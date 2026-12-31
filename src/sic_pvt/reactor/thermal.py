"""Transient axisymmetric furnace heat transfer on the region grid of any furnace spec.

Physics (generalised from Growth Studio 5, which was calibrated to furnace log 1794906604):
  * conduction with temperature-dependent conductivity per material (implicit Euler, Picard-lagged k)
  * induction heat from :mod:`induction` (distribution) × generator power × efficiency
  * radiation across gas cavities as a directional effective conductivity 4σT³·ε_eff·L, where L is the
    gas chord through the cell (diameter for runs that reach the axis) — computed from the geometry
  * radiation to the cold surroundings from every face that borders the outside, with a view factor to
    the nearest aperture found by marching through the outside region (coaxial-disk formula), plus a
    pressure-dependent convective term; water-cooled parts are fixed-temperature cells
  * PID control of the generator on a pyrometer reading (Wien correction for emissivity × window)
  * felt ageing by Si vapour (Arrhenius in the crucible-wall temperature, ∝ 1/p)
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .induction import solve_induction
from .radiation import build_enclosure
from .materials import MATERIALS, SIGMA_SB, ThermalOptions, conductivity, heat_capacity, k_argon, k_graphite, k_sic
from .source_bed import M_SIC, RHO_SIC, add_porous_plate
from .spec import CaseGeometry, resolve

RECIPE_DEFAULTS = {"Tset": 2050.0, "tHeat": 5.2, "tPump": 0.5, "tGrow": 19.6, "Tset2": 1960.0, "tGrow2": 4.7, "tCool": 34.0,
                   "coolSteps": 5, "Tend": 1050.0, "Phigh": 86660.0, "Pgrow": 267.0, "Pcool": 13332.0, "tRepress": 0.5,
                   "tHold": 0.0, "pumpShape": "log"}


def recipe_at(R: dict, t: float) -> dict:
    """Recipe state at time t (h): stage, setpoint Tsp (K), pressure P (Pa), heater on."""
    if R.get("points"):
        pts = np.asarray(R["points"], float)          # rows: t_h, T_C, P_Pa
        Tsp = float(np.interp(t, pts[:, 0], pts[:, 1])) + 273.15
        P = float(np.exp(np.interp(t, pts[:, 0], np.log(pts[:, 2]))))
        on = t <= pts[-1, 0]
        grow = P <= R.get("growth_pressure_max_Pa", 2000.0)
        return {"stage": "Growth" if grow and on else ("Off" if not on else "Ramp"), "Tsp": Tsp if on else 300.0, "P": P, "on": on, "grow": grow and on}
    R = {**RECIPE_DEFAULTS, **R}
    g2 = R.get("tGrow2", 0) or 0
    th = R.get("tHold") or 0.0
    t1 = R["tHeat"] + th; t2 = t1 + R["tPump"]; t3 = t2 + R["tGrow"]; t3b = t3 + g2; t4 = t3b + R["tCool"]
    Ts = R["Tset"] + 273.15; Ts2 = (R.get("Tset2") or R["Tset"]) + 273.15; Te = R["Tend"] + 273.15
    Pc = R.get("Pcool") or R["Phigh"]

    def logramp(a, b, f):
        f = min(1.0, max(0.0, f))
        return math.exp(math.log(a) + (math.log(b) - math.log(a)) * f)
    def pump(f):
        f = min(1.0, max(0.0, f))
        if R.get("pumpShape") == "linear":                 # linear in P: most of the decade drop comes at the end
            return R["Phigh"] + (R["Pgrow"] - R["Phigh"]) * f
        return logramp(R["Phigh"], R["Pgrow"], f)          # "log": exponential decay, constant time constant
    if t < R["tHeat"]:
        return {"stage": "Heat-up", "Tsp": 300 + (Ts - 300) * t / R["tHeat"], "P": R["Phigh"], "on": True, "grow": False}
    if t < t1:
        return {"stage": "Conditioning", "Tsp": Ts, "P": R["Phigh"], "on": True, "grow": False}
    if t < t2:
        return {"stage": "Pump-down", "Tsp": Ts, "P": pump((t - t1) / R["tPump"]), "on": True, "grow": False}
    if t < t3:
        return {"stage": "Growth", "Tsp": Ts, "P": R["Pgrow"], "on": True, "grow": True}
    if t < t3b:
        return {"stage": "Growth 2", "Tsp": Ts2, "P": R["Pgrow"], "on": True, "grow": True}
    if t < t4:
        f = (t - t3b) / R["tCool"]
        k = min(R["coolSteps"] - 1, int(f * R["coolSteps"]))
        return {"stage": "Cool-down", "Tsp": Ts2 - (k + 1) * (Ts2 - Te) / R["coolSteps"],
                "P": logramp(R["Pgrow"], Pc, (t - t3b) / R["tRepress"]), "on": True, "grow": False}
    return {"stage": "Off", "Tsp": 300.0, "P": Pc, "on": False, "grow": False}


def recipe_duration(R: dict) -> float:
    if R.get("points"):
        return float(np.asarray(R["points"], float)[-1, 0])
    R = {**RECIPE_DEFAULTS, **R}
    return R["tHeat"] + (R.get("tHold") or 0) + R["tPump"] + R["tGrow"] + (R.get("tGrow2") or 0) + R["tCool"]


def recipe_growth_start(R: dict) -> float:
    if R.get("points"):
        return 0.0
    Rr = {**RECIPE_DEFAULTS, **R}
    return Rr["tHeat"] + (Rr.get("tHold") or 0.0) + Rr["tPump"]


def output_times(R: dict, total: float, every: float) -> list:
    """Output/coupling times (h): every `every`, refined to max(tPump/12, 1 min) through pump-down and the first
    growth hour, where σ and the nucleation hazard change fastest. Identical in the browser engine."""
    win = []
    if not R.get("points"):
        Rr = {**RECIPE_DEFAULTS, **R}
        t1 = Rr["tHeat"] + (Rr.get("tHold") or 0.0)
        t2 = t1 + Rr["tPump"]
        win.append((t1, t2 + 1.0, min(every, max(Rr["tPump"] / 12.0, 1.0 / 60.0))))
    out, t = [], 0.0
    while t < total - 1e-9:
        step = every
        for a, b, st in win:
            if a - 1e-9 <= t < b - 1e-9:
                step = min(step, st)
            elif t < a - 1e-9 < t + step:
                step = a - t
        t = min(total, t + step)
        out.append(t)
    return out


def disk_view_factor(a, d):
    """Coaxial equal disks of radius a at distance d (≈ a face looking through an aperture)."""
    if d <= 0:
        return 1.0
    R = a / d
    if R > 1e3:
        return 1.0
    S = 2.0 + 1.0 / (R * R)
    return 0.5 * (S - math.sqrt(S * S - 4.0))


@dataclass
class ExteriorFace:
    k: int            # flat cell index (thermal grid)
    area: float       # m²
    half: float       # m, distance cell centre → face
    direction: str    # 'e','w','n','s'
    F: float          # view factor to the cold surroundings
    eps: float        # surface emissivity
    cold: bool = False


@dataclass
class ThermalCase:
    spec: dict
    cg: CaseGeometry
    opt: ThermalOptions
    exterior: list = field(default_factory=list)
    pyro: dict = field(default_factory=dict)

    def __post_init__(self):
        g = self.cg.grid
        self.NZ, self.NR = g.shape
        self.rf = g.rf * 1e-3
        self.zf = g.zf * 1e-3
        self.dr = np.diff(self.rf)
        self.dz = np.diff(self.zf)
        self.rc = 0.5 * (self.rf[1:] + self.rf[:-1])
        self.zc = 0.5 * (self.zf[1:] + self.zf[:-1])
        self.vol = (np.pi * (self.rf[1:] ** 2 - self.rf[:-1] ** 2))[None, :] * self.dz[:, None]
        self.refresh_geometry()
        self.pyro = self._pyrometers()

    # ---------------------------------------------------------------- geometry-derived quantities
    def refresh_geometry(self):
        cg = self.cg
        self.kind = cg.kind()
        self.active = ~np.isin(self.kind, ["ambient", "coil", "cold"])
        self.outside = np.isin(self.kind, ["ambient", "coil"])
        self.cold = self.kind == "cold"
        self.gas = self.kind == "gas"
        self.idx = -np.ones(self.active.shape, int)
        self.idx[self.active] = np.arange(int(self.active.sum()))
        self.Lr, self.Lz = self._chords()
        self.exterior = self._exterior_faces()
        self.s2s_cav = np.zeros_like(self.gas)
        self.enclosure = None
        if self.opt.cavity_radiation == "s2s":
            cav = (self.cg.role == "growth_cavity") & self.gas
            if cav.any():
                self.enclosure = build_enclosure(cav, self.rf, self.zf, self.cg.material, self.active, self.opt.s2s_rays)
                if self.enclosure is not None:
                    self.s2s_cav = cav

    def _chords(self):
        NZ, NR = self.NZ, self.NR
        Lr = np.zeros((NZ, NR))
        Lz = np.zeros((NZ, NR))
        for j in range(NZ):
            i = 0
            while i < NR:
                if not self.gas[j, i]:
                    i += 1
                    continue
                s = i
                while i < NR and self.gas[j, i]:
                    i += 1
                w = self.rf[i] - self.rf[s]
                Lr[j, s:i] = 2 * w if s == 0 else w
        for i in range(NR):
            j = 0
            while j < NZ:
                if not self.gas[j, i]:
                    j += 1
                    continue
                s = j
                while j < NZ and self.gas[j, i]:
                    j += 1
                Lz[s:j, i] = self.zf[j] - self.zf[s]
        return Lr, Lz

    def _march(self, j, i, d):
        """Walk outward from cell (j,i) (an outside cell) along direction d; return F or None if blocked."""
        NZ, NR, out = self.NZ, self.NR, self.outside
        rf, zf = self.rf, self.zf
        Fmin = 1.0
        if d in "ns":
            z_face = zf[j] if d == "n" else zf[j + 1]
            step = 1 if d == "n" else -1
            jj = j
            while 0 <= jj < NZ:
                if not out[jj, i]:
                    return None
                ia, ib = i, i
                while ia > 0 and out[jj, ia - 1]:
                    ia -= 1
                while ib < NR - 1 and out[jj, ib + 1]:
                    ib += 1
                if ib == NR - 1:
                    return Fmin
                a = rf[ib + 1] if ia == 0 else 0.5 * (rf[ib + 1] - rf[ia])
                dist = abs((zf[jj + 1] if d == "n" else zf[jj]) - z_face)
                Fmin = min(Fmin, disk_view_factor(a, dist))
                jj += step
            return Fmin
        # radial
        r_face = rf[i] if d == "e" else rf[i + 1]
        ii, sgn, dist0 = i, (1 if d == "e" else -1), 0.0
        while True:
            if ii < 0:                                     # crossed the axis: continue outward on the far side
                sgn, ii, dist0 = 1, 0, r_face
                r_face = 0.0
            if ii >= NR:
                return Fmin
            if not out[j, ii]:
                return None
            ja, jb = j, j
            while ja > 0 and out[ja - 1, ii]:
                ja -= 1
            while jb < NZ - 1 and out[jb + 1, ii]:
                jb += 1
            if ja == 0 or jb == NZ - 1:
                return Fmin
            a = 0.5 * (zf[jb + 1] - zf[ja])
            dist = dist0 + abs((rf[ii + 1] if sgn > 0 else rf[ii]) - r_face)
            Fmin = min(Fmin, disk_view_factor(a, dist))
            ii += sgn

    def _exterior_faces(self):
        NZ, NR = self.NZ, self.NR
        faces = []
        b = self.spec["boundary"]
        scale = float(b.get("view_factor_scale", 1.0))
        dirs = {"e": (0, 1), "w": (0, -1), "n": (1, 0), "s": (-1, 0)}
        perp = {"e": "ns", "w": "ns", "n": "e", "s": "e"}
        for j in range(NZ):
            for i in range(NR):
                if not self.active[j, i]:
                    continue
                eps = MATERIALS[self.cg.material[j, i]].emissivity
                for d, (dj, di) in dirs.items():
                    jj, ii = j + dj, i + di
                    if not (0 <= jj < NZ and 0 <= ii < NR):
                        continue
                    if self.active[jj, ii]:
                        continue
                    if d in "ew":
                        area = 2 * np.pi * (self.rf[i + 1] if d == "e" else self.rf[i]) * self.dz[j]
                        half = self.dr[i] / 2
                    else:
                        area = np.pi * (self.rf[i + 1] ** 2 - self.rf[i] ** 2)
                        half = self.dz[j] / 2
                    k = j * NR + i
                    if self.cold[jj, ii]:
                        faces.append(ExteriorFace(k, area, half, d, 1.0, eps, cold=True))
                        continue
                    F = self._march(jj, ii, d)
                    if F is None:
                        alts = [self._march(jj, ii, p) for p in perp[d]]
                        alts = [a for a in alts if a is not None]
                        F = 0.5 * max(alts) if alts else 0.05
                    faces.append(ExteriorFace(k, area, half, d, min(1.0, F * scale), eps))
        return faces

    def _pyrometers(self):
        out = {}
        for name, p in (self.spec.get("pyrometers") or {}).items():
            point = p["point"] if isinstance(p, dict) else p
            look = p.get("look", "down") if isinstance(p, dict) else "down"
            j, i = self.cg.grid.cell_of(*point)
            dj = {"down": -1, "up": 1}.get(look, 0)
            di = {"in": -1, "out": 1}.get(look, 0)
            for _ in range(self.NZ + self.NR):
                if 0 <= j < self.NZ and 0 <= i < self.NR and self.active[j, i] and not self.gas[j, i]:
                    break                     # pyrometers see the first solid surface (through gas)
                j += dj; i += di
            out[name] = {"cell": (int(j), int(i)), "emissivity_window": float(p.get("emissivity_window", 0.72)) if isinstance(p, dict) else 0.72,
                         "wavelength_um": float(p.get("wavelength_um", 0.9)) if isinstance(p, dict) else 0.9, "control": bool(p.get("control", name == "top")) if isinstance(p, dict) else name == "top"}
        return out


class Furnace:
    """State + time stepping for one furnace case."""

    def __init__(self, spec: dict, cg: CaseGeometry | None = None):
        self.spec = spec
        self.cg = cg or resolve(spec)
        th = spec.get("thermal", {})
        self.opt = ThermalOptions(**{k: v for k, v in th.items() if k in ThermalOptions.__dataclass_fields__})
        self.case = ThermalCase(spec, self.cg, self.opt)
        if add_porous_plate(spec, self.case, self.cg):       # Chen 2026 porous graphite plate over the source
            self.case.refresh_geometry()
        c = spec["coil"]
        self.freq = float(c.get("frequency_hz", 1e4))
        self.Pmax = float(c.get("max_power_W", 49500.0))
        self.eff = float(c.get("efficiency", 0.58))
        self.shift = float(c.get("shift_mm", 0.0))
        b = spec["boundary"]
        self.T_amb = float(b.get("T_ambient_K", 300.0))
        self.T_cold = float(b.get("T_cold_K", 300.0))
        self.h_contact = float(b.get("contact_htc", 500.0))
        self.h_conv_atm = float(b.get("convection_htc_atm", 2.0))
        ag = spec.get("ageing", {})
        self.deg_rate = float(ag.get("rate_per_h", 0.07))
        self.deg_max = float(ag.get("max", 1.0))
        self.recipe = {**RECIPE_DEFAULTS, **(spec.get("recipe") or {})} if not (spec.get("recipe") or {}).get("points") else dict(spec["recipe"])
        pid = spec.get("control", {})
        # gains scale with the available load power (220 W/K and 2400 s for the 28.7 kW calibration furnace)
        self.kp = float(pid.get("kp_W_per_K", 220.0 * self.Pmax * self.eff / 28710.0))
        self.ti = float(pid.get("ti_s", 2400.0))
        self.reset()

    # ---------------------------------------------------------------- state
    def reset(self, T0: float = 300.0):
        self.T = np.full((self.case.NZ, self.case.NR), T0)
        self.T[self.case.cold] = self.T_cold
        self.t = 0.0                     # h
        self.P = 0.0                     # load power (W)
        self.I = 0.0
        self.deg = 0.0
        self.pressure = recipe_at(self.recipe, 0.0)["P"]
        self.hist: list[dict] = []
        self._ind_T = None
        self._Ts = None
        self.update_induction(force=True)

    def update_induction(self, force=False):
        act = self.case.active
        graphite = act & np.isin(self.cg.material, ["graphite", "porous_graphite", "tac"])
        Tm = float(self.T[graphite].mean()) if graphite.any() else 300.0
        if force or self._ind_T is None or abs(Tm - self._ind_T) > 150.0:
            self.ind = solve_induction(self.cg, self.T, self.freq, self.shift, act)
            self._ind_T = Tm

    def geometry_changed(self):
        self.case.refresh_geometry()
        self._Ts = None
        self.update_induction(force=True)

    # ---------------------------------------------------------------- properties
    def _props(self):
        c, o = self.case, self.opt
        o.pressure_pa = self.pressure
        o.felt_ageing = self.deg
        NZ, NR = c.NZ, c.NR
        k = np.ones((NZ, NR))
        cp = np.ones((NZ, NR))
        rho = np.ones((NZ, NR))
        mat = self.cg.material
        for key in set(mat[c.active].ravel()):
            m = (mat == key) & c.active
            k[m] = conductivity(key, self.T[m], o)
            cp[m] = heat_capacity(key, self.T[m])
            rho[m] = MATERIALS[key].rho
        bed = getattr(self, "bed", None)
        if bed is not None and bed.mask.shape == k.shape:     # reacting source / plate: conductivity from composition
            m = bed.mask & c.active
            kb = bed.conductivity(self.T, k_sic(self.T), k_argon(self.T), k_graphite(self.T))
            k[m] = kb[m]
            f_sic, f_res, eps = bed.fractions()
            rho[m] = (f_sic * RHO_SIC + f_res * bed.rho_res)[m]
        kr, kz = k.copy(), k.copy()
        felt = np.isin(mat, ["graphite_felt", "rigid_felt"])
        kr[felt] *= o.felt_anisotropy_r
        kz[felt] *= o.felt_anisotropy_z
        fe = 1.0 / (2.0 / o.cavity_emissivity - 1.0)
        rad = 4.0 * SIGMA_SB * self.T ** 3 * fe
        eff = c.gas & ~c.s2s_cav                       # cavity with view-factor radiation: gas conduction only
        kr[eff] += rad[eff] * c.Lr[eff]
        kz[eff] += rad[eff] * c.Lz[eff]
        return kr, kz, rho * cp * c.vol

    # ---------------------------------------------------------------- one implicit step
    def step(self, dt: float | None):
        """Implicit Euler step of length dt (s); dt=None solves the steady state for the current power."""
        c = self.case
        NZ, NR = c.NZ, c.NR
        kr, kz, C = self._props()
        act, idx = c.active, c.idx
        n = int(act.sum())
        diag = np.zeros(n)
        rows, cols, vals = [], [], []
        # east faces
        A_e = 2 * np.pi * c.rf[None, 1:-1] * c.dz[:, None]
        R_e = c.dr[None, :-1] / (2 * kr[:, :-1]) + c.dr[None, 1:] / (2 * kr[:, 1:])
        G_e = A_e / R_e
        m = act[:, :-1] & act[:, 1:]
        a, b, g = idx[:, :-1][m], idx[:, 1:][m], G_e[m]
        rows += [a, b]; cols += [b, a]; vals += [-g, -g]
        np.add.at(diag, a, g); np.add.at(diag, b, g)
        # north faces
        A_n = (np.pi * (c.rf[1:] ** 2 - c.rf[:-1] ** 2))[None, :] * np.ones((NZ - 1, 1))
        R_n = c.dz[:-1, None] / (2 * kz[:-1, :]) + c.dz[1:, None] / (2 * kz[1:, :])
        G_n = A_n / R_n
        m = act[:-1, :] & act[1:, :]
        a, b, g = idx[:-1, :][m], idx[1:, :][m], G_n[m]
        rows += [a, b]; cols += [b, a]; vals += [-g, -g]
        np.add.at(diag, a, g); np.add.at(diag, b, g)
        # boundaries
        rhs_b = np.zeros(n)
        Tflat = self.T.ravel()
        krf, kzf = kr.ravel(), kz.ravel()
        hconv = self.h_conv_atm * min(1.0, self.pressure / 2e4)
        Ta = self.T_amb
        if getattr(self, "_Ts", None) is None or len(self._Ts) != len(c.exterior):
            self._Ts = np.array([Tflat[f.k] for f in c.exterior])
        for q, f in enumerate(c.exterior):
            kk = krf[f.k] if f.direction in "ew" else kzf[f.k]
            ii = idx.ravel()[f.k]
            R1 = f.half / kk
            if f.cold:
                Gb = f.area / (R1 + 1.0 / self.h_contact)
                diag[ii] += Gb
                rhs_b[ii] += Gb * self.T_cold
                continue
            # Newton linearisation of εFσ(Ts⁴ − Ta⁴) + h_c(Ts − Ta) about the last surface temperature Ts0,
            # in series with the half-cell conduction resistance R1 (stable for radiation-dominated cells)
            Ts0 = self._Ts[q]
            q0 = f.eps * f.F * SIGMA_SB * (Ts0 ** 4 - Ta ** 4) + hconv * (Ts0 - Ta)
            hp = 4.0 * f.eps * f.F * SIGMA_SB * Ts0 ** 3 + hconv + 1e-12
            Gb = f.area * hp / (1.0 + hp * R1)
            diag[ii] += Gb
            rhs_b[ii] += f.area * (hp * Ts0 - q0) / (1.0 + hp * R1)
        if c.enclosure is not None:                   # surface-to-surface links, secant-linearised
            la, lb, cf = c.enclosure.links
            Ta_, Tb_ = Tflat[la], Tflat[lb]
            G = cf * SIGMA_SB * (Ta_ * Ta_ + Tb_ * Tb_) * (Ta_ + Tb_)
            ia, ib = idx.ravel()[la], idx.ravel()[lb]
            both = (ia >= 0) & (ib >= 0)
            rows += [ia[both], ib[both]]; cols += [ib[both], ia[both]]; vals += [-G[both], -G[both]]
            np.add.at(diag, ia[both], G[both]); np.add.at(diag, ib[both], G[both])
            for side, other in ((ia, lb), (ib, la)):        # link to a fixed-temperature cell
                m_ = (side >= 0) & ~both
                np.add.at(diag, side[m_], G[m_])
                np.add.at(rhs_b, side[m_], G[m_] * Tflat[other[m_]])
        Cv = C[act] / dt if dt else np.zeros(n)
        Q = self.P * self.ind.weights[act]
        A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)) + sp.diags(diag + Cv)
        rhs = Cv * self.T[act] + Q + rhs_b
        self.T[act] = spla.spsolve(A.tocsc(), rhs)
        # update the surface temperatures: q = (h'T + q0 − h'Ts0)/(1 + h'R1), Ts = T − q R1
        Tn = self.T.ravel()
        for q, f in enumerate(c.exterior):
            if f.cold:
                continue
            kk = krf[f.k] if f.direction in "ew" else kzf[f.k]
            R1 = f.half / kk
            Ts0 = self._Ts[q]
            q0 = f.eps * f.F * SIGMA_SB * (Ts0 ** 4 - Ta ** 4) + hconv * (Ts0 - Ta)
            hp = 4.0 * f.eps * f.F * SIGMA_SB * Ts0 ** 3 + hconv + 1e-12
            flux = (hp * Tn[f.k] + q0 - hp * Ts0) / (1.0 + hp * R1)
            self._Ts[q] = max(Ta, Tn[f.k] - flux * R1)

    # ---------------------------------------------------------------- instrumentation and control
    def pyrometer(self, name: str) -> float:
        p = self.case.pyro[name]
        t = self.T[p["cell"]]
        lam = p["wavelength_um"] * 1e-6
        return 1.0 / (1.0 / t - (lam / 0.014388) * math.log(min(1.0, max(0.05, p["emissivity_window"]))))

    def control_pyrometer(self) -> str | None:
        for k, p in self.case.pyro.items():
            if p["control"]:
                return k
        return next(iter(self.case.pyro), None)

    def control(self, dt: float, rc: dict):
        if not rc["on"]:
            self.P = 0.0
            self.I = 0.0
            return
        name = self.control_pyrometer()
        meas = self.pyrometer(name) if name else float(self.T[self.case.active].max())
        e = rc["Tsp"] - meas
        u = self.kp * e + self.I
        if 0 < u < self.Pmax * self.eff:
            self.I += self.kp * e * dt / self.ti
        if e < 0 and self.I > 0 and u <= 0:
            self.I *= 0.98
        self.P = max(0.0, min(self.Pmax * self.eff, u))

    def degrade(self, dt: float):
        if not self.deg_rate:
            return
        mat = self.cg.material
        felt = np.isin(mat, ["graphite_felt", "rigid_felt"])
        hot = self.case.active & np.isin(mat, ["graphite", "porous_graphite"])
        border = np.zeros_like(felt)
        border[:, 1:] |= hot[:, 1:] & felt[:, :-1]
        border[:, :-1] |= hot[:, :-1] & felt[:, 1:]
        Tw = float(self.T[border].mean()) if border.any() else float(self.T[hot].mean())
        p = max(50.0, self.pressure)
        r = self.deg_rate / 3600 * math.exp(-6.5e4 * (1 / Tw - 1 / 2500)) * min(1.0, 267 / p) * (1 - self.deg / self.deg_max)
        if r > 0:
            self.deg += r * dt

    def advance(self, hours: float, dt_max: float = 120.0, on_step=None):
        left = hours * 3600.0
        while left > 1e-6:
            dt = min(left, dt_max)
            rc = recipe_at(self.recipe, self.t)
            self.pressure = rc["P"]
            self.control(dt, rc)
            self.step(dt)
            self.degrade(dt)
            self.t += dt / 3600.0
            left -= dt
            self.update_induction()
            if on_step:
                on_step(self, rc)

    def solve_steady_power(self, P: float, max_steps: int = 400, tol: float = 0.02):
        """Steady temperatures for a fixed load power by pseudo-transient continuation (implicit steps with a
        growing time step; plain Picard on the T³ radiation terms does not converge)."""
        self.P = P
        dt = 300.0
        act = self.case.active
        for _ in range(max_steps):
            T0 = self.T[act].copy()
            self.step(dt)
            self.update_induction()
            d = float(np.max(np.abs(self.T[act] - T0)))
            if dt >= 2e4 and d < tol:
                break
            dt = min(5e4, dt * 1.25) if d < 30 else max(300.0, dt * 0.7)
        return self

    def steady(self, T_set_C: float, pressure_pa: float, hours: float | None = None, dt: float | None = None, tol_K: float = 0.3):
        """Steady state at the power that makes the control pyrometer read T_set_C (secant on power).
        ``hours``/``dt`` are accepted for backward compatibility and ignored."""
        self.pressure = pressure_pa
        target = T_set_C + 273.15
        name = self.control_pyrometer()
        read = (lambda: self.pyrometer(name)) if name else (lambda: float(self.T[self.case.active].max()))
        Pmax = self.Pmax * self.eff
        if float(self.T[self.case.active].mean()) < 0.5 * target:
            self.T[self.case.active] = 0.8 * target
        P0, P1 = 0.25 * Pmax, 0.45 * Pmax
        self.solve_steady_power(P0)
        f0 = read() - target
        self.solve_steady_power(P1)
        f1 = read() - target
        for _ in range(30):
            if abs(f1) < tol_K or abs(f1 - f0) < 1e-9:
                break
            P2 = float(np.clip(P1 - f1 * (P1 - P0) / (f1 - f0), 0.02 * Pmax, 1.5 * Pmax))
            P0, f0 = P1, f1
            P1 = P2
            self.solve_steady_power(P1)
            f1 = read() - target
        self.I = self.P - self.kp * (target - read())       # bumpless hand-over to the PID
        return self

    def record(self, rc: dict, **extra):
        row = {"t_h": self.t, "stage": rc.get("stage"), "Tsp_K": rc.get("Tsp"), "P_Pa": self.pressure,
               "power_W": self.P, "generator_W": self.P / self.eff if self.eff else self.P, "ageing": self.deg}
        for name in self.case.pyro:
            row[f"pyro_{name}_K"] = self.pyrometer(name)
        row.update(extra)
        self.hist.append(row)
        return row

    def boundary_losses(self) -> float:
        """Heat leaving through all exterior and cold faces (W) at the current state (energy-balance check)."""
        c = self.case
        Tf = self.T.ravel()
        hconv = self.h_conv_atm * min(1.0, self.pressure / 2e4)
        Ta = self.T_amb
        kr, kz, _ = self._props()
        krf, kzf = kr.ravel(), kz.ravel()
        tot = 0.0
        for q, f in enumerate(c.exterior):
            kk = krf[f.k] if f.direction in "ew" else kzf[f.k]
            if f.cold:
                tot += f.area / (f.half / kk + 1.0 / self.h_contact) * (Tf[f.k] - self.T_cold)
            else:
                Ts = self._Ts[q]
                tot += f.area * (f.eps * f.F * SIGMA_SB * (Ts ** 4 - Ta ** 4) + hconv * (Ts - Ta))
        return float(tot)

    def temperature_at(self, r_mm: float, z_mm: float) -> float:
        j, i = self.cg.grid.cell_of(r_mm, z_mm)
        return float(self.T[j, i])
