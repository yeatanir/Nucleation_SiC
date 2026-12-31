"""Cross-checks against Ramadan et al., J. Cryst. Growth 693 (2026) 128724 (Leoben / EBNER).

  python scripts/leoben_benchmark.py [furnace.json] [--rays] [--paper]

A. Diffusivity: our Chapman-Enskog D_i vs the paper's Kaldis-Piechotka D = 5e-6 (T/273)^1.8 (1e5/P).
B. Equilibrium pressures over SiC + C vs the paper's EPP law p* = exp(30.77 - 6.71e4/T).
C. The paper's 1-D activity model (Eq. 35-38, Si + SiC2 only). With equal resistances for both species,
   a_Si at the seed depends on Ts, Tc (and P with Stefan flow) only, not on L or D, so the paper's
   Fig. 7 (Ts = 2500 K, P = 700 Pa) is a direct check on the thermodynamic data.
D. Our furnace: full-model axis values vs the 1-D model on the same Ts, Tc.
E. (--rays) radiation convergence in ray count, the analogue of the paper's azimuthal-resolution study (Fig. 5).
F. (--paper) our furnace with the paper's transport assumptions (Kaldis D, inert walls, 700 Pa).
"""
from __future__ import annotations

import sys
import time

import numpy as np

from sic_pvt.reactor.benchmarks import SRC, a_si_1d, epp, kaldis, rate_1d
from sic_pvt.reactor.spec import load_spec
from sic_pvt.reactor.thermal import Furnace
from sic_pvt.reactor.transport import diffusivity, p_si_liquid, solve_transport, SPECIES

def main(argv):
    T, P = 2500.0, 700.0
    print("A. Diffusivity at 2500 K, 700 Pa (m^2/s)")
    for s in SPECIES:
        print(f"   {s:5s} Chapman-Enskog {diffusivity(s, T, P):.4f}   Kaldis-Piechotka {kaldis(T, P):.4f}"
              f"   ratio {diffusivity(s, T, P) / kaldis(T, P):.2f}")
    print("B. Equilibrium pressures over SiC + C (Pa)")
    for t in (2400.0, 2500.0, 2600.0):
        p = SRC.partial_pressure_pa(t)
        print(f"   {t:.0f} K  Si {p['Si']:.1f}  SiC2 {p['SiC2']:.1f}  Si2C {p['Si2C']:.1f}   EPP {epp(t):.1f}"
              f"   a_Si(SiC+C) {p['Si'] / p_si_liquid(t):.3f}")
    print("C. Seed a_Si vs ΔT at Ts = 2500 K, P = 700 Pa (paper Fig. 7: diffusion 0.27 → 0.46, Stefan 0.27 → 0.57)")
    for dT in (20, 40, 60, 80, 100):
        d, _ = a_si_1d(T, T + dT)
        s, _ = a_si_1d(T, T + dT, P)
        print(f"   ΔT {dT:3d} K  diffusion {d:.3f}  Stefan {s:.3f}")
    print("   1-D growth rate at the seed centre (paper Fig. 9b: ~0.04 / 0.15 / 0.29 mm/h at ΔT 20 / 60 / 100 K)")
    for L in (0.02, 0.03, 0.04):
        print(f"   L {L * 1e3:.0f} mm: " + "  ".join(f"ΔT {dT}: {rate_1d(T, T + dT, L, P):.3f}" for dT in (20, 60, 100)))

    path = argv[0] if argv and not argv[0].startswith("--") else None
    if path is None:
        return
    spec = load_spec(path)
    Tset, Pg = spec["recipe"]["Tset"], spec["recipe"].get("Pgrow", 265)
    rays = [24, 48, 96, 192, 384, 768] if "--rays" in argv else [spec.get("thermal", {}).get("s2s_rays", 192)]
    print(f"D/E. {path}: steady at {Tset} °C, {Pg} Pa")
    variants = [(f"rays {nr:4d}", {"thermal": {"s2s_rays": nr}}) for nr in rays]
    if "--paper" in argv:   # the paper's transport assumptions on our furnace
        variants += [("Kaldis D", {"process": {"diffusivity": "kaldis"}}),
                     ("Kaldis D, inert walls", {"process": {"diffusivity": "kaldis", "wall_condition": "inert"}}),
                     ("Kaldis D, inert walls, 700 Pa", {"process": {"diffusivity": "kaldis", "wall_condition": "inert"}, "P": 700.0})]
    for lab, ov in variants:
        sp = load_spec(path)
        for k, v in ov.items():
            if isinstance(v, dict):
                sp.setdefault(k, {}).update(v)
        Pv = ov.get("P", Pg)
        t0 = time.time()
        F = Furnace(sp)
        F.steady(Tset, Pv, hours=30.0, dt=300.0)
        tr = solve_transport(F)
        fr = tr.front["faces"]
        c = fr[0]
        src = (F.cg.role == "source") & F.case.active
        j_top = np.nonzero(src[:, 0])[0].max()
        Tc = float(F.T[j_top, 0])
        aSi1, _ = a_si_1d(c["T_K"], Tc)
        L = c["z_mm"] / 1e3 - F.case.zf[j_top + 1]
        print(f"   {lab}: P_gen {F.P / F.eff / 1e3:.3f} kW  seed centre {c['T_K']:.2f} K  edge-centre"
              f" {fr[-1]['T_K'] - c['T_K']:+.2f} K  source top {Tc:.2f} K (ΔT {Tc - c['T_K']:.1f} K, L {L * 1e3:.0f} mm)"
              f"  a_Si full {c['a_Si']:.3f} / 1-D {aSi1:.3f}  rate full {c['rate_mm_h']:.3f} / 1-D {rate_1d(c['T_K'], Tc, L, Pv):.3f} mm/h"
              f"  [{time.time() - t0:.0f} s]")


if __name__ == "__main__":
    main(sys.argv[1:])
