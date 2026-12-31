"""Gaussian-process surrogate, sensitivity analysis and Bayesian (MCMC) calibration of furnace parameters.

Implements the workflow of L. Taucher et al., CrystEngComm 26 (2024) 6322, doi:10.1039/D4CE00866A
("Machine learning assisted calibration of PVT simulations for SiC crystal growth"):

1. A surrogate T_pyro = GP(x) of the furnace model, with x = [controls q, material parameters θ] normalised to
   [0, 1] by their ranges, and a squared-exponential kernel with one length scale per input (SE-ARD):

       k(x, x') = σ_f² exp(−½ Σ_d (x_d − x'_d)² / ℓ_d²) + σ_n² δ

   Hyperparameters (ℓ_d, σ_f, σ_n) maximise the log marginal likelihood (L-BFGS-B, analytic gradient, restarts).
2. Sensitivity: N Latin-hypercube points; each input in turn is swept over M values across its range with the
   others held, and the finite-difference slopes dT/dx of all N × (M − 1) pairs give a mean and spread (Table 2).
3. Calibration: Metropolis sampling of p(θ | D) ∝ Π_j Π_i N(d_ij | GP_j(q_i, θ), σ²) · Π_k N(θ_k | centre, (range/6)²),
   with σ = 5 °C (pyrometer uncertainty / 1.96) and both pyrometers j = top, bottom (Table 3).

The same machinery calibrates this code's own furnace model: `sample_model` runs the Python reactor at a
Latin-hypercube design of spec parameters (any dotted path, e.g. "thermal.felt_k_scale"), and the GP + MCMC
fit them to the user's logged pyrometer readings.

Taucher's 150 COMSOL training samples are published as ESI; they are not redistributed here. Point
`load_taucher_training` at the two text files (top and bottom pyrometer) to reproduce Tables 2 and 3.
The experimental calibration and test runs (Tables 4 and 5) are small published tables and are included below.
"""
from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.linalg import cho_factor, cho_solve

# ------------------------------------------------------------------ Taucher 2024 inputs (Table 1), in their ESI column order
TAUCHER_INPUTS = ["f", "z", "C_gamma_c", "gamma_ins", "eps_c", "eps_SiC", "eps_steel", "C_lambda_c", "C_lambda_ins", "P"]
TAUCHER_RANGES = {"P": (5.0, 11.0), "z": (-30.0, 35.0), "f": (6.5, 7.5), "eps_c": (0.5, 1.0), "eps_SiC": (0.8, 0.95),
                  "eps_steel": (0.1, 0.3), "gamma_ins": (400.0, 1600.0), "C_gamma_c": (0.6, 1.2), "C_lambda_ins": (0.9, 1.5),
                  "C_lambda_c": (0.6, 1.4)}
# slope units of Table 2: change of the input per reported slope
TAUCHER_SLOPE_STEP = {"P": 0.1, "z": 1.0, "f": 0.1, "eps_c": 0.1, "eps_SiC": 0.1, "eps_steel": 0.1, "gamma_ins": 100.0,
                      "C_gamma_c": 0.1, "C_lambda_ins": 0.1, "C_lambda_c": 0.1}
TAUCHER_TABLE2 = {"P": 9.19, "z": 2.32, "f": -2.34, "eps_c": -9.32, "eps_SiC": -0.23, "eps_steel": -1.77e-3, "gamma_ins": -6.16,
                  "C_gamma_c": -14.33, "C_lambda_ins": -45.80, "C_lambda_c": -1.86}
TAUCHER_TABLE3 = {"eps_c": (0.949, 0.052), "gamma_ins": (776.42, 170.32), "C_gamma_c": (0.725, 0.030),
                  "C_lambda_ins": (1.274, 0.034), "C_lambda_c": (1.429, 0.095)}
TAUCHER_CALIBRATED = ["eps_c", "gamma_ins", "C_gamma_c", "C_lambda_ins", "C_lambda_c"]
# Table 4 (calibration run) and Table 5 (test run): P [kW], z [mm], T_top [°C], T_bottom [°C]; f = 7 kHz, 5 mbar Ar
TAUCHER_TABLE4 = [(9.90, -30, 1900, 1865.0), (9.40, -20, 1900, 1865.0), (6.50, -20, 1600, 1583.5), (7.36, -20, 1700, 1679.0),
                  (8.30, -20, 1800, 1770.0), (7.82, -5, 1800, 1758.0), (6.10, -5, 1600, 1584.5), (7.00, -5, 1700, 1681.6),
                  (8.97, -5, 1900, 1875.3), (8.66, 5, 1900, 1854.1), (6.80, 5, 1700, 1687.0), (7.71, 5, 1800, 1775.4),
                  (7.50, 15, 1800, 1768.8), (5.80, 15, 1600, 1595.7), (6.20, 15, 1650, 1619.8), (6.60, 15, 1700, 1676.8),
                  (7.10, 15, 1750, 1719.1), (8.00, 15, 1850, 1802.1), (8.53, 15, 1900, 1851.0), (8.34, 25, 1900, 1846.5),
                  (8.25, 35, 1900, 1851.1)]
TAUCHER_TABLE5 = [(5.31, -20, 1450, 1460.0), (5.67, -20, 1500, 1507.0), (6.05, -20, 1550, 1554.0), (6.45, -20, 1600, 1601.0),
                  (6.86, -20, 1650, 1647.0), (7.31, -20, 1700, 1694.0), (8.27, -20, 1800, 1787.0), (8.80, -20, 1850, 1834.0),
                  (9.35, -20, 1900, 1880.0), (9.94, -20, 1950, 1927.0), (10.56, -20, 2000, 1974.0), (5.34, 0, 1500, 1502.0),
                  (5.68, 0, 1550, 1549.0), (6.06, 0, 1600, 1595.0), (6.87, 0, 1700, 1688.0), (7.30, 0, 1750, 1735.0),
                  (7.76, 0, 1799, 1781.0), (8.26, 0, 1850, 1827.0), (8.78, 0, 1900, 1873.0), (9.32, 0, 1950, 1920.0),
                  (9.90, 0, 2000, 1966.0)]


def load_taucher_training(path) -> tuple[np.ndarray, np.ndarray]:
    """Read one of Taucher's ESI files: columns f, z, C_γ,c, γ_ins, ε_c, ε_SiC, ε_steel, C_λ,c, C_λ,ins, P, T."""
    rows = []
    for line in Path(path).read_text(errors="ignore").splitlines():
        parts = line.split()
        if len(parts) == 11:
            try:
                rows.append([float(v) for v in parts])
            except ValueError:
                continue
    a = np.array(rows)
    return a[:, :10], a[:, 10]


# ------------------------------------------------------------------ Gaussian process (SE-ARD)
@dataclass
class GaussianProcess:
    names: list
    lo: np.ndarray
    hi: np.ndarray
    log_ell: np.ndarray = None
    log_sf: float = 0.0
    log_sn: float = -4.0
    X: np.ndarray = None
    y_mean: float = 0.0
    y_std: float = 1.0
    alpha: np.ndarray = None
    L: tuple = None
    lml: float = field(default=float("nan"))

    def norm(self, X):
        return (np.asarray(X, float) - self.lo) / (self.hi - self.lo)

    @staticmethod
    def _k(A, B, ell, sf2):
        d = (A[:, None, :] - B[None, :, :]) / ell
        return sf2 * np.exp(-0.5 * np.einsum("ijk,ijk->ij", d, d))

    def _nlml(self, th, Xn, yn):
        D = Xn.shape[1]
        ell, sf2, sn2 = np.exp(th[:D]), math.exp(2 * th[D]), math.exp(2 * th[D + 1])
        n = len(yn)
        d2 = ((Xn[:, None, :] - Xn[None, :, :]) / ell) ** 2          # (n, n, D)
        K0 = sf2 * np.exp(-0.5 * d2.sum(2))
        K = K0 + (sn2 + 1e-10) * np.eye(n)
        try:
            c = cho_factor(K, lower=True)
        except np.linalg.LinAlgError:
            return 1e10, np.zeros_like(th)
        a = cho_solve(c, yn)
        nl = 0.5 * yn @ a + np.log(np.diag(c[0])).sum() + 0.5 * n * math.log(2 * math.pi)
        W = np.outer(a, a) - cho_solve(c, np.eye(n))                   # ∂nlml/∂θ = −½ tr(W ∂K/∂θ)
        g = np.empty_like(th)
        for q in range(D):
            g[q] = -0.5 * np.sum(W * K0 * d2[:, :, q])
        g[D] = -0.5 * np.sum(W * 2 * K0)
        g[D + 1] = -0.5 * np.trace(W) * 2 * sn2
        return nl, g

    def fit(self, X, y, restarts: int = 4, seed: int = 0, ell0=None):
        Xn = self.norm(X)
        y = np.asarray(y, float)
        self.y_mean, self.y_std = float(y.mean()), float(y.std() or 1.0)
        yn = (y - self.y_mean) / self.y_std
        D = Xn.shape[1]
        rng = np.random.default_rng(seed)
        best = None
        bounds = [(math.log(0.03), math.log(1e6))] * D + [(math.log(0.05), math.log(50.0)), (math.log(1e-5), math.log(0.3))]
        starts = [np.r_[np.log(np.full(D, 1.0) if ell0 is None else ell0), math.log(1.0), math.log(1e-3)]]
        starts += [np.r_[rng.uniform(math.log(0.3), math.log(30.0), D), rng.uniform(-0.5, 1.0), rng.uniform(-7, -3)] for _ in range(restarts)]
        for th0 in starts:
            r = minimize(self._nlml, th0, args=(Xn, yn), jac=True, method="L-BFGS-B", bounds=bounds, options={"maxiter": 400})
            if best is None or r.fun < best.fun:
                best = r
        th = best.x
        self.log_ell, self.log_sf, self.log_sn = th[:D], float(th[D]), float(th[D + 1])
        self.lml = -float(best.fun)
        self.X = Xn
        K = self._k(Xn, Xn, np.exp(self.log_ell), math.exp(2 * self.log_sf)) + (math.exp(2 * self.log_sn) + 1e-10) * np.eye(len(yn))
        self.L = cho_factor(K, lower=True)
        self.alpha = cho_solve(self.L, yn)
        return self

    @property
    def length_scales(self) -> dict:
        return dict(zip(self.names, np.exp(self.log_ell)))

    def predict(self, X, return_std: bool = False):
        Xs = self.norm(np.atleast_2d(X))
        ks = self._k(Xs, self.X, np.exp(self.log_ell), math.exp(2 * self.log_sf))
        mu = self.y_mean + self.y_std * (ks @ self.alpha)
        if not return_std:
            return mu
        v = cho_solve(self.L, ks.T)
        var = math.exp(2 * self.log_sf) - np.einsum("ij,ji->i", ks, v)
        return mu, self.y_std * np.sqrt(np.maximum(var, 0.0))


def latin_hypercube(n: int, d: int, rng) -> np.ndarray:
    u = (rng.random((n, d)) + np.arange(n)[:, None]) / n
    for k in range(d):
        u[:, k] = rng.permutation(u[:, k])
    return u


def sensitivity(gp: GaussianProcess, n_lhs: int = 2000, n_values: int = 50, seed: int = 1, steps: dict | None = None) -> dict:
    """Taucher's one-at-a-time sweep over an LHS design. Returns {input: (mean slope, std slope)} per `steps` unit."""
    rng = np.random.default_rng(seed)
    D = len(gp.names)
    base = gp.lo + latin_hypercube(n_lhs, D, rng) * (gp.hi - gp.lo)
    out = {}
    for d, nm in enumerate(gp.names):
        vals = np.linspace(gp.lo[d], gp.hi[d], n_values)
        T = np.empty((n_values, n_lhs))
        for m, v in enumerate(vals):
            Xm = base.copy()
            Xm[:, d] = v
            T[m] = gp.predict(Xm)
        sl = np.diff(T, axis=0) / np.diff(vals)[:, None] * ((steps or {}).get(nm, 1.0))
        out[nm] = (float(sl.mean()), float(sl.std()))
    return out


# ------------------------------------------------------------------ Metropolis calibration
@dataclass
class Posterior:
    names: list
    mean: dict
    std: dict
    accept: float
    chain: np.ndarray
    mae_C: float


def metropolis(logp, x0, prop_sd, n_iter: int, rng, burn: int = 0, thin: int = 10):
    x = np.array(x0, float)
    lp = logp(x)
    keep, acc = [], 0
    for it in range(n_iter):
        y = x + prop_sd * rng.standard_normal(len(x))
        ly = logp(y)
        if math.log(rng.random() + 1e-300) < ly - lp:
            x, lp = y, ly
            acc += 1
        if it >= burn and (it - burn) % thin == 0:
            keep.append(x.copy())
    return np.array(keep), acc / max(n_iter, 1)


def calibrate(models: dict, data: list, controls: list, theta_names: list, ranges: dict, fixed: dict | None = None,
              sigma_C: float = 5.0, n_iter: int = 200_000, burn: int = 10_000, seed: int = 2, prop_frac: float = 0.02) -> Posterior:
    """models: {pyrometer: GaussianProcess} sharing input names; data: list of dicts with the control values and
    the measured temperature for each pyrometer name. Gaussian priors centred in the ranges, σ = range/6."""
    names = next(iter(models.values())).names
    fixed = fixed or {}
    lo = np.array([ranges[t][0] for t in theta_names])
    hi = np.array([ranges[t][1] for t in theta_names])
    mu0, sd0 = 0.5 * (lo + hi), (hi - lo) / 6.0
    n = len(data)
    X = np.zeros((n, len(names)))
    for i, row in enumerate(data):
        for nm in names:
            if nm in row:
                X[i, names.index(nm)] = row[nm]
            elif nm in fixed:
                X[i, names.index(nm)] = fixed[nm]
            elif nm not in theta_names:
                lo_, hi_ = models[next(iter(models))].lo[names.index(nm)], models[next(iter(models))].hi[names.index(nm)]
                X[i, names.index(nm)] = 0.5 * (lo_ + hi_)
    cols = [names.index(t) for t in theta_names]
    obs = {p: np.array([row[p] for row in data]) for p in models}

    def logp(th):
        Xt = X.copy()
        Xt[:, cols] = th
        s = -0.5 * np.sum(((th - mu0) / sd0) ** 2)
        for p, gp in models.items():
            s -= 0.5 * np.sum(((obs[p] - gp.predict(Xt)) / sigma_C) ** 2)
        return s

    rng = np.random.default_rng(seed)
    chain, acc = metropolis(logp, mu0, prop_frac * (hi - lo), n_iter, rng, burn=burn)
    mean = dict(zip(theta_names, chain.mean(0)))
    std = dict(zip(theta_names, chain.std(0)))
    Xt = X.copy()
    Xt[:, cols] = chain.mean(0)
    mae = float(np.mean(np.concatenate([np.abs(obs[p] - gp.predict(Xt)) for p, gp in models.items()])))
    return Posterior(theta_names, mean, std, acc, chain, mae)


def taucher_models(top_path, bottom_path, restarts: int = 4) -> dict:
    lo = np.array([TAUCHER_RANGES[n][0] for n in TAUCHER_INPUTS])
    hi = np.array([TAUCHER_RANGES[n][1] for n in TAUCHER_INPUTS])
    out = {}
    for name, p in (("T_top", top_path), ("T_bottom", bottom_path)):
        X, y = load_taucher_training(p)
        out[name] = GaussianProcess(list(TAUCHER_INPUTS), lo, hi).fit(X, y, restarts=restarts)
    return out


def taucher_calibration(models: dict, n_iter: int = 200_000, seed: int = 2) -> Posterior:
    data = [{"P": P, "z": z, "f": 7.0, "T_top": Tt, "T_bottom": Tb} for P, z, Tt, Tb in TAUCHER_TABLE4]
    fixed = {"eps_SiC": 0.875, "eps_steel": 0.2}       # negligible inputs (Table 2) held at the centre of their range
    return calibrate(models, data, ["P", "z", "f"], TAUCHER_CALIBRATED, TAUCHER_RANGES, fixed=fixed, n_iter=n_iter, seed=seed)


# ------------------------------------------------------------------ surrogate of this code's furnace model
def _set_path(d: dict, path: str, value):
    keys = path.split(".")
    for k in keys[:-1]:
        d = d.setdefault(k, {})
    d[keys[-1]] = value


def sample_model(spec: dict, params: dict, n: int, power_W: tuple | None = None, pressure_pa: float = 500.0,
                 seed: int = 3, pyrometers=("top", "bottom")) -> tuple[np.ndarray, dict]:
    """Run the Python reactor in steady state at an LHS design over `params` = {dotted spec path: (lo, hi)}.
    The load power is an extra input "power_W" when `power_W = (lo, hi)` is given. Returns X (n, d) and
    {pyrometer: T in °C}. Each sample is one steady thermal solve."""
    from .spec import load_spec
    from .thermal import Furnace
    base = load_spec(spec) if not isinstance(spec, dict) else spec
    names = list(params) + (["power_W"] if power_W else [])
    lo = np.array([params[p][0] for p in params] + ([power_W[0]] if power_W else []))
    hi = np.array([params[p][1] for p in params] + ([power_W[1]] if power_W else []))
    rng = np.random.default_rng(seed)
    X = lo + latin_hypercube(n, len(names), rng) * (hi - lo)
    T = {p: np.zeros(n) for p in pyrometers}
    for i in range(n):
        s = copy.deepcopy(base)
        for k, nm in enumerate(names[:len(params)]):
            _set_path(s, nm, float(X[i, k]))
        F = Furnace(s)
        F.pressure = pressure_pa
        P = float(X[i, -1]) if power_W else 0.6 * F.Pmax * F.eff
        F.solve_steady_power(P)
        for p in pyrometers:
            T[p][i] = F.pyrometer(p) - 273.15
    return X, T, names, lo, hi
