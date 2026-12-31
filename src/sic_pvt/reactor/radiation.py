"""Surface-to-surface (gray, diffuse) radiation in an axisymmetric enclosure: the growth cavity.

View factors between the ring surfaces bounding the cavity are found by ray tracing in 3D:
from each face, ``n_rays`` cosine-weighted rays leave from points stratified over the face (Halton
sequence, bases 2/3/5, so the result is deterministic and identical in the browser port). Each ray is
marched through the r–z cell map of the cavity, using r = √(x² + y²), and refined by bisection where it
leaves the cavity. The crossing identifies the face it hits. Reciprocity is imposed (A_i F_ij = A_j F_ji)
and the row sums are restored by symmetric scaling.

The gray-diffuse exchange is then K = (I − F)(I − (I − E)F)⁻¹ E, with net flux q = K σT⁴. It is written as
symmetric links between the solid cells behind each face, Q_ab = S_ab (σT_a⁴ − σT_b⁴), with
S_ab = ½(A_a|K_ab| + A_b|K_ba|). The heat solver linearises each link with the secant
σ(T_a² + T_b²)(T_a + T_b), so it adds to the conduction matrix like an ordinary conductance.
Inside the cavity, gas cells then carry only gas conduction: the effective radiative conductivity is switched off there.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .materials import MATERIALS

SIGMA_SB = 5.670374419e-8


def halton(index, base):
    """Radical inverse of integer array ``index`` in ``base`` (vectorised)."""
    index = np.asarray(index, dtype=np.int64)
    f = np.ones(index.shape)
    r = np.zeros(index.shape)
    i = index.copy()
    while np.any(i > 0):
        f = f / base
        r = r + f * (i % base)
        i = i // base
    return r


@dataclass
class Enclosure:
    faces: list            # dicts: k (cavity cell flat), kn (neighbour flat), d (0 e, 1 w, 2 n, 3 s), area (m²), eps
    F: np.ndarray          # view factors (n, n)
    S: np.ndarray          # symmetric exchange coefficients S_ij (m², multiply by σ(T_i⁴ − T_j⁴))
    links: tuple           # (a_cell, b_cell, coeff) aggregated per pair of neighbour cells
    lost_fraction: float


def enclosure_faces(cav, rf, zf, material, active):
    """Faces between cavity cells and non-cavity neighbours, in the order: e, w, n, s blocks, row-major."""
    NZ, NR = cav.shape
    faces = []
    for d, (dj, di) in enumerate(((0, 1), (0, -1), (1, 0), (-1, 0))):
        J, I = np.nonzero(cav)
        for j, i in zip(J, I):
            jj, ii = j + dj, i + di
            if not (0 <= jj < NZ and 0 <= ii < NR) or cav[jj, ii]:
                continue
            if d <= 1:
                rface = rf[i + 1] if d == 0 else rf[i]
                area = 2 * np.pi * rface * (zf[j + 1] - zf[j])
            else:
                area = np.pi * (rf[i + 1] ** 2 - rf[i] ** 2)
            m = material[jj, ii]
            eps = MATERIALS[m].emissivity if (active[jj, ii] and MATERIALS[m].kind != "gas") else 1.0
            if area <= 0:
                continue
            faces.append({"j": int(j), "i": int(i), "jn": int(jj), "in": int(ii), "d": d, "area": float(area), "eps": float(eps)})
    return faces


def view_factors(cav, rf, zf, faces, n_rays: int = 192, step_frac: float = 0.3, max_steps: int = 4000):
    """Monte Carlo (deterministic Halton) view factors between the enclosure faces. rf, zf in metres."""
    NZ, NR = cav.shape
    n = len(faces)
    NN = NZ * NR
    fkeys = np.array([(f["j"] * NR + f["i"]) * NN + (f["jn"] * NR + f["in"]) for f in faces], dtype=np.int64)
    keys_order = np.argsort(fkeys, kind="stable")
    keys_sorted = fkeys[keys_order]
    # emission samples for all faces at once
    q_idx = np.repeat(np.arange(n), n_rays)
    g = np.arange(n * n_rays, dtype=np.int64) + 1
    u1, u2, u3 = halton(g, 2), halton(g, 3), halton(g, 5)
    d = np.array([f["d"] for f in faces])[q_idx]
    jj = np.array([f["j"] for f in faces])[q_idx]
    ii = np.array([f["i"] for f in faces])[q_idx]
    vert = d <= 1
    r0 = rf[ii]; r1 = rf[ii + 1]; z0 = zf[jj]; z1 = zf[jj + 1]
    rpos = np.where(vert, np.where(d == 0, r1, r0), np.sqrt(r0 * r0 + u1 * (r1 * r1 - r0 * r0)))
    zpos = np.where(vert, z0 + u1 * (z1 - z0), np.where(d == 2, z1, z0))
    # inward normal (into the cavity cell): e → −x, w → +x, n → −z, s → +z (emission point at azimuth 0: x = r, y = 0)
    nx = np.where(d == 0, -1.0, np.where(d == 1, 1.0, 0.0))
    nz = np.where(d == 2, -1.0, np.where(d == 3, 1.0, 0.0))
    phi = 2 * np.pi * u2
    st = np.sqrt(u3)
    ct = np.sqrt(1.0 - u3)
    # tangents: vertical faces t1 = y, t2 = z; horizontal faces t1 = x, t2 = y
    dx = np.where(vert, nx * ct + 0.0, st * np.cos(phi))
    dy = np.where(vert, st * np.cos(phi), st * np.sin(phi))
    dz = np.where(vert, st * np.sin(phi), nz * ct)
    x0 = rpos + nx * 1e-9
    y0 = np.zeros_like(rpos)
    zz0 = zpos + nz * 1e-9

    hits = np.full(n * n_rays, -1)
    alive = np.ones(n * n_rays, bool)
    t = np.zeros(n * n_rays)
    DR = np.diff(rf)
    DZ = np.diff(zf)
    # adaptive march: step = step_frac × the smaller side of the current cell
    jc, ic, _, _ = _cell_sub(np.arange(n * n_rays), t, x0, y0, zz0, dx, dy, dz, rf, zf, cav)
    hstep = step_frac * np.minimum(DR[ic], DZ[jc])
    for _ in range(max_steps):
        idx = np.nonzero(alive)[0]
        if not len(idx):
            break
        tn = t[idx] + hstep[idx]
        jc, ic, incav, inside = _cell_sub(idx, tn, x0, y0, zz0, dx, dy, dz, rf, zf, cav)
        out = ~incav
        stay = idx[~out]
        t[stay] = tn[~out]
        hstep[stay] = step_frac * np.minimum(DR[ic[~out]], DZ[jc[~out]])
        if out.any():
            sel = idx[out]
            # cell before (last point inside the cavity) and after the step
            ja, ia, _, _ = _cell_sub(sel, t[sel], x0, y0, zz0, dx, dy, dz, rf, zf, cav)
            jb, ib, ok = jc[out], ic[out], inside[out]
            far = ok & (np.abs(ja - jb) + np.abs(ia - ib) != 1)
            if far.any():                             # not a direct neighbour: bisect to the crossing
                fs = sel[far]
                lo = t[fs].copy()
                hi = tn[out][far]
                for _ in range(14):
                    mid = 0.5 * (lo + hi)
                    _, _, mc, _ = _cell_sub(fs, mid, x0, y0, zz0, dx, dy, dz, rf, zf, cav)
                    lo = np.where(mc, mid, lo)
                    hi = np.where(mc, hi, mid)
                ja2, ia2, _, _ = _cell_sub(fs, lo, x0, y0, zz0, dx, dy, dz, rf, zf, cav)
                jb2, ib2, _, ok2 = _cell_sub(fs, hi, x0, y0, zz0, dx, dy, dz, rf, zf, cav)
                ja = ja.copy(); ia = ia.copy(); jb = jb.copy(); ib = ib.copy(); ok = ok.copy()
                ja[far], ia[far], jb[far], ib[far], ok[far] = ja2, ia2, jb2, ib2, ok2
            A_ = ja * NR + ia
            B_ = jb * NR + ib
            q = _lookup(keys_sorted, keys_order, A_ * NN + B_)
            diag = (q < 0) & (np.abs(ja - jb) + np.abs(ia - ib) == 2)
            for C_ in (ja * NR + ib, jb * NR + ia):
                q2 = _lookup(keys_sorted, keys_order, A_ * NN + C_)
                q = np.where(diag & (q < 0), q2, q)
            q = np.where(ok, q, -1)
            hits[sel] = q
            alive[sel] = False
    counts = np.zeros((n, n))
    ok = hits >= 0
    np.add.at(counts, (q_idx[ok], hits[ok]), 1.0)
    F = counts / n_rays
    lost = 1.0 - ok.mean()
    return F, float(lost)


def _lookup(keys_sorted, order, k):
    pos = np.clip(np.searchsorted(keys_sorted, k), 0, len(keys_sorted) - 1)
    return np.where(keys_sorted[pos] == k, order[pos], -1)


def _cell_sub(idx, t, x0, y0, z0, dx, dy, dz, rf, zf, cav):
    NZ, NR = cav.shape
    x = x0[idx] + t * dx[idx]
    y = y0[idx] + t * dy[idx]
    z = z0[idx] + t * dz[idx]
    r = np.sqrt(x * x + y * y)
    i = np.searchsorted(rf, r, side="right") - 1
    j = np.searchsorted(zf, z, side="right") - 1
    inside = (i >= 0) & (i < NR) & (j >= 0) & (j < NZ)
    ic = np.clip(i, 0, NR - 1)
    jc = np.clip(j, 0, NZ - 1)
    return jc, ic, inside & cav[jc, ic], inside


def build_enclosure(cav, rf_m, zf_m, material, active, n_rays: int = 192) -> Enclosure | None:
    faces = enclosure_faces(cav, rf_m, zf_m, material, active)
    if len(faces) < 3:
        return None
    F, lost = view_factors(cav, rf_m, zf_m, faces, n_rays=n_rays)
    A = np.array([f["area"] for f in faces])
    E = np.array([f["eps"] for f in faces])
    # reciprocity, then restore each row to its traced sum
    G = 0.5 * (A[:, None] * F + (A[:, None] * F).T)
    target = A * F.sum(1)                       # traced row sums (≈ A_i for a closed enclosure)
    dvec = np.ones(len(A))
    for _ in range(40):                         # symmetric scaling D G D: keeps reciprocity, restores row sums
        row = dvec * (G @ dvec)
        dvec = dvec * np.sqrt(np.where(row > 0, target / np.maximum(row, 1e-300), 1.0))
    G = dvec[:, None] * G * dvec[None, :]
    Fr = G / A[:, None]
    n = len(faces)
    I = np.eye(n)
    E_ = np.diag(np.clip(E, 1e-6, 1.0))
    K = (I - Fr) @ np.linalg.solve(I - (I - E_) @ Fr, E_)
    S = -A[:, None] * K
    np.fill_diagonal(S, 0.0)
    S = 0.5 * (S + S.T)
    S = np.clip(S, 0.0, None)
    # aggregate links per pair of neighbour (solid) cells
    NR = cav.shape[1]
    owner = np.array([f["jn"] * NR + f["in"] for f in faces])
    pa, pb = np.triu_indices(n, 1)
    keep = (S[pa, pb] > 0) & (owner[pa] != owner[pb])
    a, b, c = owner[pa][keep], owner[pb][keep], S[pa, pb][keep]
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    pair = lo.astype(np.int64) * (cav.size + 1) + hi
    uniq, inv = np.unique(pair, return_inverse=True)
    coeff = np.zeros(len(uniq))
    np.add.at(coeff, inv, c)
    la = (uniq // (cav.size + 1)).astype(int)
    lb = (uniq % (cav.size + 1)).astype(int)
    return Enclosure(faces, Fr, S, (la, lb, coeff), lost)
