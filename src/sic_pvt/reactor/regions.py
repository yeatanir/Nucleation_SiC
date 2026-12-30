"""Turn a set of drawing segments into a structured r–z cell grid split into closed regions.

Algorithm (identical in the browser port, studio/src/regions.js):

1. Grid lines: every distinct r of vertical segments and every distinct z of horizontal segments,
   plus all vertices of slanted segments, merged within ``tol_mm``. A margin is added around the
   drawing so that the outside forms one connected *exterior* region. Intervals are subdivided so no
   cell exceeds ``max_cell_mm``.
2. Walls: the face between two neighbouring cells is blocked when any drawing segment intersects
   the line joining the two cell centres. Axis-aligned lines lie exactly on grid lines, so their
   topology is exact; slanted lines are resolved to the cell size.
3. Regions: connected components of cells through unblocked faces (4-connectivity).

Regions are referred to by an interior point, so a material assignment survives regridding.
Open outlines (gaps larger than ``tol_mm``) merge regions; the importer reports them.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class RegionGrid:
    rf: np.ndarray            # radial face positions (mm), length NR+1
    zf: np.ndarray            # axial face positions (mm), length NZ+1
    region: np.ndarray        # (NZ, NR) int32 region id per cell
    wall_e: np.ndarray        # (NZ, NR-1) bool: face between (j,i) and (j,i+1) blocked
    wall_n: np.ndarray        # (NZ-1, NR) bool: face between (j,i) and (j+1,i) blocked
    exterior: int             # id of the region touching the outer margin
    info: list[dict] = field(default_factory=list)

    @property
    def rc(self) -> np.ndarray:
        return 0.5 * (self.rf[1:] + self.rf[:-1])

    @property
    def zc(self) -> np.ndarray:
        return 0.5 * (self.zf[1:] + self.zf[:-1])

    @property
    def shape(self) -> tuple[int, int]:
        return self.region.shape

    def cell_of(self, r: float, z: float) -> tuple[int, int]:
        i = int(np.clip(np.searchsorted(self.rf, r, side="right") - 1, 0, len(self.rf) - 2))
        j = int(np.clip(np.searchsorted(self.zf, z, side="right") - 1, 0, len(self.zf) - 2))
        return j, i

    def region_at(self, r: float, z: float) -> int:
        j, i = self.cell_of(r, z)
        return int(self.region[j, i])


def _merge_sorted(values, tol):
    v = np.sort(np.asarray(values, dtype=float))
    if v.size == 0:
        return v
    out = [v[0]]
    for x in v[1:]:
        if x - out[-1] > tol:
            out.append(x)
    return np.array(out)


def _refine(lines, hmax):
    out = [lines[0]]
    for a, b in zip(lines[:-1], lines[1:]):
        n = max(1, int(np.ceil((b - a) / hmax - 1e-9)))
        out.extend(a + (b - a) * np.arange(1, n + 1) / n)
    return np.array(out)


def snap_segments(segments, tol):
    """Snap near-coincident coordinates so that almost-closed outlines close."""
    S = np.asarray(segments, dtype=float).reshape(-1, 4)
    for cols in ((0, 2), (1, 3)):
        vals = np.concatenate([S[:, cols[0]], S[:, cols[1]]])
        merged = _merge_sorted(vals, tol)
        for c in cols:
            idx = np.clip(np.searchsorted(merged, S[:, c]), 0, len(merged) - 1)
            lo = np.clip(idx - 1, 0, len(merged) - 1)
            pick = np.where(np.abs(merged[lo] - S[:, c]) < np.abs(merged[idx] - S[:, c]), lo, idx)
            close = np.abs(merged[pick] - S[:, c]) <= tol
            S[close, c] = merged[pick[close]]
    return S


def _intersects(p, q, a, b, eps=1e-12):
    """Vectorised segment intersection: p,q arrays (n,2) against one segment a,b. Touching counts."""
    def orient(u, v, w):
        return (v[..., 0] - u[..., 0]) * (w[..., 1] - u[..., 1]) - (v[..., 1] - u[..., 1]) * (w[..., 0] - u[..., 0])
    a = np.broadcast_to(a, p.shape)
    b = np.broadcast_to(b, p.shape)
    d1 = orient(a, b, p)
    d2 = orient(a, b, q)
    d3 = orient(p, q, a)
    d4 = orient(p, q, b)
    proper = (d1 * d2 < -eps) & (d3 * d4 < -eps)
    # collinear/touching cases: an endpoint lying on the other segment
    def on_seg(u, v, w, d):
        return (np.abs(d) <= eps) & (np.minimum(u[..., 0], v[..., 0]) - 1e-9 <= w[..., 0]) & (w[..., 0] <= np.maximum(u[..., 0], v[..., 0]) + 1e-9) \
            & (np.minimum(u[..., 1], v[..., 1]) - 1e-9 <= w[..., 1]) & (w[..., 1] <= np.maximum(u[..., 1], v[..., 1]) + 1e-9)
    touch = on_seg(a, b, p, d1) | on_seg(a, b, q, d2) | on_seg(p, q, a, d3) | on_seg(p, q, b, d4)
    return proper | touch


def drop_frame(segments, tol: float = 1e-6, ratio: float = 4.0):
    """Remove a drawing border: segments on the outer bounding box that enclose far more area than the rest."""
    S = np.asarray(segments, dtype=float).reshape(-1, 4)
    keep = ~((S[:, 0] <= tol) & (S[:, 2] <= tol))      # lines on the axis are the domain edge anyway
    for _ in range(3):
        T = S[keep]
        r0, z0 = T[:, [0, 2]].min(), T[:, [1, 3]].min()
        r1, z1 = T[:, [0, 2]].max(), T[:, [1, 3]].max()
        on = ((np.abs(T[:, 0] - T[:, 2]) <= tol) & ((np.abs(T[:, 0] - r1) <= tol) | (np.abs(T[:, 0] - r0) <= tol) & (r0 > tol))) | \
             ((np.abs(T[:, 1] - T[:, 3]) <= tol) & ((np.abs(T[:, 1] - z0) <= tol) | (np.abs(T[:, 1] - z1) <= tol)))
        rest = T[~on]
        if len(rest) < 3:
            break
        a_all = (r1 - r0) * (z1 - z0)
        a_rest = (rest[:, [0, 2]].max() - rest[:, [0, 2]].min()) * (rest[:, [1, 3]].max() - rest[:, [1, 3]].min())
        if a_rest <= 0 or a_all / a_rest < ratio:
            break
        idx = np.nonzero(keep)[0]
        keep[idx[on]] = False
    return S[keep], int((~keep).sum())


def build_region_grid(segments, *, tol_mm: float = 0.05, max_cell_mm=(4.0, 4.0), margin_mm: float = 6.0,
                      r_max: float | None = None, extra_r=(), extra_z=()) -> RegionGrid:
    S = snap_segments(segments, tol_mm)
    vert = np.abs(S[:, 0] - S[:, 2]) <= tol_mm
    horz = np.abs(S[:, 1] - S[:, 3]) <= tol_mm
    slant = ~(vert | horz)
    r_lines = list(S[vert, 0]) + list(S[slant][:, [0, 2]].ravel()) + list(extra_r)
    z_lines = list(S[horz, 1]) + list(S[slant][:, [1, 3]].ravel()) + list(extra_z)
    rmax = float(np.max(S[:, [0, 2]])) if r_max is None else r_max
    zmin, zmax = float(np.min(S[:, [1, 3]])), float(np.max(S[:, [1, 3]]))
    r_lines += [0.0, rmax + margin_mm]
    z_lines += [zmin - margin_mm, zmax + margin_mm]
    hr, hz = (max_cell_mm, max_cell_mm) if np.isscalar(max_cell_mm) else max_cell_mm
    rl = _merge_sorted([v for v in r_lines if 0.0 <= v <= rmax + margin_mm], tol_mm)
    zl = _merge_sorted(z_lines, tol_mm)
    rf = _refine(rl, hr)
    zf = _refine(zl, hz)
    NR, NZ = len(rf) - 1, len(zf) - 1
    rc = 0.5 * (rf[1:] + rf[:-1])
    zc = 0.5 * (zf[1:] + zf[:-1])

    wall_e = np.zeros((NZ, NR - 1), bool)
    wall_n = np.zeros((NZ - 1, NR), bool)
    for r0, z0, r1, z1 in S:
        a = np.array([r0, z0])
        b = np.array([r1, z1])
        lo_r, hi_r = min(r0, r1), max(r0, r1)
        lo_z, hi_z = min(z0, z1), max(z0, z1)
        # east faces: centre-to-centre lines between rc[i] and rc[i+1] at zc[j]
        i0 = max(0, int(np.searchsorted(rc, lo_r)) - 1)
        i1 = min(NR - 1, int(np.searchsorted(rc, hi_r)) + 1)
        j0 = max(0, int(np.searchsorted(zc, lo_z)) - 1)
        j1 = min(NZ, int(np.searchsorted(zc, hi_z)) + 1)
        if i1 > i0 and j1 > j0:
            I, J = np.meshgrid(np.arange(i0, i1), np.arange(j0, j1))
            p = np.stack([rc[I], zc[J]], -1)
            q = np.stack([rc[np.minimum(I + 1, NR - 1)], zc[J]], -1)
            hit = _intersects(p, q, a, b) & (I + 1 < NR)
            wall_e[J[hit], I[hit]] = True
        # north faces
        i0 = max(0, int(np.searchsorted(rc, lo_r)) - 1)
        i1 = min(NR, int(np.searchsorted(rc, hi_r)) + 1)
        j0 = max(0, int(np.searchsorted(zc, lo_z)) - 1)
        j1 = min(NZ - 1, int(np.searchsorted(zc, hi_z)) + 1)
        if i1 > i0 and j1 > j0:
            I, J = np.meshgrid(np.arange(i0, i1), np.arange(j0, j1))
            p = np.stack([rc[I], zc[J]], -1)
            q = np.stack([rc[I], zc[np.minimum(J + 1, NZ - 1)]], -1)
            hit = _intersects(p, q, a, b) & (J + 1 < NZ)
            wall_n[J[hit], I[hit]] = True

    region = _label(wall_e, wall_n)
    exterior = int(region[-1, -1])
    grid = RegionGrid(rf, zf, region, wall_e, wall_n, exterior)
    grid.info = region_info(grid)
    return grid


def _label(wall_e, wall_n):
    NZ = wall_e.shape[0]
    NR = wall_n.shape[1]
    region = -np.ones((NZ, NR), np.int32)
    nid = 0
    for j0 in range(NZ):
        for i0 in range(NR):
            if region[j0, i0] >= 0:
                continue
            stack = [(j0, i0)]
            region[j0, i0] = nid
            while stack:
                j, i = stack.pop()
                if i + 1 < NR and not wall_e[j, i] and region[j, i + 1] < 0:
                    region[j, i + 1] = nid; stack.append((j, i + 1))
                if i > 0 and not wall_e[j, i - 1] and region[j, i - 1] < 0:
                    region[j, i - 1] = nid; stack.append((j, i - 1))
                if j + 1 < NZ and not wall_n[j, i] and region[j + 1, i] < 0:
                    region[j + 1, i] = nid; stack.append((j + 1, i))
                if j > 0 and not wall_n[j - 1, i] and region[j - 1, i] < 0:
                    region[j - 1, i] = nid; stack.append((j - 1, i))
            nid += 1
    return region


def region_info(grid: RegionGrid) -> list[dict]:
    rf, zf, reg = grid.rf, grid.zf, grid.region
    dr = np.diff(rf)[None, :]
    dz = np.diff(zf)[:, None]
    area = dr * dz
    rc, zc = grid.rc, grid.zc
    out = []
    for rid in range(int(reg.max()) + 1):
        m = reg == rid
        if not m.any():
            continue
        J, I = np.nonzero(m)
        A = float(area[m].sum())
        cr = float((area * rc[None, :])[m].sum() / A)
        cz = float((area * zc[:, None])[m].sum() / A)
        # interior point: the cell of the region with the most same-region neighbours closest to the centroid
        score = _depth(m)[J, I] * 1e6 - ((rc[I] - cr) ** 2 + (zc[J] - cz) ** 2)
        k = int(np.argmax(score))
        out.append({
            "id": rid, "cells": int(m.sum()), "area_mm2": round(A, 3),
            "bbox": [float(rf[I.min()]), float(zf[J.min()]), float(rf[I.max() + 1]), float(zf[J.max() + 1])],
            "point": [round(float(rc[I[k]]), 4), round(float(zc[J[k]]), 4)],
            "touches_axis": bool((I == 0).any()),
            "exterior": rid == grid.exterior,
        })
    return out


def _depth(mask, n=3):
    d = mask.astype(np.int32)
    cur = mask.copy()
    for _ in range(n):
        er = cur.copy()
        er[1:, :] &= cur[:-1, :]; er[:-1, :] &= cur[1:, :]; er[:, 1:] &= cur[:, :-1]; er[:, :-1] &= cur[:, 1:]
        er[0, :] = False; er[-1, :] = False; er[:, -1] = False
        d += er
        cur = er
    return d
