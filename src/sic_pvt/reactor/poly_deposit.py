"""Parasitic polycrystalline SiC on graphite: nucleation gate, stoichiometric growth, cell filling.

0. Siliconization. Where Si deposits on graphite it reacts with the wall carbon (Si + C → SiC). The Si dose
   n per face builds a conversion layer δ = n M_SiC/ρ_SiC; Si must then diffuse through it, so the wall's
   sticking falls as α_w/(1 + δ/δ0) (parabolic layer growth, δ0 = process.wall_passivation_um, 30 µm).
1. Nucleation. Every graphite face bounding the growth cavity accumulates the heterogeneous hazard
   H = ∫ J(S, T) dt, using the Yang-type rate of nucleation_map (onset S* ≈ 1.43 at 2700 K) with
   S = 1 + σ_wall relative to SiC + C. A face nucleates once its expected count reaches one: H · A ≥ 1.
   A face whose conversion layer has reached δ0 is already SiC, so it turns polycrystalline as soon as σ_wall > 0.
   A film that etches away completely leaves bare (siliconized) graphite again: the face returns to the wall chemistry
   until it is supersaturated once more, so etching never takes SiC from a deposit that is not there.
2. Growth. A nucleated face becomes a polycrystal surface (transport kind 3) with the seed's Si:C chemistry:
   a_C from Σ(s_i − c_i) J_i = 0 in [a_C,min, 1], rate G = min(J_Si, J_C) M_SiC/ρ_SiC. G can be negative (etching).
3. Filling. The deposit thickness h per face grows by G dt. When the deposits on all faces of a gas cell,
   Σ h A, reach the cell volume, that cell becomes solid polycrystal (material sic_poly, role poly). Its own faces then grow, so the
   deposit advances cell by cell into the cavity and can close the seed-edge/guide gap. The heat solver sees
   the new solid at once.
"""
from __future__ import annotations

import math

import numpy as np

from .nucleation_map import edge_rate_m2_s
from .source_bed import M_SIC, RHO_SIC


class PolyDeposit:
    def __init__(self, furnace, edge_window_mm: float = 10.0):
        self.F = furnace
        self.d0 = float(furnace.spec.get("process", {}).get("wall_passivation_um", 30.0)) * 1e-6
        furnace._poly_nucleated = set()
        furnace._poly_active = set()     # nucleated graphite faces that currently carry (or are growing) SiC
        furnace._wall_dose = {}          # Si taken up per graphite face (mol/m²): siliconization → passivation
        self.H = {}
        self.h = {}
        self.gas_of = {}
        self.vol_m3 = 0.0
        self.cells = []
        self.first_nucleation_h = None
        self.edge_window = edge_window_mm
        self.zone_h = {"seed_edge": 0.0, "walls": 0.0}
        self.zone_area = {"seed_edge": 0.0, "walls": 0.0}

    def _zone(self, r_mm, z_mm, front_edge):
        re, ze = front_edge
        return "seed_edge" if math.hypot(r_mm - re, z_mm - ze) <= self.edge_window else "walls"

    def step(self, tr, dt: float, t_h: float, front_edge) -> bool:
        F, c, cg = self.F, self.F.case, self.F.cg
        nuc, act = F._poly_nucleated, F._poly_active
        dose = F._wall_dose
        for w in tr.front.get("walls", []):
            if w["J_Si"] > 0:
                dose[w["key"]] = dose.get(w["key"], 0.0) + w["J_Si"] * dt
            if w["key"] in nuc:                            # bare again after etching: regrows once supersaturated
                if w["sigma"] > 0.0:
                    act.add(w["key"])
                continue
            if not w.get("cavity"):
                continue
            k = w["key"]
            self.H[k] = self.H.get(k, 0.0) + float(edge_rate_m2_s(1.0 + w["sigma"], w["T_K"])) * dt
            siliconized = dose.get(k, 0.0) * M_SIC / RHO_SIC >= self.d0     # the face is already a SiC conversion layer
            if self.H[k] * w["area_m2"] >= 1.0 or (siliconized and w["sigma"] > 0.0):
                nuc.add(k)
                act.add(k)
                if self.first_nucleation_h is None:
                    self.first_nucleation_h = t_h
        changed = False
        zv = {"seed_edge": 0.0, "walls": 0.0}
        za = {"seed_edge": 0.0, "walls": 0.0}
        cell_v = {}                                        # deposit volume growing into each gas cell (all its faces)
        live = 0.0
        for p in tr.front.get("poly", []):
            k, g = p["key"], p["gas"]
            if k in nuc:                                   # film on graphite: etches back to bare graphite at most
                h_new = max(0.0, self.h.get(k, 0.0) + p["rate_m_s"] * dt)
                if h_new <= 0.0 and p["rate_m_s"] <= 0.0:
                    act.discard(k)                         # no SiC left to etch: the face is graphite again
            else:                                          # face of a filled cell: etching eats into that cell
                size_ = c.dr[g[1]] if k[2] <= 1 else c.dz[g[0]]
                h_new = max(-size_, self.h.get(k, 0.0) + p["rate_m_s"] * dt)
            self.h[k] = h_new
            self.gas_of[k] = g
            v = h_new * p["area_m2"]
            cell_v[g] = cell_v.get(g, 0.0) + v
            live += v
            zn = self._zone(p["r_mm"], p["z_mm"], front_edge)
            zv[zn] += v
            za[zn] += p["area_m2"]
        for (j, i), v in cell_v.items():                   # a gas cell fills once its deposits reach its volume
            if v >= c.vol[j, i] and cg.role[j, i] == "growth_cavity" and c.gas[j, i]:
                cg.material[j, i] = "sic_poly"
                cg.role[j, i] = "poly"
                live -= v
                for kk in [kk for kk, gg in self.gas_of.items() if gg == (j, i)]:
                    self.h.pop(kk, None)
                    self.gas_of.pop(kk, None)
                self.cells.append((int(j), int(i), round(t_h, 3)))
                changed = True
        filled = 0.0
        for (j, i, _) in self.cells:                       # filled cells add their volume to their zone
            zv[self._zone(c.rc[i] * 1e3, c.zc[j] * 1e3, front_edge)] += c.vol[j, i]
            filled += c.vol[j, i]
        self.vol_m3 = filled + live                        # deposit = filled cells + films still growing
        for zn in zv:                                      # equivalent deposit thickness = volume / exposed area
            self.zone_h[zn] = zv[zn] / za[zn] if za[zn] > 0 else 0.0
            self.zone_area[zn] = za[zn]
        if changed:
            F.geometry_changed()
        return changed

    def stats(self):
        return {"poly_mass_g": self.vol_m3 * RHO_SIC * 1e3, "poly_cells": len(self.cells),
                "poly_faces_nucleated": len(self.F._poly_nucleated), "poly_first_nucleation_h": self.first_nucleation_h,
                "poly_seed_edge_mm": self.zone_h["seed_edge"] * 1e3, "poly_walls_mm": self.zone_h["walls"] * 1e3,
                "poly_seed_edge_area_cm2": self.zone_area["seed_edge"] * 1e4, "poly_walls_area_cm2": self.zone_area["walls"] * 1e4}

    def snapshot(self):
        c = self.F.case
        faces = []
        for k, h in self.h.items():
            if h <= 0:
                continue
            j2, i2, d = k
            faces.append([int(j2), int(i2), int(d), round(h * 1e3, 4)])
        return {"faces": faces, "cells": [[j, i] for j, i, _ in self.cells]}
