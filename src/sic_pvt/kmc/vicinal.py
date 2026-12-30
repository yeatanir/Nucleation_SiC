"""Vicinal-cell KMC bridge (CFD cell → local surface kinetics).

The previous implementation in this file was a placeholder: adatoms never bonded,
attached to steps or desorbed; a step "capture" was counted every time an atom
entered the step column without removing it (one Si atom logged >1,600
captures), ``island_captured`` was never incremented so the capture probability
was always 1, molecules split into atoms on random sites, and the lattice was a
single square layer with no stacking. It has been replaced by the solid-on-solid
model in :mod:`sic_pvt.kmc.sos_vicinal`, which is validated against the BCF
growth rate and against 2D nucleation theory (see tests/test_sos_vicinal.py).

This module keeps the old public entry points so scripts and the CFD coupling
continue to work, but the result now carries physically meaningful quantities.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from sic_pvt.kmc.sos_vicinal import SOSParameters, VicinalSOSKMC, ROW_SPACING_FACTOR
from sic_pvt.source_thermodynamics import GraphiteBufferedSiCSource
from sic_pvt.surface_kinetics import (
    SurfaceKineticsParameters,
    critical_nucleus,
    max_terrace_supersaturation,
    supersaturation_from_net_carbon_flux,
)

AVOGADRO = 6.02214076e23
SPECIES = ("Si", "C")
MOLECULE_COMPOSITION = {
    "Si": {"Si": 1, "C": 0},
    "Si2C": {"Si": 2, "C": 1},
    "SiC2": {"Si": 1, "C": 2},
}


@dataclass
class VicinalResult:
    """Observables of one local cell (field names kept from the old API)."""

    time_s: float
    stable_cluster_count: int          # terrace islands at the end with ≥ max(4, N*) units, not attached to a step
    largest_cluster_size: int
    terrace_nucleation_count: int      # same as stable_cluster_count (snapshot; see sos_vicinal for caveats)
    step_capture_count: int            # units incorporated net (adsorbed − desorbed) minus units in islands
    diffusion_hops: int
    deposited_atoms: dict[str, int]    # units adsorbed, reported as Si and C atoms (1:1 growth unit)
    step_capture_probability: float    # net incorporated / adsorbed  (BCF capture efficiency incl. desorption)
    stable_cluster_density_m2: float
    critical_nucleus_size: float       # CNT N* at the terrace-centre supersaturation (informational)
    supersaturation: float = 0.0       # vapour σ_v used for the run
    faulted_islands: int = 0
    faulted_unit_fraction: float = 0.0
    growth_rate_BL_s: float = 0.0


def elemental_arrival_fluxes(molecular_flux_m2_s: dict[str, float]) -> dict[str, float]:
    """Convert CFD molecular fluxes to elemental arrival fluxes."""

    result = {species: 0.0 for species in SPECIES}
    for molecule, flux in molecular_flux_m2_s.items():
        if molecule not in MOLECULE_COMPOSITION:
            raise ValueError(f"unsupported deposition species: {molecule}")
        for species, amount in MOLECULE_COMPOSITION[molecule].items():
            result[species] += float(flux) * amount
    return result


def run_local_vicinal_cell(
    *,
    temperature_k: float,
    terrace_width_m: float,
    molecular_flux_m2_s: dict[str, float] | None = None,
    duration_s: float,
    seed: int = 1,
    critical_nucleus_size: int | None = None,   # accepted for backward compatibility; N* now emerges
    supersaturation: float | None = None,
    kinetics: SurfaceKineticsParameters | None = None,
    source: GraphiteBufferedSiCSource | None = None,
    ly: int = 48,
    max_events: int = 20_000_000,
) -> VicinalResult:
    """Run the solid-on-solid KMC for one CFD cell.

    The driving force is the vapour supersaturation σ_v. Give it directly, or give the CFD *net*
    molecular fluxes (molecules m⁻² s⁻¹), which are converted to σ_v by Hertz–Knudsen inversion of
    the carbon flux at the local temperature. Diffusion length and edge energy come from ``kinetics``
    so the KMC and the continuum model use the same parameters.
    """

    kin = kinetics or SurfaceKineticsParameters()
    if supersaturation is None:
        if molecular_flux_m2_s is None:
            raise ValueError("give either supersaturation or molecular_flux_m2_s")
        carbon_mol = elemental_arrival_fluxes(molecular_flux_m2_s)["C"] / AVOGADRO
        supersaturation = float(supersaturation_from_net_carbon_flux(
            carbon_mol, temperature_k, source or GraphiteBufferedSiCSource(), kin.condensation_coefficient))
    xs = float(kin.diffusion_length_m(temperature_k))
    params = SOSParameters.from_continuum(
        temperature_k, xs, kin.edge_energy_eV, hop_barrier_eV=kin.hop_barrier_eV,
        attempt_frequency_hz=kin.attempt_frequency_hz, lattice_a_m=kin.lattice_a_m,
    )
    rows = max(4, int(round(terrace_width_m / (kin.lattice_a_m * ROW_SPACING_FACTOR))))
    model = VicinalSOSKMC(params, terrace_rows=rows, n_steps=4, ly=ly, seed=seed)
    smax = float(max_terrace_supersaturation(supersaturation, model.terrace_width_m, xs,
                                             kin.kinetic_length_ascending_m, kin.kinetic_length_descending_m))
    n_star, _ = critical_nucleus(smax, temperature_k, kin)
    # count only clusters at least as large as the critical nucleus: smaller ones are thermal fluctuations
    min_island = int(max(4, min(np.ceil(float(n_star)), 10_000)))
    res = model.run(duration_s, supersaturation=supersaturation, max_events=max_events, min_island=min_island)
    net = res.adsorbed - res.desorbed
    return VicinalResult(
        time_s=res.time_s,
        stable_cluster_count=res.islands,
        largest_cluster_size=res.largest_island,
        terrace_nucleation_count=res.islands,
        step_capture_count=int(max(net, 0)),
        diffusion_hops=res.hops,
        deposited_atoms={"Si": res.adsorbed, "C": res.adsorbed},
        step_capture_probability=float(net / res.adsorbed) if res.adsorbed else 0.0,
        stable_cluster_density_m2=res.island_density_m2,
        critical_nucleus_size=float(n_star),
        supersaturation=float(supersaturation),
        faulted_islands=res.faulted_islands,
        faulted_unit_fraction=res.faulted_unit_fraction,
        growth_rate_BL_s=res.growth_rate_BL_s,
    )
