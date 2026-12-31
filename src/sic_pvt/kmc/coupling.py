"""CFD-to-vicinal-KMC coupling helpers."""

from __future__ import annotations

from dataclasses import asdict

import numpy as np

from sic_pvt.kmc.vicinal import VicinalResult, run_local_vicinal_cell


def evaluate_cfd_cell(
    *,
    temperature_k: float,
    terrace_width_m: float,
    species_flux_m2_s: dict[str, float],
    duration_s: float,
    ensemble: int = 1,
    critical_nucleus_size: int = 2,
    seed: int = 1,
) -> dict[str, float | int | dict[str, float]]:
    """Run an ensemble for one CFD cell and return mean/std observables.

    ``species_flux_m2_s`` is the molecular CFD flux for Si, Si2C, and SiC2.
    Ensemble averaging is required because the nucleation result is stochastic.
    """

    if ensemble < 1:
        raise ValueError("ensemble must be at least one")
    results: list[VicinalResult] = [
        run_local_vicinal_cell(
            temperature_k=temperature_k,
            terrace_width_m=terrace_width_m,
            molecular_flux_m2_s=species_flux_m2_s,
            duration_s=duration_s,
            seed=seed + index,
            critical_nucleus_size=critical_nucleus_size,
        )
        for index in range(ensemble)
    ]
    scalar_fields = (
        "time_s",
        "stable_cluster_count",
        "largest_cluster_size",
        "terrace_nucleation_count",
        "step_capture_count",
        "diffusion_hops",
        "step_capture_probability",
        "stable_cluster_density_m2",
        "supersaturation",
        "faulted_unit_fraction",
        "growth_rate_BL_s",
        "critical_nucleus_size",
    )
    summary: dict[str, float | int | dict[str, float]] = {
        "ensemble": ensemble,
        "critical_nucleus_size": critical_nucleus_size,
        "temperature_k": temperature_k,
        "terrace_width_m": terrace_width_m,
    }
    for field in scalar_fields:
        values = np.asarray([getattr(result, field) for result in results], dtype=float)
        summary[f"{field}_mean"] = float(values.mean())
        summary[f"{field}_std"] = float(values.std(ddof=1)) if ensemble > 1 else 0.0
    species = sorted({key for result in results for key in result.deposited_atoms})
    summary["deposited_atoms_mean"] = {
        key: float(np.mean([result.deposited_atoms.get(key, 0) for result in results])) for key in species
    }
    return summary


def result_to_record(result: VicinalResult) -> dict[str, object]:
    """Serialize a single KMC result for CSV/JSON output."""

    return asdict(result)
