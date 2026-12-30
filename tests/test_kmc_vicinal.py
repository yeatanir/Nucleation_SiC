import pytest

from sic_pvt.kmc.sos_vicinal import HAVE_NUMBA
from sic_pvt.kmc.vicinal import elemental_arrival_fluxes, run_local_vicinal_cell
from sic_pvt.surface_kinetics import SurfaceKineticsParameters


def test_elemental_flux_bookkeeping_matches_species_stoichiometry():
    flux = elemental_arrival_fluxes({"Si": 2.0, "Si2C": 3.0, "SiC2": 5.0})
    assert flux == {"Si": 13.0, "C": 13.0}


@pytest.mark.skipif(not HAVE_NUMBA, reason="needs numba")
def test_vicinal_cell_bridge_converts_cfd_flux_and_reports_capture():
    kin = SurfaceKineticsParameters(diffusion_length_ref_m=2e-9, edge_energy_eV=0.5, reference_temperature_k=2319.15)
    result = run_local_vicinal_cell(
        temperature_k=2319.15,
        terrace_width_m=3.595e-9,
        molecular_flux_m2_s={"Si": 2.4e21, "Si2C": 1.2e21, "SiC2": 1.5e21},
        duration_s=2.0e-6,
        seed=4,
        kinetics=kin,
        ly=16,
    )
    assert result.supersaturation > 0.0
    assert sum(result.deposited_atoms.values()) > 0
    assert 0.0 < result.step_capture_probability <= 1.0
    assert result.terrace_nucleation_count == 0     # 1 BL terraces at modest σ: step flow
