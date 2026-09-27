from sic_pvt.kmc.coupling import evaluate_cfd_cell


def test_cfd_cell_coupling_returns_ensemble_uncertainty():
    result = evaluate_cfd_cell(
        temperature_k=2500.0,
        terrace_width_m=3.595e-9,
        species_flux_m2_s={"Si": 1.0e25, "Si2C": 1.0e24, "SiC2": 1.0e24},
        duration_s=1.0e-10,
        ensemble=2,
    )
    assert result["ensemble"] == 2
    assert result["stable_cluster_density_m2_mean"] >= 0.0
    assert "stable_cluster_density_m2_std" in result
