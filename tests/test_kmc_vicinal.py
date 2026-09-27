from sic_pvt.kmc.vicinal import elemental_arrival_fluxes, run_local_vicinal_cell


def test_elemental_flux_bookkeeping_matches_species_stoichiometry():
    flux = elemental_arrival_fluxes({"Si": 2.0, "Si2C": 3.0, "SiC2": 5.0})
    assert flux == {"Si": 13.0, "C": 13.0}


def test_vicinal_cell_produces_time_advanced_result():
    result = run_local_vicinal_cell(
        temperature_k=2500.0,
        terrace_width_m=3.595e-9,
        molecular_flux_m2_s={"Si": 1.0e25, "Si2C": 1.0e24, "SiC2": 1.0e24},
        duration_s=1.0e-8,
        seed=4,
    )
    assert result.time_s >= 1.0e-8
    assert result.critical_nucleus_size == 2
    assert sum(result.deposited_atoms.values()) > 0


def test_larger_terrace_can_increase_terrace_nucleation():
    kwargs = dict(
        temperature_k=2500.0,
        molecular_flux_m2_s={"Si": 1.0e25, "Si2C": 1.0e24, "SiC2": 1.0e24},
        duration_s=1.0e-8,
        seed=5,
    )
    narrow = run_local_vicinal_cell(terrace_width_m=3.595e-9, **kwargs)
    wide = run_local_vicinal_cell(terrace_width_m=4.0 * 3.595e-9, **kwargs)
    assert wide.stable_cluster_density_m2 >= narrow.stable_cluster_density_m2
