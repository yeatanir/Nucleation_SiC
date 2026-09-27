from sic_pvt.units import pressure_torr_to_pa, to_si, velocity_mps_to_mmh


def test_registry_unit_conversions_to_si():
    assert to_si(10.0, "angstrom") == 1.0e-9
    assert to_si(4.0e-12, "cm2/s") == 4.0e-16
    assert to_si(1.0, "mm/h") == 1.0e-3 / 3600.0
    assert abs(pressure_torr_to_pa(1.0) - 133.32236842105263) < 1e-12
    assert velocity_mps_to_mmh(1.0e-6 / 3600.0) == 0.001
