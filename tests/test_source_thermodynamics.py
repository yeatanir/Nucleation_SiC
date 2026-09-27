from sic_pvt.source_thermodynamics import GraphiteBufferedSiCSource
from sic_pvt.provenance import ParameterRegistry


def test_vallejos_2026_2473k_table_anchor():
    source = GraphiteBufferedSiCSource()
    partial = source.partial_pressure_pa(2473.0)
    assert abs(source.total_pressure_pa(2473.0) - 136.2) < 1e-12
    assert abs(partial["Si"] - 96.24) < 0.1
    assert abs(partial["SiC2"] - 23.08) < 0.1
    assert abs(partial["Si2C"] - 14.25) < 0.1
    assert abs(source.si_c_ratio(2473.0) - 2.42) < 1e-12


def test_vallejos_2026_seed_cooling_supersaturation_anchor():
    source = GraphiteBufferedSiCSource()
    assert abs(source.si_c_ratio(2200.0) - 4.67) < 1e-12
    assert source.silicon_supersaturation(2473.0, 2200.0) > 10.0


def test_vallejos_table_can_be_loaded_from_registry():
    registry = ParameterRegistry.from_yaml("data/parameter_registry.yaml")
    source = GraphiteBufferedSiCSource.from_registry(registry)
    assert abs(source.partial_pressure_pa(2473.0)["Si"] - 96.24) < 0.1
