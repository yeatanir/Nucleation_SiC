from sic_pvt.provenance import ParameterRegistry
from sic_pvt.vicinal_geometry import VicinalSurface


def test_four_degree_terrace_widths():
    registry = ParameterRegistry.from_yaml("data/parameter_registry.yaml")
    surface = VicinalSurface(
        bilayer_height_m=registry.value("geometry.bilayer_height_4H"),
        offcut_rad=registry.value("geometry.nominal_offcut"),
    )
    assert abs(surface.terrace_width_m(1) * 1e9 - 3.595) < 0.003
    assert abs(surface.terrace_width_m(2) * 1e9 - 7.19) < 0.01
    assert abs(surface.terrace_width_m(4) * 1e9 - 14.38) < 0.02


def test_offcut_azimuth_placeholder_rejected_for_production():
    registry = ParameterRegistry.from_yaml("data/parameter_registry.yaml")
    try:
        registry.value("geometry.offcut_azimuth")
    except ValueError as exc:
        assert "placeholder" in str(exc)
    else:
        raise AssertionError("placeholder offcut azimuth was not rejected")
