import numpy as np

from sic_pvt.provenance import ParameterRegistry
from sic_pvt.vicinal_geometry import VicinalSurface
from sic_pvt.wafer import WaferMesh


def test_165mm_wafer_area_and_step_length():
    registry = ParameterRegistry.from_yaml("data/parameter_registry.yaml")
    surface = VicinalSurface(
        bilayer_height_m=registry.value("geometry.bilayer_height_4H"),
        offcut_rad=registry.value("geometry.nominal_offcut"),
    )
    terrace_width = float(surface.terrace_width_m(1.0))
    mesh = WaferMesh.circular(diameter_m=0.165, n_radial=80, n_azimuthal=180)
    assert abs(mesh.total_area_m2 * 1e6 - np.pi * 82.5**2) < 1e-9
    assert abs(mesh.total_area_m2 * 1e4 - 213.82465) < 1e-5
    assert abs(mesh.terrace_spacings_across_diameter(terrace_width) / 1.0e7 - 4.59) < 0.02
    assert abs(mesh.total_step_length_m(terrace_width) / 1.0e6 - 5.95) < 0.03
