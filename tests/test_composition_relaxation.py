import numpy as np

from sic_pvt.composition_relaxation import CompositionRelaxationParameters
from sic_pvt.provenance import ParameterRegistry


def test_tairov_diffusion_velocity_scales():
    registry = ParameterRegistry.from_yaml("data/parameter_registry.yaml")
    params = CompositionRelaxationParameters(
        D_comp_C_m2_s=registry.value("composition_relaxation_tairov.D_C"),
        D_comp_Si_m2_s=registry.value("composition_relaxation_tairov.D_Si"),
        delta_comp_m=registry.value("composition_relaxation_tairov.delta"),
    )
    assert abs(params.diffusion_velocity_mmh("C") - 1.44) < 1e-12
    assert abs(params.diffusion_velocity_mmh("Si") - 0.54) < 1e-12


def test_chi_increases_with_growth_rate():
    params = CompositionRelaxationParameters(4.0e-16, 1.5e-16, 1.0e-9)
    growth = np.array([0.1, 1.0]) * 1e-3 / 3600.0
    chi = params.chi("Si", growth)
    assert chi[1] / chi[0] == 10.0
