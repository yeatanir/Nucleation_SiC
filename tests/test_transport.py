import numpy as np

from sic_pvt.gas_transport import InversePressureTransport, RegimeAwarePressureTransport, elemental_fluxes


def test_inverse_pressure_transport_multiplier():
    model = InversePressureTransport(600.0, {"Si": 1.0, "Si2C": 0.3, "SiC2": 0.2})
    flux = model.species_fluxes([600.0, 2.0])
    assert flux["Si"][1] / flux["Si"][0] == 300.0


def test_elemental_fluxes_keep_species_stoichiometry():
    elem = elemental_fluxes({"Si": 0.0, "Si2C": 1.0, "SiC2": 0.0})
    assert elem["J_Si_elem"] == 2.0
    assert elem["J_C_elem"] == 1.0
    elem = elemental_fluxes({"Si": 0.0, "Si2C": 0.0, "SiC2": 1.0})
    assert elem["J_Si_elem"] == 1.0
    assert elem["J_C_elem"] == 2.0


def test_regime_aware_transport_does_not_extrapolate_diffusion_above_20_torr():
    model = RegimeAwarePressureTransport(diffusive_transition_torr=20.0)
    factor = model.pressure_factor([600.0, 20.0, 2.0])
    assert np.isnan(factor[0])
    assert factor[1] == 1.0
    assert factor[2] == 10.0
