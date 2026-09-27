"""Wafer-scale geometry and deterministic field helpers."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class WaferMesh:
    diameter_m: float
    n_radial: int
    n_azimuthal: int
    r_inner_m: np.ndarray
    r_outer_m: np.ndarray
    phi_inner_rad: np.ndarray
    phi_outer_rad: np.ndarray

    @classmethod
    def circular(cls, diameter_m: float = 0.165, n_radial: int = 80, n_azimuthal: int = 180) -> "WaferMesh":
        radius = diameter_m / 2.0
        r_edges = np.linspace(0.0, radius, n_radial + 1)
        phi_edges = np.linspace(0.0, 2.0 * np.pi, n_azimuthal + 1)
        r0, p0 = np.meshgrid(r_edges[:-1], phi_edges[:-1], indexing="ij")
        r1, p1 = np.meshgrid(r_edges[1:], phi_edges[1:], indexing="ij")
        return cls(
            diameter_m=diameter_m,
            n_radial=n_radial,
            n_azimuthal=n_azimuthal,
            r_inner_m=r0.ravel(),
            r_outer_m=r1.ravel(),
            phi_inner_rad=p0.ravel(),
            phi_outer_rad=p1.ravel(),
        )

    @property
    def radius_m(self) -> float:
        return self.diameter_m / 2.0

    @property
    def r_center_m(self) -> np.ndarray:
        return 0.5 * (self.r_inner_m + self.r_outer_m)

    @property
    def phi_center_rad(self) -> np.ndarray:
        return 0.5 * (self.phi_inner_rad + self.phi_outer_rad)

    @property
    def x_m(self) -> np.ndarray:
        return self.r_center_m * np.cos(self.phi_center_rad)

    @property
    def y_m(self) -> np.ndarray:
        return self.r_center_m * np.sin(self.phi_center_rad)

    @property
    def area_m2(self) -> np.ndarray:
        return 0.5 * (self.r_outer_m**2 - self.r_inner_m**2) * (self.phi_outer_rad - self.phi_inner_rad)

    @property
    def total_area_m2(self) -> float:
        return float(np.sum(self.area_m2))

    @property
    def normalized_radius(self) -> np.ndarray:
        return self.r_center_m / self.radius_m

    def total_step_length_m(self, terrace_width_m) -> float:
        widths = np.asarray(terrace_width_m, dtype=float)
        if widths.shape == ():
            return self.total_area_m2 / float(widths)
        return float(np.sum(self.area_m2 / widths))

    def terrace_spacings_across_diameter(self, terrace_width_m: float) -> float:
        return self.diameter_m / float(terrace_width_m)


@dataclass(frozen=True)
class GaussianSpot:
    """Additive local wafer feature in Cartesian coordinates."""

    amplitude: float
    x_center_m: float
    y_center_m: float
    sigma_m: float

    def evaluate(self, mesh: WaferMesh) -> np.ndarray:
        if self.sigma_m <= 0:
            raise ValueError("GaussianSpot sigma_m must be positive")
        radius2 = (mesh.x_m - self.x_center_m) ** 2 + (mesh.y_m - self.y_center_m) ** 2
        return self.amplitude * np.exp(-0.5 * radius2 / self.sigma_m**2)


@dataclass(frozen=True)
class RadialTemperatureField:
    center_temperature_k: float
    edge_delta_k: float = -10.0
    azimuthal_delta_k: float = 0.0
    azimuthal_phase_rad: float = 0.0
    spots: tuple[GaussianSpot, ...] = ()

    def evaluate(self, mesh: WaferMesh) -> np.ndarray:
        rho = mesh.normalized_radius
        phi = mesh.phi_center_rad
        temperature = (
            self.center_temperature_k
            + self.edge_delta_k * rho**2
            + self.azimuthal_delta_k * rho * np.cos(phi - self.azimuthal_phase_rad)
        )
        for spot in self.spots:
            temperature = temperature + spot.evaluate(mesh)
        return temperature


@dataclass(frozen=True)
class SpatialFluxModifier:
    radial_edge_gain: float = 0.0
    azimuthal_gain: float = 0.0
    azimuthal_phase_rad: float = 0.0
    spots: tuple[GaussianSpot, ...] = ()

    def evaluate(self, mesh: WaferMesh) -> np.ndarray:
        rho = mesh.normalized_radius
        phi = mesh.phi_center_rad
        modifier = 1.0 + self.radial_edge_gain * rho**2 + self.azimuthal_gain * rho * np.cos(phi - self.azimuthal_phase_rad)
        for spot in self.spots:
            modifier = modifier + spot.evaluate(mesh)
        return np.clip(modifier, 0.0, None)


@dataclass(frozen=True)
class TerraceField:
    base_width_m: float
    center_multiplier: float = 1.0
    edge_multiplier: float = 1.0
    azimuthal_multiplier: float = 0.0
    azimuthal_phase_rad: float = 0.0
    spots: tuple[GaussianSpot, ...] = ()

    def width_m(self, mesh: WaferMesh) -> np.ndarray:
        rho = mesh.normalized_radius
        phi = mesh.phi_center_rad
        multiplier = (
            self.center_multiplier
            + (self.edge_multiplier - self.center_multiplier) * rho**2
            + self.azimuthal_multiplier * rho * np.cos(phi - self.azimuthal_phase_rad)
        )
        for spot in self.spots:
            multiplier = multiplier + spot.evaluate(mesh)
        return self.base_width_m * np.clip(multiplier, 1.0, None)
