"""Reference rejection-free KMC model for Si/C deposition on a vicinal surface.

This is deliberately small and inspectable.  It is a calibration/reference
model, not a replacement for atomistic ReaxFF.  ReaxFF/DFT barriers can be
inserted through :class:`VicinalKMCParameters` once they are available.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass

import numpy as np

from sic_pvt.constants import K_B_EV
from sic_pvt.kmc.engine import BKLKMC
from sic_pvt.kmc.events import Event
from sic_pvt.kmc.observables import Observables
from sic_pvt.kmc.rates import arrhenius_rate


SPECIES = ("Si", "C")
MOLECULE_COMPOSITION = {
    "Si": {"Si": 1, "C": 0},
    "Si2C": {"Si": 2, "C": 1},
    "SiC2": {"Si": 1, "C": 2},
}


@dataclass(frozen=True)
class VicinalKMCParameters:
    """Kinetic parameters for one local CFD/KMC cell."""

    temperature_k: float
    terrace_width_m: float
    surface_cell_area_m2: float = 1.0e-19
    site_spacing_m: float = 3.073e-10
    attempt_frequency_s: float = 1.0e13
    si_diffusion_barrier_ev: float = 0.96
    c_diffusion_barrier_ev: float = 1.10
    step_crossing_barrier_ev: float = 0.20
    critical_nucleus_size: int = 2
    step_capture_multiplier: float = 1.0

    def __post_init__(self) -> None:
        if self.temperature_k <= 0.0 or self.terrace_width_m <= 0.0:
            raise ValueError("temperature and terrace width must be positive")
        if self.critical_nucleus_size < 1:
            raise ValueError("critical_nucleus_size must be at least one")

    @property
    def terrace_sites(self) -> int:
        return max(2, int(round(self.terrace_width_m / self.site_spacing_m)))

    def diffusion_rate_s(self, species: str) -> float:
        barriers = {"Si": self.si_diffusion_barrier_ev, "C": self.c_diffusion_barrier_ev}
        return arrhenius_rate(self.attempt_frequency_s, barriers[species], self.temperature_k)

    def step_crossing_rate_s(self, species: str) -> float:
        return self.diffusion_rate_s(species) * np.exp(
            -self.step_crossing_barrier_ev / (K_B_EV * self.temperature_k)
        )


@dataclass
class VicinalResult:
    """Coarse-grained output returned to the continuum model."""

    time_s: float
    stable_cluster_count: int
    largest_cluster_size: int
    terrace_nucleation_count: int
    step_capture_count: int
    diffusion_hops: int
    deposited_atoms: dict[str, int]
    step_capture_probability: float
    stable_cluster_density_m2: float
    critical_nucleus_size: int


class VicinalSurfaceKMC:
    """Small 2-D lattice with periodic step-parallel boundaries."""

    def __init__(self, parameters: VicinalKMCParameters, *, seed: int = 1, ny: int = 12):
        self.parameters = parameters
        self.nx = parameters.terrace_sites
        self.ny = max(2, int(ny))
        self.rng = np.random.default_rng(seed)
        self.engine = BKLKMC(rng=seed)
        self.occupancy = np.full((self.nx, self.ny), "", dtype="U2")
        self.step_columns = np.zeros(self.nx, dtype=bool)
        self.step_columns[0] = True
        self.step_columns[-1] = True
        self.observables = Observables()
        self._flux_molecules = {name: 0.0 for name in MOLECULE_COMPOSITION}

    def set_fluxes(self, molecular_flux_m2_s: dict[str, float]) -> None:
        unknown = set(molecular_flux_m2_s) - set(MOLECULE_COMPOSITION)
        if unknown:
            raise ValueError(f"unsupported deposition species: {sorted(unknown)}")
        self._flux_molecules = {name: max(0.0, float(molecular_flux_m2_s.get(name, 0.0))) for name in MOLECULE_COMPOSITION}

    def _deposition_rates(self) -> list[Event]:
        area = self.nx * self.ny * self.parameters.surface_cell_area_m2
        total = sum(self._flux_molecules.values()) * area
        if total <= 0.0:
            return []
        events: list[Event] = []
        for molecule, flux in self._flux_molecules.items():
            rate = flux * area
            if rate <= 0.0:
                continue
            events.append(Event(f"deposit_{molecule}", rate, lambda m=molecule: self._deposit(m)))
        return events

    def _deposit(self, molecule: str) -> None:
        composition = MOLECULE_COMPOSITION[molecule]
        for species, amount in composition.items():
            for _ in range(amount):
                empty = np.argwhere(self.occupancy == "")
                if len(empty) == 0:
                    return
                x, y = empty[self.rng.integers(len(empty))]
                self.occupancy[x, y] = species
                self.observables.increment("arrivals", species)

    def _diffusion_events(self) -> list[Event]:
        events: list[Event] = []
        for x, y in np.argwhere(self.occupancy != ""):
            species = str(self.occupancy[x, y])
            rate = self.parameters.diffusion_rate_s(species) / 4.0
            for direction in range(4):
                events.append(Event("diffusion", rate, lambda x=x, y=y, d=direction: self._diffuse(x, y, d)))
        return events

    def _diffuse(self, x: int, y: int, direction: int) -> None:
        dx, dy = ((1, 0), (-1, 0), (0, 1), (0, -1))[direction]
        nx = x + dx
        ny = (y + dy) % self.ny
        if nx < 0 or nx >= self.nx or self.occupancy[nx, ny] != "":
            return
        species = str(self.occupancy[x, y])
        self.occupancy[nx, ny] = species
        self.occupancy[x, y] = ""
        self.observables.diffusion_hops += 1
        if self.step_columns[nx] and not self.step_columns[x]:
            self.observables.step_captured += 1

    def _clusters(self) -> list[list[tuple[int, int]]]:
        seen: set[tuple[int, int]] = set()
        clusters: list[list[tuple[int, int]]] = []
        for x, y in np.argwhere(self.occupancy != ""):
            start = (int(x), int(y))
            if start in seen:
                continue
            queue = deque([start])
            seen.add(start)
            cluster: list[tuple[int, int]] = []
            while queue:
                cx, cy = queue.popleft()
                cluster.append((cx, cy))
                for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    neighbour = (cx + dx, (cy + dy) % self.ny)
                    if 0 <= neighbour[0] < self.nx and neighbour not in seen:
                        if self.occupancy[neighbour] != "":
                            seen.add(neighbour)
                            queue.append(neighbour)
            clusters.append(cluster)
        return clusters

    def result(self) -> VicinalResult:
        clusters = self._clusters()
        stable = [cluster for cluster in clusters if len(cluster) >= self.parameters.critical_nucleus_size + 1]
        area = self.nx * self.ny * self.parameters.surface_cell_area_m2
        deposited = {species: int(count) for species, count in self.observables.arrivals.items()}
        total_capture = self.observables.step_captured + self.observables.island_captured
        return VicinalResult(
            time_s=self.engine.state.time_s,
            stable_cluster_count=len(stable),
            largest_cluster_size=max((len(cluster) for cluster in clusters), default=0),
            terrace_nucleation_count=len(stable),
            step_capture_count=self.observables.step_captured,
            diffusion_hops=self.observables.diffusion_hops,
            deposited_atoms=deposited,
            step_capture_probability=self.observables.step_captured / max(1, total_capture),
            stable_cluster_density_m2=len(stable) / area,
            critical_nucleus_size=self.parameters.critical_nucleus_size,
        )

    def run(self, duration_s: float, molecular_flux_m2_s: dict[str, float]) -> VicinalResult:
        if duration_s <= 0.0:
            raise ValueError("duration_s must be positive")
        self.set_fluxes(molecular_flux_m2_s)
        while self.engine.state.time_s < duration_s:
            events = self._deposition_rates() + self._diffusion_events()
            if not events:
                break
            self.engine.step(events)
        return self.result()


def elemental_arrival_fluxes(molecular_flux_m2_s: dict[str, float]) -> dict[str, float]:
    """Convert CFD molecular fluxes to elemental arrival fluxes."""

    result = {species: 0.0 for species in SPECIES}
    for molecule, flux in molecular_flux_m2_s.items():
        if molecule not in MOLECULE_COMPOSITION:
            raise ValueError(f"unsupported deposition species: {molecule}")
        for species, amount in MOLECULE_COMPOSITION[molecule].items():
            result[species] += float(flux) * amount
    return result


def run_local_vicinal_cell(
    *,
    temperature_k: float,
    terrace_width_m: float,
    molecular_flux_m2_s: dict[str, float],
    duration_s: float,
    seed: int = 1,
    critical_nucleus_size: int = 2,
) -> VicinalResult:
    """Convenience bridge for one CFD cell."""

    model = VicinalSurfaceKMC(
        VicinalKMCParameters(
            temperature_k=temperature_k,
            terrace_width_m=terrace_width_m,
            critical_nucleus_size=critical_nucleus_size,
        ),
        seed=seed,
    )
    return model.run(duration_s, molecular_flux_m2_s)
