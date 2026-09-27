"""Starting-geometry builder for SiC ReaxFF nucleation screens.

The geometries are deliberately simple, reproducible starting points for
minimization/annealing. They are not pre-relaxed surface reconstructions.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import csv
import math
import re


ANGSTROM = "angstrom"


@dataclass(frozen=True)
class CifSite:
    element: str
    frac_x: float
    frac_y: float
    frac_z: float


@dataclass(frozen=True)
class HexCell:
    a: float
    b: float
    c: float
    alpha: float
    beta: float
    gamma: float


@dataclass(frozen=True)
class Atom:
    element: str
    x: float
    y: float
    z: float
    tag: str = "slab"


@dataclass(frozen=True)
class CaseSpec:
    name: str
    face: str
    morphology: str
    adsorbate: str | None
    site: str
    description: str


@dataclass(frozen=True)
class Geometry:
    atoms: tuple[Atom, ...]
    cell: HexCell
    metadata: dict[str, object]


DEFAULT_CASES: tuple[CaseSpec, ...] = (
    CaseSpec(
        "terrace_cface_clean",
        "cface",
        "terrace",
        None,
        "center",
        "Clean C-terminated 4H-SiC terrace reference.",
    ),
    CaseSpec(
        "terrace_cface_Si_adatom",
        "cface",
        "terrace",
        "Si",
        "center",
        "Single Si adatom on a C-face terrace for diffusion/sticking screens.",
    ),
    CaseSpec(
        "terrace_cface_C_adatom",
        "cface",
        "terrace",
        "C",
        "center",
        "Single C adatom on a C-face terrace for diffusion/sticking screens.",
    ),
    CaseSpec(
        "terrace_cface_SiC_dimer",
        "cface",
        "terrace",
        "SiC",
        "center",
        "Small stoichiometric SiC adsorbate on a C-face terrace.",
    ),
    CaseSpec(
        "terrace_cface_Si2C_cluster",
        "cface",
        "terrace",
        "Si2C",
        "center",
        "Si-rich cluster motivated by Si-rich CFD arrival ratios.",
    ),
    CaseSpec(
        "terrace_cface_SiC2_cluster",
        "cface",
        "terrace",
        "SiC2",
        "center",
        "C-rich cluster control for effective carbon-carrier arrival.",
    ),
    CaseSpec(
        "terrace_siface_clean",
        "siface",
        "terrace",
        None,
        "center",
        "Clean Si-terminated 4H-SiC terrace control.",
    ),
    CaseSpec(
        "terrace_siface_Si_adatom",
        "siface",
        "terrace",
        "Si",
        "center",
        "Single Si adatom on a Si-face terrace control.",
    ),
    CaseSpec(
        "terrace_siface_C_adatom",
        "siface",
        "terrace",
        "C",
        "center",
        "Single C adatom on a Si-face terrace control.",
    ),
    CaseSpec(
        "step1bl_cface_clean",
        "cface",
        "step_1bl",
        None,
        "step_edge",
        "One-bilayer C-face step reference for step capture and ES-barrier screens.",
    ),
    CaseSpec(
        "step1bl_cface_Si_edge",
        "cface",
        "step_1bl",
        "Si",
        "step_edge",
        "Si adatom initially placed at the one-bilayer step edge.",
    ),
    CaseSpec(
        "step1bl_cface_C_edge",
        "cface",
        "step_1bl",
        "C",
        "step_edge",
        "C adatom initially placed at the one-bilayer step edge.",
    ),
    CaseSpec(
        "step1bl_cface_SiC_edge_dimer",
        "cface",
        "step_1bl",
        "SiC",
        "step_edge",
        "Stoichiometric dimer at a one-bilayer step edge.",
    ),
    CaseSpec(
        "step2bl_cface_clean",
        "cface",
        "step_2bl",
        None,
        "step_edge",
        "Two-bilayer C-face bunched-step reference.",
    ),
    CaseSpec(
        "step2bl_cface_SiC2_edge_cluster",
        "cface",
        "step_2bl",
        "SiC2",
        "step_edge",
        "Carbon-rich small cluster at a two-bilayer bunched step.",
    ),
    CaseSpec(
        "vacancy_cface_C_vacancy",
        "cface",
        "surface_C_vacancy",
        None,
        "vacancy",
        "C-face terrace with one top-layer C vacancy near the cell center.",
    ),
    CaseSpec(
        "vacancy_cface_SiC_near_vacancy",
        "cface",
        "surface_C_vacancy",
        "SiC",
        "vacancy",
        "Stoichiometric dimer initialized near a C-face surface vacancy.",
    ),
)

LARGE_THIN_TERRACE_CASES: tuple[CaseSpec, ...] = (
    CaseSpec(
        "large_thin_cface_clean",
        "cface",
        "terrace",
        None,
        "center",
        "Large thin C-face terrace reference for diffusion and cluster-stability screens.",
    ),
    CaseSpec(
        "large_thin_cface_Si_adatom",
        "cface",
        "terrace",
        "Si",
        "center",
        "Single Si adatom on a large thin C-face terrace.",
    ),
    CaseSpec(
        "large_thin_cface_C_adatom",
        "cface",
        "terrace",
        "C",
        "center",
        "Single C adatom on a large thin C-face terrace.",
    ),
    CaseSpec(
        "large_thin_cface_SiC_dimer",
        "cface",
        "terrace",
        "SiC",
        "center",
        "Stoichiometric dimer on a large thin C-face terrace.",
    ),
)


def load_minimal_cif(cif_path: Path) -> tuple[HexCell, tuple[CifSite, ...]]:
    """Parse the small P1 4H-SiC CIF used by this project."""

    text = cif_path.read_text()
    def scalar(name: str) -> float:
        match = re.search(rf"^{re.escape(name)}\s+([-+0-9.eE]+)", text, re.MULTILINE)
        if match is None:
            raise ValueError(f"Missing CIF scalar {name}")
        return float(match.group(1))

    cell = HexCell(
        a=scalar("_cell_length_a"),
        b=scalar("_cell_length_b"),
        c=scalar("_cell_length_c"),
        alpha=scalar("_cell_angle_alpha"),
        beta=scalar("_cell_angle_beta"),
        gamma=scalar("_cell_angle_gamma"),
    )
    sites: list[CifSite] = []
    for line in text.splitlines():
        parts = line.split()
        if len(parts) >= 7 and parts[0] in {"Si4+", "C4-"}:
            element = "Si" if parts[0].startswith("Si") else "C"
            sites.append(CifSite(element, float(parts[3]), float(parts[4]), float(parts[5])))
    if not sites:
        raise ValueError(f"No atom sites found in {cif_path}")
    return cell, tuple(sites)


def _frac_to_cart(cell: HexCell, fx: float, fy: float, fz: float) -> tuple[float, float, float]:
    gamma = math.radians(cell.gamma)
    ax = cell.a
    bx = cell.b * math.cos(gamma)
    by = cell.b * math.sin(gamma)
    return fx * ax + fy * bx, fy * by, fz * cell.c


def _orthogonal_basis(cell: HexCell, sites: tuple[CifSite, ...]) -> tuple[HexCell, tuple[Atom, ...]]:
    """Convert the hexagonal 4H cell to an orthogonal doubled basal cell.

    The orthogonal vectors are A=a1 and B=a1+2*a2, giving |B|=sqrt(3)*a and
    determinant 2 relative to the primitive hexagonal basal cell.
    """

    basis: list[Atom] = []
    seen: set[tuple[str, int, int, int]] = set()
    for site in sites:
        for tx in range(-2, 4):
            for ty in range(-2, 4):
                f1 = site.frac_x + tx
                f2 = site.frac_y + ty
                u = f1 - 0.5 * f2
                v = 0.5 * f2
                tol = 1e-8
                if -tol <= u < 1.0 - tol and -tol <= v < 1.0 - tol:
                    x = u * cell.a
                    y = v * math.sqrt(3.0) * cell.a
                    z = site.frac_z * cell.c
                    key = (
                        site.element,
                        round(x * 1_000_000),
                        round(y * 1_000_000),
                        round(z * 1_000_000),
                    )
                    if key not in seen:
                        seen.add(key)
                        basis.append(Atom(site.element, x, y, z))
    if len(basis) != 2 * len(sites):
        raise ValueError(
            f"Expected orthogonal doubled basis to contain {2 * len(sites)} atoms; got {len(basis)}"
        )
    orth_cell = HexCell(
        a=cell.a,
        b=math.sqrt(3.0) * cell.a,
        c=cell.c,
        alpha=90.0,
        beta=90.0,
        gamma=90.0,
    )
    return orth_cell, tuple(sorted(basis, key=lambda atom: (atom.z, atom.y, atom.x, atom.element)))


def _base_supercell(
    cif_path: Path,
    *,
    nx: int,
    ny: int,
    nz: int,
    face: str,
    vacuum_a: float,
) -> Geometry:
    cell, sites = load_minimal_cif(cif_path)
    orth_cell, basis = _orthogonal_basis(cell, sites)
    atoms: list[Atom] = []
    for iz in range(nz):
        for iy in range(ny):
            for ix in range(nx):
                for atom in basis:
                    atoms.append(
                        Atom(
                            atom.element,
                            atom.x + ix * orth_cell.a,
                            atom.y + iy * orth_cell.b,
                            atom.z + iz * orth_cell.c,
                        )
                    )

    if face not in {"cface", "siface"}:
        raise ValueError(f"Unknown face {face!r}")
    if face == "cface":
        z_min = min(atom.z for atom in atoms)
        z_max = max(atom.z for atom in atoms)
        atoms = [Atom(atom.element, atom.x, atom.y, z_max - (atom.z - z_min), atom.tag) for atom in atoms]

    z_min = min(atom.z for atom in atoms)
    atoms = [Atom(atom.element, atom.x, atom.y, atom.z - z_min + 5.0, atom.tag) for atom in atoms]

    slab_z_min = min(atom.z for atom in atoms)
    slab_z_max = max(atom.z for atom in atoms)
    out_cell = HexCell(
        a=orth_cell.a * nx,
        b=orth_cell.b * ny,
        c=(slab_z_max - slab_z_min) + vacuum_a + 10.0,
        alpha=90.0,
        beta=90.0,
        gamma=90.0,
    )
    return Geometry(
        atoms=tuple(atoms),
        cell=out_cell,
        metadata={
            "source_cif": str(cif_path),
            "face": face,
            "supercell": f"{nx}x{ny}x{nz}",
            "cell_convention": "orthogonal A=a1, B=a1+2*a2, C=c",
            "cell_a_angstrom": out_cell.a,
            "cell_b_angstrom": out_cell.b,
            "cell_c_angstrom": out_cell.c,
            "vacuum_a": vacuum_a,
            "note": "Unrelaxed starting slab; minimize/anneal before extracting kinetics.",
        },
    )


def _top_z(atoms: tuple[Atom, ...]) -> float:
    return max(atom.z for atom in atoms)


def _center_xy(atoms: tuple[Atom, ...]) -> tuple[float, float]:
    xs = [atom.x for atom in atoms]
    ys = [atom.y for atom in atoms]
    return (min(xs) + max(xs)) / 2.0, (min(ys) + max(ys)) / 2.0


def _closest_atom(atoms: tuple[Atom, ...], x: float, y: float, *, element: str | None = None) -> Atom:
    candidates = [atom for atom in atoms if element is None or atom.element == element]
    if not candidates:
        raise ValueError(f"No candidate atom for element={element}")
    return min(candidates, key=lambda atom: (atom.x - x) ** 2 + (atom.y - y) ** 2 + 0.05 * (_top_z(atoms) - atom.z) ** 2)


def _step_cut(atoms: tuple[Atom, ...], *, bilayers: int, bilayer_height_a: float) -> tuple[Atom, ...]:
    x_values = [atom.x for atom in atoms]
    x_cut = min(x_values) + 0.52 * (max(x_values) - min(x_values))
    z_cut = _top_z(atoms) - bilayers * bilayer_height_a + 0.15
    kept = [atom for atom in atoms if not (atom.x > x_cut and atom.z > z_cut)]
    if len(kept) == len(atoms):
        raise ValueError("Step cut removed no atoms")
    return tuple(kept)


def _surface_c_vacancy(atoms: tuple[Atom, ...]) -> tuple[Atom, ...]:
    cx, cy = _center_xy(atoms)
    top_c = [
        atom
        for atom in atoms
        if atom.element == "C" and atom.z > _top_z(atoms) - 0.35
    ]
    if not top_c:
        top_c = [atom for atom in atoms if atom.element == "C"]
    vacancy_atom = min(top_c, key=lambda atom: (atom.x - cx) ** 2 + (atom.y - cy) ** 2)
    removed = False
    kept: list[Atom] = []
    for atom in atoms:
        if not removed and atom == vacancy_atom:
            removed = True
            continue
        kept.append(atom)
    return tuple(kept)


def _site_position(atoms: tuple[Atom, ...], site: str) -> tuple[float, float, float]:
    if site == "center":
        cx, cy = _center_xy(atoms)
        nearest = _closest_atom(atoms, cx, cy)
        return nearest.x, nearest.y, _top_z(atoms) + 2.0
    if site == "step_edge":
        top = _top_z(atoms)
        upper = [atom for atom in atoms if atom.z > top - 0.4]
        x_values = [atom.x for atom in upper]
        edge_x = max(x_values)
        edge_candidates = [atom for atom in upper if abs(atom.x - edge_x) < 2.5]
        edge = min(edge_candidates, key=lambda atom: abs(atom.y - _center_xy(atoms)[1]))
        return edge.x + 1.4, edge.y, edge.z + 1.7
    if site == "vacancy":
        cx, cy = _center_xy(atoms)
        nearest = _closest_atom(atoms, cx, cy)
        return nearest.x, nearest.y, _top_z(atoms) + 1.7
    raise ValueError(f"Unknown site {site!r}")


def _adsorbate_atoms(kind: str, x: float, y: float, z: float) -> tuple[Atom, ...]:
    if kind == "Si":
        return (Atom("Si", x, y, z, "adsorbate"),)
    if kind == "C":
        return (Atom("C", x, y, z, "adsorbate"),)
    if kind == "SiC":
        return (
            Atom("C", x, y, z, "adsorbate"),
            Atom("Si", x + 1.65, y, z + 0.45, "adsorbate"),
        )
    if kind == "Si2C":
        return (
            Atom("C", x, y, z, "adsorbate"),
            Atom("Si", x + 1.65, y, z + 0.35, "adsorbate"),
            Atom("Si", x - 0.82, y + 1.43, z + 0.35, "adsorbate"),
        )
    if kind == "SiC2":
        return (
            Atom("Si", x, y, z + 0.35, "adsorbate"),
            Atom("C", x + 1.45, y, z, "adsorbate"),
            Atom("C", x - 0.72, y + 1.25, z, "adsorbate"),
        )
    raise ValueError(f"Unknown adsorbate {kind!r}")


def build_case(
    spec: CaseSpec,
    cif_path: Path,
    *,
    nx: int = 12,
    ny: int = 6,
    nz: int = 3,
    vacuum_a: float = 30.0,
    bilayer_height_a: float = 2.51325,
) -> Geometry:
    geom = _base_supercell(cif_path, nx=nx, ny=ny, nz=nz, face=spec.face, vacuum_a=vacuum_a)
    atoms = geom.atoms
    if spec.morphology == "step_1bl":
        atoms = _step_cut(atoms, bilayers=1, bilayer_height_a=bilayer_height_a)
    elif spec.morphology == "step_2bl":
        atoms = _step_cut(atoms, bilayers=2, bilayer_height_a=bilayer_height_a)
    elif spec.morphology == "surface_C_vacancy":
        atoms = _surface_c_vacancy(atoms)
    elif spec.morphology != "terrace":
        raise ValueError(f"Unknown morphology {spec.morphology!r}")

    if spec.adsorbate is not None:
        x, y, z = _site_position(atoms, spec.site)
        atoms = atoms + _adsorbate_atoms(spec.adsorbate, x, y, z)

    meta = dict(geom.metadata)
    meta.update(
        {
            "case": spec.name,
            "morphology": spec.morphology,
            "adsorbate": spec.adsorbate or "none",
            "site": spec.site,
            "description": spec.description,
            "atom_count": len(atoms),
            "slab_atom_count": sum(1 for atom in atoms if atom.tag == "slab"),
            "adsorbate_atom_count": sum(1 for atom in atoms if atom.tag == "adsorbate"),
            "suggested_next_step": "Run constrained minimization, short high-T anneal, then production sticking/diffusion/cluster tests.",
        }
    )
    return Geometry(atoms=tuple(atoms), cell=geom.cell, metadata=meta)


def write_bgf(path: Path, geom: Geometry) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("XTLGRF 200\n")
        handle.write(f"DESCRP {geom.metadata['case']}\n")
        handle.write("REMARK Generated by sic_pvt.reaxff_starting_geometries\n")
        handle.write("REMARK Unrelaxed starting geometry for ReaxFF screening\n")
        handle.write(
            "CRYSTX"
            f"{geom.cell.a:11.5f}{geom.cell.b:11.5f}{geom.cell.c:11.5f}"
            f"{geom.cell.alpha:8.3f}{geom.cell.beta:8.3f}{geom.cell.gamma:8.3f}\n"
        )
        for idx, atom in enumerate(geom.atoms, start=1):
            handle.write(
                f"HETATM{idx:6d} {atom.element:<4s} RES A{1:5d}"
                f"{atom.x:12.5f}{atom.y:10.5f}{atom.z:10.5f}"
                f" {atom.element:<5s}{0:3d}{0:3d}{0.0:10.5f}\n"
            )
        handle.write("END\n")


def write_xyz(path: Path, geom: Geometry) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write(f"{len(geom.atoms)}\n")
        handle.write(
            f'Lattice="{geom.cell.a:.8f} 0.00000000 0.00000000 '
            f'0.00000000 {geom.cell.b:.8f} 0.00000000 '
            f'0.00000000 0.00000000 {geom.cell.c:.8f}" '
            'Properties=species:S:1:pos:R:3:tag:S:1 pbc="T T T" '
            f'case="{geom.metadata["case"]}"\n'
        )
        for atom in geom.atoms:
            handle.write(f"{atom.element} {atom.x:.6f} {atom.y:.6f} {atom.z:.6f} {atom.tag}\n")


def write_metadata(path: Path, geom: Geometry) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for key, value in geom.metadata.items():
            if value is None:
                text = "null"
            else:
                text = str(value)
            handle.write(f"{key}: {text}\n")


def write_readme(path: Path, manifest_rows: list[dict[str, object]]) -> None:
    text = [
        "# SiC ReaxFF Edge-Nucleation Starting Geometries",
        "",
        "This folder contains unrelaxed BGF starting geometries for the atomistic part of the SiC PVT digital-twin workflow.",
        "The cases are designed to provide ReaxFF estimates of terrace diffusion, step capture, cluster survival, and defect-assisted nucleation tendencies that are currently parameterized in the wafer-scale model.",
        "",
        "Use these as starting points for minimization and thermal equilibration before extracting barriers or rates.",
        "",
        "## Files",
        "",
        "- `manifest.csv`: case table with face, morphology, adsorbate, atom counts, and intended use.",
        "- `*/geo.bgf`: periodic BGF geometry for standalone ReaxFF-style workflows.",
        "- `*/structure.xyz`: visualization copy.",
        "- `*/metadata.yaml`: provenance and modeling notes.",
        "",
        "## Initial campaign logic",
        "",
        "The clean terrace cases isolate face-dependent surface stability.",
        "The single-adatom cases target effective Si and C surface mobility.",
        "The dimer and trimer cases probe whether small clusters survive or dissolve on terraces and steps.",
        "The one- and two-bilayer step cases test whether bunched edge/step sites lower the nucleation threshold.",
        "The C-vacancy cases represent damaged or chemically depleted edge-like heterogeneous sites.",
        "",
        "## Current cases",
        "",
        "| case | face | morphology | adsorbate | atoms |",
        "|---|---|---|---:|---:|",
    ]
    for row in manifest_rows:
        text.append(
            f"| {row['case']} | {row['face']} | {row['morphology']} | {row['adsorbate']} | {row['atom_count']} |"
        )
    text.extend(
        [
            "",
            "Important caveat: these geometries do not encode a fully relaxed high-temperature reconstruction.",
            "Their value is controlled comparison: the same slab construction is used across terrace, step, cluster, and defect motifs.",
            "",
        ]
    )
    path.write_text("\n".join(text))


def generate_campaign(
    output_root: Path,
    cif_path: Path,
    *,
    cases: tuple[CaseSpec, ...] = DEFAULT_CASES,
    nx: int = 12,
    ny: int = 6,
    nz: int = 3,
) -> list[dict[str, object]]:
    output_root.mkdir(parents=True, exist_ok=True)
    manifest_rows: list[dict[str, object]] = []
    for spec in cases:
        geom = build_case(spec, cif_path, nx=nx, ny=ny, nz=nz)
        case_dir = output_root / spec.name
        write_bgf(case_dir / "geo.bgf", geom)
        write_xyz(case_dir / "structure.xyz", geom)
        write_metadata(case_dir / "metadata.yaml", geom)
        manifest_rows.append(
            {
                "case": spec.name,
                "face": spec.face,
                "morphology": spec.morphology,
                "adsorbate": spec.adsorbate or "none",
                "site": spec.site,
                "atom_count": len(geom.atoms),
                "bgf": str(case_dir / "geo.bgf"),
                "xyz": str(case_dir / "structure.xyz"),
                "description": spec.description,
            }
        )

    with (output_root / "manifest.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(manifest_rows[0]))
        writer.writeheader()
        writer.writerows(manifest_rows)
    write_readme(output_root / "README.md", manifest_rows)
    return manifest_rows
