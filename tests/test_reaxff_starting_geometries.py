from pathlib import Path

from sic_pvt.reaxff_starting_geometries import (
    CaseSpec,
    build_case,
    generate_campaign,
    load_minimal_cif,
    write_bgf,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]
CIF_PATH = PROJECT_ROOT / "dft" / "SiC.cif"


def test_load_project_sic_cif():
    cell, sites = load_minimal_cif(CIF_PATH)
    assert abs(cell.a - 3.07569415) < 1e-8
    assert abs(cell.gamma - 120.0) < 1e-8
    assert len(sites) == 8
    assert {site.element for site in sites} == {"Si", "C"}


def test_clean_and_adsorbate_cases_have_expected_atom_counts():
    clean = build_case(
        CaseSpec("clean", "cface", "terrace", None, "center", "clean"),
        CIF_PATH,
        nx=3,
        ny=2,
        nz=2,
    )
    with_si = build_case(
        CaseSpec("si_adatom", "cface", "terrace", "Si", "center", "Si adatom"),
        CIF_PATH,
        nx=3,
        ny=2,
        nz=2,
    )
    assert len(clean.atoms) == 3 * 2 * 2 * 16
    assert len(with_si.atoms) == len(clean.atoms) + 1
    assert with_si.metadata["adsorbate_atom_count"] == 1
    assert clean.metadata["cell_convention"] == "orthogonal A=a1, B=a1+2*a2, C=c"
    assert abs(clean.cell.gamma - 90.0) < 1e-12


def test_step_case_removes_surface_atoms():
    terrace = build_case(
        CaseSpec("terrace", "cface", "terrace", None, "center", "terrace"),
        CIF_PATH,
        nx=4,
        ny=2,
        nz=2,
    )
    step = build_case(
        CaseSpec("step", "cface", "step_1bl", None, "step_edge", "step"),
        CIF_PATH,
        nx=4,
        ny=2,
        nz=2,
    )
    assert len(step.atoms) < len(terrace.atoms)


def test_bgf_writer_contains_periodic_header(tmp_path):
    geom = build_case(
        CaseSpec("bgf_case", "cface", "terrace", "SiC", "center", "dimer"),
        CIF_PATH,
        nx=3,
        ny=2,
        nz=2,
    )
    bgf_path = tmp_path / "geo.bgf"
    write_bgf(bgf_path, geom)
    text = bgf_path.read_text()
    assert text.startswith("XTLGRF 200")
    assert "CRYSTX" in text
    assert text.count("\nHETATM") == len(geom.atoms)
    assert text.rstrip().endswith("END")


def test_xyz_writer_contains_extended_periodic_cell(tmp_path):
    from sic_pvt.reaxff_starting_geometries import write_xyz

    geom = build_case(
        CaseSpec("xyz_case", "cface", "terrace", "Si", "center", "adatom"),
        CIF_PATH,
        nx=3,
        ny=2,
        nz=1,
    )
    xyz_path = tmp_path / "structure.xyz"
    write_xyz(xyz_path, geom)
    lines = xyz_path.read_text().splitlines()
    assert lines[0] == str(len(geom.atoms))
    assert 'Lattice="' in lines[1]
    assert 'pbc="T T T"' in lines[1]
    assert "Properties=species:S:1:pos:R:3:tag:S:1" in lines[1]
    assert len(lines[2].split()) == 5


def test_generate_campaign_writes_manifest_and_case_files(tmp_path):
    cases = (
        CaseSpec("terrace_test", "cface", "terrace", None, "center", "clean"),
        CaseSpec("step_test", "cface", "step_1bl", "Si", "step_edge", "step with Si"),
    )
    rows = generate_campaign(tmp_path, CIF_PATH, cases=cases, nx=3, ny=2, nz=2)
    assert len(rows) == 2
    assert (tmp_path / "manifest.csv").exists()
    assert (tmp_path / "README.md").exists()
    for row in rows:
        case_dir = tmp_path / row["case"]
        assert (case_dir / "geo.bgf").exists()
        assert (case_dir / "structure.xyz").exists()
        assert (case_dir / "metadata.yaml").exists()
