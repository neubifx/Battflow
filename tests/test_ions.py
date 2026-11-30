from pathlib import Path

import pytest

from battflow.md_setup import process_ion_topologies


@pytest.mark.parametrize("ion", ["li", "na", "k", "ca", "zn"])
def test_supported_ion_topologies(ion, tmp_path):
    """Check that supported atomic ions have their topology files copied."""

    base_dir = Path(__file__).resolve().parents[1] / "battflow"

    pack_path = tmp_path / "pack"
    em_path = tmp_path / "em"
    eq_path = tmp_path / "eq"
    prod_path = tmp_path / "prod"

    for path in [pack_path, em_path, eq_path, prod_path]:
        path.mkdir()

    itp_files, topol_main, pdb_files = process_ion_topologies(
        base_dir, {}, [ion],
        pack_path, em_path, eq_path, prod_path
    )

    assert len(itp_files) == 1
    assert len(pdb_files) == 1
    assert itp_files[0].name == f"{ion}.itp"
    assert pdb_files[0].name == f"{ion}.pdb"

    assert (pack_path / f"{ion}.pdb").exists()

    for path in [em_path, eq_path, prod_path]:
        assert (path / f"{ion}.itp").exists()
        assert (path / "topol_gaff2.top").exists()


def test_ion_case_insensitive(tmp_path):
    """Check that ion identifiers are case-insensitive."""

    base_dir = Path(__file__).resolve().parents[1] / "battflow"

    paths = [tmp_path / name for name in ["pack", "em", "eq", "prod"]]

    for path in paths:
        path.mkdir()

    itp_files, _, pdb_files = process_ion_topologies(
        base_dir, {}, ["Li"],
        *paths
    )

    assert itp_files[0].name == "li.itp"
    assert pdb_files[0].name == "li.pdb"


def test_multiple_ion_topologies(tmp_path):
    """Check topology preparation for multiple atomic ion species."""

    base_dir = Path(__file__).resolve().parents[1] / "battflow"

    paths = [tmp_path / name for name in ["pack", "em", "eq", "prod"]]

    for path in paths:
        path.mkdir()

    itp_files, _, pdb_files = process_ion_topologies(
        base_dir, {}, ["li", "na"],
        *paths
    )

    assert {path.name for path in itp_files} == {"li.itp", "na.itp"}
    assert {path.name for path in pdb_files} == {"li.pdb", "na.pdb"}

