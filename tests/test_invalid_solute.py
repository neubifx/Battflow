"""Tests for solute ion validation in Battflow."""

from types import SimpleNamespace

import pytest

from battflow.md_analysis import setup_mda_analysis


@pytest.mark.parametrize("solute_ion", ["mg", "MG", "invalid"])
def test_invalid_solute(monkeypatch, tmp_path, solute_ion):
    """Check that Battflow rejects unsupported solute ions."""

    mock_universe = SimpleNamespace(
        residues=SimpleNamespace(resnames=[])
    )

    monkeypatch.setattr(
        "battflow.md_analysis.mda.Universe",
        lambda *args, **kwargs: mock_universe
    )

    with pytest.raises(ValueError, match="Unsupported solute ion"):
        setup_mda_analysis(
            md_prod_path=tmp_path,
            mols=[],
            ans=[],
            solute_ion=solute_ion,
        )

