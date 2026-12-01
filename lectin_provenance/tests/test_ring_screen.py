"""Ring extraction must find the deposited pyranose in entries whose sugar atoms are alternate conformers (3UJO, 3UL2) or are methyl glycosides (4HR6, 1JAC), and in 2BQP."""
from pathlib import Path

import pytest

from lectin_provenance.src.analyses.ring_screen import count_chpi

ROOT = Path(__file__).resolve().parents[2]
REG = ROOT / "lectin_provenance/data/downloads"


def _cif(pdb):
    for p in REG.glob(f"*/{pdb}-assembly1.cif"):
        return p
    pytest.skip(f"{pdb} not cached")


@pytest.mark.parametrize("pdb,min_rings", [("3UJQ", 4), ("3UJO", 4), ("3UL2", 4), ("2BQP", 2), ("4HR6", 2), ("1JAC", 4)])
def test_pyranose_rings_found(pdb, min_rings):
    rings, _ = count_chpi(_cif(pdb))
    assert rings >= min_rings


def test_no_ring_when_no_sugar():
    rings, contacts = count_chpi(_cif("1NLS"))
    assert rings == 0 and contacts == 0
