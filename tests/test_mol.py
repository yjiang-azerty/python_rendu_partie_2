"""Unit tests covering Molecule parsing and aggregation."""

# pylint: disable=import-error

import pytest

from chempkg.atom import C, Cl, F, H, N, Na, O, P, S
from chempkg.mol import Molecule


def test_molecule_creation():
    """Ensure the input formula is normalized and stored."""
    m = Molecule("C2H5OH")
    assert m.formula == "C2H5OH"


def test_atoms_count():
    """Check atom counts are aggregated correctly."""
    m = Molecule("C2H5OH")
    atoms = m.atoms
    assert atoms[C] == 2
    assert atoms[H] == 6
    assert atoms[O] == 1


def test_molecule_weight():
    """Confirm the molar mass is computed from constituent atoms."""
    m = Molecule("NaCl")
    assert m.weight == Na.weight + Cl.weight


def test_unknown_atom():
    """Validate that unknown symbols raise ValueError."""
    with pytest.raises(ValueError):
        Molecule("C2H5X")


MOLECULES = [
    ("C5H8O", {C: 5, H: 8, O: 1}),
    ("C21H18F3N5O", {C: 21, H: 18, F: 3, N: 5, O: 1}),
    ("C6H11O6PS", {C: 6, H: 11, O: 6, P: 1, S: 1}),
    ("C6H3ClN2O4", {C: 6, H: 3, Cl: 1, N: 2, O: 4}),
    ("C6H4Cl2O", {C: 6, H: 4, Cl: 2, O: 1}),
    ("C6H4Cl2O", {C: 6, H: 4, Cl: 2, O: 1}),
    ("CH3COOC6H4COOH", {C: 9, H: 8, O: 4}),
]


def test_molecules():
    """Iterate over sample formulas and check atom inventories."""
    for mol_name, expected_atoms in MOLECULES:
        mol = Molecule(mol_name)
        assert isinstance(mol.weight, float)

        for at, num in expected_atoms.items():
            assert num == mol.atoms.get(at)
