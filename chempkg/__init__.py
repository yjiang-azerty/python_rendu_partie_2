"""Public API surface for the chemistry package."""

from .atom import Atom, biosphere_elements
from .mol import Molecule
from .reaction_utils import (
    ReactionSimulationParams,
    kinetic_decomp,
    valid_reaction,
)

__all__ = [
    "Atom",
    "Molecule",
    "biosphere_elements",
    "ReactionSimulationParams",
    "kinetic_decomp",
    "valid_reaction",
    "main",
]


def main() -> None:
    """Simple CLI helper that lists the packaged biosphere atoms."""
    for atom in biosphere_elements:
        print(atom)
