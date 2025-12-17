"""Molecule representation built on Atom primitives."""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from .atom import Atom, biosphere_elements

_SYMBOL_PATTERN = re.compile(r"([A-Z][a-z]?)(\d*)")
_ATOM_INDEX: dict[str, Atom] = {atom.name: atom for atom in biosphere_elements}


def _normalize_formula(raw_formula: str) -> str:
    """Return the formula stripped from any whitespace characters."""
    normalized = "".join(raw_formula.split())
    if not normalized:
        msg = "Formula cannot be empty."
        raise ValueError(msg)
    return normalized


def _resolve_atom(symbol: str) -> Atom:
    """Retrieve a known Atom instance for the provided chemical symbol."""
    try:
        return _ATOM_INDEX[symbol]
    except KeyError as error:
        msg = f"Unknown atom symbol: {symbol}"
        raise ValueError(msg) from error


def _parse_formula(formula: str) -> list[tuple[Atom, int]]:
    """Convert a raw chemical formula into ordered Atom/count pairs."""
    cursor = 0
    tokens: list[tuple[Atom, int]] = []
    for match in _SYMBOL_PATTERN.finditer(formula):
        start, end = match.span()
        if start != cursor:
            msg = "Formula contains unsupported characters or ordering."
            raise ValueError(msg)
        cursor = end
        symbol = match.group(1)
        count_text = match.group(2)
        count = int(count_text) if count_text else 1
        if count <= 0:
            msg = "Atom counts must be positive integers."
            raise ValueError(msg)
        tokens.append((_resolve_atom(symbol), count))
    if cursor != len(formula):
        msg = "Formula parsing failed to consume the entire input."
        raise ValueError(msg)
    return tokens


def _aggregate_atoms(tokens: list[tuple[Atom, int]]) -> dict[Atom, int]:
    """Aggregate identical atoms by summing their respective counts."""
    aggregated: dict[Atom, int] = {}
    for atom, count in tokens:
        aggregated[atom] = aggregated.get(atom, 0) + count
    return aggregated


def _compute_weight(atom_counts: dict[Atom, int]) -> float:
    """Compute the molecule weight by summing over atom contributions."""
    total = 0.0
    for atom, count in atom_counts.items():
        total += atom.weight * count
    return total


@dataclass(slots=True, eq=False)
class Molecule:
    """Chemical molecule aggregation of Atom instances."""

    formula: str
    atoms: dict[Atom, int] = field(init=False)
    weight: float = field(init=False)

    def __post_init__(self) -> None:
        normalized_formula = _normalize_formula(self.formula)
        tokens = _parse_formula(normalized_formula)
        atom_counts = _aggregate_atoms(tokens)
        self.formula = normalized_formula
        self.atoms = atom_counts
        self.weight = _compute_weight(atom_counts)

    def __repr__(self) -> str:
        return f"Molecule(formula={self.formula!r}, atoms={self.atoms!r}, weight={self.weight!r})"

    def __str__(self) -> str:
        composition = ", ".join(
            f"{atom.name}{count if count > 1 else ''}" for atom, count in self.atoms.items()
        )
        return f"{self.formula} [{composition}] => weight {self.weight}"

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Molecule):
            raise TypeError("Comparison is only supported between Molecule instances.")
        return self.atoms == other.atoms

    def __hash__(self) -> int:
        """Compute a hash based on the molecule's atom composition."""
        items = tuple(sorted((atom, count) for atom, count in self.atoms.items()))
        return hash(items)
