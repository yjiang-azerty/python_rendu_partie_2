"""Core chemistry domain models."""

# NOTE: Chemical symbols purposely keep their conventional capitalization.
# pylint: disable=C0103

from __future__ import annotations

from dataclasses import dataclass, field
from math import isclose

ElectronConfiguration = tuple[str, ...]
_SUBSHELL_LABELS: tuple[str, ...] = ("s", "p", "d", "f")
_MAX_PRINCIPAL_QUANTUM_NUMBER: int = 7
_WEIGHT_REL_TOL: float = 1e-9
_WEIGHT_ABS_TOL: float = 1e-9


def _generate_klechkowski_sequence(max_n: int) -> tuple[tuple[int, str, int], ...]:
    """Return the subshell sequence following the Klechkowski (Madelung) rule."""
    subshells: list[tuple[int, str, int, int]] = []
    for principal_quantum_number in range(1, max_n + 1):
        for azimuthal_quantum_number in range(
            min(principal_quantum_number - 1, len(_SUBSHELL_LABELS) - 1) + 1
        ):
            label = _SUBSHELL_LABELS[azimuthal_quantum_number]
            capacity = 2 * (2 * azimuthal_quantum_number + 1)
            subshells.append(
                (
                    principal_quantum_number,
                    label,
                    capacity,
                    principal_quantum_number + azimuthal_quantum_number,
                )
            )
    subshells.sort(key=lambda entry: (entry[3], entry[0]))
    return tuple((n, label, capacity) for n, label, capacity, _ in subshells)


_SUBSHELL_SEQUENCE: tuple[tuple[int, str, int], ...] = _generate_klechkowski_sequence(
    _MAX_PRINCIPAL_QUANTUM_NUMBER
)
_MAX_SUPPORTED_ELECTRONS: int = sum(capacity for _, _, capacity in _SUBSHELL_SEQUENCE)


def build_electron_configuration(electron_count: int) -> ElectronConfiguration:
    """Compute the electron configuration using the Klechkowski filling order."""
    if electron_count <= 0:
        msg = "Electron count must be a positive integer."
        raise ValueError(msg)
    if electron_count > _MAX_SUPPORTED_ELECTRONS:
        msg = "Electron count exceeds supported range."
        raise ValueError(msg)

    remaining = electron_count
    configuration: list[str] = []
    for n, label, capacity in _SUBSHELL_SEQUENCE:
        if remaining <= 0:
            break
        electrons = min(remaining, capacity)
        configuration.append(f"{n}{label}{electrons}")
        remaining -= electrons

    if remaining != 0:
        msg = "Configuration filling failed to consume all electrons."
        raise RuntimeError(msg)

    return tuple(configuration)


@dataclass(slots=True, frozen=True, eq=False)
class Atom:
    """Atomic representation containing basic physical descriptors."""

    name: str
    num_electron: int
    weight: float
    elec_config: ElectronConfiguration = field(init=False)

    def __post_init__(self) -> None:
        configuration = build_electron_configuration(self.num_electron)
        object.__setattr__(self, "elec_config", configuration)

    def __repr__(self) -> str:
        return (
            "Atom("
            f"name={self.name!r}, "
            f"num_electron={self.num_electron}, "
            f"weight={self.weight!r}, "
            f"elec_config={self.elec_config!r}"
            ")"
        )

    def __str__(self) -> str:
        return f"{self.name} ({self.weight}, {self.num_electron})"

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Atom):
            raise TypeError("Comparison is only supported between Atom instances.")
        return (
            self.name == other.name
            and self.num_electron == other.num_electron
            and isclose(
                self.weight,
                other.weight,
                rel_tol=_WEIGHT_REL_TOL,
                abs_tol=_WEIGHT_ABS_TOL,
            )
            and self.elec_config == other.elec_config
        )

    __hash__ = object.__hash__


_ATOM_REFERENCE_DATA: dict[str, tuple[int, float]] = {
    "O": (8, 15.999),
    "C": (6, 12.011),
    "H": (1, 1.008),
    "N": (7, 14.007),
    "Ca": (20, 40.078),
    "P": (15, 30.974),
    "K": (19, 39.0983),
    "S": (16, 32.06),
    "Na": (11, 22.98976928),
    "Cl": (17, 35.45),
    "Fe": (26, 55.845),
    "I": (53, 126.90447),
    "F": (9, 18.998403163),
    "Co": (27, 58.933194),
    "Mo": (42, 95.95),
}

_BIOSPHERE_SYMBOLS: tuple[str, ...] = (
    "O",
    "C",
    "H",
    "N",
    "Ca",
    "P",
    "K",
    "S",
    "Na",
    "Cl",
    "Fe",
    "I",
    "F",
    "Co",
    "Mo",
)


def _make_atom(symbol: str) -> Atom:
    electron_count, atomic_weight = _ATOM_REFERENCE_DATA[symbol]
    return Atom(name=symbol, num_electron=electron_count, weight=atomic_weight)


O = _make_atom("O")  # noqa: E741
C = _make_atom("C")
H = _make_atom("H")
N = _make_atom("N")
Ca = _make_atom("Ca")
P = _make_atom("P")
K = _make_atom("K")
S = _make_atom("S")
Na = _make_atom("Na")
Cl = _make_atom("Cl")
Fe = _make_atom("Fe")
I = _make_atom("I")  # noqa: E741
F = _make_atom("F")
Co = _make_atom("Co")
Mo = _make_atom("Mo")

# Atom instances for the main biosphere elements.
biosphere_elements: list[Atom] = [
    O,
    C,
    H,
    N,
    Ca,
    P,
    K,
    S,
    Na,
    Cl,
    Fe,
    I,
    F,
    Co,
    Mo,
]

__all__ = ["Atom", "biosphere_elements", *_BIOSPHERE_SYMBOLS]
