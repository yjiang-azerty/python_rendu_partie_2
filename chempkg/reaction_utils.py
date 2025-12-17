"""Utilities for reasoning about chemical reactions between Molecule instances."""

# NOTE: kinetic related function names use uppercase letters to align with common chemistry notation
# pylint: disable=C0103

from __future__ import annotations

from dataclasses import dataclass

import matplotlib.pyplot as plt
import numpy as np

from .atom import Atom
from .mol import Molecule

__all__ = [
    "ReactionSimulationParams",
    "identify_limiting_reactant",
    "kinetic_decomp",
    "track_reaction_concentrations",
    "valid_reaction",
]


@dataclass(slots=True)
class ReactionSimulationParams:
    """Container for reaction-tracking parameters."""

    k: float
    T: float  # noqa: N803
    steps: int = 10
    limiting_species: Molecule | None = None
    figure_path: str | None = None


def _validate_coefficient(value: int) -> None:
    """Ensure the stoichiometric coefficient is strictly positive."""
    if value <= 0:
        msg = "Stoichiometric coefficients must be positive integers."
        raise ValueError(msg)


def _aggregate_atoms(compounds: list[tuple[Molecule, int]]) -> dict[Atom, int]:
    """Compute total atom counts for the provided list of molecules."""
    aggregated: dict[Atom, int] = {}
    for molecule, coefficient in compounds:
        _validate_coefficient(coefficient)
        for atom, count in molecule.atoms.items():
            aggregated[atom] = aggregated.get(atom, 0) + count * coefficient
    return aggregated


def valid_reaction(
    reactives: list[tuple[Molecule, int]],
    products: list[tuple[Molecule, int]],
) -> bool:
    """Return True when the reaction conserves every atom across both sides."""
    reactive_atoms = _aggregate_atoms(reactives)
    product_atoms = _aggregate_atoms(products)
    return reactive_atoms == product_atoms


# fmt: off
def _validate_kinetic_inputs(A0: float, k: float, total_time: float, steps: int)\
    -> None:  # noqa: N803
    """Validate first-order kinetic parameters such that $[A](t) = A_0 e^{-kt}$ remains
    well-defined."""
    if A0 < 0:
        msg = "Initial concentration must be non-negative."
        raise ValueError(msg)
    if k < 0:
        msg = "Reaction constant k must be non-negative."
        raise ValueError(msg)
    if total_time < 0:
        msg = "Total time must be non-negative."
        raise ValueError(msg)
    if steps <= 0:
        msg = "Number of steps must be a positive integer."
        raise ValueError(msg)
# fmt: on


def kinetic_decomp(
    A0: float,  #  noqa: N803
    k: float,
    # pylint: disable-next=global-statement
    T: float,  #  noqa: N803
    steps: int = 10,
    figure_path: str | None = None,
) -> np.ndarray:
    """Model $A \to$ products under first-order kinetics where $[A](t) = A_0 e^{-kt}$."""
    _validate_kinetic_inputs(A0, k, T, steps)
    times = np.linspace(0.0, T, steps)
    concentrations = A0 * np.exp(-k * times)

    if figure_path is not None:
        fig, ax = plt.subplots()
        ax.plot(times, concentrations, marker="+")
        ax.set_xlabel(r"Time $t$ (s)")
        ax.set_ylabel(r"$[A](t)$ (mol L$^{-1}$)")
        ax.set_title(r"First-order decomposition kinetics")
        ax.grid(True, linestyle="--", linewidth=0.5)
        fig.tight_layout()
        fig.savefig(figure_path)
        plt.close(fig)

    return concentrations


def _high_level_reaction_validation(
    reactives: list[tuple[Molecule, int]],
    products: list[tuple[Molecule, int]],
) -> None:
    """Ensure reaction lists are non-empty and atomically balanced."""
    if not reactives or not products:
        msg = "Reaction must contain at least one reactive and one product."
        raise ValueError(msg)
    if not valid_reaction(reactives=reactives, products=products):
        msg = "Reaction is not atomically balanced."
        raise ValueError(msg)


def _build_coeff_lookup(compounds: list[tuple[Molecule, int]]) -> dict[Molecule, int]:
    """Create a lookup table from Molecule to stoichiometric coefficient."""
    lookup: dict[Molecule, int] = {}
    for molecule, coefficient in compounds:
        _validate_coefficient(coefficient)
        lookup[molecule] = coefficient
    return lookup


def _validate_initial_concentrations(initial_concentrations: dict[Molecule, float]) -> None:
    """Ensure every concentration entry is non-negative."""
    for molecule, concentration in initial_concentrations.items():
        if concentration < 0:
            msg = f"Initial concentration cannot be negative for {molecule.formula}."
            raise ValueError(msg)


def identify_limiting_reactant(
    reactives: list[tuple[Molecule, int]],
    initial_concentrations: dict[Molecule, float],
) -> tuple[Molecule | None, bool]:
    """Return the limiting reactant and whether reactants match stoichiometric ratios."""
    _validate_initial_concentrations(initial_concentrations)
    if not reactives:
        return None, True

    ratios: list[tuple[Molecule, float]] = []
    for molecule, coeff in reactives:
        available = initial_concentrations.get(molecule)
        if available is None:
            msg = f"Missing initial concentration for {molecule.formula}."
            raise ValueError(msg)
        ratios.append((molecule, available / coeff))

    ratios.sort(key=lambda entry: entry[1])
    limiting_candidate, limiting_ratio = ratios[0]
    stoichiometric = all(np.isclose(ratio, limiting_ratio) for _, ratio in ratios)
    return (None, True) if stoichiometric else (limiting_candidate, False)


def track_reaction_concentrations(
    reactives: list[tuple[Molecule, int]],
    products: list[tuple[Molecule, int]],
    initial_concentrations: dict[Molecule, float],
    params: ReactionSimulationParams,
) -> tuple[np.ndarray, dict[Molecule, np.ndarray]]:
    """Track concentrations for all species by scaling `kinetic_decomp` with stoichiometry."""

    _high_level_reaction_validation(reactives, products)
    _validate_initial_concentrations(initial_concentrations)

    reactive_coeffs = _build_coeff_lookup(reactives)
    product_coeffs = _build_coeff_lookup(products)

    limiting_species, stoichiometric = _resolve_limiting_species(
        reactives=reactives,
        reactive_coeffs=reactive_coeffs,
        initial_concentrations=initial_concentrations,
        requested_limiting=params.limiting_species,
    )

    times, limiting_delta = _simulate_limiting_profile(
        limiting_species=limiting_species,
        initial_concentrations=initial_concentrations,
        params=params,
    )

    concentrations = _build_concentration_profiles(
        reactive_coeffs=reactive_coeffs,
        product_coeffs=product_coeffs,
        initial_concentrations=initial_concentrations,
        limiting_species=limiting_species,
        limiting_delta=limiting_delta,
    )

    _maybe_plot_profiles(
        times=times,
        concentrations=concentrations,
        params=params,
        limiting_species=limiting_species,
        stoichiometric=stoichiometric,
    )

    return times, concentrations


def _plot_reaction_profiles(
    times: np.ndarray,
    concentrations: dict[Molecule, np.ndarray],
    figure_path: str,
    *,
    limiting_species: Molecule | None,
    stoichiometric: bool,
) -> None:
    """Persist the concentration curves for every molecule in the reaction."""
    fig, ax = plt.subplots()
    for molecule, profile in concentrations.items():
        label = molecule.formula
        if molecule is limiting_species and not stoichiometric:
            label += " (limiting)"
        ax.plot(times, profile, marker="+", label=label)
    ax.set_xlabel(r"Time $t$ (s)")
    ax.set_ylabel(r"Concentration (mol L$^{-1}$)")
    if stoichiometric:
        ax.set_title("Reaction progress (stoichiometric reactants)")
    else:
        ax.set_title("Reaction progress with limiting reactant")
    ax.legend()
    ax.grid(True, linestyle="--", linewidth=0.5)
    fig.tight_layout()
    fig.savefig(figure_path)
    plt.close(fig)


def _resolve_limiting_species(
    *,
    reactives: list[tuple[Molecule, int]],
    reactive_coeffs: dict[Molecule, int],
    initial_concentrations: dict[Molecule, float],
    requested_limiting: Molecule | None,
) -> tuple[Molecule, bool]:
    detected, stoichiometric = identify_limiting_reactant(reactives, initial_concentrations)
    if requested_limiting is not None:
        limiting = requested_limiting
    elif stoichiometric:
        limiting = reactives[0][0]
    else:
        if detected is None:
            msg = "Failed to detect limiting species in a non-stoichiometric reaction."
            raise RuntimeError(msg)
        limiting = detected
    if limiting not in reactive_coeffs:
        msg = "Limiting species must belong to the reactives list."
        raise ValueError(msg)
    return limiting, stoichiometric


def _simulate_limiting_profile(
    *,
    limiting_species: Molecule,
    initial_concentrations: dict[Molecule, float],
    params: ReactionSimulationParams,
) -> tuple[np.ndarray, np.ndarray]:
    limiting_initial = initial_concentrations.get(limiting_species)
    if limiting_initial is None:
        msg = "Limiting species must have an initial concentration entry."
        raise ValueError(msg)
    profile = kinetic_decomp(
        A0=limiting_initial,
        k=params.k,
        T=params.T,
        steps=params.steps,
        figure_path=None,
    )
    times = np.linspace(0.0, params.T, params.steps)
    return times, limiting_initial - profile


def _build_concentration_profiles(
    *,
    reactive_coeffs: dict[Molecule, int],
    product_coeffs: dict[Molecule, int],
    initial_concentrations: dict[Molecule, float],
    limiting_species: Molecule,
    limiting_delta: np.ndarray,
) -> dict[Molecule, np.ndarray]:
    limiting_coeff = reactive_coeffs[limiting_species]
    concentrations: dict[Molecule, np.ndarray] = {}
    for molecule, coeff in reactive_coeffs.items():
        ratio = coeff / limiting_coeff
        baseline = initial_concentrations.get(molecule, 0.0)
        profile = baseline - ratio * limiting_delta
        concentrations[molecule] = np.maximum(profile, 0.0)
    for molecule, coeff in product_coeffs.items():
        ratio = coeff / limiting_coeff
        baseline = initial_concentrations.get(molecule, 0.0)
        profile = baseline + ratio * limiting_delta
        concentrations[molecule] = profile
    return concentrations


def _maybe_plot_profiles(
    *,
    times: np.ndarray,
    concentrations: dict[Molecule, np.ndarray],
    params: ReactionSimulationParams,
    limiting_species: Molecule,
    stoichiometric: bool,
) -> None:
    if params.figure_path is None:
        return
    _plot_reaction_profiles(
        times,
        concentrations,
        params.figure_path,
        limiting_species=limiting_species,
        stoichiometric=stoichiometric,
    )
