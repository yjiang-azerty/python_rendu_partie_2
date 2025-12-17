# chempkg

`chempkg` est un package pédagogique permettant de manipuler des atomes, des molécules et des réactions
chimiques élémentaires dans le cadre du module ACT12. Il fournit une API concise mais rigoureuse pour
illustrer la construction d'objets chimiques et la modélisation de cinétiques de décomposition.

## Installation

```bash
uv sync
```

> `uv` installe les dépendances listées dans `pyproject.toml` (numpy, matplotlib, pandas, seaborn…). Si
> vous n'utilisez pas `uv`, remplacez la commande par votre gestionnaire préféré (`pip install -e .`).

## Fonctionnalités principales

- **Atomes** (`chempkg.atom`)
  - `Atom` représente un atome (symbole, nombre d'électrons, masse, configuration électronique via la
    règle de Klechkowski).
  - `biosphere_elements` expose les principaux atomes de la biosphère prêts à l'emploi et chaque
    élément peut être importé directement par son symbole (`from chempkg.atom import C, H, O, Na...`).
- **Molécules** (`chempkg.mol`)
  - `Molecule` parse une formule brute (`"C2H6O"`, `"NaCl"`, etc.), calcule la composition atomique et
    la masse molaire.
- **Réactions** (`chempkg.reaction_utils`)
  - `valid_reaction(reactives, products)` vérifie l'équilibrage atomique.
  - `kinetic_decomp(A0, k, T, steps, figure_path)` renvoie la courbe analytique d'une cinétique
    d'ordre 1 et peut enregistrer un graphique.
  - `ReactionSimulationParams` regroupe les paramètres nécessaires aux simulations.
  - `track_reaction_concentrations(...)` simule l'évolution de toutes les espèces, détecte le réactif
    limitant, trace les concentrations et annote le diagramme.
  - `identify_limiting_reactant(reactives, initial_concentrations)` indique si les réactifs sont en
    proportion stœchiométrique et fournit le réactif limitant le cas échéant.


## Convention de nommage

Certaines fonctions (ex: `kinetic_decomp`) conservent les noms de paramètres donnés dans l'énoncé
(`A0`, `T`). Pylint est configuré pour tolérer cette exception afin de respecter les consignes
pédagogiques d'origine.