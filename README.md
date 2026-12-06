# SCO ATLAS Analysis 

This repository contains reproducible analyses built on the SCO ATLAS, 
a chemically aware data infrastructure represented and navigated with SCOPE. 
The underlying data objects and calculations are archived on Zenodo, 
while this repository contains the notebooks, derived outputs and 
interactive resources used to interrogate these data.

The first analysis layer accompanies *Mapping How Ligands Shape Spin-State
Thermodynamics in Fe(II)N₆ Complexes: Insights from the SCO ATLAS*.

The revised manuscript uses the **V1 gas-phase dataset with SCOPE 1.0.3
(`scope-qc`) and SCO add-on 1.0.1 (`scope-sco`)**. The ATLAS Zenodo record is
[10.5281/zenodo.23083798](https://doi.org/10.5281/zenodo.23083798). Use the V1
archive accompanying the revised study, not the original V0 deposit. Dataset
release labels and software package versions are independent.

## Repository Structure

```text
SCO-Atlas/                 This Repository
├── 1-TMC_Thermodynamics/
│   ├── Bibliography/      Bibliographic lookup and retrieval utilities
│   ├── Inputs/            Curated reference tables and naming annotations
│   ├── Notebooks/         Production and diagnostic notebooks and helpers
│   ├── Outputs/           Derived CSV tables
│   │   └── Tables/        LaTeX result tables
│   ├── Figures/           Locally generated figures
│   │   └── HTML/          Interactive maps and accompanying CSV tables
│   └── README.md          Study-specific workflow documentation
├── docs/
│   └── analysis_layers.md Study contents and organization
├── AGENTS.md              Project context for assistants
└── README.md
```

Each scientific layer (e.g. `1-TMC_Thermodynamics/`) has its own numbered
directory at the repository root. Future studies, such as `2-Solid_State/`, can
be added alongside it when their publication material is ready. See
[Study contents](docs/analysis_layers.md). Static PNG (and PDF) figures are generated locally by the notebooks
and are not versioned. `1-TMC_Thermodynamics/Figures/HTML/` contains
the versioned configurable ligand maps and associated CSV tables for direct
exploration. Generated LaTeX tables in `Outputs/Tables/` are also versioned.
Curated inputs are kept separate from generated outputs. Revision-only reports
remain local and are not part of the published analysis.

## ATLAS Data Organization

The external data is expected to have the following structure:

```text
SCO_ATLAS_V1/              Local extraction of the V1 archive
└── Data/
    ├── 1-Sources/          Experimental structures and SCOPE Source objects
    ├── 2-Systems/          Serialized SCOPE System objects
    ├── 3-Computations/
    │   └── <system>/
    │       ├── isolated/   Gas-phase molecular calculations
```

Each file under `Data/2-Systems/<system>/` links the corresponding sources,
branches, workflows, calculations, and derived results. These serialized System
objects are the principal entry points for navigating the ATLAS with SCOPE.

Instructions for extracting, verifying, and configuring the archived data are
provided in the README distributed with the Zenodo record.

## Requirements

- Python 3.12.
- SCOPE 1.0.3 (`scope-qc`) and SCO add-on 1.0.1 (`scope-sco`), importable as
  `scope` and `scope_sco`.
- The complete V1 gas-phase data archive and its accompanying README.

If you're unsure, you can check the installed SCOPE version with:

```bash
python -c "from importlib.metadata import version; print('scope-qc:', version('scope-qc')); print('scope-sco:', version('scope-sco'))"
```

The current notebooks check for these exact package versions. The original V0
analysis targeted SCOPE 0.9.6; use its matching repository release to reproduce
that earlier version. The repository may be updated as SCOPE evolves.

## Notebook Configuration

Follow the [analysis-layer setup instructions](1-TMC_Thermodynamics/README.md)
to verify and extract V1, generate a local SCOPE environment with
`scope config -n atlas_v1`, and configure the notebooks. Set `data_path` to the
extracted `Data/` directory, not its parent. Use the same extraction and
environment for every notebook. Notebook 0 saves updated System objects, so run
it on a writable extraction rather than on a preserved release directory.

The main notebooks are:

```text
0-Prepare_Systems.ipynb
1-Crystal_Breakdown.ipynb
2-Bibliographic_Data.ipynb
3-Thermodynamics.ipynb
4-Ligand_Composition.ipynb
5-Structural_Correlations.ipynb
6-VNM_Analysis.ipynb
```

Notebooks beginning with `D-` are focused diagnostic examples and are not
required for the standard analysis sequence. Layer-specific notebook helpers
are collected in `1-TMC_Thermodynamics/Notebooks/local_functions.py`.

## Trust and Distribution

SCOPE System and Environment files are serialized Python objects and should only
be loaded from a trusted copy of the dataset. Before public distribution, confirm
that all crystallographic source material is shared in accordance with the
applicable CSD/CCDC licensing conditions.
