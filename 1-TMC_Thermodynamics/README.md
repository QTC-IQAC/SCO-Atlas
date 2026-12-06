# 1 - TMC Thermodynamics

This analysis describes the gas-phase thermodynamics of the SCO
ATLAS and supports the manuscript *Mapping How Ligands Shape Spin-State
Thermodynamics in Fe(II)N₆ Complexes: Insights from the SCO ATLAS*. It reads SCOPE `System` objects
from the external ATLAS data, and executes the analyses discussed in the manuscript.
The ATLAS Zenodo record is
[10.5281/zenodo.23083798](https://doi.org/10.5281/zenodo.23083798). Use the **V1**
archive accompanying the revised manuscript, not the original V0 dataset.

The current revision uses the re-registered V1 dataset. Configure all notebooks
with the same V1 data root and its matching SCOPE environment (locally named
`scope_env_atlas_v1.npy`), rather than mixing it with the earlier working data.

## Requirements

The notebooks require:

- Python 3.12 with SCOPE 1.0.3 (`scope-qc`, imported as `scope`) and SCO add-on
  1.0.1 (`scope-sco`, imported as `scope_sco`);
- the complete SCO ATLAS `Data` directory from the V1 archive, including
  `1-Sources/`, `2-Systems/`, and `3-Computations/`; and
- a local `scope_env_atlas_v1.npy` environment generated as described in the ATLAS `README.md`.

The production and diagnostic notebooks check for these exact package versions.
The original V0 analysis used SCOPE 0.9.6 and remains associated with its
repository release. The repository may be updated when necessary to follow
later SCOPE releases; V1 is the dataset version, not a software version.

## Set Up V1

1. Install the matching packages in a Python 3.12 environment and select that
   environment as the notebook kernel:

```bash
python -m pip install "scope-qc==1.0.3" "scope-sco==1.0.1"
python -c "from importlib.metadata import version; print('scope-qc:', version('scope-qc')); print('scope-sco:', version('scope-sco'))"
```

For an editable SCOPE installation, updating the source alone may leave the
installed version metadata unchanged. Reinstall the `core` and `sco` packages
after updating their source, then repeat the version check in the selected
kernel.

2. Place the V1 `SCO_ATLAS_Data.tar.gz` and its `SHA256SUMS.txt` in the same
   directory, verify the archive, and extract a working copy:

```bash
shasum -a 256 -c SHA256SUMS.txt
mkdir SCO_ATLAS_V1
tar -xzf SCO_ATLAS_Data.tar.gz -C SCO_ATLAS_V1
```

On Linux, use `sha256sum -c SHA256SUMS.txt`. The resulting
`SCO_ATLAS_V1/Data/` directory contains `1-Sources/`, `2-Systems/`, and
`3-Computations/`. Keep the downloaded archive unchanged. Notebook 0 refreshes
thermochemistry and saves System objects in this working extraction; it does
not launch new quantum-chemical calculations.

3. Generate an environment for this extraction, rather than reusing a binary
   environment containing paths from another machine or dataset:

```bash
cd SCO_ATLAS_V1/Data
scope config -n atlas_v1
```

At the prompts, point the source, system and computation directories to the
absolute paths of `1-Sources/`, `2-Systems/`, and `3-Computations/` in this
extraction. The command creates `scope_env_atlas_v1.npy` locally. Gaussian 16
and an HPC scheduler are not required to analyse the existing calculations.

4. Configure every notebook to use this same extraction and environment.

Each notebook begins with a configuration cell that collects its external data
paths and the additional files it reads or writes. Adapt the following root
paths to the local installation before running the workflow:

```python
data_path     = "/path/to/SCO_ATLAS_V1/Data/"   # Update with your path
analysis_path = "/path/to/SCO-Atlas/1-TMC_Thermodynamics/"
env_path      = data_path + "scope_env_atlas_v1.npy"
figures_path  = analysis_path + "Figures/"
```

Here `data_path` is the folder directly containing `1-Sources/`, `2-Systems/`,
and `3-Computations/`, not the extraction's parent folder. A local staging
directory such as `ATLAS/releases/V1/` can have a different wrapper structure;
do not point notebook 0 at a preserved release. Open the notebooks from
`Notebooks/`, rerun the configuration cells, and run notebooks 0-6 in order.
Their CSV System paths are relative to `data_path`, and loaded Systems are
remapped with the local environment. Existing outputs from another dataset
must not be mixed with a V1 rerun.

## Contents

- `Notebooks/`: production and diagnostic notebooks.
- `Notebooks/local_functions.py`: helper functions developed specifically for
  this analysis layer. They support the notebooks but are not part of SCOPE.
- `Inputs/`: curated experimental/reference data, journal-name resources and
  ligand-family naming annotations. See its [README](Inputs/README.md).
- `Outputs/`: generated CSV data and production characterization reports.
- `Figures/`: PNG/PDF figures generated locally by the user.
- `Outputs/Tables/`: generated LaTeX tables, read by the manuscript through
  `tables/`. Table files remain available when figure saving is disabled
  and are included in the repository.
- `Figures/HTML/`: hosts interactive ligand maps and their CSV data tables.
- `Inputs/ligand_family_annotations.csv`: curated names and searchable aliases
  keyed by denticity and core label. Edit names here, not in generated outputs.
- `Outputs/ligand_family_catalogue.csv`: the refreshed catalogue for
  all ligand families, with denticity, grid coordinates, core labels, member
  refcodes, and the representative's original CIF compound name. Names identify
  core motifs, not necessarily a unique ligand or constitutional isomer. Join
  website map records using `(denticity, family_id)`; `family_id` alone is not
  unique across denticities. The `(denticity, core_label)` key preserves naming
  annotations if regenerated maps assign different grid positions.
- `Figures/Ligand_Family_Cores/`: representative core drawings used in the ESI
  legend. The final cell of notebook 4 refreshes the catalogue's positions and
  membership and generates `Outputs/Tables/ligand_family_core_legend.tex` without
  modifying the annotation input.
- `Bibliography/`: Crossref/OpenAlex utilities; their journal-name resources are
  in `Inputs/`.

## Notebooks

The documented workflow contains two notebook categories. Numbered production
notebooks form the reproducible analysis sequence, whereas notebooks prefixed
with `D-` are focused diagnostic examples used to inspect or validate individual
procedures and are not required for production.

Run the production notebooks in numerical order:

```text
0-Prepare_Systems.ipynb
1-Crystal_Breakdown.ipynb
2-Bibliographic_Data.ipynb
3-Thermodynamics.ipynb
4-Ligand_Composition.ipynb
5-Structural_Correlations.ipynb
6-VNM_Analysis.ipynb
```

The CSV and LaTeX files in `Outputs/`, including `Outputs/Tables/`, are the primary records of this analysis
layer. The workflow does not add a parallel set of analysis-specific
`atlas_*` results to the SCOPE `System` objects; underlying thermodynamic values
remain accessible from their original SCOPE `Collection` objects.

Notebook 0 first requires HS and LS minima without negative frequencies, then
applies the structural and spin-population checks before selecting unique TMCs.
It also refreshes thermochemistry and saves the updated System objects. Run it
on a working copy when the downloaded release must remain unchanged, and use
that same refreshed working copy for the subsequent notebooks. The December
2026 V1 refresh was performed on temporary System copies; the release itself
was not modified. The supplied `.scope` workflow files are for inspection;
there is no need to register or execute those tasks to run this analysis.
Section 1.3 characterizes the selected HS and LS states of every finished system,
including Fe, non-Fe and individual-ligand populations and calculation provenance.
The spin filter reuses these parsed records for structurally accepted systems,
with the same thresholds as before. Spin-contamination and charge-sum flags are
diagnostic only; they do not add exclusion criteria. After uniqueness selection,
Section 1.5 exports `gaussian_spin_population_audit.csv`,
`gaussian_ligand_spin_population_audit.csv`, and `gaussian_spin_population_audit.md`
in `Outputs/`, with each record assigned to the final selection category.
The former standalone spin-audit script is no longer needed.

The spin thresholds and output paths are set in the configuration cell.
`spin_population_data.csv` records the compact filter checks, while
`filtered_spin_systems.csv` records exclusions and their reasons.
`finished_systems.csv` is the inventory before structural and spin filtering;
downstream analyses use the accepted `unique_systems.csv` list. Revision-only
reports and preliminary comparisons are not production dependencies and remain
in the ignored local `Notes/Revision_Reports/` directory.

The current correspondence with the main manuscript is:

| Notebook | Main role | Main-text section(s) |
| --- | --- | --- |
| `0-Prepare_Systems.ipynb` | System preparation, structural and spin-population filtering | 2.1, Dataset Construction; 3.1, Chemical Space of Fe(II)N6 Complexes |
| `1-Crystal_Breakdown.ipynb` | Crystal composition | 3.1, Chemical Space of Fe(II)N6 Complexes |
| `2-Bibliographic_Data.ipynb` | Bibliographic provenance | 3.1, Chemical Space of Fe(II)N6 Complexes |
| `3-Thermodynamics.ipynb` | Thermodynamic terms, transition temperatures, and frequency-resolved contributions | 2.2-2.3, Thermodynamic Framework and Computational Details; 3.2, Thermodynamics of the Spin Transition |
| `4-Ligand_Composition.ipynb` | Ligand descriptors, interactive family maps, and family-resolved statistics | 2.4, Ligand-family Assignment; 3.4, Ligand Families Guide Thermodynamics |
| `5-Structural_Correlations.ipynb` | Structure-property correlations | 3.5, Structure-Property Correlations |
| `6-VNM_Analysis.ipynb` | Normal-mode mapping and group-resolved vibrational analysis | 3.3, Vibrational Origin of the Denticity Dependence; VNM methodology in the ESI |

### Diagnostic Notebooks

The diagnostic notebooks document the ligand-core assignment and the
normal-mode mapping for individual systems:

```text
D-Core_Ring_Assignment.ipynb
D-VNM_Mapping.ipynb
```
