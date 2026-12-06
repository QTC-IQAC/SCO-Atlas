# SCO ATLAS Notes

## Project Identity

- Project name: `SCO ATLAS`.
- Repository root: `/Users/sergivela/Documents/SCOPE/Sub-Projects/1-ATLAS`.
- External data root: `/Users/sergivela/Documents/SCOPE/ATLAS/Data`.
- Current manuscript baseline: `/Users/sergivela/Documents/SCOPE/ATLAS/releases/V1`.
  Use V1 consistently for the revision; do not mix it with the earlier live data.
  Notebook 0 saves refreshed thermochemistry, so execute it on working System
  copies when preserving the release. Never write into a release implicitly.
- Purpose: construct, document, and analyse a chemically aware dataset of
  Fe(II)N6 spin-crossover complexes.
- The current manuscript analyses the gas-phase `isolated` branch. Periodic
  `solid` computations belong to a later analysis layer.

## Relationship to SCOPE

- SCOPE source repository: `/Users/sergivela/Documents/SCOPE/Program/Scope`.
- The V1 revision notebooks require SCOPE 1.0.3 (`scope-qc`, imported as
  `scope`) and SCO add-on 1.0.1 (`scope-sco`, imported as `scope_sco`). The
  original V0 notebooks targeted SCOPE 0.9.6.
- Most production calculations were orchestrated with earlier frozen SCOPE
  releases; do not rewrite or regenerate them unless explicitly requested.
- Prefer analysis changes in this repository. Changes to SCOPE should be made
  only when the task explicitly concerns a reusable SCOPE bug or feature.

## Repository Structure

- Current analysis layer: `1-TMC_Thermodynamics/`.
- Analysis notebooks: `1-TMC_Thermodynamics/Notebooks/`.
- Layer-specific notebook helpers: `1-TMC_Thermodynamics/Notebooks/local_functions.py`.
- Curated references and annotations: `1-TMC_Thermodynamics/Inputs/`.
- Derived tables and CSV files: `1-TMC_Thermodynamics/Outputs/`.
- Generated LaTeX tables: `1-TMC_Thermodynamics/Outputs/Tables/`.
- Bibliographic tools and journal data: `1-TMC_Thermodynamics/Bibliography/`.
- Local figures: `1-TMC_Thermodynamics/Figures/`.
- Versioned interactive maps: `1-TMC_Thermodynamics/Figures/HTML/`.
- Study overview: `docs/analysis_layers.md`. Numbered studies live directly at
  the repository root; the solid-state development project remains independent.
- Scientific and development notes: `Notes/`.
- Main manuscript and ESI: `Manuscript/main.tex` and `Manuscript/esi.tex`.
- LaTeX PDFs: `Manuscript/build/main.pdf` and `Manuscript/build/esi.pdf`.
- Reviewer-response source: `Manuscript/Revision1/Reviewer_Comments.tex`.
- Reviewer-response PDF: `Manuscript/Revision1/build/Reviewer_Comments.pdf`.

The standard analysis sequence is:

```text
0-Prepare_Systems.ipynb
1-Crystal_Breakdown.ipynb
2-Bibliographic_Data.ipynb
3-Thermodynamics.ipynb
4-Ligand_Composition.ipynb
5-Structural_Correlations.ipynb
6-VNM_Analysis.ipynb
```

Files beginning with `D-` are focused diagnostic notebooks and are not required
for the production sequence. Local exploratory notebooks beginning with `X-`
are ignored by Git; inspect them before executing cells because some analyses
are computationally expensive.

## External Data Structure

The large ATLAS data are deliberately kept outside the Git repository:

```text
/Users/sergivela/Documents/SCOPE/ATLAS/Data/
├── 1-Sources/
├── 2-Systems/
├── 3-Computations/
│   └── <system>/
│       ├── isolated/
│       └── solid/
├── scope_env_atlas.npy
├── *.scope
└── *.py
```

System indexes in `1-TMC_Thermodynamics/Outputs/` store paths relative to the external
`Data/` directory, for example `2-Systems/ABITEM/ABITEM.npy`. Notebooks load the
serialized environment and call `system.set_paths_from_environment(env)` to
restore local source and computation paths.

For V1 reproduction, extract the archive to a writable working directory and
set `data_path` to its `Data/` folder. Create `scope_env_atlas_v1.npy` there with
`scope config -n atlas_v1`; use that same extraction and environment throughout.
Notebook path placeholders must be configured before execution. Never use the
preserved `releases/V1/` directory as notebook 0's save destination.

The data-store release and branch-compression instructions live in
`/Users/sergivela/Documents/SCOPE/ATLAS/docs/Notes_for_Publication.md`.

## Working Conventions

- Preserve the numbered, readable notebook workflow. Put reusable or complex
  layer-specific helpers in `local_functions.py`, but keep short analysis loops visible in the
  notebooks.
- Avoid pandas and `pathlib.Path` in the analysis notebooks unless a task
  specifically requires them; prefer `csv`, ordinary dictionaries, and string
  paths.
- Do not execute long-running notebooks or regenerate expensive data unless the
  user explicitly asks for it.
- Do not overwrite raw `Sources`, `Systems`, or `Computations` while performing
  analysis.
- Preserve six-letter refcodes in analysis tables while retaining physical file
  paths containing derived suffixes such as `01` or `02`.
- Treat serialized SCOPE objects as trusted-data-only files.
- Keep curated inputs separate from regenerated outputs. Notebook 0 performs
  state- and ligand-resolved spin characterization as part of system selection;
  its reproducible population tables and summary are production outputs.
  Revision-only audits and preliminary comparisons belong in ignored
  `Notes/Revision_Reports/`, not in the published analysis.

## Manuscript

- Build the ESI before the main manuscript with `make -C Manuscript`.
- Build reviewer responses separately with `make -C Manuscript/Revision1`.
  Draft replies in `Manuscript/Revision1/Reviewer_Comments.md`. Synchronize
  `Reviewer_Comments.tex` and rebuild its PDF only when requested by the user.
- Figures are read through `Manuscript/figures`, a link to
  `1-TMC_Thermodynamics/Figures/`.
- Tables are read through `Manuscript/tables`, a link to
  `1-TMC_Thermodynamics/Outputs/Tables/`.
- Do not edit prose unless requested. When discussing manuscript changes, propose
  LaTeX text in chat unless the user explicitly asks for direct modification.
- Keep gas-phase molecular results distinct from experimental crystal or
  solution observables. The computed molecular crossing temperature is an
  analogue of experimental `T1/2`, not a direct prediction of it.
