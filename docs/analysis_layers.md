# Study Contents

The SCO ATLAS analyses are organized as chronological, self-contained layers.
Each layer has a descriptive numbered name and owns its notebooks, derived
outputs, figures, and any analysis-specific support files.

The current layer, `1-TMC_Thermodynamics`, uses the SCO ATLAS **V1** dataset,
SCOPE **1.0.3** (`scope-qc`) and SCO add-on **1.0.1** (`scope-sco`). See its
[README](../1-TMC_Thermodynamics/README.md) for extraction and configuration.

```text
SCO-Atlas/
└── 1-TMC_Thermodynamics/
    ├── Bibliography/
    ├── Inputs/
    ├── Notebooks/
    ├── Outputs/
    │   └── Tables/
    └── Figures/
        └── HTML/
```

Each numbered study is directly under the repository root, without an outer
`Analysis/` directory. Future analyses should be added as sibling directories, for example
`2-<Analysis_Name>/`, rather than mixed into the existing layer. Shared code can
be introduced later if two or more layers genuinely require it.

Static figures are reproducible notebook products and remain untracked. HTML
maps and their associated CSV tables are versioned under each layer's
`Figures/HTML/` directory because they are direct interactive research outputs.
Curated references are versioned under `Inputs/`; generated CSV results and
LaTeX tables belong in `Outputs/` and `Outputs/Tables/`. Notebook 0's electronic
characterization tables and report are part of the production workflow.
Revision-only reports are kept locally outside this layer and are not tracked.
