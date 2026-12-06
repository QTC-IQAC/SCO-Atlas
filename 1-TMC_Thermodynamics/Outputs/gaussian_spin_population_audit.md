# Gaussian Spin-Population Characterization

Date: 2026-12-06

Spin populations from the frequency outputs of the selected HS and LS minima. Notebook 0 uses these same populations for its spin filter, then labels each record with the final structural/spin/uniqueness selection. The characterization step does not save SCOPE Systems or change quantum-chemical files.

## Coverage

| Set | States audited | Successful | Errors |
|---|---:|---:|---:|
| analysed_unique | 1190 | 1190 | 0 |
| nonunique | 176 | 176 | 0 |
| structure_excluded | 64 | 64 | 0 |
| spin_excluded | 14 | 14 | 0 |

## Main Findings

Of 595 analysed HS states, 0 have Fe spin below 3.
The other 595 analysed HS states have Fe populations from 3.632783 to 4.049328.
The largest printed absolute atomic spin in the 595 analysed LS states is 0.000000.

## Population Summary

Mulliken spin is the alpha-minus-beta electron population, not a count of formal radicals. The expected total is 4 for a quintet and 0 for a singlet. All atoms, including H, are included; Gaussian's H-summed duplicate table is ignored. Restricted-singlet zeros, if present, are identified as imposed by construction, not an independent electronic-state test.

| Set | Spin | N | Fe spin min | Fe spin median | Fe spin max | Max non-Fe atom absolute spin |
|---|---|---:|---:|---:|---:|---:|
| all_completed | HS | 722 | 0.321800 | 3.780469 | 4.049328 | 0.937117 |
| all_completed | LS | 722 | -0.000000 | 0.000000 | -0.000000 | 0.000000 |
| analysed_unique | HS | 595 | 3.632783 | 3.780117 | 4.049328 | 0.279780 |
| analysed_unique | LS | 595 | -0.000000 | 0.000000 | -0.000000 | 0.000000 |

Population-table types: explicit: 1436; restricted_zero_by_construction: 8.

## Diagnostic Flags

Selection thresholds: HS Fe spin below 3, or an LS absolute atom spin above 0.1. Multiplicity, atom order, frequencies and total spin must also be consistent. Pre-annihilation S(S+1) excess above 0.5 and total charge mismatch above 0.001 are diagnostic flags only, not additional exclusion criteria. The Fe threshold is only a transparent triage rule. Ordinary covalency and spin polarization also redistribute spin. Opposite local spins can cancel, so both signed and absolute sums are retained in the CSVs.

| System | Set | Spin | Minimum | Fe spin | Non-Fe net | Max absolute ligand net | S2 before | Flags |
|---|---|---|---|---:|---:|---:|---:|---|
| CUSWUK | spin_excluded | HS | b3lyp_opt | 2.850393 | 1.149608 | 1.019671 | 6.0430 | HS_Fe_spin_below_3 |
| DELPOZ | structure_excluded | HS | b3lyp_opt | 1.067230 | 2.932770 | 1.502107 | 6.0419 | HS_Fe_spin_below_3 |
| GAFYUJ | structure_excluded | HS | b3lyp_opt | 1.026784 | 2.973219 | 1.486964 | 6.0303 | HS_Fe_spin_below_3 |
| GOGBAF | structure_excluded | HS | b3lyp_opt | 0.987831 | 3.012164 | 1.506112 | 6.0292 | HS_Fe_spin_below_3 |
| GUJFOH | spin_excluded | HS | b3lyp_opt | 2.934657 | 1.065343 | 0.939093 | 6.0430 | HS_Fe_spin_below_3 |
| ILOXAK | structure_excluded | HS | b3lyp_opt | 0.689705 | 3.310296 | 1.686046 | 6.0453 | HS_Fe_spin_below_3 |
| INILOJ | structure_excluded | HS | b3lyp_opt | 0.809971 | 3.190026 | 1.595126 | 6.0572 | HS_Fe_spin_below_3 |
| JAPTIG | spin_excluded | HS | b3lyp_opt | 2.932015 | 1.067983 | 0.940613 | 6.0557 | HS_Fe_spin_below_3 |
| JIYQUG | structure_excluded | HS | b3lyp_opt | 0.913054 | 3.086946 | 1.543479 | 6.0372 | HS_Fe_spin_below_3 |
| MATKIE | structure_excluded | HS | b3lyp_opt | 1.005436 | 2.994560 | 1.518467 | 6.0313 | HS_Fe_spin_below_3 |
| NALPOF | spin_excluded | HS | b3lyp_opt | 2.804489 | 1.195506 | 1.096672 | 6.0590 | HS_Fe_spin_below_3 |
| NITQAJ | spin_excluded | HS | b3lyp_opt | 2.802621 | 1.197378 | 1.047995 | 6.0398 | HS_Fe_spin_below_3 |
| NUPKIV | structure_excluded | HS | b3lyp_opt | 1.090275 | 2.909725 | 1.458464 | 6.0199 | HS_Fe_spin_below_3 |
| OBAMOV | spin_excluded | HS | corr_opt | 2.135950 | 1.864048 | 2.006327 | 6.0813 | HS_Fe_spin_below_3 |
| QIBBEK | structure_excluded | HS | b3lyp_opt | 0.824070 | 3.175927 | 1.594032 | 6.0381 | HS_Fe_spin_below_3 |
| UMOSAT | structure_excluded | HS | b3lyp_opt | 1.317575 | 2.682424 | 2.682424 | 6.0285 | HS_Fe_spin_below_3 |
| WEZRAW | structure_excluded | HS | b3lyp_opt | 1.077335 | 2.922663 | 1.458530 | 6.0416 | HS_Fe_spin_below_3 |
| XUKDIS | spin_excluded | HS | b3lyp_opt | 2.064233 | 1.935765 | 1.915291 | 6.0581 | HS_Fe_spin_below_3 |
| YIQNOD | structure_excluded | HS | b3lyp_opt | 0.321800 | 3.678200 | 1.839113 | 6.0267 | HS_Fe_spin_below_3 |
| YIQNUJ | structure_excluded | HS | b3lyp_opt | 0.321822 | 3.678175 | 1.839095 | 6.0268 | HS_Fe_spin_below_3 |
| YOYMUV | structure_excluded | HS | b3lyp_opt | 0.766784 | 3.233215 | 1.616646 | 6.0397 | HS_Fe_spin_below_3 |
| YURSAF | structure_excluded | HS | b3lyp_opt | 0.972503 | 3.027496 | 1.528061 | 6.0299 | HS_Fe_spin_below_3 |

## Lowest HS Fe Populations

| System | Set | Fe spin | Non-Fe net | S2 before |
|---|---|---:|---:|---:|
| YIQNOD | structure_excluded | 0.321800 | 3.678200 | 6.0267 |
| YIQNUJ | structure_excluded | 0.321822 | 3.678175 | 6.0268 |
| ILOXAK | structure_excluded | 0.689705 | 3.310296 | 6.0453 |
| YOYMUV | structure_excluded | 0.766784 | 3.233215 | 6.0397 |
| INILOJ | structure_excluded | 0.809971 | 3.190026 | 6.0572 |
| QIBBEK | structure_excluded | 0.824070 | 3.175927 | 6.0381 |
| JIYQUG | structure_excluded | 0.913054 | 3.086946 | 6.0372 |
| YURSAF | structure_excluded | 0.972503 | 3.027496 | 6.0299 |
| GOGBAF | structure_excluded | 0.987831 | 3.012164 | 6.0292 |
| MATKIE | structure_excluded | 1.005436 | 2.994560 | 6.0313 |
| GAFYUJ | structure_excluded | 1.026784 | 2.973219 | 6.0303 |
| DELPOZ | structure_excluded | 1.067230 | 2.932770 | 6.0419 |
| WEZRAW | structure_excluded | 1.077335 | 2.922663 | 6.0416 |
| NUPKIV | structure_excluded | 1.090275 | 2.909725 | 6.0199 |
| UMOSAT | structure_excluded | 1.317575 | 2.682424 | 6.0285 |

## Interpretation Limits

This checks the existing converged solutions, not all possible electronic states. A metal-dominated quintet population is consistent with the intended Fe(II) HS description, but does not by itself prove a formal oxidation state or ligand redox innocence. Substantial ligand spin warrants orbital/electronic inspection; it is not automatically a ligand radical. No alternative spin states, wavefunction-stability calculations or independent population schemes were computed.

## Parsing and Provenance Checks

Each accepted log must terminate normally, contain the final SCF's complete full-atom population table, match the stored state's atom order and frequencies, and have the expected multiplicity. The output CSV records the selected state, computation and log path. Frequency-SCF and stored optimization energies are reported separately, not assumed identical.

Per-ligand partitions verified for 1442/1444 successful states (4052 ligand records).
- FEPHAK HS ligand partition: Stored ligands do not partition all non-Fe atoms exactly once
- FEPHAK LS ligand partition: Stored ligands do not partition all non-Fe atoms exactly once
