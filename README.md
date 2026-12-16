# Deciphering VOC adsorption in metal–organic frameworks

Version 1.1.0

## Overview

This repository contains source data, simulation definitions, machine-learning workflows, and selected DFT inputs supporting the manuscript by Pengyu Zhang, Weijun Deng, and Jing Hu.

## Study scope

The study compares pure-component formaldehyde (HCHO), benzene, and toluene adsorption at 298 K and 100 Pa. The focused panel contains 24 frameworks and 72 framework–guest calculations. Pair-level quality control yielded 68 eligible records, including 63 records forming 21 complete triplets. The expanded model dataset contains 400 records for 141 canonical MOFs, including 128 complete triplets.

## Repository structure

| Directory | Contents |
| --- | --- |
| `data/screening/` | Framework roster, simulation matrix, uptake, exclusions, matched phenotypes, Henry/Widom results, and sampling and electrostatic sensitivity |
| `data/modeling/` | 400-record analysis matrix, 113 conservative family blocks, five-fold assignments, OOF predictions, OOF SHAP, model metrics, and feature definitions |
| `data/figures/` | Source data for Figures 2–6 and Figures S1–S2 |
| `data/modeling/ablation/`, `data/tables/` | Descriptor comparisons, paired intervals and Table S9 |
| `raspa/` | Guest and force-field definitions and input templates for GCMC, Henry/Widom, and Q3 |
| `zeopp/` | Pore characterization protocol and descriptors |
| `structures/` | Exact focused-screening CIFs, selected additional CIFs, and a structure registry |
| `dft/` | Selected adsorption structures, single-point and relaxation inputs, energy references, distances, and Bader charges |
| `scripts/` | Portable analysis, source-data plotting, simulation-input preparation, and integrity checks |
| `environment/` | Software versions and environment definitions |
| `docs/`, `manifests/` | Reading guides, third-party sources, and SHA-256 manifest |

## Main analysis workflow

1. Evaluate pore accessibility with [Zeo++](zeopp/README.md) and screen the 24 frameworks with pure-component GCMC.
2. Compare Henry coefficients and Widom insertion energies with the finite-pressure results.
3. Fit guest-specific ExtraTrees models using [five family-blocked folds](docs/family_blocking.md).
4. Compare grouped descriptor ablations and nested representations on each guest’s full cohort.
5. Compute held-out Tree SHAP values and group shares.
6. Estimate paired losses in the matched 128-MOF cohort.
7. Repeat the matched analysis after the uncertainty screen.
8. Compare adsorption energies, local contacts and Bader charges using the [DFT inputs](dft/README.md).
9. Reproduce the figures and Table S9 using the [reproduction guide](docs/reproduction_guide.md).

## Descriptor-group ablation

The two grouped ablations retain geometry + connectivity (17 features) or chemistry + connectivity (25). The nested series uses the base representation (28), base + generalized metal chemistry (36, primary), and base + generalized metal chemistry + charge statistics (49, sensitivity analysis). All use the same family folds.

For each ablated model, ΔR² loss equals the primary 36-feature R² minus the ablated R². A positive loss indicates poorer prediction after removal. The contrast subtracts geometry-removal loss from chemistry-removal loss. The matched analysis includes 128 MOFs in 102 family blocks. The uncertainty screen excludes a framework if any guest has uptake ≥1 mmol g⁻¹ and absolute uncertainty exceeding 10% of uptake, leaving 117 MOFs in 94 blocks. Intervals use 20,000 paired family-block bootstrap resamples per cohort.

```sh
python scripts/ablation/reproduce_grouped_ablation.py --out reproduced/ablation
```

## Reproducing the machine-learning analysis

Install the [system rendering dependencies](docs/reproduction_guide.md#environment) for the complete check. Use Python 3.10 and install the packages in [python_requirements.txt](environment/python_requirements.txt). Run the validation commands from the repository root. For individual reproduction steps, set `workdir` to a separate output directory.

```sh
python -m pip install -r environment/python_requirements.txt
python scripts/validate_release.py
python scripts/reproduce_and_check.py
```

The reproduction check trains the primary models on the supplied folds and compares all held-out predictions, feature attributions, base values, and group attribution shares against the release. It also verifies the ablation models, paired intervals, Table S9, Figure S2 and local DFT distances. To retain model output, run the individual steps below.

```sh
workdir=$(mktemp -d)
python scripts/prepare_model_data.py --output "$workdir/analysis_matrix.csv"
python scripts/run_family_blocked_models.py --with-shap --output "$workdir/primary"
python scripts/build_shap_summary.py --input "$workdir/primary/oof_shap_values.csv" --output "$workdir/attribution"
```

The primary representation adds generalized metal physicochemical descriptors to the base framework descriptors. Each guest uses an `ExtraTreesRegressor` with `n_estimators=800`, `criterion="poisson"`, `random_state=42`, `max_features=1.0`, `min_samples_leaf=1`, and `bootstrap=False`. Conservative family assignments are read from the supplied table. Within each fold the model sees only training families. Charge-augmented models are a sensitivity analysis and use training-fold medians for charge statistics that are undefined when an element is absent.

```sh
python scripts/run_family_blocked_models.py --representation base --output "$workdir/base"
python scripts/run_family_blocked_models.py --representation charge_augmented --output "$workdir/charge"
```

TreeExplainer calculates tree-path-dependent SHAP values on held-out rows using each fold's fitted model. [TreeExplainer documentation](https://shap.readthedocs.io/en/stable/generated/shap.TreeExplainer.html) Group fractions sum the mean absolute held-out attributions within each group, then divide by the total attribution across features.

## Reproducing figures

See the [figure map](docs/figure_source_map.md) and [commands for all seven plots](docs/reproduction_guide.md#figures-and-table-s9).

For Figure 4c the script sums absolute OOF-SHAP values for geometry, chemistry and connectivity within each held-out MOF, then divides each group sum by the sample total. Each kernel-density curve is scaled independently to unit peak height. Compare horizontal distributions only. Vertical density heights are not compared between groups. The labeled percentages are overall mean-absolute attribution shares, with 69.2% for HCHO chemistry and 74.7% and 76.5% for benzene and toluene geometry, respectively.

## Simulation definitions

[The RASPA guide](raspa/README.md) covers the rigid four-site HCHO model, the six-site TraPPE-UA-derived benzene model, the TraPPE-UA-derived toluene model, and the Q3 aromatic electrostatic definitions. [The Zeo++ guide](zeopp/README.md) gives the probe settings and descriptor fields.

## DFT

The [DFT guide](dft/README.md) identifies the inputs and references for the five framework–guest systems. For DITJOH–benzene, the [lowest-energy configuration](dft/DITJOH/benzene/lowest_energy_configuration/) supplies Figure 5a,b (−0.34093551 eV), while the [Bader-analysis configuration](dft/DITJOH/benzene/bader_analysis_configuration/) supplies Figure 5c,d (−0.33726165 eV). The difference is 0.00367386 eV. See [adsorption energies](dft/summaries/adsorption_energies.csv), [distances](dft/summaries/key_distances.csv), and [net Bader charges](dft/summaries/bader_summary.csv).

## Data availability

Exact calculation CIFs for the focused 24-framework screening panel and selected additional structures are included. The expanded machine-learning cohort is reproduced from the released model-ready descriptor and target table. [Structure sources and CIF coverage](structures/README.md)

The manifest lists every release file and its SHA-256. The manifest's own checksum field is blank because adding its digest would change the file.


## Software

[Software versions](environment/software_versions.txt) and [Conda environment](environment/environment.yml). RASPA, Zeo++, and VASP require separate installations. The release contains no POTCAR files.

## License

Study-generated source code is released under the [MIT License](LICENSE-CODE).

Study-generated tabular data and documentation are released under [CC BY 4.0](LICENSE-DATA).

Third-party structure files retain the terms of their original sources. See [NOTICE](NOTICE) and [third-party sources](docs/THIRD_PARTY_SOURCES.md).

## Citation

Please cite the manuscript and [version 1.1.0 of the reproducibility package on Zenodo](https://doi.org/10.5281/zenodo.25272056). See [CITATION.cff](CITATION.cff).
