# Deciphering VOC adsorption in metal–organic frameworks

## Overview

This repository contains source data, simulation definitions, machine-learning workflows, and selected DFT inputs supporting the manuscript by Pengyu Zhang, Weijun Deng, and Jing Hu.

## Study scope

The study compares pure-component formaldehyde (HCHO), benzene, and toluene adsorption at 298 K and 100 Pa. The focused panel contains 24 frameworks and 72 framework–guest calculations. Pair-level quality control yielded 68 eligible records, including 63 records forming 21 complete triplets. The expanded model dataset contains 400 records for 141 canonical MOFs, including 128 complete triplets.

## Repository structure

| Directory | Contents |
| --- | --- |
| `data/screening/` | Framework roster, simulation matrix, uptake, exclusions, matched phenotypes, Henry/Widom results, and sampling and electrostatic sensitivity |
| `data/modeling/` | 400-record analysis matrix, 113 conservative family blocks, five-fold assignments, OOF predictions, OOF SHAP, model metrics, and feature definitions |
| `data/figures/` | Source data for Figures 2–6 and Figure S1 |
| `raspa/` | Guest and force-field definitions and input templates for GCMC, Henry/Widom, and Q3 |
| `zeopp/` | Pore characterization protocol and descriptors |
| `structures/` | Exact focused-screening CIFs, selected additional CIFs, and a structure registry |
| `dft/` | Selected adsorption structures, single-point and relaxation inputs, energy references, distances, and Bader charges |
| `scripts/` | Portable analysis, source-data plotting, simulation-input preparation, and integrity checks |
| `environment/` | Software versions and environment definitions |
| `docs/`, `manifests/` | Reading guides, third-party sources, and SHA-256 manifest |

## Main analysis workflow

1. Characterize framework pore geometry using [Zeo++](zeopp/README.md).
2. Prepare pure-component screening calculations with the [guest definitions and templates](raspa/README.md).
3. Obtain infinite-dilution affinity using [Henry/Widom insertion calculations](raspa/README.md#henrywidom).
4. Assemble the expanded 400-record modeling dataset from the supplied targets and descriptors.
5. Run guest-specific [family-blocked validation](docs/family_blocking.md).
6. Compute held-out Tree SHAP values and summarize descriptor-group attribution.
7. Compare selected local adsorption configurations using the [DFT inputs and energy references](dft/README.md).
8. Generate data panels using the [figure source tables](docs/figure_source_map.md).

## Reproducing the machine-learning analysis

Use Python 3.10 and install the packages in [python_requirements.txt](environment/python_requirements.txt). Run the validation commands from the repository root. For individual reproduction steps, set `workdir` to a separate output directory.

```sh
python -m pip install -r environment/python_requirements.txt
python scripts/validate_release.py
python scripts/reproduce_and_check.py
```

The reproduction check refits the primary models on the supplied folds and compares all held-out predictions, feature attributions, base values, and group attribution shares against the release. To retain the output tables, run the individual steps:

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

Use `python scripts/plot_figures.py FIGURE --output PATH` with `2`, `3`, `4`, `5`, `6`, or `S1`. For example:

```sh
python scripts/plot_figures.py 4 --output "$workdir/Figure4.pdf"
python scripts/plot_figures.py S1 --output "$workdir/FigureS1.pdf"
```

The plotting script draws standalone views of the released source values. Figure 5 local geometries are supplied as structures and contact tables. The plot layouts are designed for reuse outside the manuscript. [Per-panel source map](docs/figure_source_map.md)

## Simulation definitions

[The RASPA guide](raspa/README.md) covers the rigid four-site HCHO model, the six-site TraPPE-UA-derived benzene model, the TraPPE-UA-derived toluene model, and the Q3 aromatic electrostatic definitions. [The Zeo++ guide](zeopp/README.md) gives the probe settings and descriptor fields.

## DFT

The [DFT guide](dft/README.md) identifies the inputs and references for the five framework–guest systems. The two DITJOH–benzene structures are supplied separately, with their roles and energies documented. See [adsorption energies](dft/summaries/adsorption_energies.csv), [distances](dft/summaries/key_distances.csv), and [net Bader charges](dft/summaries/bader_summary.csv).

## Data availability

Exact calculation CIFs for the focused 24-framework screening panel and selected additional structures are included. The expanded machine-learning cohort is reproduced from the released model-ready descriptor and target table. [Structure sources and CIF coverage](structures/README.md)

The manifest lists every release file and its SHA-256. The manifest's own checksum field is blank because adding its digest would change the file.


## Software

[Software versions](environment/software_versions.txt) and [Conda environment](environment/environment.yml). RASPA, Zeo++, and VASP require separate installations. The release contains no POTCAR files.

## License

Study-generated source code is released under the [MIT License](LICENSE-CODE).

Study-generated tabular data and documentation are released under [CC BY 4.0](LICENSE-DATA).

Third-party structure files retain the terms of their original sources. See [NOTICE](NOTICE) and [third-party sources](docs/THIRD_PARTY_SOURCES.md).

## Archived release

Version 1.0.0 of this reproducibility package is archived on Zenodo. [https://doi.org/10.5281/zenodo.25127345](https://doi.org/10.5281/zenodo.25127345)

[GitHub release v1.0.0](https://github.com/ppap-prog/VOC_MOF_adsorption_reproducibility/releases/tag/v1.0.0)

## Citation

Please cite the manuscript and the archived reproducibility package. [Citation metadata](CITATION.cff) and [paper reference](docs/paper_reference.md)
