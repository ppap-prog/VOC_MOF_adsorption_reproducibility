# Reproduction guide

Run the commands from the repository root in a clean copy. Use a separate output directory to keep the file list in the manifest unchanged.

## Environment

Install the Python dependencies with `python -m pip install -r environment/python_requirements.txt` under Python 3.10. For the complete check, Linux also needs the shared libraries librsvg 2 and Cairo, the Poppler utility pdftoppm, and fontconfig. On Ubuntu these are provided by `librsvg2-2 libcairo2 poppler-utils fontconfig`. The manuscript uses Times New Roman. Make it available to fontconfig and Matplotlib for matching typography. Font substitution can change glyphs and spacing. You can set `FIGURE_FONT_DIR` to a directory containing the installed TrueType fonts for Matplotlib.

## Checks and model outputs

```sh
export PYTHONDONTWRITEBYTECODE=1
python scripts/validate_release.py
python scripts/reproduce_and_check.py
```

The first check verifies file hashes, record counts, family separation, simulation definitions and figure inputs. The second trains the models and checks predictions (absolute tolerance 10⁻¹²), SHAP and base values (10⁻¹⁰), and prediction reconstruction (10⁻⁸). It then repeats the ablation, the 20,000 paired bootstrap draws per cohort and the coordinate calculations. The ablation tables use absolute and relative tolerances of 10⁻⁸. A mismatch stops the check with a nonzero exit status.

To retain the intermediate results, run the following commands. Each analysis writes to a separate subdirectory.

```sh
workdir=$(mktemp -d)
python scripts/prepare_model_data.py --output "$workdir/analysis_matrix.csv"
python scripts/run_family_blocked_models.py --with-shap --output "$workdir/primary"
python scripts/build_shap_summary.py --input "$workdir/primary/oof_shap_values.csv" --output "$workdir/attribution"
python scripts/ablation/reproduce_grouped_ablation.py --out "$workdir/ablation"
```

The optional `--from-reference` argument to the ablation driver uses supplied predictions and recomputes intervals without training. Bootstrap draws sample family blocks with replacement, using the same multiplicities for all representations and guests within each matched cohort. The seed is 20261213. Percentile intervals use the 2.5th and 97.5th percentiles of the 20,000 draws. The estimate uses the unresampled observations.

## Figures and Table S9

```sh
export FIGURE_OUTPUT="$workdir/figures"
for f in 2 3 6 S1; do
    python scripts/plot_figures.py "$f" --output "$FIGURE_OUTPUT/Figure$f.png"
done
python scripts/figures/make_figure4.py
python scripts/figures/make_figure5.py
python scripts/figures/make_figureS2.py
```

Figure S2 and Table S9 read the released ablation files by default. Set `ABLATION_DATA="$workdir/ablation"` in the environment to use the regenerated tables. The seven-column Table S9 files preserve the full numerical scores and present each loss with its interval to three decimals. The complete interval table retains unrounded values for each statistic.

The figure scripts use supplied vector artwork for the unchanged panels of Figures 4 and 5. The scripts draw Figure 4b from the representation scores, compute the Figure 4c distributions from individual SHAP values, and project Figure 5c from optimized atomic coordinates. The remaining panels have matching source tables in the [figure map](figure_source_map.md). Figures 2, 3, 6 and S1 provide standalone data plots.

## Related analyses

The detailed predictions also include a chemistry-only comparison and a sensitivity calculation that excludes individual high-uncertainty records. Neither enters the five-representation panel or the paired matched-cohort intervals. The uncertainty status table lists the records meeting the exclusion criterion. A complete triplet is excluded from the 117-MOF analysis if any of its records meets that criterion.
