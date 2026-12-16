# Figure source data

| Figure or panel | Source files | Contents |
| --- | --- | --- |
| 2 | [Figure2_source_data.csv](../data/figures/Figure2_source_data.csv) | 21 QC-complete MOFs with three pure-component uptakes, phenotype and accessibility |
| 3 | [Figure3_source_data.csv](../data/figures/Figure3_source_data.csv) | The same 21 MOFs, HCHO versus mean aromatic uptake, and accessibility |
| 4a | [Predictions and observations](../data/figures/Figure4/Figure4a_oof_predictions.csv) | Marginal distributions and 400 held-out comparisons |
| 4b | [Representation scores](../data/figures/Figure4/Figure4b_descriptor_representation_metrics.csv) | Two grouped ablations and three nested feature sets |
| 4c | [Individual shares](../data/figures/Figure4/Figure4c_sample_level_shap_group_shares.csv), [global fractions](../data/figures/Figure4/Figure4c_global_shap_group_shares.csv) | Distributions across MOFs and group means normalized by total mean absolute SHAP |
| 4d | [Displayed descriptors](../data/figures/Figure4/Figure4d_top_descriptor_attribution.csv), [rankings](../data/figures/Figure4/Figure4d_descriptor_rankings.csv) | Mean absolute contribution per feature |
| 5a,b | [Figure5_source_data.csv](../data/figures/Figure5_source_data.csv), [adsorption_energies.csv](../dft/summaries/adsorption_energies.csv) | Selected adsorption energies and HCHO–benzene contrasts. DITJOH–benzene uses the lowest-energy configuration |
| 5c | [Optimized structures](../data/figures/Figure5/Figure5_local_environment_sources.csv), [distances](../data/figures/Figure5/Figure5_local_distances.csv) | DITJOH–benzene uses the Bader-analysis configuration. Guest atoms unwrapped about the first ring carbon or carbonyl oxygen, then minimum-image contacts measured from the ring centroid or oxygen |
| 5d | [Figure5_source_data.csv](../data/figures/Figure5_source_data.csv), [DFT configuration guide](../dft/README.md) | Local distances, DITJOH Bader charges, and the DITJOH–benzene Bader-analysis configuration |
| 6 | [Figure6_source_data.csv](../data/figures/Figure6_source_data.csv) | Four model–experiment pairs, original units, conditions, and references |
| S1 | [FigureS1_source_data.csv](../data/figures/FigureS1_source_data.csv) | 128 complete triplets and uptake phenotypes |
| S2a,b | [Matched](../data/figures/FigureS2/FigureS2_matched_128.csv), [uncertainty screen](../data/figures/FigureS2/FigureS2_uncertainty_screen_117.csv) | Paired family-block losses with 95% intervals |
| Table S9 | [Parts A, B and C](../data/tables/) | Five representations, matched comparison and uncertainty screen |

Mean aromatic uptake is the average of the benzene and toluene uptakes. In Figures 3 and S1, the dashed line marks mean aromatic uptake equal to five times HCHO uptake. The dotted line marks HCHO uptake equal to five times mean aromatic uptake. These ratios provide a visual reference. Classification uses the following uptake rules, in order, with uptake in mmol g⁻¹.

1. Low uptake if the maximum uptake is less than 0.3.
2. Aromatic-VOC-selective if mean aromatic uptake is at least 1.0 and at least three times HCHO uptake.
3. HCHO-selective if HCHO uptake is at least 0.3 and at least twice mean aromatic uptake.
4. Mixed for the remaining frameworks.

All 128 expanded triplets contain an externally connected 1.86 Å channel. Figure S1 therefore addresses recurrence of preference regimes. The focused-panel accessibility association is evaluated using Figure 3. Figure 6 compares selected material orderings using experiments at their reported conditions.
