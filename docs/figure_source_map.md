# Figure source data

| Figure or panel | Source files | Contents |
| --- | --- | --- |
| 2 | [Figure2_source_data.csv](../data/figures/Figure2_source_data.csv) | 21 QC-complete MOFs with three pure-component uptakes, phenotype and accessibility |
| 3 | [Figure3_source_data.csv](../data/figures/Figure3_source_data.csv) | The same 21 MOFs, HCHO versus mean aromatic uptake, and accessibility |
| 4a | [Figure4_predictions.csv](../data/figures/Figure4_source_data/Figure4_predictions.csv) | 400 held-out observations and predictions from 141 MOFs with plot metrics |
| 4b | [Figure4_nested_metrics.csv](../data/figures/Figure4_source_data/Figure4_nested_metrics.csv), [model_metrics.csv](../data/modeling/model_metrics.csv) | Nested descriptor comparison and complete validation metrics |
| 4c | [Figure4_shap_group_attribution.csv](../data/figures/Figure4_source_data/Figure4_shap_group_attribution.csv) | Primary OOF-SHAP shares by descriptor group |
| 4d | [Figure4_selected_features.csv](../data/figures/Figure4_source_data/Figure4_selected_features.csv), [Figure4_shap_rankings.csv](../data/figures/Figure4_source_data/Figure4_shap_rankings.csv) | Displayed features and complete OOF-SHAP rankings |
| 5a,b | [Figure5_source_data.csv](../data/figures/Figure5_source_data.csv), [adsorption_energies.csv](../dft/summaries/adsorption_energies.csv) | Selected adsorption energies and HCHO–benzene contrasts. DITJOH–benzene uses the best-sampled node-face configuration |
| 5c,d | [Figure5_source_data.csv](../data/figures/Figure5_source_data.csv), [DFT configuration guide](../dft/README.md) | Local distances, DITJOH Bader charges, and the DITJOH–benzene charge-analysis configuration |
| 6 | [Figure6_source_data.csv](../data/figures/Figure6_source_data.csv) | Four model–experiment pairs, original units, conditions, and references |
| S1 | [FigureS1_source_data.csv](../data/figures/FigureS1_source_data.csv) | 128 complete triplets and uptake phenotypes |

Mean aromatic uptake is the average of the benzene and toluene uptakes. In Figures 3 and S1, the dashed line marks mean aromatic uptake equal to five times HCHO uptake. The dotted line marks HCHO uptake equal to five times mean aromatic uptake. These ratios provide a visual reference. Classification uses the following uptake rules, in order, with uptake in mmol g⁻¹.

1. Low uptake if the maximum uptake is less than 0.3.
2. Aromatic-VOC-selective if mean aromatic uptake is at least 1.0 and at least three times HCHO uptake.
3. HCHO-selective if HCHO uptake is at least 0.3 and at least twice mean aromatic uptake.
4. Mixed for the remaining frameworks.

All 128 expanded triplets contain an externally connected 1.86 Å channel. Figure S1 therefore addresses recurrence of preference regimes. The focused-panel accessibility association is evaluated using Figure 3. Figure 6 compares selected material orderings using experiments at their reported conditions.
