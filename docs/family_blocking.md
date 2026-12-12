# Family-blocked evaluation

Frameworks related by structure were assigned to the same conservative family block to reduce structural leakage. The 141 canonical MOFs are assigned to 113 blocks. Each block is held out in exactly one of the five folds, with zero family overlap between training and test. Each guest-specific model uses the same framework-level assignment.

`data/modeling/conservative_family_folds.csv` stores each framework–guest record with its block ID and held-out fold. Join it to the integrated analysis table on `canonical_mof_id` and `VOC`. The uptake columns in the model table use mol kg⁻¹, numerically equivalent to mmol g⁻¹. The published held-out predictions and attributions are supplied alongside the folds.

The feature dictionary lists geometry, chemistry, connectivity, and charge descriptors. `metal_property_reference.csv` provides the element properties used for metal statistics. The charge sensitivity uses two DDEC6-targeted PACMAN implementations, and charge-generation implementation covaries with framework composition.
