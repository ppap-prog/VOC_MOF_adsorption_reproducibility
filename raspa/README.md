# RASPA definitions and inputs

The baseline definitions represent rigid HCHO with four sites, benzene with six TraPPE-UA-derived united-atom sites, and toluene with a TraPPE-UA-derived alkylbenzene model. The baseline aromatics are neutral at all sites. HCHO uses its tabulated site charges. The force-field tables include framework and adsorbate entries with shifted Lennard–Jones interactions, no tail correction, and Lorentz–Berthelot mixing.

## Focused screening

The 24 framework supercells are specified in [framework_supercell_repetitions.csv](screening_inputs/framework_supercell_repetitions.csv). GCMC was conducted at 298 K and 100 Pa in rigid frameworks, with a 12.8 Å van der Waals cutoff, 12.0 Å charge–charge cutoff, and Ewald precision of 10⁻⁶. The production inputs relied on the verified RASPA 2.0.50 electrostatic defaults. The explicit reproduction templates state the same settings directly for GCMC and Henry/Widom. In each baseline directory, `simulation.input.template` follows the executed input style and `simulation.explicit.input.template` specifies the verified settings. The initial calculations used 10,000 initialization and 10,000 production cycles. Selected cases used 50,000 initialization and 50,000 production cycles. The result tables record which cycle counts apply.

```sh
python scripts/prepare_raspa_input.py CIZMIJ benzene --output reproduced/cizmij_benzene
```

This command writes a local input, force-field definitions, and the verified CIF. It defaults to the explicit reproduction template. Pass `--electrostatics executed-style` to reproduce the original keyword conventions. Install RASPA 2.0.50 separately and run its simulation executable from the prepared directory. If your installation resolves named definitions from its shared directory, place the two force-field definition files under `share/raspa/forcefield/VOC_MOF_ForceField/`, the molecular definitions under `share/raspa/molecules/VOCDefinitions/`, and keep the CIF beside `simulation.input`. Use `--protocol screening-eligible` for the cycles used in the eligible result and `--cif` to supply a matching local CIF. Independent-seed comparisons are provided in the screening data directory.

## Henry/Widom

The template uses 298 K, `WidomProbability 1.0`, zero initial molecules, and zero initialization cycles. It omits an external-pressure setting. Production uses 10,000 cycles or 50,000 for selected cases, as indicated in the published output table. The Henry coefficient measures infinite-dilution affinity. In the [Henry/GCMC concordance table](../data/screening/henry_gcmc_concordance.csv), ratios are listed for frameworks where the Henry estimates support quantitative comparison. The ensemble insertion energy is the framework–guest Widom energy, distinct from an isosteric heat of adsorption.

```sh
python scripts/prepare_raspa_input.py CIZMIJ benzene --protocol henry-widom --output reproduced/cizmij_benzene_henry
```

## Q3 electrostatic sensitivity

The supplied Q3 definitions preserve the baseline united-atom sites and add three massless, charge-only sites. The two outer sites are placed at (0, 0, ±0.785000) Å and have −1.21 e each. The +2.42 e site is at (0, 0, 0) Å for benzene and (0.009600, 0, 0) Å for toluene. The net auxiliary charge is zero for each guest. The `none` Lennard–Jones interaction type gives zero Lennard–Jones interaction for these sites. The Q3 force field and definitions are kept together.

```sh
python scripts/prepare_raspa_input.py CIZMIJ benzene --protocol q3-gcmc --output reproduced/cizmij_benzene_q3
python scripts/prepare_raspa_input.py CIZMIJ benzene --protocol q3-henry --output reproduced/cizmij_benzene_q3_henry
```

Q3 GCMC specifies the Ewald settings explicitly. Q3 Henry/Widom uses the equivalent RASPA 2.0.50 defaults. The published sensitivity data cover eight MOFs and six extended Henry calculations. The nominal HCHO-versus-aromatic preference direction was retained in seven of eight MOFs. TOZHAR showed a reversal.
