# Pore geometry

Zeo++ 0.3 was run in high-accuracy mode with probe radii of 1.20 Å and 1.86 Å. Surface-area and accessible-volume calculations used 100,000 Monte Carlo samples. The model inputs include pore limiting diameter (PLD), largest cavity diameter (LCD), density, accessible surface area (ASA), accessible volume (AV), accessible volume fraction, and channel and pocket descriptors.

The same calculation CIF identity applies to the pore descriptors and the adsorption records where they are paired. Use the checksum and role in the [structure registry](../structures/STRUCTURE_SOURCES.csv). `framework_geometry_descriptors.csv` gives the expanded model descriptors. [Focused descriptors](../data/screening/accessibility_descriptors.csv) give the measurements for the 24-framework panel.

For each CIF, substitute the relevant radius `r` in both probe arguments.

```sh
network -ha -res framework.res structure.cif
network -ha -sa 1.20 1.20 100000 framework_r120.sa structure.cif
network -ha -vol 1.20 1.20 100000 framework_r120.vol structure.cif
network -ha -sa 1.86 1.86 100000 framework_r186.sa structure.cif
network -ha -vol 1.86 1.86 100000 framework_r186.vol structure.cif
```

An isolated pocket denotes geometric space accessible to equilibrium insertion. External transport accessibility requires an externally connected channel.
