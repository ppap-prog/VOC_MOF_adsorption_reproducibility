# Local adsorption calculations

The directories contain the initial geometry for the selected guest relaxation, the relaxed geometry used in the final energy evaluation, and the final single-point settings. The `relaxation/` subdirectory holds settings that differ from the final single point. `references/` contains the method-matched framework and gas single-point inputs. Use the PBE PAW potentials Zr_sv, C, H, and O for DITJOH, and Cu, C, H, N, and O for EBIZUN.

The reported adsorption energy is `Eads = E(MOF+VOC) − E(MOF) − E(VOC)`. Values refer to selected sampled fixed-host configurations. `summaries/adsorption_energies.csv` lists the complex, framework, and gas energies entering each subtraction. `summaries/key_distances.csv` gives the contacts from the local panels. The charge summary covers the two DITJOH configurations.

## DITJOH–benzene

| Directory | Role | Adsorption energy |
| --- | --- | --- |
| `DITJOH/benzene/lowest_energy_configuration/` | DITJOH–benzene lowest-energy configuration for Figure 5a,b and the energy comparison | −0.34093551 eV |
| `DITJOH/benzene/bader_analysis_configuration/` | Bader-analysis configuration for the local geometry and Bader comparison in Figure 5c,d | −0.33726165 eV |

The energy difference is 0.00367386 eV. The DITJOH–toluene energy uses its corresponding static framework reference in `references/DITJOH_toluene_framework/`.

Figure 5c uses the optimized coordinates in `POSCAR_final`. The selective-dynamics flags in `POSCAR_initial` identify the guest atoms. See `data/figures/Figure5/Figure5_local_environment_sources.csv` for the exact file hashes.
