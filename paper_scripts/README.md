# Paper figures and tables

Scripts that make the simulation and data-application figures and tables of Lim et al. (*Evolution*, accepted):
"Unifying differentiation statistics at multiallelic loci: FST, G'ST, and D maximize under the same allele frequency configurations".

This folder is part of the repository (and of its Zenodo archive) but not of the installed R package.

## How to run

The scripts aren't included in the installed package. Download the repository from [GitHub](https://github.com/nalcala/PopGenBounds) (Code > Download ZIP) and open `PopGenBounds.Rproj` in RStudio. Install PopGenBounds, plus `ggplot2`, `patchwork`, `writexl`, `dplyr`, `tidyr` and `ggpointdensity`. Then, from the root folder of the repository:

```r
source("paper_scripts/fig7_toad.R")
```

Figures and tables are written to `paper_scripts/output/`.

## Which script makes which output

| Output | Script | Needs the saved results |
|---|---|---|
| Figure 3 | `fig3_areas.R` | no |
| Figure 4, table of K and SNV counts | `fig4_loci_counts.R` (prints it; the figure was drawn in BioRender) | no |
| Figure 5 | `fig5_figS1_figS2_simulations.R` | simulations |
| Figure 6 | `fig6_simulation_means.R` | simulations |
| Figure 7 | `fig7_toad.R` | no |
| Figure 8 | `fig8_organoids_means.R` | no |
| Figures S1 and S2 | `fig5_figS1_figS2_simulations.R` | simulations |
| Figure S3 | `figS3_toad_caterpillar.R` | toad |
| Figure S4 | `figS4_organoids_bounds.R` | no |
| Figure S5 | `figS5_organoids_caterpillar.R` | organoids |
| Table S1 | `tableS1_toad.R` | toad |
| Table S2 | `tableS2_organoids.R` | organoids |

The bootstrap results (B = 1000, `set.seed(2021)`) are saved in `results/`, so these scripts run in seconds. To recompute them (several minutes each):

- `toad_bootstrap.R` writes `results/toad_bootstrap_B1000.rds`.
- `organoids_bootstrap.R` writes `results/organoids_bootstrap_B1000.rds`.

`helpers.R` holds the setup shared by all scripts; `helpers_organoids.R` adds the per-locus organoid statistics used by Figs. 4, 8 and S4; `helpers_simulations.R` adds the simulation means used by Figs. 5, 6, S1 and S2.

`toad_diagnostics.R` prints descriptive checks on the toad data: individuals per population, and per locus the number of alleles, global M and the number of monomorphic populations and of pairs with M = 1 (excluded from the pairwise analyses).

`organoids_diagnostics.R` prints data checks on the loci kept by `ccf_prepare()` (duplicated mutations, missing values, maximum CCF) and the sequencing depth per experiment and sample, which sets the width of the bootstrap intervals.

`plot_2d_freq.R` isn't used for the paper. It plots the subclonal fractions of one organoid experiment, coloured by DPClust cluster, to inspect the clustering.

## Simulations

`results/simulation_results.csv` has one row per replicate: K, 4Nmu, 4Nm, HS, HT, FST, GpST (G'ST), D and M (1,000 replicates per combination, 100 sequences per subpopulation).

- `simulations.R` runs the simulations with MS (package `phyclust`). It is slow, and writes to `output/simulations/`, not to `results/`.
- `simulations_K40.R` runs only the two largest combinations (K = 40, 4Nmu = 10, 4Nm = 0.1 and 1), in parallel and with seeds (about 1 hour). The saved rows for these two combinations come from this script.
- `simulation_functions.R` holds the functions used by both.
- `simulations.R` sets no random seed, so a rerun doesn't give exactly the saved values of the other combinations.

## Data

- Toad microsatellites: `toad_genotypes` (Pröhl et al. 2021, doi:10.1007/s10592-021-01350-5).
- Organoid subclonal fractions: `organoids_ccf_data` (Dayton et al. 2023, doi:10.1016/j.ccell.2023.11.007; Alcala et al. 2024, doi:10.1093/gigascience/giae008).

See `data-raw/DATASET.R` for how they were built.
