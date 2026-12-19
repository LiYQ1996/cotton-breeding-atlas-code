# Cotton breeding atlas: analysis and figure code

Scripts used to analyze the LD-merged atlas of 872 cotton association loci, to run the statistical tests reported in the
manuscript, and to generate its figures, source data and supplementary tables. CottonBreeders is not part of this
archive: Fig. 5 and tables S20 to S22 are not produced here.

The repository holds code only. Input data are described in [`data/README.md`](data/README.md).

## Scope

The scripts start from the association results of the seven cohorts and from the frozen atlas. Genome-wide
association scans, clumping, the LD-based merging that froze the atlas, colocalization and fine mapping, and the
permutation tests of allele frequencies were run upstream, and their outputs enter here as inputs.

## Layout

```
figures/              one script per supplementary figure and for main figures 1 to 4
tables/               scripts that write tables S1 to S19
atlas_construction/   parsing of PLINK clump files and same-trait merging of detection events
analysis/             statistical analyses whose outputs are read by the figure and table scripts
data/                 input data (not distributed here; see data/README.md)
output/               created at run time: figures/, source_data/, tables/
```

Paths are resolved from the location of each script, so scripts can be started from any directory.

## Figures

| Item | Script | Analyses read |
| --- | --- | --- |
| Fig. 1 | `figures/Figure1.py` | `02_merge_rule_comparison`, `03_cross_cohort_support`, `05_single_cohort_coverage` |
| Fig. 2 | `figures/Figure2.py` | `17_supplementary_analyses/validation_lmm` |
| Fig. 3 | `figures/Figure3.py` | `11_hub_direction`, colocalization tables |
| Fig. 4 | `figures/Figure4.py` | `11_hub_direction`, `17_supplementary_analyses/lint_index_correction/trajectories.py` |
| Fig. S1 | `figures/FigS1.py` | `10_phenotype_inventory` (input table) |
| Fig. S2 | `figures/FigS2.py` | `15_merging_threshold_scan` |
| Fig. S3 | `figures/FigS3.py` | `03_cross_cohort_support` |
| Fig. S4 | `figures/FigS4.py` | `16_joint_pca` |
| Fig. S5 | `figures/FigS5.py` | `11_hub_direction`, colocalization tables |
| Fig. S6 | `figures/FigS6.py` | `11_hub_direction` |
| Fig. S7 | `figures/FigS7.py` | `06_intermediate_optimum_sensitivity`, `11_hub_direction` |
| Fig. S8 | `figures/FigS8.py` | `08_trajectory_cluster_stability` |
| Fig. S9 | `figures/FigS9.py` | `11_hub_direction`, frequency tests without clusters |

Each figure script writes SVG, PDF, TIFF and PNG files to `output/figures/` and one CSV file per panel to
`output/source_data/`. Figures are 183 mm wide. Script numbers follow the order of first citation in the manuscript.

## Supplementary tables

Three scripts are run in order.

1. `tables/make_supplementary_tables.py` writes `output/tables/Supplementary_Tables_S1-S19.xlsx`, with fiber quality
   validated at Yazhou and Shihezi (`analysis/17_supplementary_analyses/validation_lmm/two_sites`).
2. `tables/add_wensu_fiber_environments.py` adds the Wensu 2025 fiber quality environments to tables S12a to S12d.
   It first reproduces the existing raw-mean columns from the phenotype table (`tables/raw_validation.py`) and
   writes a cell-level change log.
3. `tables/journal_style.py` renames sheets and cross-references and writes `output/tables/Tables_S1_to_S19.xlsx`.

| Tables | Content | Analyses read |
| --- | --- | --- |
| 1-3 | cohorts, phenotypes and accessions | |
| 4-7 | the atlas, detection events and merging | `17_supplementary_analyses/lint_index_correction`, `03_cross_cohort_support` |
| 8 | loci detected in more than one cohort or field environment | `03_cross_cohort_support` |
| 9-10 | lead-SNP genotypes, effects and favorable directions | |
| 11 | donor panel accessions and their genotypes at the atlas loci | `13_donor_panel_identity` (input tables) |
| 12 | field validation in the donor panel | `17_supplementary_analyses/validation_lmm`, `tables/raw_validation.py` |
| 13-15 | colocalization, hub members, genetic coupling and phenotypic correlation | `11_hub_direction` |
| 16-18 | breeding periods, trajectory clusters, allele frequencies and frequency tests | `17_supplementary_analyses/lint_index_correction/trajectories.py`, upstream frequency tests |
| 19 | focal-trait tests, with the lint and seed components of lint percentage | `11_hub_direction`, `17_supplementary_analyses/reservoir_periods`, `17_supplementary_analyses/lp_decomp` |

## Analyses

| Directory | Question |
| --- | --- |
| `01_window_vs_ld_merging` | fixed physical windows against measured linkage for cross-trait co-localization |
| `02_merge_rule_comparison` | physical-overlap merging against LD merging on the same detection events |
| `03_cross_cohort_support` | support of each locus across cohorts and field environments |
| `04_subgenome_distribution` | distribution of loci between the At and Dt subgenomes |
| `05_single_cohort_coverage` | share of the atlas seen by one, two or three cohorts |
| `06_intermediate_optimum_sensitivity` | sensitivity to the six traits with an intermediate optimum |
| `08_trajectory_cluster_stability` | choice of k and stability of the trajectory clusters |
| `11_hub_direction` | synergistic and antagonistic hubs under the Elite-allele rule |
| `12_maturity_micronaire` | relation of fiber maturity to micronaire within environments |
| `15_merging_threshold_scan` | number and resolution of loci across merging thresholds |
| `16_joint_pca` | joint PCA of the GWAS cohorts and the donor panel |
| `17_supplementary_analyses` | mixed-model field validation, lint percentage decomposition, reservoir tests, and the lint index correction of cohort HZG486 |

## Requirements

Python 3.13 with the packages in `requirements.txt`. The versions listed there are those used for the figures and
tables of the manuscript.

```bash
pip install -r requirements.txt
```

The shell scripts and the scripts that read genotypes call PLINK 1.9, PLINK 2, EMMAX, bcftools and tabix.
They were run on a Linux server next to the genotype files; their data locations are written as `/path/to/...` and
must be set before use.

## Running

```bash
python figures/Figure1.py
```

```bash
python tables/make_supplementary_tables.py
python tables/add_wensu_fiber_environments.py
python tables/journal_style.py
```

Figure and table scripts read the analysis outputs listed above, so the analyses come first when starting from the
raw inputs.

## Notes on names in the code

**Trajectory clusters.** The six clusters keep the names of an earlier draft as internal keys, because the upstream
frequency tables are keyed by them. Every figure and table shows the names used in the manuscript through the
`CLUSTER_DISPLAY` mapping in `figures/Figure4.py`, `figures/FigS7.py`, `figures/FigS8.py`,
`figures/FigS9.py` and `tables/make_supplementary_tables.py`.

| Internal key | Name in the manuscript |
| --- | --- |
| Inherent backbone | Persistently high |
| Post-selection fixed | Founder-enriched |
| On-selecting | Steadily rising |
| Inherent antagonistic | Gradually declining |
| Temporarily forgotten | Persistently rare |
| Unintentionally given-up | Founder-depleted |

The reservoir comprises the last three clusters.

**Breeding periods.** `G1` to `G4` are the Ancestral, Founder, Improvement and Modern periods.

**Atlas versions.** The atlas was first frozen at 876 association loci. Correcting two lint index phenotypes of cohort HZG486
(`analysis/17_supplementary_analyses/lint_index_correction`) gave the final atlas of 872 loci and 2,121 detection
events. File names and comments that contain `876`, `v3`, `v6` or `v7` refer to these build stages, and `R2` to `R5`
in comments refer to the second to fifth Results sections.

**Loci.** `QTL` in file names, column names and comments denotes an association locus of the atlas.

**Cohort keys.** The seven cohorts are DXM1688, FL258, HZG486, MAGIC920, MZY419, MZY1081 and ZXL267. Input files use
several spellings of these names, which the scripts map to the names above.

## Data availability

Raw sequencing reads of the seven cohorts are available in the NCBI Sequence Read Archive under the BioProject
accessions listed in table S1. The atlas and
all derived tables are provided as tables S1 to S22 and as Source Data with the manuscript.
