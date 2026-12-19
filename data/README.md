# Input data

Input files are not distributed in this repository. The scripts expect them in the layout below.

```
data/
  clump_result/         PLINK .clumped files of every association scan, one directory per cohort
  atlas_frozen/         build files of the atlas as first frozen at 876 loci
  assets/               inputs of the figure and table scripts
    atlas_v7/           build files of the final atlas of 872 loci
    phenotype/          phenotype tables of the seven cohorts, one file per cohort
    pca/                principal components of the GWAS accessions
    revision/           colocalization and fine-mapping results
  upstream/             tables carried over from earlier stages of the project
```

## Main files

| File | Content | Corresponds to |
| --- | --- | --- |
| `assets/QTL_atlas_v3_typed.tsv` | the atlas, one row per locus, with lead SNP, interval, hub and effects | Tables S4 and S9 |
| `assets/atlas_v7/detection_events.tsv` | the 2,121 cohort-level association signals | Table S5 |
| `assets/atlas_v7/layer1_r2_final.tsv`, `layer1_pairs.tsv` | lead-SNP r2 between signals of the same trait | Table S6 |
| `assets/cluster_833.pairs.tsv`, `atlas_v7/cluster_833.qtl.tsv` | lead-SNP r2 between loci of different traits and the resulting hubs | Table S14 |
| `assets/revision/pairs_coloc.tsv`, `revision/ng_checks/` | single-variant and multi-variant colocalization of locus pairs | Table S13 |
| `assets/Figure4_cluster_freq.tsv` | Elite-allele frequency per locus and period, with trajectory cluster | Tables S16 and S17 |
| `assets/period_accessions_231.tsv` | Name, data source, origin and year of release or introduction of the 231 period accessions | Table S16a |
| `assets/sample_table_updates.tsv` | Per-sample SRA runs, names and origins added to or corrected in the cohort sample table | Table S3 |
| `upstream/Table_S21_frequency_without_clusters.xlsx` | frequency tests that do not use the clusters | Table S18 |
| `assets/T1_qtl_haplotype.tsv` | Elite, Mid and Bad genotypes of each lead SNP with substitution effects | Table S9 |
| `assets/donor_core600_samples_876.tsv` | genotype class of each donor panel accession at each locus | Table S11 |
| `assets/phenotype/*_phenotype.txt` | accession phenotypes per environment | source studies in table S1 |
| `assets/phenotype/donor_panel_field_phenotypes.csv` | field phenotypes of the 600 donor panel accessions at Yazhou, Shihezi and Wensu | Table S12 |
| `assets/china_provinces.geojson` | province outlines for the trial-site map | |

Two tables are read from the analysis directories and are also inputs: `analysis/10_phenotype_inventory/environments.tsv`,
the 523 phenotypes analyzed by GWAS, and the identity tables in `analysis/13_donor_panel_identity/`.

## Access

Raw sequencing reads of the seven cohorts are available in the NCBI Sequence Read Archive under the BioProject
accessions listed in table S1. Phenotypes of each cohort come from its source study. The atlas and the
tables derived from it are provided as tables S1 to S22, and the values plotted in every figure panel are
provided as data S1 of the manuscript.

Genotype files of the cohorts and of the donor panel are read from a compute server by the scripts in
`analysis/15_merging_threshold_scan`, `analysis/16_joint_pca` and `analysis/17_supplementary_analyses`. Their
locations are written as `/path/to/...` in those scripts.
