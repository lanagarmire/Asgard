# Reproduce the breast cancer cluster rankings

The two quick checks in the [main README](../../README.md#test-cluster-specific-scoring-with-docker) run entirely inside Docker. The first exercises the installed R function. The second checks the saved outputs of the full run. For the actual C8 result, mebendazole reversed 990 of 1,667 measured genes and colchicine reversed 986. Their input FDRs were equal, so those four genes explain the difference in score.

## Full calculation

Use a compute node with enough memory for the LINCS matrices. The validated run used a 128 GB allocation for reference preparation. The full calculation uses the following public inputs:

- The normalized breast tutorial Seurat object, with an RNA data layer and the original 41,695 cell names. To build it, extract the [GSE123926](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123926) and [GSE113197](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113197) RAW archives under `inputs/GSE123926/` and `inputs/GSE113197/`. Keep the original compressed matrix, barcode, gene and expression filenames. Save [Normal_celltype.txt](https://raw.githubusercontent.com/lanagarmire/Single-cell-drug-repositioning/fffff19fa77d45c2a65d04b7b17409d2f77c1e75/Drug/Normal_celltype.txt) as `inputs/Normal_celltype.txt`.
- The two **decompressed** LINCS level-5 matrices. Use the March 2017 118,050-signature file from [GSE70138](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70138) and the 473,647-signature MODZ file from [GSE92742](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742).
- A `metadata/` folder containing these compressed GEO supplements: `GSE70138_Broad_LINCS_cell_info_2017-04-28.txt.gz`, `GSE70138_Broad_LINCS_gene_info_2017-03-06.txt.gz`, `GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz` and `GSE92742_Broad_LINCS_sig_info.txt.gz`.

In the following Bash example, set `DATA` to your absolute input directory. It should contain `inputs/`, `metadata/` and the two matrices with the filenames shown below. The account running the container needs write access to this directory. Run the preparation command once, or supply the matching existing checkpoint as `output/integrated.rds`.

```bash
DATA=/absolute/path/to/breast-tutorial
docker run --rm -v "$DATA:/data" -w /home/rstudio/Asgard --entrypoint Rscript asgard:sai \
  examples/paper-eight/prepare-expression.R /data

docker run --rm -v "$DATA:/data" -w /home/rstudio/Asgard --entrypoint bash asgard:sai \
  examples/paper-eight/reproduce.sh \
  /data/output/integrated.rds /data/metadata \
  /data/Level5_COMPZ_n118050x12328_2017-03-06.gctx \
  /data/Level5_COMPZ.MODZ_n473647x12328.gctx /data/paper-eight-run C8
```

Use a new output directory on each full run. The script restores the published cell membership from `assignments.csv.gz`, fits limma within each cluster, rebuilds the breast LINCS reference and drug tests, then invokes the branch's cluster selector. C8 produces a CSV of 995 drugs. Omitting the cluster argument scores all eight groups. For a different selection after the full run, reuse the prepared cache:

```bash
docker run --rm -v "$DATA:/data" -w /home/rstudio/Asgard --entrypoint Rscript asgard:sai \
  examples/score_breast_clusters.R /data/paper-eight-run/output/degs.rds \
  /data/paper-eight-run/output/metadata.rds \
  /data/Level5_COMPZ_n118050x12328_2017-03-06.gctx \
  /data/Level5_COMPZ.MODZ_n473647x12328.gctx /data/paper-eight-run/output C1
```

## Reference results

- [Complete FDA-panel rankings](expected/eight-cluster-drug-metrics.csv) contain 995 drugs per cluster. The scorer uses the input FDR across compound IDs. The returned FDR adjusts the raw p-values across distinct drug names within a cluster.
- [Figure 3A comparison](expected/figure-3A-comparison.csv) reports the published p-value ranking and independent runs. The release-compatible calculation matches all eight AUCs and all 90,984 published compound p-values within relative tolerance of one part per million.
- [Matched-name comparison](expected/new-score-matched-drug-AUC.csv) evaluates the new therapeutic score and the p-value ranking on the same eligible drug names. In C8, the AUCs are 0.7742 and 0.8344 respectively. C8 contains 15 tumor cells and 736 normal cells.

For historical reproduction, the reference builder preserves the released numeric row indexing and `release-ks.R` uses the historical one-sided asymptotic KS p-value. Matching by gene ID instead yielded a mean Figure 3A AUC of 0.80520. In the historical lookup, 5,044 of 12,328 gene positions were missing. This distinction matters when interpreting biological predictions. The [paper](https://doi.org/10.1038/s41467-023-36637-3) and [authors' evaluation script](https://github.com/lanagarmire/Single-cell-drug-repositioning/blob/fffff19fa77d45c2a65d04b7b17409d2f77c1e75/ROC/ROC_BreastCancer.R) describe the reference benchmark.

## Cluster annotations

The bundled list uses the published C1–C8 memberships in `assignments.csv.gz`. To recover each normal-cell label, join the `cell` column for Normal1–Normal3 to the row names in the [authors' normal breast annotations](https://github.com/lanagarmire/Single-cell-drug-repositioning/blob/fffff19fa77d45c2a65d04b7b17409d2f77c1e75/Drug/Normal_celltype.txt). Count labels within each cluster. The [annotation table](cluster-annotations.csv) records the largest group and its count. The CLI divides that count by all normal cells in the cluster. A leading group can be a minority: C1 contains 2,063 luminal L1.1 cells (37.5%) and 1,990 luminal L2 cells (36.1%) among its 5,505 normal cells.

The tumor column describes the two [breast tumor models](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123926) separately from the healthy tissue. All eight groups contain epithelial tumor-model cells. State descriptions use detection of at least one raw count in the model cells assigned to each cluster:

| Cluster | Tumor marker observations |
| --- | --- |
| C3 | HSPA5 in 1,883/2,679 cells and TRIB3 in 1,376/2,679 support a stress-associated signal. |
| C4 | ACTA2 in 412/499 cells and TAGLN in 429/499 support a contractile signal, mainly in one tumor model. |
| C7 | IFI6 in 1,152/1,240 cells and ISG15 in 940/1,240 support an interferon-response signal. |

The other groups retain the broad epithelial description. C8 contains only 15 tumor cells. The reference labels and marker observations are specific to this breast study. For custom data the CLI reports the user's own annotations.
