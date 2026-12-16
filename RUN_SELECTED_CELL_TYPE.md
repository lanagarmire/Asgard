# Rank drugs for a cell group you choose

ASGARD compares tumor cells and normal cells in a group, then ranks drugs by how strongly their gene patterns reverse the changes seen in that group. The public breast tutorial uses group labels such as `C1`. A dataset with cell type annotations can use names such as `Basal epithelial` when the cell metadata, differential-expression results, and drug-test results all use those names.

## On the prepared Cheaha breast tutorial

Use a Cheaha compute shell with access to the completed tutorial. The short launcher in this run directory already knows the container and input paths.

**1. Open the run directory.** This path uses the account that prepared the run.

```bash
cd /data/user/srenduch/projects/Asgard/tutorial/fang-rerun-sE1lpe/paper-eight
```

**2. See which groups you can choose.**

```bash
bash choose-cluster.sh --list
```

This release-compatible run lists all eight published groups, C1 through C8.

**3. Run the group you want.** Replace `C8` with your choice.

```bash
bash choose-cluster.sh C8
```

**4. Open your results.** The line beginning with `Ranked drugs` prints the full path to `cluster_drug_scores.csv`. Each request gets its own `fresh-release/selection-...` folder. Open the CSV in Excel, or use `head` followed by the printed file path in the shell. The columns give the chosen group, drug name, therapeutic score, p-value, and FDR (the p-value adjusted for testing many drugs). The highest scores come first. Equal scores share the same standing.

## In RStudio

Run the breast tutorial through the drug-testing step, using the ASGARD version on the `sai` branch. The following code uses the tutorial's existing objects and LINCS file paths. A menu opens so you can choose one eligible group.

```r
cell_metadata <- SC.integrated@meta.data
cell_metadata$cluster <- cell_metadata$celltype
case_counts <- table(as.character(cell_metadata$cluster[cell_metadata$sample %in% Case]))
choices <- Reduce(intersect, list(names(case_counts[case_counts > 3]),
                                  names(Gene.list), names(Drug.ident.res)))
if (!length(choices)) stop("No eligible groups in these inputs.")
choice <- utils::select.list(choices, title = "Choose one cell type or cluster")
if (!nzchar(choice)) stop("Selection cancelled.")

scores <- Asgard::DrugScore(
    cell_metadata, cluster_degs = Gene.list, cluster_drugs = Drug.ident.res,
    tissue = "breast", gse70138_gctx_path = gse70138_gctx_path,
    gse92742_gctx_path = gse92742_gctx_path, case = Case,
    clusters = choice, by_cluster = TRUE
)
head(scores)
result_file <- tempfile("selected-drugs-", tmpdir = getwd(), fileext = ".csv")
write.csv(scores, result_file, row.names = FALSE)
print(result_file)
```

`clusters = choice` selects the group. `by_cluster = TRUE` returns its own ranking. The tutorial compares tumor and normal cells assigned to that group during differential-expression analysis. Group numbers are specific to each analysis. Confirm the labels before comparing different runs.

## From another checkout

Open the root of the fork on branch `sai`. Run the following inside the ASGARD environment, with the updated checkout and input files accessible. Set the five shell variables to your own paths. Use the completed drug-hit cache only with the same inputs and reference that produced it.

```bash
degs=/path/to/degs.rds
metadata=/path/to/metadata.rds
gse70138=/path/to/GSE70138.gctx
gse92742=/path/to/GSE92742.gctx
out=/path/to/output
Rscript examples/score_breast_clusters.R "$degs" "$metadata" "$gse70138" "$gse92742" "$out" --list
Rscript examples/score_breast_clusters.R "$degs" "$metadata" "$gse70138" "$gse92742" "$out" C1
```

The command-line example uses the public tutorial's breast tissue and case samples. Use the R interface for other tissues or case groups. Quote a label containing spaces. Omitting the labels from the Rscript command runs every eligible group. On Cheaha, pass `--list` to display the choices.

The change lives in [the tutorial script](examples/score_breast_clusters.R). The existing container supplies the R environment and [DrugScore](R/DrugScore.R) supplies the scoring method. The updated tutorial script can run inside the existing image.
