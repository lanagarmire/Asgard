# Run from the repository root with the four paths shown in the report.
# Input RDS files are the public tutorial's limma list and cell metadata.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5L)
.libPaths(c(".container-library", .libPaths()))
suppressPackageStartupMessages(library(Asgard))
load("data/L1000_meta.rda")
load("data/FDA_drug.rda")
source("R/CombinePvalue.R")
source("R/DrugScore.R")
degs <- readRDS(args[1])
cells <- readRDS(args[2])
case <- c("PDX-110", "PDX-332")
out <- args[5]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
lines <- cell_data$cell_id[cell_data$primary_site == "breast"]

# Build the same per-signature ranks as PrepareReference. Match genes and
# signature annotations by ID before assembling the FDA breast reference.
rank_phase <- function(meta, path) {
    select <- meta$cell_id %in% lines & meta$pert_type == "trt_cp" &
        meta$pert_id != "BRD-K18910433" & !grepl("REP\\.", meta$sig_id) &
        meta$pert_iname %in% FDA.drug
    meta <- meta[select, , drop = FALSE]
    message("Ranking ", nrow(meta), " breast signatures from ", basename(path))
    mat <- cmapR::parse_gctx(path, cid = meta$sig_id)@mat
    meta <- meta[match(colnames(mat), meta$sig_id), , drop = FALSE]
    stopifnot(identical(as.character(meta$sig_id), colnames(mat)))
    ranks <- apply(mat, 2, function(x) rank(-x, ties.method = "min"))
    rownames(ranks) <- gene_meta$pr_gene_symbol[match(rownames(mat), gene_meta$pr_gene_id)]
    stopifnot(!anyNA(rownames(ranks)), !anyDuplicated(rownames(ranks)))
    list(ranks = ranks, names = paste(meta$pert_iname, meta$pert_id, sep = "_"))
}
hit_path <- file.path(out, "drug_hits.rds")
if (file.exists(hit_path)) {
    hits <- readRDS(hit_path)
} else {
    a <- rank_phase(col_meta_GSE70138, args[3])
    b <- rank_phase(col_meta_GSE92742, args[4])
    stopifnot(setequal(rownames(a$ranks), rownames(b$ranks)))
    ranks <- cbind(a$ranks, b$ranks[rownames(a$ranks), , drop = FALSE])
    colnames(ranks) <- as.character(seq_len(ncol(ranks)))
    info <- data.frame(instance_id = seq_len(ncol(ranks)), cmap_name = c(a$names, b$names))
    ref <- list(drug.rank.matrix = ranks, drug.info = info)
    rm(a, b, ranks)
    message("Testing ", length(unique(info$cmap_name)), " compound IDs in ", length(degs), " clusters")
    workers <- as.integer(Sys.getenv("ASGARD_WORKERS", "1"))
    test_one <- function(cluster) {
        message("GetDrug: ", cluster)
        GetDrug(degs[cluster], ref, drug.type = "FDA", connectivity = "negative")[[1]]
    }
    hits <- setNames(parallel::mclapply(names(degs), test_one, mc.cores = workers), names(degs))
    stopifnot(all(vapply(hits, is.data.frame, logical(1))))
    saveRDS(hits, hit_path)
    rm(ref)
    gc()
}
score_args <- list(cell_metadata = cells, cluster_degs = degs, cluster_drugs = hits,
                   tissue = "breast", gse70138_gctx_path = args[3], gse92742_gctx_path = args[4], case = case)
scores <- do.call(DrugScore, c(score_args, list(by_cluster = TRUE)))
stopifnot(nrow(scores) > 0L, !anyDuplicated(scores[, c("cluster", "drug")]))
leaders <- do.call(rbind, lapply(split(scores, scores$cluster), head, 1L))
write.csv(scores, file.path(out, "cluster_drug_scores.csv"), row.names = FALSE)
write.csv(leaders, file.path(out, "first_ranked.csv"), row.names = FALSE)
# Re-read the leading drug's signatures for one cluster via the single-cluster API.
pick <- leaders[1L, ]
score_args$cluster_drugs <- lapply(hits, function(h) h[h$Drug.name == pick$drug, , drop = FALSE])
one <- do.call(DrugScore, c(score_args, list(clusters = pick$cluster)))
stopifnot(isTRUE(all.equal(one[pick$drug, "Drug.therapeutic.score"], pick$Drug.therapeutic.score)),
          isTRUE(all.equal(one[pick$drug, "P.value"], pick$P.value)))
for (part in split(scores, scores$cluster)) {
    stopifnot(isTRUE(all.equal(part$FDR, p.adjust(part$P.value, "BH"))))
}
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
print(leaders, row.names = FALSE, digits = 8)
cat("PASS: single-cluster score and P value; BH in every cluster. Rows:", nrow(scores), "\n")
