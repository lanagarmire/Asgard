# Run from the repository root. Extra arguments select exact group labels.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5L) {
    stop("Usage: Rscript examples/score_breast_clusters.R DEGS METADATA GSE70138 GSE92742 OUT [--list | LABEL ...]",
         call. = FALSE)
}
selected <- unique(args[-seq_len(5L)])
degs <- readRDS(args[1])
cells <- readRDS(args[2])
case <- c("PDX-110", "PDX-332")
counts <- table(as.character(cells$cluster[cells$sample %in% case]))
available <- intersect(names(counts[counts > 3L]), names(degs))
if (identical(selected, "--list")) {
    cat(available, sep = "\n")
    quit(status = 0L)
}
unknown <- setdiff(selected, available)
if (length(unknown)) {
    stop("Unavailable group: ", paste(unknown, collapse = ", "),
         ". Available groups: ", paste(available, collapse = ", "), call. = FALSE)
}
if (length(selected)) degs <- degs[selected]
.libPaths(c(".container-library", .libPaths()))
suppressPackageStartupMessages(library(Asgard))
load("data/L1000_meta.rda")
load("data/FDA_drug.rda")
source("R/CombinePvalue.R")
source("R/DrugScore.R")
out <- args[5]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
hit_path <- file.path(out, "drug_hits.rds")
if (length(selected)) {
    out <- tempfile(pattern = "selection-", tmpdir = out)
    if (!dir.create(out)) stop("Could not create a selection output directory")
}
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
hits <- if (file.exists(hit_path)) readRDS(hit_path) else NULL
if (length(selected) && all(selected %in% names(hits))) hits <- hits[selected]
if (is.null(hits) || !all(names(degs) %in% names(hits))) {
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
    saveRDS(hits, file.path(out, "drug_hits.rds"))
    rm(ref)
    gc()
}
score_args <- list(cell_metadata = cells, cluster_degs = degs, cluster_drugs = hits,
                   tissue = "breast", gse70138_gctx_path = args[3], gse92742_gctx_path = args[4], case = case)
scores <- do.call(DrugScore, c(score_args, list(clusters = selected, by_cluster = TRUE)))
stopifnot(nrow(scores) > 0L, !anyDuplicated(scores[, c("cluster", "drug")]))
if (length(selected)) stopifnot(setequal(unique(scores$cluster), selected))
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
cat("Ranked drugs:", normalizePath(file.path(out, "cluster_drug_scores.csv")), "\n")
cat("PASS: single-cluster score and P value; BH in every cluster. Rows:", nrow(scores), "\n")
