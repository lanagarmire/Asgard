# Exercise the installed selector with two genes and two synthetic drug profiles.
suppressPackageStartupMessages(library(Asgard))
data("L1000_meta", package = "Asgard")
drugs <- c("mebendazole", "colchicine")
genes <- head(gene_meta[!duplicated(gene_meta$pr_gene_symbol), ], 2)
breast <- cell_data$cell_id[cell_data$primary_site == "breast"]
fixture <- function(meta) {
    use <- meta$cell_id %in% breast & meta$pert_iname %in% drugs
    signatures <- meta[use, , drop = FALSE]
    stopifnot(all(drugs %in% signatures$pert_iname))
    # Mebendazole reverses both C8 changes, colchicine reverses one.
    response <- rbind(rep(-1, nrow(signatures)), ifelse(signatures$pert_iname == drugs[1], 1, -1))
    dimnames(response) <- list(as.character(genes$pr_gene_id), as.character(signatures$sig_id))
    path <- tempfile(fileext = ".gctx")
    cmapR::write_gctx(cmapR::GCT(mat = response), path, appenddim = FALSE)
    path
}
files <- c(fixture(col_meta_GSE70138), fixture(col_meta_GSE92742))
cells <- data.frame(cluster = rep(c("C1", "C8"), each = 4), sample = "case")
changes <- data.frame(score = c(1, -1), adj.P.Val = c(.01, .01), row.names = genes$pr_gene_symbol)
hits <- data.frame(Drug.name = drugs, P.value = c(.005, .01), FDR = c(.01, .01))
args <- list(cell_metadata = cells, cluster_degs = list(C1 = transform(changes, score = -score), C8 = changes),
             cluster_drugs = list(C1 = hits, C8 = hits), tissue = "breast", case = "case",
             gse70138_gctx_path = files[1], gse92742_gctx_path = files[2], by_cluster = TRUE)
all <- do.call(Asgard::DrugScore, args)
one <- do.call(Asgard::DrugScore, c(args, list(clusters = "C8")))
stopifnot(nrow(all) == 4L, identical(one$drug, drugs),
          isTRUE(all.equal(one, all[all$cluster == "C8", ], check.attributes = FALSE)),
          isTRUE(all.equal(one$Drug.therapeutic.score, c(2, 1))),
          isTRUE(all.equal(one$FDR, c(.01, .01))))
# The Docker CLI must score both clusters even when the input saved a selection.
if (nzchar(Sys.which("cluster"))) {
    args$clusters <- "C8"
    rds <- tempfile(fileext = ".rds")
    saveRDS(args, rds)
    run_cli <- function(mode) {
        csv <- system2("cluster", c(mode, rds), stdout = TRUE)
        stopifnot(is.null(attr(csv, "status")))
        read.csv(text = csv)
    }
    collective <- run_cli("--all")
    pooled <- run_cli("--overall")
    fisher <- pchisq(-4 * log(hits$P.value), df = 4, lower.tail = FALSE)
    stopifnot(isTRUE(all.equal(collective, all)),
              setequal(pooled$drug, drugs),
              isTRUE(all.equal(pooled$Drug.therapeutic.score, c(1, 1))),
              isTRUE(all.equal(pooled$P.value[match(drugs, pooled$drug)], fisher)),
              isTRUE(all.equal(pooled$FDR, p.adjust(pooled$P.value, "BH"))))
    unlink(rds)
}
unlink(files)
print(one, row.names = FALSE)
cat("PASS: selecting C8 reproduced both expected scores.\n")
