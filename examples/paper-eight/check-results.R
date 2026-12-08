# Validate the published-run export without downloading the LINCS matrices.
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else "examples/paper-eight/expected/eight-cluster-drug-metrics.csv"
x <- read.csv(path, check.names = FALSE)
stopifnot(identical(names(table(x$cluster)), paste0("C", 1:8)),
          all(table(x$cluster) == 995L), !anyDuplicated(x[c("cluster","drug")]))
for (g in split(x, x$cluster)) {
    calculated <- -log10(g$input_fdr) * g$reversed_genes / g$measured_genes
    stopifnot(isTRUE(all.equal(g$Drug.therapeutic.score, calculated)),
              isTRUE(all.equal(g$FDR, p.adjust(g$P.value, "BH"))))
}
c8 <- subset(x, cluster == "C8" & cluster_rank <= 2)
stopifnot(identical(c8$drug, c("mebendazole","colchicine")),
          all(c8$measured_genes == 1667L), identical(c8$reversed_genes,c(990L,986L)))
print(c8[c("cluster","cluster_rank","drug","Drug.therapeutic.score","P.value","FDR")],row.names=FALSE)
cat("PASS: verified 7,960 exported scores and within-cluster FDRs.\n")
