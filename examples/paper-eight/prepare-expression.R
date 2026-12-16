# Public breast-cancer tutorial from lanagarmire/Asgard, commit fc2b608.
# The repository's five samples, integration settings and limma contrast are retained.
# Fixes cover README variable names, prefixed GEO input files and Seurat 5 accessors.

stopifnot("by_cluster" %in% names(formals(Asgard::DrugScore)))
suppressPackageStartupMessages({
    library(Asgard)
    library(Seurat)
    library(limma)
    library(Matrix)
})
options(Seurat.object.assay.version = "v3", warn = 1)
set.seed(123456)
project <- commandArgs(trailingOnly=TRUE)[1]
setwd(project)
dir.create("output", showWarnings = FALSE)
output <- "output"

status <- function(stage, detail = "") {
    text <- paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), stage, detail, sep = " | ")
    message(text)
    writeLines(text, file.path(output, "status.txt"))
}
save_checkpoint <- function(object, name) {
    destination <- file.path(output, name)
    temporary <- paste0(destination, ".partial")
    saveRDS(object, temporary)
    stopifnot(file.rename(temporary, destination))
}
read_counts <- function(path) {
    table <- data.table::fread(cmd = paste("gzip -dc", shQuote(path)),
                              data.table = FALSE, check.names = FALSE)
    genes <- make.unique(as.character(table[[1]]))
    counts <- as.matrix(table[, -1, drop = FALSE])
    storage.mode(counts) <- "numeric"
    rownames(counts) <- genes
    Matrix(counts, sparse = TRUE)
}
normal_sample <- function(accession, sample, annotation) {
    path <- file.path("inputs/GSE113197", paste0(accession, "_", sample,
                                                "_Expression_Matrix.txt.gz"))
    status("READ_NORMAL", sample)
    counts <- read_counts(path)
    wanted <- annotation[annotation$sample == sample &
                         annotation$celltype %in% c("Luminal_L2_epithelial_cells",
                             "Luminal_L1.1_epithelial_cells",

                             "Luminal_L1.2_epithelial_cells", "Basal_epithelial_cells"), ,
                         drop = FALSE]
    if (!any(colnames(counts) %in% rownames(wanted))) {
        prefixed <- paste0(sample, "_", colnames(counts))
        if (any(prefixed %in% rownames(wanted))) colnames(counts) <- prefixed
    }
    cells <- intersect(colnames(counts), rownames(wanted))
    stopifnot(length(cells) > 3)
    metadata <- wanted[cells, , drop = FALSE]
    metadata$type <- "Normal"
    CreateSeuratObject(counts[, cells, drop = FALSE], project = sample,
                       min.cells = 3, min.features = 200, meta.data = metadata)
}
tumor_sample <- function(accession, name, sample) {
    prefix <- file.path("inputs/GSE123926", paste0(accession, "_", name, "-"))
    status("READ_TUMOR", sample)
    counts <- Matrix::readMM(gzfile(paste0(prefix, "matrix.mtx.gz")))
    genes <- read.delim(gzfile(paste0(prefix, "genes.tsv.gz")), header = FALSE)
    barcodes <- readLines(gzfile(paste0(prefix, "barcodes.tsv.gz")))
    rownames(counts) <- make.unique(as.character(genes[[2]]))
    colnames(counts) <- paste0(sample, "_", barcodes)
    metadata <- data.frame(row.names = colnames(counts), sample = rep(sample, ncol(counts)), type = rep("TNBC.PDX", ncol(counts)))
    CreateSeuratObject(counts, project = sample, min.cells = 3, min.features = 200,
                       meta.data = metadata)
}

tryCatch({
    integrated_path <- file.path(output, "integrated.rds")
    if (file.exists(integrated_path)) {
        status("LOAD_CHECKPOINT", integrated_path)
        integrated <- readRDS(integrated_path)
    } else {
        samples_path <- file.path(output, "samples.rds")
        if (file.exists(samples_path)) {
            samples <- readRDS(samples_path)
        } else {
            annotation <- read.table("inputs/Normal_celltype.txt", header = TRUE,
                                     row.names = 1, check.names = FALSE)
            samples <- list(
                PDX110 = tumor_sample("GSM3516947", "PDX110", "PDX-110"),
                PDX322 = tumor_sample("GSM3516948", "PDX322", "PDX-332"),
                Ind5 = normal_sample("GSM3099847", "Ind5", annotation),
                Ind6 = normal_sample("GSM3099848", "Ind6", annotation),

                Ind7 = normal_sample("GSM3099849", "Ind7", annotation)
            )
            save_checkpoint(samples, "samples.rds")
        }
        status("NORMALIZE", paste(length(samples), "samples"))
        for (i in seq_along(samples)) {
            samples[[i]] <- NormalizeData(samples[[i]], verbose = FALSE)
            samples[[i]] <- FindVariableFeatures(samples[[i]], selection.method = "vst",
                                                 nfeatures = 2000, verbose = FALSE)
        }
        status("INTEGRATE", "2000 features, dimensions 1:15")
        anchors <- FindIntegrationAnchors(object.list = samples, anchor.features = 2000,
                                          dims = 1:15)
        integrated <- IntegrateData(anchorset = anchors, dims = 1:15)
        rm(anchors, samples)
        gc()
        DefaultAssay(integrated) <- "integrated"
        integrated <- CellCycleScoring(integrated, s.features = cc.genes$s.genes,
                                       g2m.features = cc.genes$g2m.genes,
                                       set.ident = TRUE)
        integrated <- ScaleData(integrated, vars.to.regress = c("S.Score", "G2M.Score"),
                                 features = rownames(integrated), verbose = FALSE)
        integrated <- RunPCA(integrated, npcs = 15, verbose = FALSE)
        integrated <- RunUMAP(integrated, reduction = "pca", dims = 1:15)
        integrated <- FindNeighbors(integrated, reduction = "pca", dims = 1:15)
        integrated <- FindClusters(integrated, algorithm = 1, resolution = 0.4)
        integrated$celltype <- paste0("C", as.numeric(integrated$seurat_clusters))
        labels <- c(Ind5 = "Normal1", Ind6 = "Normal2", Ind7 = "Normal3")
        for (sample in names(labels)) {
            integrated$sample[integrated$sample == sample] <- labels[[sample]]
        }
        save_checkpoint(integrated, "integrated.rds")
    }
}, error = function(e) stop(conditionMessage(e)))
