#' @title Calculate drug score
#' @description The drug score is a comprehensive estimation of drug therapeutic 
#' effects using all or a selected set of clusters. 
#' @details This function calculates drug score using cellular proportion of 
#' clusters, the significance of reversal in DEGs' expressions, and the ratio of 
#' the reversed genes. 
#' @param cell_metadata A data.frame of cell metadata. It must have a column 
#' named 'cluster' indicating which cluster cells belong, and a column named 
#' 'sample' indicating which sample cells belong. 
#' @param cluster_degs A list of differential gene expression profiles for 
#' each cluster.
#' @param cluster_drugs Drug repurposing result from GetDrug function.
#' @param tissue Reference tissue. If one used 'lung_rankMatrix.txt' in 
#' GetDrugRef function, then the Reference tissue is lung. Please use " " 
#' instead of "-" in tissue name. For example, while 
#' 'haematopoietic-and-lymphoid-tissue' is the prefix of the drug reference 
#' files, the corresponding tissue name is "haematopoietic and lymphoid tissue".
#' @param gse70138_gctx_path The gctx file contains drug responses from GSE70138 
#' dataset (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70138).
#' @param gse92742_gctx_path The gctx file contains drug responses from GSE92742 
#' dataset (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742)..
#' @param clusters Select which clusters (cell types) to be used for drug score 
#' estimation. By default, it uses all clusters.
#' @param case A vector containing case sample names.
#' @param fda_drugs_only logical; if TRUE, will only return FDA-approved drugs, 
#' else, will return all drugs/compounds.
#' @param by_cluster If TRUE, return one ranking per eligible cluster. Each
#' cluster has unit weight, as when selecting that cluster alone.
#' @return By default, one row per drug. With by_cluster = TRUE, columns are
#' cluster, drug, Drug.therapeutic.score, P.value and FDR. The output FDR is
#' BH-adjusted within each cluster. The score uses the input GetDrug FDR.
#' @export
#' @import cmapR
DrugScore <- function(cell_metadata, cluster_degs, cluster_drugs, tissue,
                      gse70138_gctx_path, gse92742_gctx_path,
                      clusters = NULL, case = NULL, fda_drugs_only = TRUE,
                      by_cluster = FALSE) {
    if (length(clusters)) {
        clusters <- unique(as.character(clusters))
        unknown <- setdiff(clusters, unique(as.character(cell_metadata$cluster)))
        if (length(unknown)) stop("Unknown cluster: ", paste(unknown, collapse = ", "))
        cell_metadata <- cell_metadata[cell_metadata$cluster %in% clusters, , drop = FALSE]
    }
    if (length(case)) {
        cell_metadata <- cell_metadata[cell_metadata$sample %in% case, , drop = FALSE]
    }
    sizes <- table(as.character(cell_metadata$cluster))
    eligible <- intersect(names(sizes[sizes > 3]), intersect(names(cluster_degs), names(cluster_drugs)))
    proportions <- round(100 * sizes / nrow(cell_metadata), 2) / 100

    hits <- lapply(eligible, function(cluster) {
        x <- cluster_drugs[[cluster]]
        x <- x[!duplicated(x$Drug.name), , drop = FALSE]
        if (fda_drugs_only) x <- x[x$Drug.name %in% FDA.drug, , drop = FALSE]
        if (!nrow(x)) return(NULL)
        data.frame(cluster = cluster, drug = as.character(x$Drug.name),
                   P.value = x$P.value, input_fdr = x$FDR, stringsAsFactors = FALSE)
    })
    hits <- do.call(rbind, hits)
    empty <- data.frame(cluster = character(), drug = character(),
                        Drug.therapeutic.score = numeric(), P.value = numeric(), FDR = numeric())
    if (!nrow(as.data.frame(hits))) {
        if (by_cluster) return(empty)
        return(empty[, 3:5, drop = FALSE])
    }

    # Read only signatures for the selected tissue and drugs. Gene IDs and
    # signature IDs must stay aligned even when only one signature is present.
    cell_lines <- cell_data$cell_id[cell_data$primary_site == tissue]
    read_responses <- function(meta, path) {
        keep <- meta$cell_id %in% cell_lines & meta$pert_iname %in% hits$drug
        meta <- meta[keep, c("sig_id", "pert_iname"), drop = FALSE]
        if (!nrow(meta)) return(NULL)
        mat <- cmapR::parse_gctx(path, cid = as.character(meta$sig_id))@mat
        symbol <- gene_meta$pr_gene_symbol[match(rownames(mat), gene_meta$pr_gene_id)]
        mapped <- !is.na(symbol)
        mat <- mat[mapped, , drop = FALSE]
        rownames(mat) <- symbol[mapped]
        if (anyDuplicated(rownames(mat))) stop("Non-unique gene symbols in drug reference")
        list(mat = mat, drug = as.character(meta$pert_iname[match(colnames(mat), meta$sig_id)]))
    }
    phases <- Filter(Negate(is.null), list(read_responses(col_meta_GSE92742, gse92742_gctx_path),
                                           read_responses(col_meta_GSE70138, gse70138_gctx_path)))
    covered <- unique(unlist(lapply(phases, function(x) x$drug)))
    missing <- setdiff(unique(hits$drug), covered)
    if (length(missing)) warning("No tissue signatures for: ", paste(missing, collapse = ", "))
    hits <- hits[hits$drug %in% covered, , drop = FALSE]
    if (!nrow(hits)) {
        if (by_cluster) return(empty)
        return(empty[, 3:5, drop = FALSE])
    }
    genes <- Reduce(intersect, lapply(phases, function(x) rownames(x$mat)))
    degs <- lapply(cluster_degs[eligible], function(x) {
        keep <- which(x$adj.P.Val < 0.05)
        setNames(x$score[keep], rownames(x)[keep])
    })
    hits$Drug.therapeutic.score <- 0
    drugs <- sort(unique(hits$drug))
    for (drug in drugs) {
        total <- setNames(numeric(length(genes)), genes)
        count <- 0L
        for (phase in phases) {
            idx <- which(phase$drug == drug)
            if (length(idx)) {
                total <- total + rowSums(phase$mat[genes, idx, drop = FALSE])
                count <- count + length(idx)
            }
        }
        response <- total / count
        for (row in which(hits$drug == drug)) {
            changes <- degs[[hits$cluster[row]]]
            measured <- intersect(names(changes), genes)
            if (length(measured)) {
                reversed <- sum(changes[measured] * response[measured] < 0, na.rm = TRUE)
                if (reversed > 0) {
                    hits$Drug.therapeutic.score[row] <- -log10(hits$input_fdr[row]) *
                        (reversed / length(measured))
                }
            }
        }
    }
    if (by_cluster) {
        hits$FDR <- ave(hits$P.value, hits$cluster, FUN = function(p) p.adjust(p, "BH"))
        hits <- hits[order(hits$cluster, -hits$Drug.therapeutic.score, hits$drug),
                     names(empty), drop = FALSE]
        rownames(hits) <- NULL
        return(hits)
    }
    weights <- as.numeric(proportions[hits$cluster])
    overall_drug_scores(hits, weights)
}

# Share the aggregation between freshly calculated and saved cluster scores.
overall_drug_scores <- function(hits, weights) {
    drugs <- sort(unique(hits$drug))
    scores <- tapply(weights * hits$Drug.therapeutic.score, hits$drug, sum)
    combine <- function(p) if (length(p) == 1L) p else CombineP(p)
    p <- tapply(hits$P.value, hits$drug, combine)
    data.frame(Drug.therapeutic.score = as.numeric(scores[drugs]),
               P.value = as.numeric(p[drugs]), FDR = as.numeric(p.adjust(p[drugs], "BH")),
               row.names = drugs)
}
