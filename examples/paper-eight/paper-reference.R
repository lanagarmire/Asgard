args <- commandArgs(TRUE)
suppressPackageStartupMessages({library(cmapR);library(data.table)})
refdir <- args[1]
src <- function(pattern) {
    found <- list.files(refdir,pattern=pattern,full.names=TRUE)
    stopifnot(length(found)==1L)
    read.delim(gzfile(found),check.names=FALSE,quote="",stringsAsFactors=FALSE)
}
genes <- src("gene_info")
lines <- src("cell_info")
lines <- lines$cell_id[lines$primary_site=="breast"]
dir.create("reference",showWarnings=FALSE)
info <- list()
for(j in 1:2){
    phase <- c("GSE70138","GSE92742")[j]
    meta <- src(paste0(phase,".*sig_info"))
    m <- meta[meta$cell_id %in% lines & meta$pert_type=="trt_cp" & meta$pert_id!="BRD-K18910433" & !grepl("REP\\.",meta$sig_id),]
    message(phase," signatures=",nrow(m))
    mat <- cmapR::parse_gctx(args[j+1],cid=m$sig_id)@mat
    stopifnot(setequal(colnames(mat),m$sig_id))
    if(j==1L) ids <- rownames(mat) else { ids2 <- rownames(mat); stopifnot(setequal(ids,ids2)) }
    info[[j]] <- data.frame(physical=colnames(mat), historical=m$sig_id,
                            drug=paste(m$pert_iname,m$pert_id,sep="_"),
                            aligned_drug=paste(m$pert_iname,m$pert_id,sep="_")[match(colnames(mat),m$sig_id)])
    batches <- split(seq_len(ncol(mat)),ceiling(seq_len(ncol(mat))/512))
    for(b in seq_along(batches)) {
        ii <- batches[[b]]
        ranks <- vapply(ii,function(i) as.integer(data.table::frank(-mat[,i],ties.method="min")),integer(nrow(mat)))
        saveRDS(ranks,sprintf("reference/ranks-%d-%04d.rds",j,b),compress=FALSE)
    }
    rm(mat);gc()
}
# GetDrugRef reads a data.frame from disk. Capture its actual R row-index
# semantics on the original numeric probe IDs, including any missing positions.
map <- data.frame(pos=seq_along(ids),row.names=ids)
legacy <- map[genes[[1]],"pos"]
aligned <- match(genes[[1]],ids)
info <- do.call(rbind,info)
stopifnot(!anyNA(aligned),!anyDuplicated(genes[[2]]))
message("Rows missing under release indexing: ",sum(is.na(legacy)),". Matched by gene ID: ",sum(!is.na(aligned)))
message("Signature annotation order differences: ",sum(info$physical!=info$historical))
saveRDS(list(info=info,legacy=legacy,aligned=aligned,aligned2=match(genes[[1]],ids2),genes=genes[[2]]),"reference/map.rds")
