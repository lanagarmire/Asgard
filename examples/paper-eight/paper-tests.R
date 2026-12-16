args <- commandArgs(TRUE)
k <- paste0("C",args[1])
t <- readRDS("output/degs.rds")[[k]]
m <- readRDS("reference/map.rds")
load(args[2])
q <- data.frame(geneSymbol=rownames(t),score=t$score)
info <- m$info
fda <- sub("_.*","",info$drug) %in% FDA.drug
files <- sort(list.files("reference",pattern="^ranks-.*rds$",full.names=TRUE))
z <- numeric(nrow(info))
start <- 1L
for(file in files){
    x <- readRDS(file)
    ii <- seq.int(start,length.out=ncol(x))
    # Matrix indexing rejects out-of-range positive values, so map them
    # through the release's data.frame read step before slicing a batch.
    x <- x[m$legacy,,drop=FALSE]
    rownames(x) <- m$genes; colnames(x) <- as.character(ii)
    pre <- Asgard:::data_preprocess(q,x,"negative")
    p1 <- Asgard:::get_gene_pval("min",pre[[2]],pre[[1]])
    p2 <- Asgard:::get_gene_pval("max",pre[[2]],pre[[1]])
    zz <- qnorm(pmin(p1,p2),lower.tail=FALSE)
    z[ii] <- Asgard:::get_CEGs(p1,p2,zz,.05)[["CEG.sumz.scores"]]
    start <- start+length(ii)
}
names(z) <- as.character(seq_along(z))
stopifnot(start==length(z)+1L,all(is.finite(z)))
saveRDS(z,file.path("reference",paste0(k,"-signature-statistics.rds")))
for(panel in c("FDA","all")){
    ii <- if(panel=="FDA") which(fda) else seq_len(nrow(info))
    di <- data.frame(instance_id=ii,drug=info$drug[ii])
    raw <- Asgard:::get_drug_pval(z[ii],di)
    ids <- rownames(raw)
    results <- data.frame(Drug.name=sub("_BRD-.*","",ids),Drug.id=sub(".*_","",ids),P.value=raw$pval,FDR=p.adjust(raw$pval,"BH"))
    results <- results[order(results$P.value),]
    write.csv(results,sprintf("reference/%s-%s.csv",panel,k),row.names=FALSE)
    message(k," ",panel," compound IDs=",nrow(results))
}
