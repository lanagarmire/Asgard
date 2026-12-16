# Historical one-sided asymptotic two-sample KS used by R 4.0.x.
# Compute the statistic at each boundary immediately before a treated score.
map <- readRDS("reference/map.rds")$info
load(commandArgs(trailingOnly=TRUE)[1])
table_for <- function(z, compound) {
    n <- length(z)
    below <- rank(z,ties.method="min")-1
    groups <- split(seq_along(z),compound)
    p <- vapply(groups,function(i) {
        m <- length(i); other <- n-m
        treated_below <- rank(z[i],ties.method="min")-1
        D <- max(0,(below[i]-treated_below)/other - treated_below/m)
        exp(-2*(m*as.double(other)/n)*D^2)
    }, numeric(1))
    ids <- names(p)
    data.frame(Drug.name=sub("_BRD-.*","",ids),Drug.id=sub(".*_","",ids),P.value=unname(p),FDR=p.adjust(unname(p),"BH"))
}
kscheck <- function(z,compound) {
    for(name in head(unique(compound),7)){
        mask <- compound==name
        stat <- suppressWarnings(ks.test(z[mask],z[!mask],alternative="less")$statistic)
        wanted <- exp(-2*sum(mask)*as.double(sum(!mask))/length(z)*unname(stat)^2)
        p <- tab$P.value[tab$Drug.id==sub(".*_","",name) & tab$Drug.name==sub("_BRD-.*","",name)]
        stopifnot(length(p)==1L,isTRUE(all.equal(wanted,p,tolerance=1e-9)))
    }
}
dir.create("release",showWarnings=FALSE)
for(k in paste0("C",1:8)){
    z <- readRDS(file.path("reference",paste0(k,"-signature-statistics.rds")))
    for (panel in c("FDA","all")){
        idx <- if(panel=="all") seq_along(z) else which(sub("_.*","",map$drug) %in% FDA.drug)
        tab <- table_for(z[idx],map$drug[idx]); kscheck(z[idx],map$drug[idx])
        write.csv(tab[order(tab$P.value),],sprintf("release/%s-%s.csv",panel,k),row.names=FALSE)
    }
}
