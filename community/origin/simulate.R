# Independent library draws. A species-wide change is separate from a within-species effect.
args <- commandArgs(TRUE)
genes <- read.delim(args[1], colClasses="character")
stopifnot(!anyDuplicated(genes$id),nrow(genes)==1320,sum(genes$taxid=="2843")==360)
set.seed(763491)
meta <- expand.grid(replicate=1:6,condition=c("base","shift","response"),trial=1:4,stringsAsFactors=FALSE)
meta$library <- sprintf("s%02d",seq_len(nrow(meta)))
meta$depth <- runif(nrow(meta),.8,1.2)
save_tsv <- function(x,n) write.table(x,n,quote=FALSE,row.names=FALSE,sep="\t")
save_tsv(meta,"libraries.tsv")
design <- counts <- data.frame(id=genes$id,taxid=genes$taxid)
for (i in 1:4) {
    lfc <- numeric(nrow(genes))
    lfc[sample(which(genes$taxid=="2843"),72)] <- rep(c(-2,-1,1,2),each=18)
    mu <- exp(runif(nrow(genes),log(30),log(240)))
    design[[paste0("effect",i)]] <- lfc
    design[[paste0("mean",i)]] <- mu
    for (k in which(meta$trial==i)) {
        cond <- meta$condition[k]
        copies <- ifelse(genes$taxid=="267566" & cond!="base",3,1)
        expected <- mu*copies*meta$depth[k]*2^(lfc*(cond=="response"))
        counts[[meta$library[k]]] <- rnbinom(length(mu),mu=expected,size=12.5)
    }
}
save_tsv(design,"effects.tsv")
save_tsv(counts,"truth_counts.tsv")
