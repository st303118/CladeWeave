# A second perturbation reuses the base libraries. No additional control replication.
set.seed(246953)
x <- read.delim("effects.tsv",colClasses=c("character","character",rep("numeric",8)))
save_tsv <- function(x,n) write.table(x,n,quote=FALSE,row.names=FALSE,sep="\t")
counts <- effects <- x[,1:2]
stopifnot(nrow(x)==1320)
depth <- runif(24,.8,1.2)
for (i in 1:4) {
    lfc <- numeric(nrow(x))
    for (tax in c("3028027","2572395")) {
        pool <- which(x$taxid==tax)
        stopifnot(length(pool)==120)
        lfc[sample(pool,24)] <- rep(c(-2,-1,1,2),each=6)
    }
    effects[[paste0("effect",i)]] <- lfc
    for (j in 1:6) {
        k <- (i-1)*6+j
        mu <- x[[paste0("mean",i)]]*depth[k]*2^lfc*ifelse(x$taxid=="267566",3,1)
        counts[[sprintf("r%02d",k)]] <- rnbinom(nrow(x),mu=mu,size=12.5)
    }
}
save_tsv(effects,"red_effects.tsv")
save_tsv(counts,"red_counts.tsv")
save_tsv(data.frame(library=sprintf("r%02d",1:24),trial=rep(1:4,each=6),depth=depth),"red_libraries.tsv")
