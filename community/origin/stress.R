# A diagnostic prompted by an observed congener error, separate from the locked benchmark.
mode <- commandArgs(TRUE)[1]
labels <- read.delim("labels.tsv",row.names=1,colClasses="character")
stopifnot(nrow(labels)==7000L,!anyDuplicated(rownames(labels)))
save <- function(d,f)write.table(d,f,quote=FALSE,row.names=FALSE,sep="\t")
if(mode=="generate"){
    set.seed(574392)
    mu <- exp(runif(nrow(labels),log(30),log(120)))
    depth <- runif(18,.8,1.2)
    effects <- numeric(nrow(labels))
    effects[sample(which(labels$group=="Rhodophyta"),204)] <- rep(c(-2,-1,1,2),each=51)
    d <- data.frame(id=rownames(labels),lfc=effects)
    for(i in 1:18) {
        # The first contrast changes only the amount of the unrepresented species.
        copies <- ifelse(labels$taxid=="267567" & i>6,3,1)
        d[[paste0("s",i)]] <- rnbinom(nrow(labels),size=12.5,mu=mu*depth[i]*copies*2^(effects*(i>12)))
    }
    save(d,"planted.tsv")
    quit(save="no",status=0)
}
stopifnot(mode=="fit")
suppressPackageStartupMessages(library(DESeq2))
mat <- function(n) as.matrix(read.delim(paste0(n,".tsv"),row.names=1))
y <- round(mat("NumReads"))
L <- mat("EffectiveLength")
plant <- mat("planted")
stopifnot(identical(dimnames(y),dimnames(L)),identical(rownames(plant),rownames(labels)),setequal(rownames(y),rownames(plant)))
condition <- factor(rep(c("base","shift","response"),each=6),levels=c("base","shift","response"))
fit <- function(key) {
    select <- switch(key,red=labels$primary=="Rhodophyta",dohrnii=labels$species_taxid=="267566",
                     costatum=labels$species_taxid=="2843",true_dohrnii=labels$taxid=="267566",true_red=labels$group=="Rhodophyta")
    ids <- rownames(labels)[which(select)]
    ids <- ids[rowSums(y[ids,]>=10)>=6]
    dds <- DESeqDataSetFromMatrix(y[ids,],data.frame(condition=condition,row.names=colnames(y)),~condition)
    eff <- L[ids,]
    dds <- estimateSizeFactors(dds,normMatrix=eff/exp(rowMeans(log(eff))))
    dds <- DESeq(dds,fitType="mean",minReplicatesForReplace=Inf,quiet=TRUE)
    do.call(rbind,lapply(c("shift","response"),function(j) {
        w <- results(dds,contrast=c("condition",j,"base"),alpha=.05,independentFiltering=FALSE)
        data.frame(panel=key,contrast=j,id=ids,taxid=labels[ids,"taxid"],red_effect=plant[ids,"lfc"]*(j=="response"),
                   log2FC=w$log2FoldChange,p=w$pvalue,padj=w$padj)
    }))
}
answer <- parallel::mclapply(c("red","dohrnii","costatum","true_dohrnii","true_red"),fit,mc.cores=5,mc.set.seed=FALSE)
stopifnot(all(vapply(answer,is.data.frame,logical(1))))
save(do.call(rbind,answer),"stress_tests.tsv")
