# Model-only follow-up. Independent NB draws, fixed classification masks, no mapping error.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(TRUE)
origin <- read.delim(args[1],colClasses="character")
stopifnot(nrow(origin)==1200,!anyDuplicated(origin$id),!any(origin$channel=="recovery_only" & (origin$red=="1" | origin$diatom=="1")))
groups <- list(red=origin$taxid %in% c("2572395","3028027"),diatom=origin$taxid=="2843")
trials <- expand.grid(run=1:100,group=c("red","diatom"),stringsAsFactors=FALSE)
condition <- factor(rep(c("base","shift","response"),each=6),levels=c("base","shift","response"))
cond <- data.frame(condition=condition,row.names=paste0("s",1:18))
simulate <- function(k) {
    set.seed(930001+k)
    g <- trials$group[k]
    truth <- groups[[g]]
    sel <- origin[[g]]=="1"
    stopifnot(all(!sel | truth))
    n <- sum(truth)
    flag <- numeric(n)
    flag[sample.int(n,n/5)] <- rep(c(-2,-1,1,2),each=n/20)
    base <- exp(runif(n,log(30),log(240)))
    pos <- sel[truth]
    depth <- runif(18,.8,1.2)
    counts <- sapply(1:18,function(i) rnbinom(n,mu=base*depth[i]*2^(flag*(i>12)),size=12.5))
    colnames(counts) <- rownames(cond)
    keep <- pos & rowSums(counts>=10)>=6
    dds <- DESeqDataSetFromMatrix(counts[keep,],cond,~condition)
    dds <- DESeq(dds,fitType="mean",minReplicatesForReplace=Inf,quiet=TRUE)
    do.call(rbind,lapply(c("shift","response"), function(test) {
        est <- results(dds,contrast=c("condition",test,"base"),independentFiltering=FALSE,alpha=.05)
        hits <- is.finite(est$padj) & est$padj<.05
        actual <- flag[keep]*(test=="response")
        false <- sum(hits & actual==0)
        data.frame(group=g,trial=trials$run[k],test=test,available=sum(keep),planted=sum(flag!=0)*(test=="response"),
            retained=sum(actual!=0),called=sum(hits),true=sum(hits)-false,false=false,
            wrong_sign=sum(hits & actual*est$log2FoldChange<0,na.rm=TRUE),fdp=false/max(1,sum(hits)))
    }))
}
done <- parallel::mclapply(seq_len(nrow(trials)),simulate,mc.cores=as.integer(args[2]),mc.set.seed=FALSE)
stopifnot(all(vapply(done,is.data.frame,logical(1))))
d <- do.call(rbind,done)
stopifnot(nrow(d)==400)
write.table(d,"calibration.tsv",quote=FALSE,sep="\t",row.names=FALSE)
print(aggregate(cbind(called, false, fdp)~group+test,d,mean))
