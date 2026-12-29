# Confirm the statistical warning on new draws. Match both methods on offsets and features.
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(TRUE)
origin <- read.delim(args[1],colClasses="character")
stopifnot(nrow(origin)==1200, !anyDuplicated(origin$id))
condition <- factor(rep(c("base","shift","response"),each=6),levels=c("base","shift","response"))
cond <- data.frame(condition=condition,row.names=paste0("s",1:18))
design <- model.matrix(~condition)
groups <- list(red=origin$taxid %in% c("2572395","3028027"),diatom=origin$taxid=="2843")
analyse <- function(y,lengths=NULL,methods=c("Wald","QL")){
    colnames(y) <- rownames(cond)
    dds <- DESeqDataSetFromMatrix(round(y),cond,~condition)
    if (is.null(lengths)){
        dds <- estimateSizeFactors(dds)
        offset <- matrix(log(sizeFactors(dds)),nrow=nrow(y),ncol=ncol(y),byrow=TRUE)
    } else {
        colnames(lengths) <- colnames(y)
        dds <- estimateSizeFactors(dds,normMatrix=lengths/exp(rowMeans(log(lengths))))
        offset <- log(normalizationFactors(dds))
    }
    lists <- list()
    if("Wald" %in% methods){
        dds <- DESeq(dds,fitType="mean",minReplicatesForReplace=Inf,quiet=TRUE)
        lists$Wald <- lapply(c("shift","response"),function(test) {
            w <- results(dds,contrast=c("condition",test,"base"),independentFiltering=FALSE)
            data.frame(p=w$pvalue,padj=w$padj,lfc=w$log2FoldChange)
        })
    }
    if("QL" %in% methods){
        z <- DGEList(counts=round(y))
        z$offset <- offset+mean(log(colSums(y)))
        model <- glmQLFit(z,design=design,robust=TRUE,abundance.trend=FALSE,legacy=FALSE)
        lists$QL <- lapply(2:3,function(j) {
            t <- glmQLFTest(model,coef=j)$table
            data.frame(p=t$PValue,padj=p.adjust(t$PValue,"BH"),lfc=t$logFC)
        })
    }
    lists
}
grid <- expand.grid(run=1:100,group=c("red","diatom"),stringsAsFactors=FALSE)
simulate <- function(k){
    set.seed(1712183+k)
    g <- grid$group[k]
    n <- sum(groups[[g]])
    sel <- (origin[[g]]=="1")[groups[[g]]]
    stopifnot(sum(sel)==sum(origin[[g]]=="1"))
    logFC <- numeric(n)
    logFC[sample.int(n,n/5)] <- rep(c(-2,-1,1,2),each=n/20)
    baseline <- exp(runif(n,log(30),log(240)))
    depth <- runif(18,.8,1.2)
    y <- sapply(1:18,function(i)rnbinom(n,size=12.5,mu=baseline*depth[i]*2^(logFC*(i>12))))
    keep <- sel & rowSums(y>=10)>=6
    fit <- analyse(y[keep,])
    do.call(rbind,lapply(names(fit),function(m)do.call(rbind,lapply(1:2,function(t){
        calls <- fit[[m]][[t]]
        stopifnot(all(is.finite(calls$p)))
        pos <- calls$padj<.05
        truth <- logFC[keep]*(t==2)
        fp <- sum(pos & truth==0)
        data.frame(method=m,group=g,trial=grid$run[k],test=c("shift","response")[t],
            planted=sum(logFC!=0)*(t==2),retained=sum(truth!=0),called=sum(pos),
            correct=sum(pos)-fp,false=fp,wrong_sign=sum(pos & truth*calls$lfc<0),fdp=fp/max(1,sum(pos)))
    }))))
}
write_tsv <- function(x,name)write.table(x,name,quote=FALSE,row.names=FALSE,sep="\t")
# Recheck the original stress test without changing the assignment mask or its selection thresholds.
sm <- function(f)read.delim(file.path(args[2],paste0(f,".tsv")),row.names=1)
anno <- sm("labels")
y <- as.matrix(sm("NumReads"))
eff <- as.matrix(sm("EffectiveLength"))
known <- sm("planted")
sets <- list(dohrnii=anno$species_taxid==267566,red=anno$primary=="Rhodophyta",
             true_dohrnii=anno$taxid==267566,true_red=anno$group=="Rhodophyta",costatum=anno$species_taxid==2843)
stopifnot(identical(dimnames(y),dimnames(eff)),setequal(rownames(y),rownames(anno)))
z <- do.call(rbind,lapply(names(sets),function(g) {
    idx <- rownames(anno)[which(sets[[g]])]
    idx <- idx[rowSums(round(y[idx,])>=10)>=6]
    results <- analyse(y[idx,],eff[idx,],"QL")$QL
    do.call(rbind,lapply(1:2,function(i)
       data.frame(panel=g,contrast=c("shift","response")[i],id=idx,taxid=anno[idx,"taxid"],
                  red_effect=known[idx,"lfc"]*(i==2),log2FC=results[[i]]$lfc,p=results[[i]]$p,padj=results[[i]]$padj)))
}))
write_tsv(z,"alternative.tsv")
res <- parallel::mclapply(1:nrow(grid),simulate,mc.cores=as.integer(args[3]),mc.set.seed=FALSE)
stopifnot(all(vapply(res,is.data.frame,logical(1))))
d <- do.call(rbind,res)
stopifnot(nrow(d)==800)
write_tsv(d,"paired.tsv")
writeLines(capture.output(sessionInfo()),"session.txt")
print(aggregate(cbind(called,false,fdp)~method+group+test,d,mean))
