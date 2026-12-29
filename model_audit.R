# Refit one prespecified group with the lineage model's exact offsets.
# Intermediate tests isolate sources of disagreement. They are diagnostics.
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(edgeR))
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)==6L)
readtab <- function(x) read.delim(x, check.names=FALSE, stringsAsFactors=FALSE,
                                 colClasses="character", na.strings=character(), quote="", comment.char="")
samples <- readtab(a[1])
labels <- readtab(a[2])
target <- a[5]
valid <- function(x) length(x)>0 && all(nzchar(x)) && !anyDuplicated(x)
stopifnot(valid(samples$sample),valid(labels$id), all(nzchar(samples$condition)),
          length(unique(samples$condition))==2L, min(table(samples$condition))>=3,
          grepl('^[1-9][0-9]*$',target), !file.exists(a[6]),
          all(labels$channel[nzchar(labels$group)]=="primary"))
condition <- factor(samples$condition, levels=unique(samples$condition), labels=c("arm1","arm2"))
design <- model.matrix(~condition)
matrix_for <- function(f) {
  x <- readtab(f)
  stopifnot(names(x)[1]=='id',valid(x$id),valid(names(x)),setequal(x$id,labels$id),
            setequal(names(x)[-1], samples$sample))
  z <- as.matrix(x[match(labels$id,x$id),samples$sample,drop=FALSE])
  storage.mode(z)<-'double'
  rownames(z) <- labels$id
  stopifnot(all(is.finite(z)))
  z
}
counts <- matrix_for(a[3])
lengths <- matrix_for(a[4])
stopifnot(all(counts>=0 & counts<=.Machine$integer.max),all(lengths>0))
counts <- round(counts)
nmin <- min(table(condition))
keep <- labels$group==target & rowSums(counts>=10)>=nmin
y <- counts[keep,,drop=FALSE]
stopifnot(nrow(y)>=20,sum(rowSums(y==0)==0)>=10)
len <- lengths[keep,,drop=FALSE]
cd <- data.frame(condition,row.names=colnames(y))
dds <- DESeqDataSetFromMatrix(y,cd,~condition)
dds <- estimateSizeFactors(dds,normMatrix=exp(log(len)-rowMeans(log(len))))
offset <- log(normalizationFactors(dds))
stopifnot(all(is.finite(offset)))
dds <- DESeq(dds,fitType="mean",minReplicatesForReplace=Inf,quiet=TRUE)
w <- results(dds,contrast=c("condition","arm2","arm1"),independentFiltering=FALSE)
z <- DGEList(counts=y)
z$offset <- offset+mean(log(colSums(y)))
model <- glmQLFit(z,design=design,robust=TRUE,abundance.trend=FALSE,legacy=FALSE)
q <- glmQLFTest(model,coef=2)
stopifnot(identical(rownames(w),rownames(y)),identical(rownames(q$table),rownames(y)))
# Shared implementation of the NB likelihood ratio with two dispersion choices.
lr_d <- glmLRT(glmFit(y,design=design,offset=z$offset,dispersion=dispersions(dds),prior.count=0),coef=2)
lr_e <- glmLRT(model,coef=2)
# Hold the fitted QL statistic fixed. Change only its reference distribution.
asym <- pchisq(q$table$F,1,lower.tail=FALSE)
finite <- pf(q$table$F,1,q$df.total,lower.tail=FALSE)
trend <- glmQLFTest(glmQLFit(z,design=design,robust=TRUE,abundance.trend=TRUE,legacy=FALSE),coef=2)
norm <- y/exp(offset)
loo <- vapply(seq_len(ncol(norm)),function(i){
    m <- function(k) rowMeans(norm[,condition==k & seq_len(ncol(norm))!=i,drop=FALSE])
    log2((m('arm2')+.5)/(m('arm1')+.5))
},numeric(nrow(norm)))
out <- data.frame(id=rownames(y),mean=w$baseMean,lfc=w$log2FoldChange,lfc_ql=q$table$logFC,
                  se=w$lfcSE,disp_de=dispersions(dds),disp_nb=as.numeric(model$dispersion),
                  F=q$table$F,df=q$df.total,min_loo=apply(loo,1,min),max_loo=apply(loo,1,max),
                  wald=w$pvalue,lr_de=lr_d$table$PValue,lr_edge=lr_e$table$PValue,
                  q_chi=asym,q_f=finite,ql=q$table$PValue,ql_trend=trend$table$PValue)
stopifnot(all(out$df>0),all(out$F>=0),all(out$disp_de>=0),
          all(out$disp_nb>=0),all(is.finite(out$ql)),all(out$ql+1e-12>=out$q_f))
write.table(out,a[6],quote=FALSE,sep="\t",row.names=FALSE)
