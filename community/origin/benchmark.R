# Fixed-dispersion simulation benchmark only. The assessment includes every planted effect.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(TRUE)
stopifnot(length(args)==5L, !dir.exists(args[4]))
a <- args[1]
b <- args[2]
labels <- read.delim(args[3],colClasses="character",quote="",comment.char="")
dest <- args[4]
dir.create(dest)
threads <- as.integer(args[5])
readm <- function(d,f) read.delim(file.path(d,paste0(f,".tsv")),row.names=1,check.names=FALSE)
x <- readm(a,"effects")
rx <- readm(b,"red_effects")
lib <- readm(a,"truth_counts")
rlib <- readm(b,"red_counts")
samples <- read.delim(file.path(a,"libraries.tsv"))
added <- read.delim(file.path(b,"red_libraries.tsv"))
stopifnot(identical(rownames(x),rownames(rx)),identical(x$taxid,rx$taxid),
          identical(lib$taxid,x$taxid),identical(rlib$taxid,x$taxid),
          identical(rownames(x),rownames(lib)),identical(rownames(x),rownames(rlib)),
          nrow(x)==1320L, !anyDuplicated(labels$transcript_id), nrow(labels)==1200L,
          identical(rownames(x)[1:1200],labels$transcript_id),
          !any(labels$channel=="recovery_only" & (labels$primary!="unresolved" | labels$species_taxid!="")))
rownames(labels) <- labels$transcript_id
ids <- rownames(x)
trueHost <- ids[x$taxid==2843]
trueRed <- ids[x$taxid %in% c(3028027,2572395)]
selected <- list(diatom=rownames(labels)[labels$species_taxid=="2843"],red=rownames(labels)[labels$primary=="Rhodophyta"])
stopifnot(length(trueHost)==360L,length(trueRed)==240L)
allSamples <- c(samples$library,added$library)
allTruth <- as.matrix(cbind(lib[,samples$library],rlib[,added$library]))
matrixSet <- function(which,field) {
    y <- readm(a,paste0(which,".",field))
    if (which=="complete") {
        z <- readm(b,paste0("red.",field))
        stopifnot(setequal(rownames(y),rownames(z)),setequal(rownames(y),ids))
        y <- cbind(y,z[rownames(y),,drop=FALSE])
    } else stopifnot(setequal(rownames(y),rownames(labels)))
    z <- as.matrix(y)
    stopifnot(!anyDuplicated(colnames(z)),all(is.finite(z)),all(z>=0))
    z
}
arms <- c("complete","initial")
tab <- setNames(lapply(arms,function(i)matrixSet(i,"NumReads")),arms)
len <- setNames(lapply(arms,function(i)matrixSet(i,"EffectiveLength")),arms)
save_tsv <- function(x,n) write.table(x,file.path(dest,n),quote=FALSE,row.names=FALSE,sep="\t")
correlations <- do.call(rbind,lapply(arms,function(arm) {
    q <- tab[[arm]]
    stopifnot(identical(dimnames(q),dimnames(len[[arm]])),all(len[[arm]]>0))
    do.call(rbind,lapply(colnames(q),function(j) {
        sub <- if (startsWith(j,"r")) trueRed else trueHost
        v <- allTruth[sub,j]
        est <- q[sub,j]
        data.frame(panel=arm,library=j,rho=cor(est,v,method="spearman"),absolute_error=sum(abs(est-v)),true=sum(v),estimated=sum(est))
    }))
}))
save_tsv(correlations,"allocation.tsv")
fit <- function(k) {
    i <- tasks$trial[k]
    panel <- tasks$panel[k]
    group <- tasks$group[k]
    mask <- tasks$mask[k]
    red <- group=="red"
    intended <- if (red) trueRed else trueHost
    keep <- if (mask=="known") intended else selected[[group]]
    if (length(keep)<20) return(data.frame())
    fun <- function(key) samples$library[samples$trial==i & samples$condition==key]
    sets <- list(base=fun("base"),shift=fun("shift"),response=if(red)added$library[added$trial==i] else fun("response"))
    names <- unlist(sets,use.names=FALSE)
    stopifnot(all(lengths(sets)==6),length(unique(names))==18)
    condition <- factor(rep(c("base","shift","response"),each=6),levels=c("base","shift","response"))
    mat <- if (panel=="realized") allTruth else tab[[panel]]
    y <- round(mat[keep,names,drop=FALSE])
    y <- y[rowSums(y>=10)>=6,,drop=FALSE]
    stopifnot(nrow(y)>=20)
    info <- data.frame(condition=condition,row.names=names)
    dds <- DESeqDataSetFromMatrix(y,info,design=~condition)
    if (panel!="realized") {
        eff <- len[[panel]][rownames(y),names,drop=FALSE]
        norm <- eff/exp(rowMeans(log(eff)))
        dds <- estimateSizeFactors(dds,normMatrix=norm)
    }
    # The data generator uses one dispersion for all concentrations.
    dds <- DESeq(dds,fitType="mean",minReplicatesForReplace=Inf,quiet=TRUE)
    do.call(rbind,lapply(c("response","shift"),function(which) {
        w <- results(dds,contrast=c("condition",which,"base"),alpha=.05,independentFiltering=FALSE)
        truth <- if (red)rx else x
        implanted <- if (which=="response")truth[rownames(w),paste0("effect",i)] else rep(0,nrow(w))
        data.frame(group=group,panel=panel,mask=mask,trial=i,condition=which,id=rownames(w),
                   correct_origin=rownames(w) %in% intended,truth=implanted,
                   log2FC=w$log2FoldChange,p=w$pvalue,padj=w$padj)
    }))
}
tasks <- expand.grid(trial=1:4,panel=c("realized","complete","initial"),group=c("diatom","red"),mask=c("known","classified"),stringsAsFactors=FALSE)
tasks <- subset(tasks,!(group=="red" & panel=="initial") & !(mask=="classified" & panel=="realized"))
tasks$n <- mapply(function(g,m) if (m=="classified")length(selected[[g]]) else if(g=="red")240 else 360,tasks$group,tasks$mask)
save_tsv(tasks,"tasks.tsv")
out <- parallel::mclapply(seq_len(nrow(tasks)),fit,mc.cores=threads,mc.set.seed=FALSE)
stopifnot(!any(vapply(out,inherits,logical(1),"try-error")),all(vapply(out,is.data.frame,logical(1))))
allFits <- do.call(rbind,out)
save_tsv(allFits,"tests.tsv")
writeLines(capture.output(sessionInfo()),file.path(dest,"session.txt"))
print(table(allFits$group,allFits$mask))
