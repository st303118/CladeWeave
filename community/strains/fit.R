# Paired benchmark. Neither the truth effects nor the lineage of individual
# transcripts enters a fitted model. The oracle mask is the positive control.
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(TRUE)
stopifnot(length(args)==3)
labels <- read.delim(args[1],colClasses="character",na.strings=NULL)
stopifnot(nrow(labels)==4800, !anyDuplicated(labels$id))
readmat <- function(key) {
    m <- read.delim(file.path(args[2],paste0(key,".tsv")),row.names=1)
    stopifnot(setequal(rownames(m),labels$id),identical(colnames(m),paste0("s",1:54)))
    m <- as.matrix(m[labels$id,])
    stopifnot(all(is.finite(m)),all(m>=0))
    m
}
counts <- readmat("NumReads")
lengths <- readmat("EffectiveLength")
stopifnot(all(lengths>0))
channels <- c("known","first","second","union","screened")
if ("checked_multi" %in% names(labels)) channels <- c(channels,"checked_first","checked_multi")
stopifnot(identical(names(labels),c("id",channels)))
tasks <- do.call(rbind,lapply(channels,function(ch){
    species <- sort(unique(c(labels$known, labels[[ch]])))
    species <- species[nzchar(species)]
    expand.grid(mask=ch, species=species,trial=1:3, stringsAsFactors=FALSE)
}))
condition <- factor(rep(c("base","shift","response"),each=6),levels=c("base","shift","response"))
design <- model.matrix(~condition)
fit <- function(i) {
    row <- tasks[i,]
    ix <- which(labels[[row$mask]]==row$species)
    cols <- (row$trial-1L)*18L+1:18
    y <- round(counts[ix,cols,drop=FALSE])
    use <- rowSums(y>=10)>=6
    info <- data.frame(row,selected=length(ix),eligible=sum(use))
    if(sum(use)<20) return(list(info=info,tests=NULL))
    y <- y[use,,drop=FALSE]
    eff <- lengths[ix[use],cols,drop=FALSE]
    stopifnot(all(colSums(y)>0))
    coldata <- data.frame(condition,row.names=colnames(y))
    dds <- DESeqDataSetFromMatrix(y,coldata,~condition)
    dds <- estimateSizeFactors(dds,normMatrix=eff/exp(rowMeans(log(eff))))
    offset <- log(normalizationFactors(dds))
    dds <- DESeq(dds,fitType="mean",minReplicatesForReplace=Inf,quiet=TRUE)
    z <- DGEList(counts=y)
    z$offset <- offset+mean(log(colSums(y)))
    model <- glmQLFit(z,design=design,robust=TRUE,abundance.trend=FALSE,legacy=FALSE)
    out <- lapply(2:3,function(j){
        contrast <- levels(condition)[j]
        w <- results(dds,contrast=c("condition",contrast,"base"),independentFiltering=FALSE)
        q <- glmQLFTest(model,coef=j)$table
        stopifnot(identical(rownames(q),rownames(y)),identical(rownames(w),rownames(y)))
        emit <- function(method,p,effect) {
            adj <- rep(NA_real_,length(p))
            ok <- is.finite(p)
            adj[ok] <- p.adjust(p[ok],method="BH")
            data.frame(id=rownames(y),mask=row$mask,species=row$species,trial=row$trial,contrast,
                       method,lfc=effect,p,adj)
        }
        rbind(emit("Wald",w$pvalue,w$log2FoldChange),emit("QL",q$PValue,q$logFC))
    })
    list(info=info,tests=do.call(rbind,out))
}
workers <- as.integer(args[3])
stopifnot(workers>=1)
# Fork a fixed number of workers and fail on any incomplete fit.
runs <- parallel::mclapply(seq_len(nrow(tasks)),fit,mc.cores=workers)
stopifnot(all(vapply(runs,function(r)is.list(r) && nrow(r$info)==1,logical(1))))
save_table <- function(key){
    tab <- do.call(rbind,lapply(runs,"[[",key))
    write.table(tab,if(key=="info")"groups.tsv" else "tests.tsv",sep="\t",quote=FALSE,row.names=FALSE)
}
save_table("info")
save_table("tests")
capture.output(sessionInfo(),file="session.txt")
