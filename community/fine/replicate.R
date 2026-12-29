# Independent prospective repeat. Compare a shared dispersion (.23) to a spread
# of dispersions with the same mean, holding the design and underlying effects fixed.
args <- commandArgs(TRUE)
stopifnot(length(args)==3L,file.exists(args[1]),!file.exists(args[2]))
model <- normalizePath(args[1])
stopifnot(dir.create(args[2]))
workers <- as.integer(args[3])
stopifnot(workers>=1)
save_table <- function(x,p)write.table(x,p,quote=FALSE,row.names=FALSE,sep="\t")
for (n in c(3L,8L)) {
    path <- file.path(args[2],paste0("n",n))
    stopifnot(dir.create(path))
    samples <- data.frame(sample=paste0("s",seq_len(2*n)),condition=rep(c("A","B"),each=n))
    save_table(samples,file.path(path,"samples.tsv"))
    one <- function(j) {
        i <- (j-1L)%%128L+1L
        set.seed(2722541L+i)
        abundance <- exp(runif(600,log(8),log(260)))
        spread <- sample(rep(c(.04,.15,.50),each=200))
        alpha <- if (j<=128) spread else rep(.23,600)
        beta <- if (i<=64) rep(0,600) else sample(c(rep(0,480),rep(c(-2,-1,1,2),each=30)))
        set.seed(665101L+n*1000L+i)
        library_size <- exp(rnorm(2*n,0,.17))
        mu <- outer(abundance,library_size)*2^outer(beta,as.numeric(samples$condition=="B"))
        set.seed(889713L+n*1000L+j)
        x <- matrix(rnbinom(length(mu),mu=as.vector(mu),size=1/alpha),nrow=600)
        colnames(x) <- samples$sample
        data.frame(id=paste0("r",j,"_",seq_len(600)),group=j,beta,alpha,abundance,x)
    }
    z <- do.call(rbind,lapply(1:256,one))
    save_table(z[,1:5],file.path(path,"truth.tsv"))
    save_table(data.frame(id=z$id,channel="primary",group=z$group),file.path(path,"labels.tsv"))
    counts <- z[,c("id",samples$sample)]
    save_table(counts,file.path(path,"counts.tsv"))
    counts[,-1] <- 1
    save_table(counts,file.path(path,"unit.tsv"))
    status <- system2("Rscript",c("--vanilla",shQuote(model),shQuote(file.path(path,c("labels.tsv","samples.tsv","counts.tsv","unit.tsv","fit"))),workers))
    stopifnot(status==0L)
    g <- read.delim(file.path(path,"fit","groups.tsv"))
    stopifnot(nrow(g)==256,all(g$fitted==1),all(g$selected==600))
}
