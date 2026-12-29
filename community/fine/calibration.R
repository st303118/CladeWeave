# A controlled test of the unchanged per-lineage model, independent of taxonomy.
args <- commandArgs(TRUE)
stopifnot(length(args)==3L, file.exists(args[1]), !file.exists(args[2]))
model <- normalizePath(args[1])
stopifnot(dir.create(args[2]))
workers <- as.integer(args[3])
stopifnot(workers>=1L)
write <- function(x,p) write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE)
for (n in c(3L,8L)) {
  path <- file.path(args[2],paste0('n',n))
  stopifnot(dir.create(path))
  samples <- data.frame(sample=paste0("s",seq_len(2*n)),condition=rep(c("A","B"),each=n))
  write(samples,file.path(path,'samples.tsv'))
  one <- function(i) {
    # Paired designs share the same underlying features and effects. Counts are independent.
    set.seed(178102L+i)
    N <- 600L
    abundance <- exp(runif(N,log(8),log(260)))
    alpha <- sample(c(.04,.15,.50),N,replace=TRUE)
    beta <- if (i<=32) rep(0,N) else sample(c(rep(0,480),rep(c(-2,-1,1,2),each=30)))
    set.seed(980233L+n*1000L+i)
    lib <- exp(rnorm(2*n,0,.17))
    mu <- outer(abundance,lib)*2^outer(beta,as.numeric(samples$condition=="B"))
    x <- matrix(rnbinom(length(mu),mu=as.vector(mu),size=1/alpha),nrow=N)
    colnames(x) <- samples$sample
    data.frame(id=paste0("r",i,"_",seq_len(N)),group=i,beta,alpha,abundance,x)
  }
  z <- do.call(rbind,lapply(1:64,one))
  write(z[,1:5],file.path(path,'truth.tsv'))
  write(data.frame(id=z$id,channel="primary",group=z$group),file.path(path,'labels.tsv'))
  counts <- z[,c("id",samples$sample)]
  write(counts,file.path(path,"counts.tsv"))
  counts[,-1] <- 1
  write(counts,file.path(path,"unit.tsv"))
  status <- system2("Rscript",c("--vanilla",shQuote(model),shQuote(file.path(path,c("labels.tsv","samples.tsv","counts.tsv","unit.tsv","fit"))),workers))
  stopifnot(status==0L)
  g <- read.delim(file.path(path,'fit','groups.tsv'))
  stopifnot(nrow(g)==64,all(g$fitted==1),all(g$selected==600))
}
