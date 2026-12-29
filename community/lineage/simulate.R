# Two disjoint sets of loci. Simulate library depth and biological variability.
args <- commandArgs(TRUE)
trial <- as.integer(args[1])
stopifnot(trial %in% 1:2)
set.seed(918372 + trial)
q <- read.delim("truth.tsv",colClasses="character")
n <- nrow(q)
stopifnot(n==2880L, all(q$trial==trial), !anyDuplicated(q$id), all(table(q$assembly)==120L))
base <- exp(runif(n,log(15),log(145)))
disp <- runif(n,.03,.165)
response <- numeric(n)
for (name in sort(unique(q$assembly))) {
  ix <- which(q$assembly==name)
  response[ix] <- sample(c(rep(c(-2,-1,1,2),each=6),rep(0,96)))
}
# One member per multi-species genus increases, no within-organism regulation.
turnover <- numeric(n)
for (tax in sort(unique(q$genus))) {
  species <- sort(unique(q$assembly[q$genus==tax]))
  if(length(species)>1) turnover[q$assembly==sample(species,1)] <- log2(2.5)
}
# A class-wide twofold increase preserves within-group relative expression.
scale <- as.numeric(q$class %in% c("3166","33836"))
effects <- data.frame(id=q$id,base,disp,response,turnover,scale)
samples <- data.frame(sample=paste0('s',1:30),condition=rep(c("baseline","null","response","turnover","scale"),each=6))
counts <- data.frame(id=q$id)
for (i in 1:30) {
   arm <- samples$condition[i]
   effect <- if (arm %in% c("baseline","null")) 0 else effects[[arm]]
   counts[[samples$sample[i]]] <- rnbinom(n,mu=base*2^effect*runif(1,.85,1.15),size=1/disp)
}
save_tsv <- function(obj,key) write.table(obj,paste0(key,".tsv"),sep="\t",quote=FALSE,row.names=FALSE)
save_tsv(samples,"samples")
save_tsv(effects,"effects")
save_tsv(counts,"planted")
