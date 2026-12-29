# Three independent draws of counts and effects on the same templates.
set.seed(331825)
t <- read.delim("truth.tsv", colClasses="character")
t <- subset(t,region!="chimera")
n <- nrow(t)
stopifnot(n==4800,!anyDuplicated(t$id),all(table(t$species)==240))
write <- function(d,f)write.table(d,f,sep="\t",row.names=FALSE,quote=FALSE)
counts <- data.frame(id=t$id)
truth <- list()
for (trial in 1:3){
    base <- exp(runif(n,log(15),log(145)))
    disp <- runif(n,.03,.165)
    shift <- ifelse(t$role=="absent",log2(2.5),0)
    response <- shift
    for (sp in unique(t$species[t$role=="represented"])){
        ix <- which(t$species==sp)
        response[ix] <- sample(c(rep(c(-2,-1,1,2),each=12),rep(0,192)))
    }
    truth[[trial]] <- data.frame(id=t$id,trial,base,disp,shift,response)
    for(j in 1:18){
        effect <- if(j<=6) 0 else if(j<=12) shift else response
        counts[[paste0("s",18*(trial-1)+j)]] <- rnbinom(n,mu=base*2^effect*runif(1,.85,1.15),size=1/disp)
    }
}
write(do.call(rbind,truth),"effects.tsv")
write(counts,"planted.tsv")
