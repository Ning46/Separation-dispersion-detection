source("RQ2/models.R")
set.seed(261210)
grid <- data.frame(scenario=c("Base","Pep","Run","Both","Mid3","Mid10","Mid5"),
                   r=c(5,5,5,5,3,10,5),
                   b=c(0,3,0,3,1,1,1),
                   u=c(0,0,.5,.5,.5,.5,.5)
                   )

# Keep the summaries for each independently generated experiment.
write.csv(grid,"results/RQ2/design.csv",row.names=FALSE)
B <- 150L
score <- function(t,s){
  use <- !is.na(t$sep)
  tests <- evaluate_tests(t$p)
  valid <- tests$valid
  null <- s$kind=="null"
  idx <- valid & null
  e <- t$est-s$target
  mod <- valid & s$kind=="moderate"
  sw <- valid & s$kind=="switch"
  metrics <- simulation_metrics(tests, null, s$kind == "moderate", s$kind == "switch")
  c(metrics,
    hit=mean(t$hit[valid]),train=mean(t$train[valid]),drop=mean(!use),fail=sum(use&!valid),
    raw=median(t$raw[idx]),below=mean(t$raw[idx]<1),sep=mean(t$sep[valid]%in%c("complete","quasi")),
    flat=mean(t$sep[valid]=="flat"),complete=mean(t$sep[sw]=="complete"),
    biasM=mean(e[mod]*sign(s$beta[mod])),sdM=sd(e[mod]*sign(s$beta[mod])),
    biasS=mean(e[sw]*sign(s$beta[sw])),sdS=sd(e[sw]*sign(s$beta[sw])))
}
one <- function(i,j){
  a <- grid[i,]
  s <- simulate_D(a$r,a$b,a$u)
  o <- pipeline(s$d)
  sc <- data.frame(scenario=a$scenario,iter=j,method=names(o),t(sapply(o,score,s=s)),row.names=NULL)
  # Null strata are defined before observing counts. Pool tails symmetrically.
  sel <- s$kind=="null"
  P <- sapply(o,function(z) z$p[sel])
  bins <- paste(s$d$n[sel],ifelse(abs(s$alpha[sel])>2,"tail","middle"),sep="_")
  tab <- rowsum(cbind(is.finite(P),P<=.05,P<=.01)*1,bins,na.rm=TRUE)
  hist <- sapply(seq_len(ncol(P)),function(k) tabulate(pmax(1,ceiling(20*P[,k])),20))
  list(scores=sc,tab=tab,hist=hist)
}
totals <- list()
for(i in seq_len(nrow(grid))){
  t0 <- proc.time()
  l <- lapply(1:B,function(j) one(i,j))
  stopifnot(all(vapply(l,function(a) identical(rownames(a$tab),rownames(l[[1]]$tab)),logical(1))))
  scores <- do.call(rbind,lapply(l,"[[","scores"))
  scores[scores$method %in% c("Rate","Eff"),c("biasM","sdM","biasS","sdS")] <- NA_real_
  tab <- Reduce("+",lapply(l,"[[","tab"))
  hist <- Reduce("+",lapply(l,"[[","hist"))
  colnames(hist) <- scores$method[1:8]
  totals[[grid$scenario[i]]] <- list(scores=scores,tab=tab,hist=hist)
  saveRDS(totals,"results/RQ2/experiments.rds")
  print(c(i,proc.time()[3]-t0[3]))
}
