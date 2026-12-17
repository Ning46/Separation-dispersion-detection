# Optional deterministic peptide-level pilot, only base R matrix operations.
# Independent Gaussian penalties on peptide intercepts and a centered treatment slope.
source("RQ2/models.R")
pep_fit <- function(D,x) {
  n <- nrow(D)
  X <- cbind(diag(n)[rep(seq_len(n),length(x)),,drop=FALSE],rep(x-.5,each=n))
  penalty <- diag(c(rep(1/3^2,n),1/5^2))
  b <- numeric(n+1)
  for(j in 1:60){
    p <- plogis(drop(X%*%b))
    H <- crossprod(X,X*(p*(1-p)))+penalty
    score <- crossprod(X,c(D)-p)-penalty%*%b
    step <- drop(solve(H,score))
    if(max(abs(step))<1e-8) break
    b <- b+step/max(1,max(abs(step))/2)
  }
  se <- sqrt(solve(H)[n+1,n+1])
  z <- b[n+1]/se
  c(est=b[n+1],se=se,df=Inf,p=if(max(abs(step))<1e-8) 2*pnorm(-abs(z)) else NA)
}
set.seed(992)
pilot <- do.call(rbind,lapply(1:10,function(k){
  s <- simulate_D(5,1,.5)
  tb <- system.time(o <- pipeline(s$d))[3]
  tp <- system.time(pp <- t(sapply(1:500,function(i) pep_fit(s$D[s$id==i,,drop=FALSE],s$d$x))))[3]
  data.frame(iter=k,n=s$d$n,kind=s$kind,sep=o$DB$sep,pp,DB=o$DB$p,DU=o$DU$p,t8=unname(tb),tpep=unname(tp))
}))
write.csv(pilot,"results/RQ2/pilot.csv",row.names=FALSE)
print(colMeans(pilot[pilot$kind=="null",c("p","DB","DU")]<=.05,na.rm=TRUE))
print(c(mean(pilot$t8),mean(pilot$tpep),sum(is.na(pilot$p))))
