source("RQ2/models.R")
a <- readRDS("results/inputs/pe.rds")
X <- model.matrix(~a$group)
F0 <- lapply(seq_along(a$n),function(i)fit_baseline(a$Y[i,],a$n[i],X))
phi <- sapply(F0,"[[","dispersion")
post <- moderate_dispersion(phi, sapply(F0, "[[", "df"), bound = FALSE)$post
fr <- tapply(rowSums(a$D)==20,a$id,mean)[rownames(a$Y)]
pe <- data.frame(id=rownames(a$Y),n=a$n,always=as.numeric(fr),phi=phi,post=post,hit=post<1,errors=rowSums(a$Y!=a$wrong))
write.csv(pe,"results/RQ2/pe_diagnostics.csv",row.names=FALSE)
print(c(below=sum(phi<1),bound=sum(post<1),rho=cor(fr,log(phi+1e-8)),rho2=cor(fr[phi>1e-10],log(phi[phi>1e-10])),mismatch=sum(pe$errors)))
print(pe[which.max(pe$n),])
# Positive contrast always means B minus A. Compare against independent glm.fit calculations.
set.seed(42)
d <- simulate_D(5,1,.5,100)$d
x <- d$x
z <- as.numeric(scale(d$z))
verify <- function(adjust,coding){
  xx <- switch(coding,standard=x,reverse=1-x,sum=1-2*x)
  X <- if(adjust) cbind(1,xx,z) else cbind(1,xx)
  L <- c(0,switch(coding,standard=1,reverse=-1,sum=-2),if(adjust) 0)
  ref <- lapply(seq_along(d$n),function(i)fit_baseline(d$Y[i,],d$n[i],X))
  pc <- sapply(seq_along(d$n),function(i){
    y <- d$Y[i,]
    f <- suppressWarnings(glm.fit(X,cbind(y,d$n[i]-y)+.1,family=binomial()))
    sum(f$weights*0+f$prior.weights*(f$y-f$fitted.values)^2/(f$fitted.values*(1-f$fitted.values)))/f$df.residual
  })
  raw <- rawfit(d,adjust)
  stopifnot(max(abs(pc-raw$pear))<1e-5)
  do.call(rbind,lapply(c(TRUE,FALSE),function(bound){
    test <- test_all(raw,bound=bound)
    gold <- test_contrast(ref,L,bound=bound)
    data.frame(adjust,coding,bound,est=max(abs(test$est-gold$est)),se=max(abs(test$se-gold$se)),p=max(abs(test$p-gold$p)),pear=max(abs(pc-raw$pear)))
  }))
}
chk <- do.call(rbind,lapply(c(TRUE,FALSE),function(a)do.call(rbind,lapply(c("standard","reverse","sum"),function(k) verify(a,k)))))
print(chk)
write.csv(chk,"results/RQ2/checks_RQ2.csv",row.names=FALSE)
stopifnot(max(chk$est)<1e-5,max(chk$p)<1e-4,max(chk$se)<1e-3)
# Empirical variance ratio. Same fixed peptides across many samples, no fitted df or pseudo-counts.
set.seed(144)
mech <- do.call(rbind,lapply(c(1,2,5,10,30),function(n)do.call(rbind,lapply(1:4,function(j){
  b <- c(0,3,0,3)[j]
  u <- c(0,0,.5,.5)[j]
  res <- replicate(200,{
    p <- plogis(outer(rnorm(n,0,b),rnorm(2000,0,u),"+"))
    Y <- colSums(matrix(rbinom(length(p),1,p),n))
    avg <- mean(p)
    var(Y)/(n*avg*(1-avg))
  })
  data.frame(n,b,u,ratio=mean(res),mcse=sd(res)/sqrt(length(res)))
}))))
write.csv(mech,"results/RQ2/mechanism.csv",row.names=FALSE)
print(mech)
