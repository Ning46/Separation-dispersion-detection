# Exact two-group fits for repeated simulations and matched comparisons.
source("RQ2/models.R")
source("comparisons.R")

# In group-logit coordinates |I| is proportional to prod_g p_g(1-p_g).
# The full Jeffreys penalty adds 1/2 success and 1/2 failure per GROUP,
# also under the common-logit null. The residual deviance uses original counts.
lr_fit <- function(d, firth=TRUE) {
  g <- d$x==1
  Y <- d$Y
  sizes <- c(sum(!g),sum(g))
  add <- if(firth) c(.5,.5) else .1*sizes
  a <- sweep(cbind(rowSums(Y[,!g,drop=FALSE]),rowSums(Y[,g,drop=FALSE])),2,add,"+")
  total <- sweep(outer(d$n,sizes),2,2*add,"+")
  prob <- a/total
  p0 <- rowSums(a)/rowSums(total)
  lr <- 2*rowSums(a*log(prob/p0)+(total-a)*log((1-prob)/(1-p0)))
  f <- rawfit(d)
  if(firth) {
    mu <- d$n*prob[,1L+d$x,drop=FALSE]
    dev <- 2*rowSums(Y*log(pmax(1e-100,Y/mu))+
                     (d$n-Y)*log(pmax(1e-100,(d$n-Y)/(d$n-mu))))
    f$dev <- pmax(dev,0)/f$df
    f$V <- rowSums(1/(outer(d$n,sizes)*prob*(1-prob)))
    f$est <- qlogis(prob[,2])-qlogis(prob[,1])
    f$pear <- NULL
  }
  f$lr <- pmax(lr,0)
  f
}

lr_test <- function(f, clean=FALSE, moderate=TRUE) {
  if(!moderate) return(data.frame(est=f$est,se=sqrt(f$V),df=Inf,
    p=pchisq(f$lr,1,lower.tail=FALSE),hit=NA))
  z <- test_all(f,bound=!clean,clean=clean)
  z$p <- pf(f$lr/ifelse(z$hit,1,z$post),1,z$df,lower.tail=FALSE)
  z
}
