dir.create("results/RQ2", recursive=TRUE, showWarnings=FALSE)
source("evaluation.R", local = TRUE)

# Adapted from the group's simulate_dataset. Keep D and the shared run effect.
simulate_D <- function(r,b,u,N=500){
  n <- sample(rep(c(1,2,5,10,30),length.out=N))
  x <- rep(0:1,each=r)
  kind <- sample(rep(c(rep("null",8),"moderate","switch"),length.out=N))
  beta <- sample(c(-1,1),N,TRUE)*c(null=0,moderate=1.5,switch=10)[kind]
  alpha <- runif(N,-3,3)
  alpha[kind=="switch"] <- -beta[kind=="switch"]/2
  id <- rep(seq_len(N),n)
  base <- alpha[id]+rnorm(length(id),0,b)
  U <- rnorm(2*r,0,u)
  eta <- outer(base,rep(1,2*r))+outer(beta[id],x)+rep(U,each=length(id))
  D <- matrix(rbinom(length(eta),1,plogis(eta)),ncol=2*r)
  # Marginal target integrates over the shared normal sample effect.
  avg <- function(v) {
    if(u==0) return(plogis(v))
    Reduce("+",lapply(seq_along(gh$nodes),function(j) gh$weights[j]*plogis(v+u*gh$nodes[j])))
  }
  p <- rowsum(cbind(avg(base),avg(base+beta[id])),id,reorder=FALSE)/n
  list(d=collapse_D(D,id,x),D=D,id=id,kind=kind,alpha=alpha,U=U,
       target=qlogis(p[,2])-qlogis(p[,1]),beta=beta)
}
gh <- statmod::gauss.quad.prob(12,dist="normal")
# Exact two-group fit for the baseline; optionally fit one sample covariate
# by weighted group centering (Schur complement in Fisher scoring).
rawfit <- function(d,adjust=FALSE,prior=.1){
  Y <- d$Y
  N <- d$n+2*prior
  A <- Y+prior
  g <- d$x==1
  sums <- function(M) cbind(rowSums(M[,!g,drop=FALSE]),rowSums(M[,g,drop=FALSE]))
  expand <- function(M) M[,1L+d$x,drop=FALSE]
  sizes <- c(sum(!g),sum(g))
  means <- sweep(sums(Y),2,sizes,"/")
  edge <- (means==0|means==d$n)
  constant <- rowSums(Y)==0|rowSums(Y)==d$n*ncol(Y)
  sep <- ifelse(constant,"flat",ifelse(rowSums(edge)==2,"complete",ifelse(rowSums(edge)==1,"quasi","regular")))
  B <- qlogis((means+prior)/N)
  eta <- expand(B)
  ok <- rep(TRUE,nrow(Y))
  extra <- 0
  if(adjust){
    stopifnot(qr(cbind(1,d$x,d$z))$rank==3)
    Z <- matrix(rep(as.numeric(scale(d$z)),each=nrow(Y)),nrow(Y))
    for(j in 1:60){
      p <- plogis(eta)
      W <- N*p*(1-p)
      S <- sums(W)
      zb <- sums(W*Z)/S
      R <- Z-expand(zb)
      H <- rowSums(W*R^2)
      E <- A-N*p
      dc <- rowSums(E*R)/H
      db <- sums(E)/S-dc*zb
      de <- expand(db)+dc*Z
      err <- apply(abs(de),1,max)
      if(all(err<1e-8)) break
      step <- pmax(1,err/2)
      B <- B+db/step
      eta <- eta+de/step
    }
    ok <- err<1e-8
    extra <- (zb[,2]-zb[,1])^2/H
  }
  p <- plogis(eta)
  M <- N*p
  S <- sums(N*p*(1-p))
  df <- ncol(Y)-2L-as.integer(adjust)
  dev <- 2*rowSums(A*log(A/M)+(N-A)*log((N-A)/(N-M)))
  dev[dev<1e-12] <- 0
  list(est=B[,2]-B[,1],V=rowSums(1/S)+extra,df=df,dev=dev/df,
       pear=rowSums((A-M)^2/(M*(1-p)))/df,sep=sep,ok=ok)
}
# EB is learned across proteins, separately for each procedure and dataset.
test_all <- function(f, pear = FALSE, bound = TRUE, clean = FALSE) {
  v <- if (pear) f$pear else f$dev
  use <- f$ok & is.finite(v)
  if (clean) use <- use & f$sep == "regular" & f$dev > 1e-10
  stopifnot(sum(use) >= 3, f$df > 0)
  moderation <- moderate_dispersion(v, f$df, bound, use, predict_excluded = TRUE)
  se <- sqrt(f$V * moderation$variance)
  results <- wald_results(f$est, se, moderation$df, f$ok & is.finite(se) & se > 0)
  data.frame(results, raw = v, post = moderation$post, hit = moderation$hit,
             train = use, sep = f$sep)
}
pipeline <- function(d){
  ix <- d$n>d$always+d$never
  small <- list(Y=d$Y[ix,,drop=FALSE],n=d$n[ix],x=d$x)
  eff <- list(Y=small$Y-d$always[ix],n=small$n-d$always[ix]-d$never[ix],x=d$x)
  f <- rawfit(d)
  out <- list(DB=test_all(f),DU=test_all(f,bound=FALSE),PB=test_all(f,pear=TRUE),
              PU=test_all(f,TRUE,FALSE),Clean=test_all(f,bound=FALSE,clean=TRUE),
              Rate=test_all(rawfit(d,TRUE)),Matched=test_all(rawfit(small)),Eff=test_all(rawfit(eff)))
  for(m in c("Matched","Eff")) out[[m]] <- out[[m]][match(seq_along(ix),which(ix)),]
  out
}
