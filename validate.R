source("RQ1/two_group.R")
source("RQ1/fit_baselines.R")
pkgs <- c("limma","edgeR","msqrob2","QFeatures","arm","brglm2","logistf","statmod","ggplot2","knitr","rmarkdown")
write.csv(data.frame(package=c("R",pkgs),version=c(as.character(getRversion()),
          vapply(pkgs,function(p) as.character(packageVersion(p)),character(1)))),
          "results/versions.csv",row.names=FALSE)
source("audit.R")
inputs <- real_inputs()
stopifnot(all(t(inputs$splits)==as.matrix(read2("mock_splits"))))
a <- real_summary(rep(NA_real_,3),rep(FALSE,3))
stopifnot(a$n_tested==0,a$failed==3,is.na(a$fp_rate_neg),is.na(a$BH05_neg))
bad <- simulation_metrics(evaluate_tests(rep(NA_real_,3)),1:3==1,1:3==2,1:3==3)
stopifnot(all(is.na(bad[c("fdp","modAll","swAll")])))
# Check separation, quasi-separation, regular data and an unbalanced design.
validation <- do.call(rbind,lapply(c(3L,5L),function(r) {
  x <- rep(0:1,c(r,3))
  X <- model.matrix(~x)
  Y <- rbind(complete=c(rep(0,r),10,10,10),quasi=c(rep(0,r),4,5,7),
             regular=c(rep(5,r),5,6,9),flat=rep(0,r+3))
  f <- lr_fit(list(Y=Y,n=rep(10,4),x=x))
  do.call(rbind,lapply(seq_len(4),function(i) {
    b <- fit_firth_MPL_Jeffreys(Y[i,],10,X)
    prob <- if(i<4) fit_firth_logistf(Y[i,],10,X)$plrt_p[2] else NA_real_
    data.frame(group0=r,pattern=rownames(Y)[i],est_error=abs(b$coef[2]-f$est[i]),
               variance_error=abs(b$vcov[2,2]-f$V[i]),disp_error=abs(b$dispersion-f$dev[i]),
               p_error=abs(prob-pchisq(f$lr[i],1,lower.tail=FALSE)),
               rate_cor=cor(inputs$pe$x,inputs$pe$z),row.names=NULL)
  }))
}))
print(validation)
stopifnot(max(validation$est_error)<1e-5,max(validation$variance_error)<1e-5,
          max(validation$disp_error)<1e-5,max(validation$p_error,na.rm=TRUE)<1e-6)
write.csv(validation,"results/validation.csv",row.names=FALSE)
for(tag in c("pe","cptac")){
  d <- inputs[[tag]]
  z <- read2(paste0(toupper(tag),"_p"))
  stopifnot(identical(z$id,rownames(d$Y)),all(z$label==d$truth),all(z$n==d$n))
  fits <- lapply(seq_along(d$n),function(i)fit_baseline(d$Y[i,],d$n[i],model.matrix(~d$x)))
  ref <- test_contrast(fits,c(0,1))
  delta <- max(abs(ref$p-z$DB))
  print(c(dataset=tag,max_diff=delta))
  stopifnot(delta<1e-4,identical(unname(evaluate_tests(ref$p)$reject),unname(evaluate_tests(z$DB)$reject)))
}
message("All consistency checks passed.")
