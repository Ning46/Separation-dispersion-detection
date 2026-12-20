source("RQ2/models.R")
assess <- function(d,lab,tag,iter){
  res <- pipeline(d)
  out <- lapply(names(res),function(m){
    t <- res[[m]]
    tests <- evaluate_tests(t$p)
    test <- tests$valid
    stopifnot(!anyNA(lab))
    summary <- real_summary(t$p,lab==1,!is.na(t$sep))
    null <- test & lab==0
    pos <- test & lab==1
    data.frame(dataset=tag,iter,method=m,n=summary$n_tested,removed=summary$removed,
      fail=summary$failed,nneg=summary$n_neg,npos=summary$n_pos,neg5=summary$fp_rate_neg,
      neg1=mean(tests$raw01[null]),pos5=summary$raw05_pos,
      BH=summary$BH05_pos+summary$BH05_neg,BHneg=summary$BH05_neg,BHpos=summary$BH05_pos,
      hit=mean(t$hit[test]),
      sep=mean(t$sep[test]%in%c("complete","quasi")),flat=mean(t$sep[test]=="flat"),
      complete=mean(t$sep[pos]=="complete"))
  })
  if(iter==1) write.csv(data.frame(id=rownames(d$Y),label=lab,n=d$n,sapply(res,"[[","p")),file.path("results", "RQ2", paste0(tag,"_p.csv")),row.names=FALSE)
  do.call(rbind,out)
}
source("comparisons.R")
inputs <- real_inputs()
C <- assess(inputs$cptac,as.integer(inputs$cptac$truth),"CPTAC",1)
P <- assess(inputs$pe,as.integer(inputs$pe$truth),"PE",1)
write.csv(t(inputs$splits),"results/RQ2/mock_splits.csv",row.names=FALSE)
M <- do.call(rbind,lapply(seq_along(inputs$mock),function(j){
  d <- inputs$mock[[j]]
  assess(d,as.integer(d$truth),"Mock",j)
}))
write.csv(rbind(C,P,M),"results/RQ2/real_results.csv",row.names=FALSE)
