source("RQ2/models.R")
assess <- function(d,lab,tag,iter){
  res <- pipeline(d)
  out <- lapply(names(res),function(m){
    t <- res[[m]]
    tests <- evaluate_tests(t$p)
    test <- tests$valid
    sel <- tests$reject
    null <- test & lab==0 & !is.na(lab)
    pos <- test & lab==1 & !is.na(lab)
    data.frame(dataset=tag,iter,method=m,n=sum(test),removed=sum(is.na(t$sep)),
      fail=sum(!test & !is.na(t$sep)),nneg=sum(null),npos=sum(pos),neg5=mean(tests$raw05[null]),
      neg1=mean(tests$raw01[null]),pos5=sum(tests$raw05[pos]),BH=sum(sel),
      BHneg=sum(sel&null),BHpos=sum(sel&pos),hit=mean(t$hit[test]),
      sep=mean(t$sep[test]%in%c("complete","quasi")),flat=mean(t$sep[test]=="flat"),
      complete=mean(t$sep[pos]=="complete"))
  })
  if(iter==1) write.csv(data.frame(id=rownames(d$Y),label=lab,n=d$n,sapply(res,"[[","p")),file.path("results", "RQ2", paste0(tag,"_p.csv")),row.names=FALSE)
  do.call(rbind,out)
}
a <- readRDS("results/cptac.rds")
d <- collapse_D(a$D,a$id,a$group)
C <- assess(d,as.numeric(grepl("_UPS$",rownames(d$Y))),"CPTAC",1)
print(C)
a <- readRDS("results/pe.rds")
i <- a$group%in%c("a","b")
d <- collapse_D(a$D[,i],a$id,as.integer(a$group[i]=="b"))
lab <- rep(NA_real_,length(d$n))
if(file.exists("results/RQ2/species.csv")){
  sp <- read.csv("results/RQ2/species.csv")
  tax <- sp$tax[match(rownames(d$Y),sp$id)]
  lab[tax==9606 & !is.na(tax)] <- 0
  lab[tax==83333 & !is.na(tax)] <- 1
}
P <- assess(d,lab,"PE",1)
print(P)
set.seed(725)
a <- readRDS("results/mock.rds")
combs <- combn(9,4)
splits <- combs[,sample(ncol(combs),30)]
write.csv(t(splits),"results/RQ2/mock_splits.csv",row.names=FALSE)
M <- do.call(rbind,lapply(1:ncol(splits),function(j){
  d <- collapse_D(a$D,a$id,as.integer(1:9 %in% splits[,j]))
  assess(d,rep(0,length(d$n)),"Mock",j)
}))
print(aggregate(cbind(n,neg5,neg1,BH,anyBH=BH>0)~method,M,mean))
write.csv(rbind(C,P,M),"results/RQ2/real_results.csv",row.names=FALSE)
