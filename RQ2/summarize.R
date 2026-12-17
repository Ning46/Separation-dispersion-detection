E <- readRDS("results/RQ2/experiments.rds")
stopifnot(length(E)==7)
raw <- do.call(rbind,lapply(E,"[[","scores"))
summ <- function(r){
  vals <- r[,4:ncol(r)]
  data.frame(scenario=r$scenario[1],method=r$method[1],runs=nrow(r),
             t(colMeans(vals,na.rm=TRUE)),t(setNames(sapply(vals,sd,na.rm=TRUE)/sqrt(nrow(r)),paste0(names(vals),"_MCSE"))))
}
summary_table <- do.call(rbind,lapply(split(raw,list(raw$method,raw$scenario)),summ))
write.csv(summary_table,"results/RQ2/simulation.csv",row.names=FALSE)
strata <- do.call(rbind,lapply(names(E),function(a){
  t <- E[[a]]$tab
  do.call(rbind,lapply(1:8,function(m){
    data.frame(scenario=a,method=colnames(t)[m],stratum=rownames(t),n0=t[,m],
               type5=t[,m+8]/t[,m],type1=t[,m+16]/t[,m])
  }))
}))
write.csv(strata,"results/RQ2/strata.csv",row.names=FALSE)
histogram <- do.call(rbind,lapply(names(E),function(a)data.frame(scenario=a,upper=(1:20)/20,E[[a]]$hist)))
write.csv(histogram,"results/RQ2/null_histogram.csv",row.names=FALSE)
print(summary_table[summary_table$scenario%in%c("Both","Mid5","Run"),c("scenario","method","type5","type1","fdp","modAll","swAll","fail")],digits=3)
