# Standalone comparisons using the same two-group designs, labels and seeds.
source("RQ1/design.R")
source("RQ1/two_group.R")
suppressPackageStartupMessages(library(edgeR))
outdir <- "results/RQ3"
dir.create(outdir,showWarnings=FALSE,recursive=TRUE)

filter_detection <- function(y,n) rowSums(y>0)>=2 & rowSums(y==n)<ncol(y)

# Fixed specification for every arm. Store warnings and errors with dataset IDs.
edge_fit <- function(d,tmm=FALSE,trend=FALSE) {
  Y <- d$Y
  z <- data.frame(est=rep(NA_real_,nrow(Y)),se=NA_real_,df=NA_real_,
                  p=NA_real_,excess=NA_real_,disp=NA_real_)
  notes <- character()
  problem <- ""
  ans <- tryCatch(withCallingHandlers({
    obj <- DGEList(Y)
    off <- numeric(ncol(Y))
    if(tmm){
      obj <- normLibSizes(obj,method="TMM")
      off <- log(obj$samples$lib.size*obj$samples$norm.factors)
      off <- off-mean(off)
    }
    obj <- scaleOffset(obj,outer(log(d$n),off,"+"))
    fit <- glmQLFit(obj,model.matrix(~d$x),legacy=FALSE,abundance.trend=trend)
    test <- glmQLFTest(fit,contrast=c(0,1))
    z$est <- test$table$logFC*log(2)
    z$p <- test$table$PValue
    z$df <- test$df.total
    z$disp <- fit$var.post
    z$excess <- rowMeans(fit$fitted.values>d$n+1e-6)
    z
  },warning=function(w) {
    notes <<- unique(c(notes,conditionMessage(w)))
    invokeRestart("muffleWarning")
  }),error=function(e) {
    problem <<- conditionMessage(e)
    z$p <- NA_real_
    z
  })
  list(result=ans,warning=paste(notes,collapse=" | "),error=problem)
}

compare_methods <- function(d,tag,iter) {
  rows <- list()
  for(filtered in c(FALSE,TRUE)) {
    keep <- if(filtered) filter_detection(d$Y,d$n) else rep(TRUE,length(d$n))
    s <- list(Y=d$Y[keep,,drop=FALSE],n=d$n[keep],x=d$x)
    b <- rawfit(s)
    f <- lr_fit(s)
    none <- edge_fit(s)
    norm <- edge_fit(s,TRUE)
    methods <- list(baseline=test_all(b),Clean=test_all(b,bound=FALSE,clean=TRUE),
                    firth_qplr=lr_test(f),FirthClean=lr_test(f,clean=TRUE),
                    edgeR_none=none$result,edgeR_TMM=norm$result)
    for(m in names(methods)) {
      name <- paste0(m,if(filtered) "_filt" else if(startsWith(m,"edgeR")) "" else "_all")
      z <- methods[[m]]
      note <- switch(m,edgeR_none=none,edgeR_TMM=norm,list(warning="",error=""))
      p <- rep(NA_real_,length(keep))
      p[keep] <- z$p
      tests <- evaluate_tests(p)
      meta <- data.frame(dataset=tag,iter,method=name,
                         warning=note$warning,error=note$error,
                         above_n=if(is.null(z$excess)) NA_real_ else mean(z$excess))
      if(is.null(d$type)) {
        rows[[name]] <- cbind(meta,real_summary(p,d$truth,keep))
      } else {
        null <- d$type=="null"
        a <- simulation_metrics(tests,null,d$type=="moderate",d$type=="onoff")
        n1 <- null & tests$valid & d$n==1
        n30 <- null & tests$valid & d$n==30
        rows[[name]] <- data.frame(meta,n_tested=sum(tests$valid),
          removed=sum(!keep),failed=sum(keep & !tests$valid),t(a),
          single=mean(tests$raw05[n1]),many=mean(tests$raw05[n30]))
      }
    }
  }
  do.call(rbind,rows)
}

# In the balanced sensitivity analysis swap the two group logits of half
# the alternatives in each effect class and peptide-count stratum.
simulate_comparison <- function(k,r,balanced) {
  setting <- sim_settings[k,]
  if(!balanced) {
    x <- sim_one(setting$nPerGroup,setting$sdPep,setting$sdSample,k,r)
    prot <- x$prot
    sim <- x$sim
  } else {
    set.seed(k*1000+r)
    prot <- sim_proteins()
    flip <- prot$type!="null" & seq_len(nrow(prot))%%2==0
    prot$alpha[flip] <- prot$alpha[flip]+prot$beta[flip]
    prot$beta[flip] <- -prot$beta[flip]
    sim <- simulate_dataset(nrow(prot),setting$nPerGroup,prot$npep,prot$alpha,
                             prot$beta,setting$sdPep,setting$sdSample)
  }
  compare_methods(list(Y=sim$y,n=sim$n,x=sim$x,type=prot$type),
                  paste0(setting$setting,if(balanced)"_balanced" else ""),r)
}

summarise_rq3 <- function(x) {
  do.call(rbind,lapply(split(x,list(x$dataset,x$method),drop=TRUE),function(z){
    ok <- z$n_tested>0 & z$failed==0
    avg <- function(y) if(any(ok)) mean(y[ok]) else NA_real_
    mc <- function(y) if(sum(ok)>1) sd(y[ok])/sqrt(sum(ok)) else NA_real_
    data.frame(setting=z$dataset[1],method=z$method[1],runs=nrow(z),ok=sum(ok),
       proteins_tested=mean(z$n_tested),removed=mean(z$removed),failed=mean(z$failed),
       type1_05=avg(z$type5),type1_01=avg(z$type1),FDP=avg(z$fdp),
       pow_mod=avg(z$modAll),pow_onoff=avg(z$swAll),mcse05=mc(z$type5),
       mcseFDR=mc(z$fdp),mcseOn=mc(z$swAll),single=avg(z$single),
       many=avg(z$many),above_n=avg(z$above_n))
  }))
}

export <- function(x,name) write.csv(x,file.path(outdir,paste0(name,".csv")),row.names=FALSE)
inputs <- real_inputs()
# Reproduce the old specification separately. A failed fit has no FPR or power.
trend_check <- do.call(rbind,lapply(c("pe","cptac"),function(name) {
  z <- edge_fit(inputs[[name]],trend=TRUE)
  data.frame(dataset=name,warning=z$warning,error=z$error,
             real_summary(z$result$p,inputs[[name]]$truth))
}))
export(trend_check,"trend_check")

sim <- do.call(rbind,lapply(c(4,6),function(k) {
  message("Running setting ",sim_settings$setting[k])
  do.call(rbind,lapply(c(FALSE,TRUE),function(b)
    do.call(rbind,lapply(seq_len(sim_R),function(r) simulate_comparison(k,r,b)))))
}))
saveRDS(sim,file.path(outdir,"sim_rq3.rds"))
export(sim,"simulation_runs")
export(summarise_rq3(sim),"sim_rq3_summary")
real <- list(pe=compare_methods(inputs$pe,"pe",1),
             cptac=compare_methods(inputs$cptac,"cptac",1),
             mock=lapply(seq_along(inputs$mock),function(i)
               compare_methods(inputs$mock[[i]],"mock",i)))
saveRDS(real,file.path(outdir,"real_rq3.rds"))
export(real$pe,"real_rq3_pe")
export(real$cptac,"real_rq3_cptac")
export(do.call(rbind,real$mock),"mock_runs")
export(mock_summary(real$mock),"mock_rq3")
print(table(sim$failed))
print(table(do.call(rbind,real$mock)$failed))
