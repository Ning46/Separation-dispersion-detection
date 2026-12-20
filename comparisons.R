# Shared contrasts and accession-level labels. Keep n from the whole pe experiment.
real_inputs <- function() {
  pe <- readRDS("results/inputs/pe.rds")
  a <- readRDS("results/inputs/cptac.rds")
  m <- readRDS("results/inputs/mock.rds")
  i <- pe$group %in% c("a","e")
  p <- collapse_D(pe$D[,i], pe$id, as.integer(pe$group[i]=="e"))
  ids <- rownames(p$Y)
  sp <- read.csv("results/RQ2/species.csv")
  tax <- sp$tax[match(ids, sp$id)]
  stopifnot(!anyDuplicated(sp$id), all(tax %in% c(83333,9606)),
            all(p$Y == pe$Y[ids,i]), all(p$n == pe$n[match(ids,rownames(pe$Y))]),
            all(table(p$x)==4), length(ids)==100, sum(tax==83333)==30)
  p$truth <- tax==83333
  ct <- collapse_D(a$D, a$id, a$group)
  ct$truth <- grepl("_UPS$",rownames(ct$Y))
  stopifnot(all(grepl("_(UPS|YEAST)$",rownames(ct$Y))), all(table(ct$x)==3))
  set.seed(725)
  comb <- combn(ncol(m$D),4)
  splits <- comb[,sample(ncol(comb),30)]
  mock <- lapply(seq_len(ncol(splits)), function(j) {
    d <- collapse_D(m$D,m$id,as.integer(seq_len(ncol(m$D)) %in% splits[,j]))
    d$truth <- rep(FALSE,length(d$n))
    d
  })
  list(pe=p, cptac=ct, mock=mock, splits=splits)
}

# Counts for an empty test family are undefined. Retain the reason for missing tests.
real_summary <- function(p, truth, kept=rep(TRUE,length(p))) {
  z <- evaluate_tests(p)
  pos <- z$valid & truth
  neg <- z$valid & !truth
  count <- function(b) if(any(z$valid)) sum(b) else NA_integer_
  data.frame(n_tested=sum(z$valid), removed=sum(!kept), failed=sum(kept & !z$valid),
             n_pos=sum(pos), n_neg=sum(neg),
             raw05_pos=count(z$raw05 & pos), raw05_neg=count(z$raw05 & neg),
             BH05_pos=count(z$reject & pos), BH05_neg=count(z$reject & neg),
             fp_rate_neg=if(any(neg)) mean(z$raw05[neg]) else NA_real_,
             anyBH=if(any(z$valid)) as.numeric(any(z$reject)) else NA_real_)
}

mock_summary <- function(tables) {
  d <- do.call(rbind,tables)
  do.call(rbind,lapply(split(d,d$method),function(x){
    cols <- c("n_tested","removed","failed","raw05_neg","BH05_neg","fp_rate_neg","anyBH")
    data.frame(method=x$method[1], splits_ok=sum(x$n_tested>0),
               t(colMeans(x[cols],na.rm=TRUE)))
  }))
}
