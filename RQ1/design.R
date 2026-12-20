simulate_dataset <- function(nProt, nPerGroup, npep, alpha, beta, sdPep, sdSample) {
  x <- rep(0:1, each = nPerGroup)
  u <- rnorm(length(x), 0, sdSample) # shared by all proteins
  y <- t(sapply(seq_len(nProt), function(i){
    b <- rnorm(npep[i], 0, sdPep)
    eta <- outer(alpha[i] + b, beta[i] * x + u, "+")
    colSums (matrix(rbinom(length(eta), 1, plogis(eta)), nrow = npep[i]))
  }))
  list(y = y, n = npep, x = x, truth = beta != 0)
}

sim_proteins <- function(nNull = 300, nMod = 100, nOnOff = 100,
                         npep_levels = c(1, 2, 5, 10, 30), beta_mod = 1.5,
                         beta_onoff = 7) {
  type <- rep(c("null", "moderate", "onoff"), c(nNull, nMod, nOnOff))
  npep <- unlist(lapply(c(nNull, nMod, nOnOff),
                        function(k) rep(npep_levels, length.out = k)))
  alpha <- ifelse(type == "onoff", runif(length(type), -6, -4), runif(length(type), -3, 3))
  beta <- c(null = 0, moderate = beta_mod, onoff = beta_onoff)[type]
  data.frame(type = type, npep = npep, alpha = alpha, beta = unname(beta))
}

# One simulated dataset, reproducible from (seed, r). RQ3 calls this too, so
# that RQ1 and RQ3 methods are compared on exactly the same datasets.
sim_one <- function(nPerGroup, sdPep, sdSample, seed, r, ...) {
  set.seed(seed * 1000 + r)
  prot <- sim_proteins(...)
  sim <- simulate_dataset(nrow(prot), nPerGroup, prot$npep, prot$alpha,
                          prot$beta, sdPep, sdSample)
  list(prot = prot, sim = sim, X = model.matrix(~ factor(sim$x)))
}

sim_settings <- data.frame(
  setting   = c("A", "B", "C", "D", "E", "F"),
  nPerGroup = c(3, 3, 3, 3, 5, 10),
  sdPep     = c(0, 1, 3, 1, 1, 1),
  sdSample  = c(0, 0, 0, 0.5, 0.5, 0.5))
sim_R <- 20
