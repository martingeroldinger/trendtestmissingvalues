# Rank based trend test under MCAR simulation - independent setting

library(dplyr)
library(xtable)
library(openxlsx)

trend_test_mcar <- function(y, group, lambda = NULL, var.type=NULL,
                            pi = NULL, n_per_group = NULL) {
  
  
  if (is.null(lambda)) lambda <- rep(1L, length(y))
  stopifnot(length(y) == length(group), length(y) == length(lambda))
  
  keep <- (lambda == 1L) & !is.na(y) & !is.na(group)
  if (!any(keep)) return(list(Test = NA_real_, p = NA_real_))
  
  y_obs <- y[keep]
  g_all <- group[keep]
  
  groups <- sort(unique(group))
  g_idx  <- as.integer(factor(g_all, levels = groups))
  k <- length(groups)
  
  if (is.null(n_per_group)) {
    ni_nominal <- tabulate(as.integer(factor(group, levels = groups)), nbins = k)
  } else {
    if (length(n_per_group) == 1L) ni_nominal <- rep(n_per_group, k) else ni_nominal <- n_per_group
  }
  
  N <- length(y_obs)
  if (N <= 1) return(list(Test = NA_real_, p = NA_real_))
  
  R <- rank(y_obs, ties.method = "average")
  Rbar <- (N + 1) / 2
  
  ni_obs <- tabulate(g_idx, nbins = k)
  
  csum <- c(0L, cumsum(ni_obs))
  w <- numeric(k)
  for (i in seq_len(k)) {
    before <- csum[i]
    after  <- N - csum[i + 1L]
    w[i] <- 0.5 * (before - after)
  }
  
  cs   <- cumsum(ni_nominal)
  w_ht <- 0.5 * ((cs - ni_nominal) - (sum(ni_nominal) - cs))
  
  
  if (is.null(pi)) {
    pi_vec <- ifelse(ni_nominal > 0, ni_obs / ni_nominal, NA_real_)
  } else {
    if (length(pi) == 1L) pi_vec <- rep(pi, k) else pi_vec <- pi
  }
  if (any(is.na(pi_vec)) || any(pi_vec <= 0)) return(list(Test = NA_real_, p = NA_real_))
  m <- ni_nominal * pi_vec 

  
  # U
  sumR <- tapply(R, g_idx, sum)
  sumR <- as.numeric(sumR)
  if (length(sumR) < k) {
    temp <- numeric(k)
    temp[as.integer(names(sumR))] <- sumR
    sumR <- temp
  }
  U <- sum(w * (sumR - ni_obs * Rbar))
  
  VR_hat <- mean((R - Rbar)^2)
  
  # variances
  if (var.type == "perm") {
    varU <- VR_hat * (N / (N - 1)) * sum(ni_obs * (w^2))
  } else if (var.type == "sand") {
    if (any(ni_obs < 2L)) return(list(Test = NA_real_, p = NA_real_))
    S2i <- sapply(seq_len(k), function(i) {
      idx <- which(g_idx == i)
      ri  <- R[idx]
      sum((ri - mean(ri))^2) / (length(ri) - 1)
    })
    varU <- sum(ni_obs * (w^2) * S2i)
  } else if (var.type == "ht") {
    
    zeta <- ni_nominal/ni_obs
    varU <- VR_hat * (N / (N - 1)) * sum(ni_obs * zeta^2 * w_ht^2)
    U    <- sum(w_ht * zeta * (sumR - ni_obs*Rbar))
  }
  
  if (!is.finite(varU) || varU <= 0) return(list(Test = NA_real_, p = NA_real_))
  Test <- U / sqrt(varU)
  
  p <- 1 - pnorm(Test)
  
  data.frame(Test = Test, p = p,var.type = var.type)
}

# Simulation
simulate_once <- function(n, k, pi_obs, step_effect,
                          distribution = "normal", effect = "linear") {
  group <- rep(1:k, each = n)
  shift <- if (effect == "linear") step_effect * (0:(k - 1)) else c(rep(0, k - 1), step_effect * (k - 1))
  if(distribution == "normal"){
    mu <- shift
    y  <- rnorm(k * n, mean = rep(mu, each = n), sd = 1)
  } else if (distribution =="exp"){
    mean_exp <- 1 + shift
    rate <- 1 / mean_exp
    y <- rexp(k * n, rate = rep(rate, each = n))
  }
  lambda <- rbinom(length(y), 1, prob = rep(pi_obs, each = n))
  
  
  methods <- c("perm", "sand", "ht")
  
 results_methods <- bind_rows(lapply(methods, function(method) {
    trend_test_mcar(
      y, group, lambda,
      var.type = method,
      pi = pi_obs,
      n_per_group = n
    )
  }))
  
  return(results_methods)
}

simulate_rate <- function(B = 2000, n, k, pi_obs=.8, step_effect=0,
                          alpha = 0.05, max_tries = 50 * B,
                          distribution = c("normal", "exp"), effect = "linear") {
  distribution <- match.arg(distribution)

  kept <- 0L; rej_perm <- rep(0L, 1); rej_sand <- rep(0L, 1); rej_ht <- rep(0L, 1); tries <- 0L
  while (kept < B && tries < max_tries) {
    tries <- tries + 1L
    out <- simulate_once(n=n, k=k, pi_obs=pi_obs, step_effect=step_effect,
                         distribution = distribution, effect = effect)
    
    
    if (!any(is.na(out$p))) {
      kept <- kept + 1L
      if (out$p[out$var.type == "perm"] < alpha) rej_perm <- rej_perm + 1L
      if (out$p[out$var.type == "sand"] < alpha) rej_sand <- rej_sand + 1L
      if (out$p[out$var.type == "ht"]   < alpha) rej_ht   <- rej_ht + 1L
    }
  }
  rate_perm <- if (kept > 0) rej_perm / kept else NA_real_
  rate_sand <- if (kept > 0) rej_sand / kept else NA_real_
  rate_ht <- if (kept > 0) rej_ht / kept else NA_real_
  list(rate = c(rate_perm, rate_sand, rate_ht), kept = kept, tries = tries)
}

B_SIM <- 2000
ALPHA <- 0.05
ks    <- c(3, 4)
ns    <- c(10, 50, 100)
dists <- c("normal", "exp")
pis   <- list(rep(0.9, 4), rep(0.7, 4), rep(0.5, 4),
              c(0.9, 0.7, 0.5, 0.2), c(0.9, 0.7, 0.2, 0.2))

run_grid <- function(grid, effect, seed_offset) {
  do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    k <- grid$k[i]; n <- grid$n[i]; eff <- grid$step[i]; d <- grid$dist[i]
    pi0 <- pis[[grid$pi[i]]][1:k]
    set.seed(seed_offset + i)                     
    sim <- simulate_rate(B = B_SIM, n = n, k = k, pi_obs = pi0, step_effect = eff,
                         alpha = ALPHA, distribution = d, effect = effect)
    data.frame(effect_type = effect, distribution = d, k = k, n = n,
               pi_idx = grid$pi[i], pi_obs = paste(pi0, collapse = ", "),
               delta = eff, perm = sim$rate[1], sand = sim$rate[2], ht = sim$rate[3],
               reps_used = sim$kept, tries = sim$tries,
               discarded_share = 1 - sim$kept / sim$tries)
  }))
}

# Simulation 1: linear Trend 
grid_lin <- expand.grid(k = ks, n = ns, step = c(0, 0.25, 0.50), pi = seq_along(pis),
                        dist = dists, stringsAsFactors = FALSE)
res_lin <- run_grid(grid_lin, effect = "linear", seed_offset = 2025)

# Simulation 2: only one effect in sprarsely group
grid_last <- expand.grid(k = ks, n = ns, step = c(0.25, 0.50), pi = 4:5,
                         dist = dists, stringsAsFactors = FALSE)
res_last <- run_grid(grid_last, effect = "last", seed_offset = 5000)

results_all <- rbind(res_lin, res_last)
