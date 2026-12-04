# ============================================================
# Rank-basierter gerichteter Trendtest unter MCAR (univariat)
# mit drei Varianzschätzern: perm, sand, ht
#unabhängig!
# ============================================================

# ---------------------------
# Testfunktion
# ---------------------------

library(dplyr)
library(xtable)
library(openxlsx)

trend_test_mcar <- function(y, group, lambda = NULL, var.type=NULL,
                            pi = NULL, n_per_group = NULL) {
  
  
  if (is.null(lambda)) lambda <- rep(1L, length(y))
  stopifnot(length(y) == length(group), length(y) == length(lambda))
  
  # nur beobachtete Werte
  keep <- (lambda == 1L) & !is.na(y) & !is.na(group)
  if (!any(keep)) return(list(T = NA_real_, p = NA_real_))
  
  y_obs <- y[keep]
  g_all <- group[keep]
  
  # Gruppen 1..k
  groups <- sort(unique(group))
  g_idx  <- as.integer(factor(g_all, levels = groups))
  k <- length(groups)
  
  #Gruppengrößen
  if (is.null(n_per_group)) {
    ni_nominal <- tabulate(as.integer(factor(group, levels = groups)), nbins = k)
  } else {
    if (length(n_per_group) == 1L) ni_nominal <- rep(n_per_group, k) else ni_nominal <- n_per_group
  }
  
  N <- length(y_obs)
  if (N <= 1) return(list(T = NA_real_, p = NA_real_))
  
  # Midranks
  R <- rank(y_obs, ties.method = "average")
  Rbar <- (N + 1) / 2
  
  # Beobachtete Gruppengrößen
  ni_obs <- tabulate(g_idx, nbins = k)
  
  # Gewichte w_i basierend auf beobachteten ni_obs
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
  if (any(is.na(pi_vec)) || any(pi_vec <= 0)) return(list(T = NA_real_, p = NA_real_))
  m <- ni_nominal * pi_vec 
  # from zeta = 1/ pi = mi/lambda_i -> lambda_i = mi*pi (i.e. we estimate the lambda_i??) 
  #i.e. those are the expected counts and for w we use the observed ones
  # why? Justify? 

  
  # U-Statistik
  sumR <- tapply(R, g_idx, sum)
  sumR <- as.numeric(sumR)
  if (length(sumR) < k) {
    temp <- numeric(k)
    temp[as.integer(names(sumR))] <- sumR
    sumR <- temp
  }
  U <- sum(w * (sumR - ni_obs * Rbar))
  
  # Rangvarianz
  VR_hat <- var(R)
  
  # Varianzschätzer
  if (var.type == "perm") {
    varU <- VR_hat * (N / (N - 1)) * sum(ni_obs * (w^2))
  } else if (var.type == "sand") {
    if (any(ni_obs < 2L)) return(list(T = NA_real_, p = NA_real_))
    S2i <- sapply(seq_len(k), function(i) {
      idx <- which(g_idx == i)
      ri  <- R[idx]
      sum((ri - mean(ri))^2) / (length(ri) - 1)
    })
    varU <- sum(ni_obs * (w^2) * S2i)
  } else if (var.type == "ht") {
    # HT: m_i = n_i * pi_i
    
    #zeta <- 1/pi_vec
    zeta <- ni_nominal/ni_obs
    varU <- VR_hat * (N / (N - 1)) * sum(ni_obs *zeta^2*(w^2))
    
    U <- sum(w * zeta*(sumR - ni_obs*Rbar))
  }
  
  if (!is.finite(varU) || varU <= 0) return(list(Test = NA_real_, p = NA_real_))
  Test <- U / sqrt(varU)
  
  p <- 1 - pnorm(Test)
  
  data.frame(Test = Test, p = p,var.type = var.type)
}

# ---------------------------
# Simulation
# ---------------------------
simulate_once <- function(n, k, pi_obs, step_effect,
                          distribution = "normal") {
  group <- rep(1:k, each = n)
  if(distribution == "normal"){
    mu <- step_effect * (0:(k - 1))
    y  <- rnorm(k * n, mean = rep(mu, each = n), sd = 1)
  } else if (distribution =="exp"){
    mean_exp <- 1 + step_effect * (0:(k - 1))
    rate <- 1 / mean_exp
    y <- rexp(k * n, rate = rep(rate, each = n))
  }
  lambda <- rbinom(length(y), 1, prob = pi_obs)
  
  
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
                          distribution = c("normal", "exp")) {
  distribution <- match.arg(distribution)
  
  kept <- 0L; rej_perm <- rep(0L, 1); rej_sand <- rep(0L, 1); rej_ht <- rep(0L, 1); tries <- 0L
  while (kept < B && tries < max_tries) {
    tries <- tries + 1L
    out <- simulate_once(n=n, k=k, pi_obs=pi_obs, step_effect=step_effect, 
                         distribution = distribution)
    
    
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

#Calculate one scenario
simulate_rate(B = 2000, n = 10, k = 4, pi_obs = 0.9,
              step_effect = 0, alpha = 0.05,
              distribution = "exp")



# ---------------------------
# Grid for different scenarios
# ---------------------------
set.seed(2025)

ks   <- c(3,4)
ns   <- c(10, 50, 100)
pis  <- list(rep(0.9,4), rep(0.7,4), rep(0.5,4), c(0.9, 0.7, 0.5, 0.2), c(0.9, 0.7, 0.2, 0.2))
effs <- c(0.00, 0.25, 0.50)
dists <- c("normal", "exp")


grid <- expand.grid(k = ks, n = ns,  step = effs,
                    pi = seq_along(pis),
                    dist = dists,
                    stringsAsFactors = FALSE)

res_list <- lapply(seq_len(nrow(grid)), function(i) {
  k   <- grid$k[i]
  n   <- grid$n[i]
  pi0 <- pis[[grid$pi[i]]]
  eff <- grid$step[i]
  d <- grid$dist[i]
  if (length(pi0) < k) pi0 <- rep(pi0[1], k)
  if (length(pi0) > k) pi0 <- pi0[1:k]
  
  sim <- simulate_rate(B = 2000, n = n, k = k, pi_obs = pi0,
                       step_effect = eff, alpha = 0.05,
                       distribution = d)
  
  data.frame(
    k = k, n = n, pi_obs =  paste0(round(pi0,2), collapse=","), 
    scenario = if (eff == 0) "Type I error" else "Power",
    effect_per_step = eff,
    perm = sim$rate[1],
    sand = sim$rate[2],
    ht = sim$rate[3],
    distribution = d,
    reps_used = sim$kept,
    tries = sim$tries
  )
})

results <- do.call(rbind, res_list)

results <- do.call(rbind, res_list) %>% 
  mutate(pi_obs = ifelse(pi_obs %in% c("0.9,0.9,0.9",
                                       "0.9,0.9,0.9,0.9"),0.9, pi_obs),
         pi_obs = ifelse(pi_obs %in% c("0.7,0.7,0.7",
                                       "0.7,0.7,0.7,0.7"),0.7, pi_obs),
         pi_obs = ifelse(pi_obs %in% c("0.5,0.5,0.5",
                                       "0.5,0.5,0.5,0.5"),0.5, pi_obs),
         pi_obs = ifelse(pi_obs %in% c("0.2,0.2,0.2",
                                       "0.2,0.2,0.2,0.2"),0.2, pi_obs),
         pi_obs = ifelse(pi_obs %in% c("1,1,1",
                                       "1,1,1,1"),1, pi_obs))

results <- results[order(results$scenario, 
                         results$k, results$n,
                         results$pi_obs, results$effect_per_step), ] %>% 
  arrange(pi_obs)


print(xtable((results %>% 
                filter(distribution=="normal") %>% 
                mutate(distribution=NULL))[,1:8], type = "latex", digits=c(0,0,0,0,0,2,4,4, 4)),
      include.rownames = F)

print(xtable((results %>% 
                filter(distribution=="exp") %>% 
                mutate(distribution=NULL))[,1:8], type = "latex", digits=c(0,0,0,0,0,2,4,4, 4)),
      include.rownames = F)

