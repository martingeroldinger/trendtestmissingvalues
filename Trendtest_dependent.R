# ---------------------------
# Packages
# ---------------------------
if (!requireNamespace("MASS", quietly = TRUE)) install.packages("MASS")
if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
library(MASS)
library(openxlsx)
library(ggplot2)
library(dplyr)
library(tidyr)

inv_logit <- function(x) 1 / (1 + exp(-x))

# ---------------------------
# Trend test for dependent/block design (HT-consistent -> estimator only for dependent)
# ---------------------------
trend_test_dependent_ht <- function(X_mat, lambda_mat, w = NULL,
                                    pi_vec = NULL,
                                    zeta_max = 50, zeta_min = 1e-3,
                                    tol = 1e-12) {
  # X_mat: b x n ; lambda_mat same dims
  if (!all(dim(X_mat) == dim(lambda_mat))) stop("dims mismatch")
  b <- nrow(X_mat); n <- ncol(X_mat)
  if (is.null(w)) w <- (1:b) - (b + 1)/2
  
  obs_idx <- which(lambda_mat == 1, arr.ind = TRUE)
  if (nrow(obs_idx) == 0) return(list(T = NA_real_, p = NA_real_, reason = "no observed"))
  
  # observed ranks
  y_obs <- numeric(nrow(obs_idx))
  for (i in seq_len(nrow(obs_idx))) y_obs[i] <- X_mat[ obs_idx[i,1], obs_idx[i,2] ]
  R_obs <- rank(y_obs, ties.method = "average")
  N_lambda <- length(R_obs)
  if (N_lambda <= 1) return(list(T = NA_real_, p = NA_real_, reason = "too few observed"))
  
  # assemble R_mat
  R_mat <- matrix(NA_real_, nrow = b, ncol = n)
  for (i in seq_len(nrow(obs_idx))) {
    j <- obs_idx[i,1]; k <- obs_idx[i,2]
    R_mat[j,k] <- R_obs[i]
  }
  lambda_j <- rowSums(lambda_mat)
  if (any(lambda_j == 0)) return(list(T = NA_real_, p = NA_real_, reason = "empty level"))
  
  # compute zeta: prefer known pi_vec, otherwise plug-in
  # if (!is.null(pi_vec)) {
  #   if (length(pi_vec) == 1) pi_vec <- rep(pi_vec, b)
  #   zeta <- 1 / pi_vec
  # } else {
    pi_hat <- lambda_j / n
    # protect against zero or extremely small pi_hat
    # pi_hat[pi_hat <= 0] <- NA_real_
    zeta <- 1 / pi_hat
  # }
  # # stabilize zeta
  # zeta[is.na(zeta)] <- zeta_max
  # zeta <- pmin(pmax(zeta, zeta_min), zeta_max)
  
  # HT-centered global rank mean
  # m_j = n * pi_j (if pi known) or n * pi_hat (plug-in)
  if (!is.null(pi_vec)) m_j <- n * pi_vec else m_j <- pmax(lambda_j, 1)  # fallback
  denom <- sum(m_j)
  # sum_j zeta_j * sum_{k observed} R_jk
  sum_zR <- numeric(b)
  for (j in seq_len(b)) {
    idx_k <- which(lambda_mat[j,] == 1)
    if (length(idx_k) > 0) sum_zR[j] <-  sum(R_mat[j, idx_k], na.rm = TRUE)
  }
  Rbar_HT <- sum(sum_zR) / denom
  
  # build Psi (b x n): zeta_j * (R_jk - Rbar_HT) for observed, 0 else
  Psi <- matrix(0, nrow = b, ncol = n)
  for (k in seq_len(n)) {
    for (j in seq_len(b)) {
      if (lambda_mat[j,k] == 1L) Psi[j,k] <- zeta[j] * (R_mat[j,k] - Rbar_HT)
    }
  }
  # U^{HT} using same w (if you want expected-group-scores tilde w, plug them instead)
  U <- sum(w * rowSums(Psi, na.rm = TRUE))
  
  # center rows (subtract row means)
  barPsi <- rowMeans(Psi)
  Psi_centered <- sweep(Psi, 1, barPsi, "-")
  if (n <= 1) return(list(T = NA_real_, p = NA_real_, reason = "n<=1"))
  Vhat <- (Psi_centered %*% t(Psi_centered)) / (n - 1)
  VarUhat <- as.numeric(n * crossprod(w, Vhat %*% w))
  if (!is.finite(VarUhat) || VarUhat <= tol) return(list(T = NA_real_, p = NA_real_, reason = "VarUhat bad"))
  
  Tstat <- U / sqrt(VarUhat)
  pval <- 1 - pnorm(Tstat)
  list(T = Tstat, p = pval, U = U, VarUhat = VarUhat,
       lambda_j = lambda_j, N_lambda = N_lambda, zeta = zeta, Rbar_HT = Rbar_HT)
}

# ---------------------------
# MCAR simulation per subject/block
# ---------------------------
simulate_once_dep <- function(n, b, pi_vec = 0.8, step_effect = 0, rho = 0.3, cor_type = "AR1",
                              distribution = NA) {
  if (length(pi_vec) == 1) pi_vec <- rep(pi_vec, b)
  mu_j <- step_effect * (0:(b-1))
  mean_exp <- 1 + mu_j
  rate <- 1 / mean_exp
  if (cor_type == "AR1") Sigma <- outer(1:b, 1:b, function(i,j) rho^abs(i-j))
  else { Sigma <- matrix(rho, b,b); diag(Sigma) <- 1 }
  
  X_mat <- matrix(NA_real_, nrow = b, ncol = n)
  lambda_mat <- matrix(0L, nrow = b, ncol = n)
  for (k in seq_len(n)) {
    if(distribution == "normal"){
    xk <- as.numeric(MASS::mvrnorm(1, mu = mu_j, Sigma = Sigma))
    } else if(distribution == "exp"){
      z <- MASS::mvrnorm(1,
                         mu = rep(0, b),
                         Sigma = Sigma)
      u <- pnorm(z)
      
      xk <- qexp(u, rate = rate)
    }
    X_mat[,k] <- xk
    lambda_mat[,k] <- rbinom(b, 1, pi_vec)
  }
  
  trend_test_dependent_ht(X_mat, lambda_mat)
}

# ---------------------------
# Run B replicates
# ---------------------------
simulate_rate_dep <- function(B = 2000, n, b, pi_vec = 0.8, step_effect = 0,
                              rho = 0.3, cor_type = "AR1", alpha = 0.05, max_tries = 50*B,
                              distribution = c("normal", "exp")) {
  distribution <- match.arg(distribution)
  kept <- 0L; rej <- 0L; tries <- 0L
  while (kept < B && tries < max_tries) {
    tries <- tries + 1L
    out <- simulate_once_dep(n, b, pi_vec, step_effect, rho, cor_type,
                             distribution = distribution)
    if (!is.na(out$p)) {
      kept <- kept + 1L
      if (out$p < alpha) rej <- rej + 1L
    }
  }
  list(rate = if (kept>0) rej/kept else NA_real_, kept = kept, tries = tries)
}

# ---------------------------
# Grid-simulation
# ---------------------------
set.seed(2025)
bs   <- c(3, 4)
ns   <- c(10, 50, 100)
pis  <- list(rep(0.9,4), rep(0.7,4), rep(0.5,4), c(0.9, 0.7, 0.5, 0.2),c(0.9, 0.7, 0.2, 0.2))
#pis  <- 1
rhos <- c(0.0, 0.3, 0.6)
effs <- c(0.0, 0.25, 0.5)
Bsim <- 5000
dists <- c("exp", "normal")

grid <- expand.grid(b = bs, n = ns, rho = rhos, eff = effs, pi_group = seq_along(pis),
                    dist = dists, stringsAsFactors = FALSE)

res_list <- lapply(seq_len(nrow(grid)), function(i) {
  b_i <- grid$b[i]; n_i <- grid$n[i]; rho_i <- grid$rho[i]; eff_i <- grid$eff[i]; dist_i <- grid$dist[i]
  pi_vec_i <- pis[[grid$pi_group[i]]]
  if (length(pi_vec_i) < b_i) pi_vec_i <- rep(pi_vec_i[1], b_i)
  if (length(pi_vec_i) > b_i) pi_vec_i <- pi_vec_i[1:b_i]
  
  sim <- simulate_rate_dep(B = Bsim, n = n_i, b = b_i, pi_vec = pi_vec_i,
                           step_effect = eff_i, rho = rho_i,
                           distribution = dist_i)
  data.frame(b = b_i, n = n_i, rho = rho_i, pi = paste0(round(pi_vec_i,2), collapse=","),
             effect_per_step = eff_i,
             scenario = if (eff_i==0) "Type I error" else "Power",
             reject_rate = sim$rate, reps_used = sim$kept, tries = sim$tries,
             distribution = dist_i,
             stringsAsFactors = FALSE)
})

results_dep <- do.call(rbind, res_list)

results <- results_dep %>% 
  pivot_wider(id_cols=c(b, n,rho, pi, distribution), values_from = reject_rate,
              names_from = effect_per_step) %>% 
  rename(Type_1_Error = `0`,
         Power_Effect_0.25 = `0.25`,
         Power_Effect_0.5 = `0.5`) %>% 
  mutate(pi = ifelse(pi %in% c("0.9,0.9,0.9",
                               "0.9,0.9,0.9,0.9"),0.9, pi),
         pi = ifelse(pi %in% c("0.7,0.7,0.7",
                               "0.7,0.7,0.7,0.7"),0.7, pi),
         pi = ifelse(pi %in% c("0.5,0.5,0.5",
                               "0.5,0.5,0.5,0.5"),0.5, pi),
         pi = ifelse(pi %in% c("0.2,0.2,0.2",
                               "0.2,0.2,0.2,0.2"),0.2, pi),
         pi = ifelse(pi %in% c("1,1,1",
                               "1,1,1,1"),1, pi))

print(xtable(results %>% 
               filter(distribution=="exp") %>% 
               mutate(distribution=NULL), type = "latex", digits=c(0,0,0,1,0, 4,4,4)),
      include.rownames = F)

print(xtable(results %>% 
               filter(distribution=="normal")%>% 
               mutate(distribution=NULL), type = "latex", digits=c(0,0,0,1,0, 4,4,4)),
      include.rownames = F)

# ---------------------------
# Save results
# ---------------------------
wb <- createWorkbook()
addWorksheet(wb, "Results")
writeData(wb, "Results", results_dep)
saveWorkbook(wb, "TrendTest_Dependent_Results_neuerzähler.xlsx", overwrite = TRUE)
print(head(results_dep))

