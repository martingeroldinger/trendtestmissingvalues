# =============================================================================
# PEBLES real-data illustration 

input_file      <- "PEBLES_Extract_Loise.csv" 
output_dir      <- "pebles_trend_output"
alpha           <- 0.05
horizons        <- 4:11
b_primary       <- 9L
RUN_CALIBRATION <- TRUE                        
B_calibration   <- 5000L
set.seed(20261010)

if (!file.exists(input_file)) {
  if (interactive()) {
    message("Datei '", input_file, "' nicht im Arbeitsverzeichnis gefunden (", getwd(), "). Bitte auswählen.")
    input_file <- file.choose()
  } else stop("Datei nicht gefunden: ", input_file, " (Arbeitsverzeichnis: ", getwd(), ")")
}
output_dir <- file.path(dirname(normalizePath(input_file)), output_dir)

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

raw <- if (grepl("\\.xlsx?$", input_file, ignore.case = TRUE)) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Für .xlsx bitte install.packages('readxl') ausführen oder die .csv verwenden.")
  readxl::read_excel(input_file, col_types = "text", na = c("", "NA", "N/A", "NULL", "NaN"))
} else {
  utils::read.table(input_file, sep = ";", header = TRUE, colClasses = "character",
                    na.strings = c("", "NA", "N/A", "NULL", "NaN"), strip.white = TRUE,
                    quote = "\"", comment.char = "", fileEncoding = "UTF-8-BOM", check.names = FALSE)
}
d <- as.data.frame(raw, stringsAsFactors = FALSE)
required <- c("ID", "Review_No", "Review_Age", "Subtype", "QOLEB_total", "LIS_sev")
if (length(setdiff(required, names(d))) > 0L)
  stop("Fehlende Spalten: ", paste(setdiff(required, names(d)), collapse = ", "))

num <- function(x) suppressWarnings(as.numeric(gsub(",", ".", trimws(as.character(x)))))
d$id      <- num(d$ID)
d$review  <- num(d$Review_No)
d$age     <- num(d$Review_Age)
d$subtype <- num(d$Subtype)
d$qoleb   <- num(d$QOLEB_total)
d$lis_sev <- num(d$LIS_sev)

cat("Records mit Alter > 120:", sum(d$age > 120, na.rm = TRUE),
    "| Alter < 0:", sum(d$age < 0, na.rm = TRUE),
    "| Alter fehlt/nicht lesbar:", sum(is.na(d$age)), "\n")

# ------------------------------ Kohorte --------------------------------------
adult    <- d[!is.na(d$id) & !is.na(d$age) & d$age >= 18, , drop = FALSE]
adult    <- adult[order(adult$id, adult$review, na.last = TRUE), , drop = FALSE]
baseline <- adult[!duplicated(adult$id), , drop = FALSE]
baseline <- baseline[baseline$subtype %in% c(1, 2), , drop = FALSE]
ids      <- sort(baseline$id)
baseline <- baseline[match(ids, baseline$id), , drop = FALSE]

n_patients <- length(ids)
n_sub1 <- sum(baseline$subtype == 1); n_sub2 <- sum(baseline$subtype == 2)
cat("Kohorte: N =", n_patients, "(Subtyp 1:", n_sub1, "; Subtyp 2:", n_sub2, ")\n")
if (n_patients != 46L || n_sub1 != 21L || n_sub2 != 25L)
  warning("Kohorte weicht von N = 46 (21/25) ab. Einschlusskriterien prüfen.")

long <- adult[adult$id %in% ids, , drop = FALSE]
long$visit <- as.integer(ave(seq_len(nrow(long)), long$id, FUN = seq_along))

make_X <- function(outcome, b) {
  X <- matrix(NA_real_, nrow = b, ncol = length(ids),
              dimnames = list(paste0("visit", seq_len(b)), as.character(ids)))
  z <- long[long$visit <= b, , drop = FALSE]
  X[cbind(z$visit, match(z$id, ids))] <- z[[outcome]]
  X
}

# =============================================================================
# dependent
# =============================================================================
trend_dependent_ht <- function(X, lambda = is.finite(X), tol = 1e-12) {
  X <- as.matrix(X); lambda <- (as.matrix(lambda) != 0) & is.finite(X)
  b <- nrow(X); n <- ncol(X)
  w <- seq_len(b) - (b + 1) / 2
  lam_i <- rowSums(lambda)
  if (any(lam_i == 0L) || n < 2L) return(NULL)
  R <- matrix(NA_real_, b, n)
  R[lambda] <- rank(X[lambda], ties.method = "average")
  Rbar <- mean(R[lambda])                        # = (N_lambda + 1) / 2
  zeta <- n / lam_i
  Psi <- matrix(0, b, n)
  for (i in seq_len(b)) { jj <- which(lambda[i, ]); Psi[i, jj] <- zeta[i] * (R[i, jj] - Rbar) }
  U    <- sum(w * rowSums(Psi))
  Vhat <- tcrossprod(sweep(Psi, 1, rowMeans(Psi))) / (n - 1)
  vU   <- as.numeric(n * crossprod(w, Vhat %*% w))
  if (!is.finite(vU) || vU <= tol) return(NULL)
  T <- U / sqrt(vU)
  data.frame(T = T, p_normal = pnorm(T, lower.tail = FALSE),
             p_t = pt(T, df = n - 1, lower.tail = FALSE),
             n_observed = sum(lambda), n_possible = b * n,
             obs_by_visit = paste(lam_i, collapse = ", "))
}

dep <- do.call(rbind, lapply(c("qoleb", "lis_sev"), function(y) {
  do.call(rbind, lapply(horizons, function(b) {
    fit <- trend_dependent_ht(make_X(y, b))
    if (is.null(fit)) { warning("Kein gültiger Test für ", y, ", b = ", b); return(NULL) }
    data.frame(outcome = y, horizon = b, fit)
  }))
}))
dep$p_holm_normal <- p.adjust(dep$p_normal, method = "holm")
dep$p_holm_t      <- p.adjust(dep$p_t, method = "holm")
write.csv(dep, file.path(output_dir, "dependent_trend_horizons.csv"), row.names = FALSE)

long_missing <- data.frame(
  outcome = c("QOLEB_total", "LIS_sev"), adult_records = nrow(long),
  observed = c(sum(!is.na(long$qoleb)), sum(!is.na(long$lis_sev))),
  missing  = c(sum(is.na(long$qoleb)),  sum(is.na(long$lis_sev))))
long_missing$missing_pct <- 100 * long_missing$missing / long_missing$adult_records
write.csv(long_missing, file.path(output_dir, "dependent_missingness.csv"), row.names = FALSE)

if (RUN_CALIBRATION) {
  calib <- do.call(rbind, lapply(c("qoleb", "lis_sev"), function(y) {
    mask <- is.finite(make_X(y, b_primary)); b <- nrow(mask); n <- ncol(mask)
    do.call(rbind, lapply(c("normal", "exponential"), function(dist) {
      do.call(rbind, lapply(c(0, 0.3, 0.6), function(rho) {
        L <- t(chol(rho^abs(outer(seq_len(b), seq_len(b), "-"))))
        rej <- c(normal = 0, t = 0); valid <- 0
        for (r in seq_len(B_calibration)) {
          Z <- L %*% matrix(rnorm(b * n), b, n)
          Xs <- if (dist == "normal") Z else qexp(pnorm(Z))
          fit <- trend_dependent_ht(Xs, mask)
          if (!is.null(fit)) { valid <- valid + 1
            rej <- rej + c(fit$p_normal < alpha, fit$p_t < alpha) }
        }
        data.frame(outcome = y, distribution = dist, rho = rho, valid = valid,
                   type1_normal = rej[["normal"]] / valid, type1_t = rej[["t"]] / valid)
      }))
    }))
  }))
  write.csv(calib, file.path(output_dir, "dependent_type1_calibration_b9.csv"), row.names = FALSE)
}

# =============================================================================
# independent
# =============================================================================
trend_test_mcar <- function(y, group, lambda, var.type, n_per_group) {
  keep <- lambda == 1L & !is.na(y) & !is.na(group)
  yo <- y[keep]; groups <- sort(unique(group[!is.na(group)]))
  gi <- match(group[keep], groups); k <- length(groups)
  n_nom <- if (length(n_per_group) == 1L) rep(n_per_group, k) else n_per_group
  N  <- length(yo); R <- rank(yo, ties.method = "average"); Rbar <- (N + 1) / 2
  lam <- tabulate(gi, nbins = k)
  if (any(lam == 0L)) stop("Eine Gruppe hat keine beobachteten Werte.")
  cs  <- c(0, cumsum(lam)); w  <- 0.5 * (cs[1:k] - (N - cs[2:(k + 1)]))                  # beobachtete Gewichte
  cn  <- c(0, cumsum(n_nom)); wn <- 0.5 * (cn[1:k] - (sum(n_nom) - cn[2:(k + 1)]))        # Design-Gewichte w^(n)
  S   <- vapply(seq_len(k), function(i) sum(R[gi == i]), numeric(1))
  VR  <- mean((R - Rbar)^2)                                                                 # V_R mit Nenner N
  if (var.type == "perm") {
    U <- sum(w * (S - lam * Rbar)); vU <- VR * N / (N - 1) * sum(lam * w^2)
  } else if (var.type == "sand") {
    if (any(lam < 2L)) return(data.frame(Test = NA, p = NA, estimator = var.type))
    S2 <- vapply(seq_len(k), function(i) var(R[gi == i]), numeric(1))
    U <- sum(w * (S - lam * Rbar)); vU <- sum(lam * w^2 * S2)
  } else if (var.type == "ht") {
    zeta <- n_nom / lam
    stopifnot(abs(sum(lam * zeta * wn)) < 1e-8)                                             # Bedingung (eq. ht-key)
    U <- sum(wn * zeta * (S - lam * Rbar)); vU <- VR * N / (N - 1) * sum(lam * zeta^2 * wn^2)
  } else stop("var.type muss 'perm', 'sand' oder 'ht' sein")
  T <- U / sqrt(vU)
  data.frame(Test = T, p = pnorm(T, lower.tail = FALSE), estimator = var.type)
}

br <- as.numeric(quantile(baseline$age, c(0, 1/3, 2/3, 1), type = 7))
if (length(unique(br)) != 4L) stop("Tertilgrenzen nicht eindeutig.")
baseline$age_group <- as.integer(cut(baseline$age, br, include.lowest = TRUE))
ng    <- tabulate(baseline$age_group, nbins = 3)
lam_q <- as.integer(!is.na(baseline$qoleb))

age_summary <- data.frame(
  group = 1:3,
  age_min = tapply(baseline$age, baseline$age_group, min),
  age_max = tapply(baseline$age, baseline$age_group, max),
  nominal_n = ng, QOLEB_observed = tabulate(baseline$age_group[lam_q == 1L], nbins = 3))
age_summary$QOLEB_missing <- age_summary$nominal_n - age_summary$QOLEB_observed
write.csv(age_summary, file.path(output_dir, "independent_age_groups.csv"), row.names = FALSE)

y_ind <- -baseline$qoleb          
ind <- do.call(rbind, lapply(c("perm", "sand", "ht"), function(v)
  trend_test_mcar(y_ind, baseline$age_group, lam_q, v, ng)))
ind$outcome <- "-QOLEB_total"; ind$n_patients <- n_patients
ind$n_observed <- sum(lam_q); ind$n_missing <- sum(1L - lam_q)
write.csv(ind, file.path(output_dir, "independent_age_trend.csv"), row.names = FALSE)


