## ---- User tuning parameters ----
r_types   <- c("Cir", "Log_1", "Pow_5")
samp_cand <- c(50, 100, 200, 400, 800)
rho_cand  <- c(0, 1)

R         <- 200     # repetitions per setting
alpha_sig <- 0.05    # target level (avoid name conflict with scales::alpha)
B_mc      <- 2000    # Monte Carlo draws for spectrum null simulation
Kn        <- NULL    # optional eigen truncation (e.g., 200); NULL keeps all |eig| > eps
eps_eig   <- 1e-10   # drop tiny eigenvalues

sig       <- 1       # noise level for Log/Lin/Pow generator
ncores    <- 50      # requested cores

out_file  <- "Spectrum.RData"


Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)


suppressPackageStartupMessages({
  library(parallel)
  library(doParallel)
  library(foreach)
  library(doRNG)
  
  library(ODP)   # GetPairDist
  library(Ball)  # bcov.test
})


if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(1)
  RhpcBLASctl::omp_set_num_threads(1)
}


met_Euclid <- function(a, b) {
  a <- as.numeric(a); b <- as.numeric(b)
  sqrt(sum((a - b)^2))
}

## ============================================================
## Data generators
## ============================================================

## Cir generator (your function)
generate_Cir <- function(n, a) {
  if (a < 0 || a > 1) stop("The value of 'a' must be in [0, 1].")
  
  compute_norm <- function(x, a) {
    if (a == 0) return(max(abs(x)))
    if (a == 1) return(sqrt(sum(x^2)))
    p <- 2 / a
    (sum(abs(x)^p))^(1 / p)
  }
  
  result <- matrix(0, nrow = n, ncol = 2)
  for (i in 1:n) {
    repeat {
      x <- runif(2, -1, 1)
      if (compute_norm(x, a) < 1) {
        result[i, ] <- x
        break
      }
    }
  }
  result
}

## Euclidean vector generator (fixed to respect input rho)
generate_sample_list <- function(type, n, rho, sig) {
  parts <- strsplit(type, "_")[[1]]
  rho_t <- parts[1]
  p <- as.integer(parts[2])
  
  Data_X <- matrix(0, n, p)
  Data_Y <- matrix(0, n, p)
  X_list <- vector("list", n)
  Y_list <- vector("list", n)
  
  if (rho_t == "Log") {
    for (i in 1:n) {
      Data_X[i, ] <- rnorm(p)
      Data_Y[i, ] <- rnorm(p)
      Data_Y[i, 1] <- rho * log(4 * Data_X[i, 1]^2) + sig * rnorm(1)
      X_list[[i]] <- Data_X[i, ]
      Y_list[[i]] <- Data_Y[i, ]
    }
  } else if (rho_t == "Lin") {
    for (i in 1:n) {
      Data_X[i, ] <- rnorm(p)
      Data_Y[i, ] <- rnorm(p)
      Data_Y[i, 1] <- rho * Data_X[i, 1] + sig * rnorm(1)
      X_list[[i]] <- Data_X[i, ]
      Y_list[[i]] <- Data_Y[i, ]
    }
  } else if (rho_t == "Pow") {
    for (i in 1:n) {
      Data_X[i, ] <- runif(p, -1, 1)
      Data_Y[i, ] <- rnorm(p)
      Data_Y[i, ] <- Data_Y[i, 1] * (abs(Data_X[i, 1])^rho)
      X_list[[i]] <- Data_X[i, ]
      Y_list[[i]] <- Data_Y[i, ]
    }
  } else {
    stop("Unrecognized type: must begin with 'Log', 'Lin', or 'Pow'.")
  }
  
  list(X = X_list, Y = Y_list)
}

## ============================================================
## Spectrum test implementation using Dx, Dy distance matrices
## ============================================================

double_center <- function(G) {
  rowm  <- rowMeans(G)
  colm  <- colMeans(G)
  grand <- mean(G)
  Gc <- sweep(G, 1, rowm, "-")
  Gc <- sweep(Gc, 2, colm, "-")
  Gc + grand
}

estimate_Ghat_from_dist_fast <- function(D) {
  D <- as.matrix(D)
  n <- nrow(D)
  
  Rmat <- matrix(0L, n, n)
  for (k in 1:n) {
    Rmat[k, ] <- as.integer(rank(D[k, ], ties.method = "max"))
  }
  
  csum <- colSums(Rmat)
  S <- as.matrix(dist(t(Rmat), method = "manhattan"))  # sum_k |r_k(i)-r_k(j)|
  M <- (outer(csum, csum, "+") + S) / 2
  
  M / (n^2)
}

spectrum_pvalue_from_dist <- function(Dx, Dy, B = 2000, Kn = NULL, eps = 1e-10) {
  Dx <- as.matrix(Dx)
  Dy <- as.matrix(Dy)
  n <- nrow(Dx)
  
  G1_hat <- estimate_Ghat_from_dist_fast(Dx)
  G2_hat <- estimate_Ghat_from_dist_fast(Dy)
  
  G1c <- double_center(G1_hat)
  G2c <- double_center(G2_hat)
  
  A <- G1c * G2c
  
  eigvals <- eigen(A / n, symmetric = TRUE, only.values = TRUE)$values
  
  if (is.null(Kn)) {
    weights <- eigvals[abs(eigvals) > eps]
    weights <- weights[order(abs(weights), decreasing = TRUE)]
  } else {
    weights <- eigvals[order(abs(eigvals), decreasing = TRUE)]
    weights <- weights[1:min(Kn, length(weights))]
  }
  
  T_obs <- (2 / (n - 1)) * sum(A[upper.tri(A)])
  
  K <- length(weights)
  if (K == 0L || !is.finite(T_obs)) return(NA_real_)
  
  Z <- matrix(rchisq(B * K, df = 1), nrow = B, ncol = K)
  T_sim <- drop((Z - 1) %*% weights)
  
  mean(T_sim >= T_obs)
}

## ============================================================
## One replicate for one setting
## ============================================================

run_one <- function(r_type, n, rho, rep_id,
                    sig, B_mc, Kn, eps_eig, met_fun) {
  
  ## --- Generate (X_list, Y_list) ---
  if (r_type == "Cir") {
    Data <- generate_Cir(n, rho)
    List_X <- as.list(Data[, 1])
    List_Y <- as.list(Data[, 2])
  } else {
    dat <- generate_sample_list(type = r_type, n = n, rho = rho, sig = sig)
    List_X <- dat$X
    List_Y <- dat$Y
  }
  
  ## --- Distances (ODP) ---
  t0 <- proc.time()[["elapsed"]]
  Dx <- GetPairDist(data = List_X, met_fun)
  Dy <- GetPairDist(data = List_Y, met_fun)
  Dx <- as.matrix(Dx)
  Dy <- as.matrix(Dy)
  t_dist <- proc.time()[["elapsed"]] - t0
  
  ## --- Spectrum test ---
  t1 <- proc.time()[["elapsed"]]
  p_spec <- tryCatch(
    spectrum_pvalue_from_dist(Dx, Dy, B = B_mc, Kn = Kn, eps = eps_eig),
    error = function(e) NA_real_
  )
  t_spec <- proc.time()[["elapsed"]] - t1
  
  ## --- Ball test ---
  t2 <- proc.time()[["elapsed"]]
  p_ball <- tryCatch(
    as.numeric(bcov.test(Dx, Dy, method = "limit", distance = TRUE, num.threads = 1)$p.value),
    error = function(e) NA_real_
  )
  t_ball <- proc.time()[["elapsed"]] - t2
  
  data.frame(
    r_type = r_type,
    n = n,
    rho = rho,
    sig = sig,
    rep = rep_id,
    
    p_spectrum = p_spec,
    p_ball = p_ball,
    
    t_dist = t_dist,
    t_spectrum = t_spec,
    t_ball = t_ball,
    
    t_total_spectrum = t_dist + t_spec,
    t_total_ball = t_dist + t_ball,
    
    stringsAsFactors = FALSE
  )
}

## ============================================================
## Build grid and run in parallel
## ============================================================

param_grid <- expand.grid(
  r_type = r_types,
  n = samp_cand,
  rho = rho_cand,
  rep = seq_len(R),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

ncores_use <- min(ncores, parallel::detectCores())
cl <- parallel::makeCluster(ncores_use)
on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)

doParallel::registerDoParallel(cl)
doRNG::registerDoRNG(12345)

cat("Running", nrow(param_grid), "tasks on", ncores_use, "cores...\n")

results <- foreach(
  ii = 1:nrow(param_grid),
  .combine = rbind,
  .inorder = FALSE,
  .packages = c("ODP", "Ball"),
  .export = c(
    "generate_Cir",
    "generate_sample_list",
    "double_center",
    "estimate_Ghat_from_dist_fast",
    "spectrum_pvalue_from_dist",
    "run_one",
    "met_Euclid",
    "sig", "B_mc", "Kn", "eps_eig"
  )
) %dorng% {
  g <- param_grid[ii, ]
  run_one(
    r_type = g$r_type, n = g$n, rho = g$rho, rep_id = g$rep,
    sig = sig, B_mc = B_mc, Kn = Kn, eps_eig = eps_eig, met_fun = met_Euclid
  )
}

parallel::stopCluster(cl)

## ============================================================
## Summary per setting
## ============================================================

split_key <- interaction(results$r_type, results$n, results$rho, drop = TRUE)

summary_list <- lapply(split(results, split_key), function(df) {
  data.frame(
    r_type = df$r_type[1],
    n = df$n[1],
    rho = df$rho[1],
    sig = df$sig[1],
    
    mean_p_spectrum = mean(df$p_spectrum, na.rm = TRUE),
    mean_p_ball     = mean(df$p_ball, na.rm = TRUE),
    
    rej_spectrum = mean(df$p_spectrum <= alpha_sig, na.rm = TRUE),
    rej_ball     = mean(df$p_ball <= alpha_sig, na.rm = TRUE),
    
    mean_t_dist = mean(df$t_dist, na.rm = TRUE),
    mean_t_spectrum = mean(df$t_spectrum, na.rm = TRUE),
    mean_t_ball = mean(df$t_ball, na.rm = TRUE),
    mean_t_total_spectrum = mean(df$t_total_spectrum, na.rm = TRUE),
    mean_t_total_ball = mean(df$t_total_ball, na.rm = TRUE),
    
    median_t_total_spectrum = median(df$t_total_spectrum, na.rm = TRUE),
    median_t_total_ball = median(df$t_total_ball, na.rm = TRUE),
    
    stringsAsFactors = FALSE
  )
})

summary_df <- do.call(rbind, summary_list)
summary_df <- summary_df[order(summary_df$r_type, summary_df$n, summary_df$rho), ]

## ============================================================
## Save outputs (RData)
## ============================================================

sim_config <- list(
  r_types   = r_types,
  samp_cand = samp_cand,
  rho_cand  = rho_cand,
  R         = R,
  alpha_sig = alpha_sig,
  B_mc      = B_mc,
  Kn        = Kn,
  eps_eig   = eps_eig,
  sig       = sig,
  ncores    = ncores_use,
  seed      = 12345,
  timestamp = Sys.time()
)

save(results, summary_df, sim_config, file = out_file)
cat("Done. Saved:", out_file, "\n")