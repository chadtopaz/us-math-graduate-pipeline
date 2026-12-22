## Sensitivity to optimizer starting points (Section 4)
## Run from the repository root with source("code/multistartSensitivity.R").
## This standalone check uses the same model, data and log-scale SSE as
## mathPipeline.R. The implementation uses base R for the larger search.
## Only the newly generated starts enter the wider search and its rankings.

## ---- Settings ------------------------------------------------------
n_starts_model1 <- 300       # starts for Model 1 (the paper used 12)
n_starts_grid   <- 100       # starts for each of the other 17 specifications
start_sd        <- 0.5       # size of the random perturbations (as in the paper)
seed            <- 20261222  # fixes the random starting points
out_dir         <- file.path("output", "sensitivity")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(out_dir))

## ---- 1. Data: same window, time scaling and visa series as the paper
d <- read.csv("data/data.csv", colClasses = "character")
names(d) <- tolower(names(d))
d <- d[, c("year", "bachelors", "masters", "phd")]
d[] <- lapply(d, function(x) as.numeric(gsub("[^0-9.]", "", x)))
d <- d[d$year >= 1969, ]
d <- d[order(d$year), ]
stopifnot(nrow(d) > 1, all(diff(d$year) == 1), !anyNA(d))

yrs <- d$year
n   <- length(yrs)
s   <- (yrs - (min(yrs) + max(yrs)) / 2) / ((max(yrs) - min(yrs)) / 2)
X   <- cbind(1, s, s^2)
stopifnot(all(c(2010, 2020) %in% yrs))

sed_years <- c(1978, 1983, 1988, 1993, 1998, 2003, 2008, 2013, 2018, 2023)
sed_vals  <- c(157, 208, 307, 518, 444, 440, 651, 843, 965, 1112)
sed <- approx(sed_years, sed_vals, xout = yrs, rule = 2)$y
sed[yrs < min(sed_years)] <- 0

## ---- 2. Model builder ----------------------------------------------
## dg, dr = polynomial degree (0, 1 or 2) of the hazards and of the
## branching fractions; forcing = TRUE adds the international term.
## Parameter order and default start match code/mathPipeline.R.
make_spec <- function(dg, dr, forcing, X, b, m, p, sed) {
  ## Evaluate every argument now, so that the functions built below
  ## carry their own copy of the data to the parallel workers
  force(dg); force(dr); force(forcing); force(X)
  force(b); force(m); force(p); force(sed)
  n  <- length(b)
  ig <- dg + 1
  ir <- dr + 1
  Xg <- X[, seq_len(ig), drop = FALSE]
  Xr <- X[, seq_len(ir), drop = FALSE]
  i_gM <- seq_len(ig)
  i_gP <- ig + seq_len(ig)
  i_BM <- 2 * ig + seq_len(ir)
  i_BP <- 2 * ig + ir + seq_len(ir)
  i_MP <- 2 * ig + 2 * ir + seq_len(ir)
  k    <- 2 * ig + 3 * ir + as.integer(forcing)
  abc  <- c("a", "b", "c")[seq_len(ir)]
  par_names <- c(paste0("eta_gM", 0:dg), paste0("eta_gP", 0:dg),
                 paste0(abc, "_BM"), paste0(abc, "_BP"), paste0(abc, "_MP"),
                 if (forcing) "log_lambda_scale")
  start <- c(qlogis(0.50), rep(0, dg), qlogis(0.20), rep(0, dg),
             qlogis(0.25), rep(0, dr), qlogis(0.08), rep(0, dr),
             qlogis(0.25), rep(0, dr),
             if (forcing) log(1e-2))

  ## Fitted curves and modeled completions for one parameter vector
  sim <- function(th) {
    gm  <- plogis(as.numeric(Xg %*% th[i_gM]))
    gp  <- plogis(as.numeric(Xg %*% th[i_gP]))
    bm  <- plogis(as.numeric(Xr %*% th[i_BM]))
    bp  <- plogis(as.numeric(Xr %*% th[i_BP]))
    mp  <- plogis(as.numeric(Xr %*% th[i_MP]))
    lam <- if (forcing) exp(th[k]) * sed else numeric(n)
    M <- numeric(n)
    P <- numeric(n)
    M[1] <- m[1] / gm[1]
    P[1] <- p[1] / gp[1]
    for (t in seq_len(n - 1)) {
      M[t + 1] <- M[t] + bm[t] * b[t] - gm[t] * M[t]
      P[t + 1] <- P[t] + bp[t] * b[t] + mp[t] * gm[t] * M[t] + lam[t] -
        gp[t] * P[t]
    }
    list(gamma_M = gm, gamma_P = gp, rho_BM = bm, rho_BP = bp, rho_MP = mp,
         m_hat = gm * M, p_hat = gp * P)
  }

  ## Sum of squared log residuals, with the same guards as the paper's code
  loss <- function(th) {
    if (any(!is.finite(th)) || any(abs(th) > 50)) return(1e20)
    out <- sim(th)
    if (any(!is.finite(out$m_hat)) || any(!is.finite(out$p_hat)) ||
        any(out$m_hat <= 0) || any(out$p_hat <= 0)) return(1e20)
    v <- sum((log(m) - log(out$m_hat))^2 + (log(p) - log(out$p_hat))^2)
    if (is.finite(v)) v else 1e20
  }

  list(dg = dg, dr = dr, forcing = forcing, k = k, par_names = par_names,
       start = start, sim = sim, loss = loss)
}

## One optimization: first with the paper's settings, then tightened
run_one <- function(sv, loss) {
  f1 <- tryCatch(
    optim(sv, loss, method = "BFGS",
          control = list(maxit = 3000, reltol = 1e-8)),
    error = function(e) NULL
  )
  if (is.null(f1) || !is.finite(f1$value) || f1$value >= 1e19) return(NULL)
  cur <- f1
  for (i in 1:4) {
    f2 <- tryCatch(
      optim(cur$par, loss, method = "BFGS",
            control = list(maxit = 5000, reltol = 1e-13,
                           ndeps = rep(1e-4, length(sv)))),
      error = function(e) NULL
    )
    if (is.null(f2) || !is.finite(f2$value) || f2$value >= cur$value) break
    gain <- cur$value - f2$value
    cur  <- f2
    if (gain < 1e-10) break
  }
  list(par = as.numeric(cur$par), value = cur$value,
       value_first = f1$value, conv_first = f1$convergence)
}

## ---- 3. The 18 specifications and their starting points -------------
grid <- expand.grid(forcing = c(FALSE, TRUE), dr = 2:0, dg = 2:0)
grid <- grid[, c("dg", "dr", "forcing")]          # row 1 is Model 1
specs <- lapply(seq_len(nrow(grid)), function(i) {
  make_spec(grid$dg[i], grid$dr[i], grid$forcing[i],
            X, d$bachelors, d$masters, d$phd, sed)
})
stopifnot(specs[[1]]$dg == 2, specs[[1]]$dr == 2, !specs[[1]]$forcing)

set.seed(seed)
tasks <- list()
for (j in seq_along(specs)) {
  n_j <- if (j == 1) n_starts_model1 else n_starts_grid
  for (i in seq_len(n_j)) {
    sv <- specs[[j]]$start
    if (i > 1) sv <- sv + rnorm(specs[[j]]$k, sd = start_sd)
    tasks[[length(tasks) + 1]] <- list(spec = j, start = sv)
  }
}

## ---- 4. Run and refine each start ----------------------------------
## All starting points were generated above, before any parallel work.
run_search <- function(tasks, specs, run_one) {
  task_fun <- function(tk, specs, run_one) {
    run_one(tk$start, specs[[tk$spec]]$loss)
  }
  cores <- parallel::detectCores()
  available <- if (is.na(cores)) 1L else max(1L, cores - 1L)
  workers <- getOption("mc.cores", min(4L, available))
  if (workers <= 1L) return(lapply(tasks, task_fun, specs, run_one))
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::parLapplyLB(cl, tasks, task_fun, specs = specs, run_one = run_one,
                        chunk.size = 5L)
}

cat("Fitting", length(tasks), "starts across", nrow(grid), "specifications.\n")
res <- run_search(tasks, specs, run_one)
task_spec <- vapply(tasks, function(tk) tk$spec, integer(1))
valid <- !vapply(res, is.null, logical(1))
losses <- vapply(res, function(r) if (is.null(r)) NA_real_ else r$value, numeric(1))

## ---- 5. Rank all specifications using the wider search alone ---------
winners <- vapply(seq_along(specs), function(j) {
  idx <- which(task_spec == j & valid)
  if (!length(idx)) stop("No finite fit for specification ", j)
  idx[which.min(losses[idx])]
}, integer(1))

comparison <- grid
comparison$k <- vapply(specs, function(sp) sp$k, numeric(1))
comparison$starts <- tabulate(task_spec, nrow(grid))
comparison$finite <- tabulate(task_spec[valid], nrow(grid))
comparison$SSE <- losses[winners]
N <- 2 * n
comparison$AIC <- 2 * comparison$k + N * log(comparison$SSE / N)
comparison$BIC <- log(N) * comparison$k + N * log(comparison$SSE / N)
comparison$delta_AIC <- comparison$AIC - min(comparison$AIC)
comparison$delta_BIC <- comparison$BIC - min(comparison$BIC)
print(comparison[order(comparison$AIC), ], row.names = FALSE)
write.csv(comparison, file.path(out_dir, "model_comparison.csv"), row.names = FALSE)

## Preserve the individual runs for Model 1, including their fitted parameters.
m1 <- specs[[1]]
runs <- data.frame(start = seq_len(n_starts_model1),
                   initial_SSE = vapply(res[task_spec == 1L], function(r) {
                     if (is.null(r)) NA_real_ else r$value_first
                   }, numeric(1)),
                   refined_SSE = losses[task_spec == 1L])
parameters <- t(vapply(res[task_spec == 1L], function(r) {
  if (is.null(r)) rep(NA_real_, m1$k) else r$par
}, numeric(m1$k)))
colnames(parameters) <- m1$par_names
write.csv(cbind(runs, parameters), file.path(out_dir, "model1_starts.csv"),
          row.names = FALSE)

## ---- 6. Compare the two fits of Model 1 -----------------------------
## This vector reproduces the twelve-start fit shown in Figure 3.
## It is used only for the comparison, never as a starting point.
ref_paper <- c(0.76129678983676, 2.97868837077938, 1.51535228621212,
               -1.04766176990811, 5.15772599231675, 4.59928911793495,
               -1.07107930796868, 0.714028129424657, 0.222018485952468,
               -3.40231226358514, -0.100044121451644, 0.773244123815786,
               -3.17386847717126, 7.06825604151834, -7.41814395244426)
wider <- res[[winners[1]]]$par
reported_fit <- m1$sim(ref_paper)
wider_fit <- m1$sim(wider)
curves <- data.frame(year = yrs,
                     rho_BM_reported = reported_fit$rho_BM,
                     rho_BM_wider = wider_fit$rho_BM,
                     rho_MP_reported = reported_fit$rho_MP,
                     rho_MP_wider = wider_fit$rho_MP)
write.csv(curves, file.path(out_dir, "model1_curves.csv"), row.names = FALSE)
cat("Model 1 SSE for the reported and wider-search fits, respectively\n")
print(c(reported = m1$loss(ref_paper), wider = m1$loss(wider)))
cat("Largest absolute difference in the bachelor's-to-master's fraction\n")
print(max(abs(curves$rho_BM_reported - curves$rho_BM_wider)))
print(curves[curves$year %in% c(2010, 2020), ], row.names = FALSE)
