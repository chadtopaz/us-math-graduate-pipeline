############################################################
## BA -> MA / PhD pipeline - GROUPED DEGREE GRID VERSION
##
## Discrete-time ANNUAL model (difference equations); the estimation
## window is defined by data/data.csv (currently 1969--2020, i.e.,
## academic years 1969-70 through 2020-21, NCES Digest 2022 table 325.65):
##   M_{t+1} = M_t + rho_BM(t) * b(t) - gamma_M(t) * M_t
##   P_{t+1} = P_t + rho_BP(t) * b(t) + rho_MP(t) * m_hat(t)
##                + lambda_P(t) - gamma_P(t) * P_t
##   m_hat(t) = gamma_M(t) * M_t,  p_hat(t) = gamma_P(t) * P_t
##
## - All hazards (gamma_M, gamma_P) share degree in s:
##     0 = constant, 1 = linear, 2 = quadratic
## - All branching fractions (rho_BM, rho_BP, rho_MP) share degree in s:
##     0 = constant, 1 = linear, 2 = quadratic
## - Inflow term (lambda * SED temp-visa) is either off or on
## - Total models: 3 (gamma) * 3 (rho) * 2 (inflow) = 18
## - Parallelized with furrr / future using detectCores()-1 (grid,
##   hindcast, and robustness multistarts all run across workers)
############################################################

library(MASS)      # for mvrnorm, ginv
library(tidyverse)
library(purrr)
library(patchwork)
library(furrr)
library(parallel)
library(mgcv)

############################################################
## 1. Read main pipeline data
##    - Keep only the consecutive ANNUAL series from 1969 onward
##      (earlier rows are irregular selected years: 1949, 1959, 1967)
############################################################

data_raw <- read_csv("data/data.csv", show_col_types = FALSE)

first_model_year <- 1969   # earliest year of consecutive annual data

pipeline_df <- data_raw %>%
  rename_with(tolower) %>%
  mutate(
    bachelors = parse_number(as.character(bachelors)),
    masters   = parse_number(as.character(masters)),
    phd       = parse_number(as.character(phd))
  ) %>%
  arrange(year) %>%
  filter(year >= first_model_year)

## Guardrail: the filter above is year-based (not position-based), and we
## verify the window starts exactly where we think it does.
stopifnot(min(pipeline_df$year) == first_model_year)

# Guardrail: this script implements an ANNUAL difference-equation model.
# If the filtered years are not consecutive, we stop rather than silently
# switching interpretations.
year_diffs <- diff(pipeline_df$year)
if (length(year_diffs) > 0 && any(year_diffs != 1)) {
  stop("Filtered sample is not consecutive annual data. ",
       "This script assumes year-to-year steps of exactly 1.")
}

n_years       <- nrow(pipeline_df)
n_data_points <- 2 * n_years

## scaled time s_t in roughly [-1, 1] based on the *filtered* sample
year_min  <- min(pipeline_df$year)
year_max  <- max(pipeline_df$year)
year_mid  <- 0.5 * (year_min + year_max)
year_span <- year_max - year_min

pipeline_df <- pipeline_df %>%
  mutate(s = (year - year_mid) / (0.5 * year_span))

############################################################
## 2. SED temporary-visa counts (for optional inflow)
############################################################

sed_temp_key <- tibble(
  year = c(1978, 1983, 1988, 1993, 1998, 2003, 2008, 2013, 2018, 2023),
  phd_tempvisa = c(157, 208, 307, 518, 444, 440, 651, 843, 965, 1112)
)

sed_interp <- approx(
  x    = sed_temp_key$year,
  y    = sed_temp_key$phd_tempvisa,
  xout = pipeline_df$year,
  rule = 2
)$y
sed_interp[pipeline_df$year < min(sed_temp_key$year)] <- 0

pipeline_df <- pipeline_df %>%
  mutate(phd_tempvisa = sed_interp)

############################################################
## 3. Parameter setup - NO HARD BOUNDS
############################################################

logit <- function(p) log(p / (1 - p))

## Full parameter vector (all possible coefficients)
param_defaults <- c(
  eta_gM0          = logit(0.5),   # baseline gamma_M ~ 0.5 (annual completion fraction)
  eta_gM1          = 0,
  eta_gM2          = 0,
  eta_gP0          = logit(0.2),   # baseline gamma_P ~ 0.2 (annual completion fraction)
  eta_gP1          = 0,
  eta_gP2          = 0,
  a_BM             = logit(0.25),
  b_BM             = 0,
  c_BM             = 0,
  a_BP             = logit(0.08),
  b_BP             = 0,
  c_BP             = 0,
  a_MP             = logit(0.25),
  b_MP             = 0,
  c_MP             = 0,
  log_lambda_scale = log(1e-2)   # start lambda where the objective has
                                 # numerical gradient signal; the profile
                                 # fit is nearly flat in lambda, so a
                                 # 1e-8 start leaves it stuck at its
                                 # starting value
)

param_start <- param_defaults

make_par_all <- function(par_free) {
  par_all <- param_defaults
  par_all[names(par_free)] <- par_free
  par_all
}

############################################################
## 4. Helper: evaluate time-varying functions given degrees
############################################################
## deg_gamma, deg_rho in {0,1,2} for constant/linear/quadratic

eval_time_functions <- function(par_all, s_vec, deg_gamma, deg_rho) {
  with(as.list(par_all), {
    n <- length(s_vec)
    
    ## Hazards: eta_M_t, eta_P_t use same degree
    eta_M_t <- switch(
      as.character(deg_gamma),
      "0" = rep(eta_gM0, n),
      "1" = eta_gM0 + eta_gM1 * s_vec,
      "2" = eta_gM0 + eta_gM1 * s_vec + eta_gM2 * s_vec^2
    )
    
    eta_P_t <- switch(
      as.character(deg_gamma),
      "0" = rep(eta_gP0, n),
      "1" = eta_gP0 + eta_gP1 * s_vec,
      "2" = eta_gP0 + eta_gP1 * s_vec + eta_gP2 * s_vec^2
    )
    
    gamma_M_t <- plogis(eta_M_t)
    gamma_P_t <- plogis(eta_P_t)
    
    ## Branching fractions on logit scale share same degree
    logit_rho_BM <- switch(
      as.character(deg_rho),
      "0" = rep(a_BM, n),
      "1" = a_BM + b_BM * s_vec,
      "2" = a_BM + b_BM * s_vec + c_BM * s_vec^2
    )
    logit_rho_BP <- switch(
      as.character(deg_rho),
      "0" = rep(a_BP, n),
      "1" = a_BP + b_BP * s_vec,
      "2" = a_BP + b_BP * s_vec + c_BP * s_vec^2
    )
    logit_rho_MP <- switch(
      as.character(deg_rho),
      "0" = rep(a_MP, n),
      "1" = a_MP + b_MP * s_vec,
      "2" = a_MP + b_MP * s_vec + c_MP * s_vec^2
    )
    
    rho_BM_t <- plogis(logit_rho_BM)
    rho_BP_t <- plogis(logit_rho_BP)
    rho_MP_t <- plogis(logit_rho_MP)
    
    list(
      gamma_M_t = gamma_M_t,
      gamma_P_t = gamma_P_t,
      rho_BM_t  = rho_BM_t,
      rho_BP_t  = rho_BP_t,
      rho_MP_t  = rho_MP_t
    )
  })
}

############################################################
## 5. Simulator (ANNUAL discrete-time difference equations)
############################################################

simulate_pipeline <- function(par_free, data_df, deg_gamma, deg_rho, use_inflows) {
  
  par_all <- make_par_all(par_free)
  if (any(!is.finite(par_all)) || any(abs(par_all) > 50)) return(NULL)
  
  with(as.list(par_all), {
    
    years        <- data_df$year
    s_vec        <- data_df$s
    b_vec        <- data_df$bachelors
    sed_temp_vec <- data_df$phd_tempvisa
    n            <- length(years)
    
    # Guardrail: enforce annual step = 1 inside the simulator too.
    if (n > 1 && any(diff(years) != 1)) return(NULL)
    
    tf <- eval_time_functions(par_all, s_vec, deg_gamma, deg_rho)
    gamma_M_t <- tf$gamma_M_t
    gamma_P_t <- tf$gamma_P_t
    rho_BM_t  <- tf$rho_BM_t
    rho_BP_t  <- tf$rho_BP_t
    rho_MP_t  <- tf$rho_MP_t
    
    ## Optional inflow to PhD (reduced-form forcing term)
    lambda_scale <- if (use_inflows) exp(log_lambda_scale) else 0
    lambda_P_t   <- lambda_scale * sed_temp_vec
    
    if (any(!is.finite(c(gamma_M_t, gamma_P_t,
                         rho_BM_t, rho_BP_t, rho_MP_t,
                         lambda_P_t)))) {
      return(NULL)
    }
    
    ## Initial conditions (match observed completions exactly in first year)
    masters1 <- max(data_df$masters[1], 1)
    phd1     <- max(data_df$phd[1], 1)
    
    M     <- numeric(n)
    P     <- numeric(n)
    m_hat <- numeric(n)
    p_hat <- numeric(n)
    
    M[1] <- masters1 / gamma_M_t[1]
    P[1] <- phd1     / gamma_P_t[1]
    
    # Model-implied completions in the same year as the stock/hazard index
    m_hat[1] <- gamma_M_t[1] * M[1]
    p_hat[1] <- gamma_P_t[1] * P[1]
    
    ## Annual updates: t = 1,...,n-1 corresponds to years[t] -> years[t+1]
    if (n > 1) {
      for (t in 1:(n - 1)) {
        
        ## Update stocks using parameters at year t and flows b(t), m_hat(t)
        M[t + 1] <- M[t] +
          rho_BM_t[t] * b_vec[t] -
          gamma_M_t[t] * M[t]
        
        P[t + 1] <- P[t] +
          rho_BP_t[t] * b_vec[t] +
          rho_MP_t[t] * m_hat[t] +
          lambda_P_t[t] -
          gamma_P_t[t] * P[t]
        
        ## Completions in year t+1 use stock and hazard at t+1
        m_hat[t + 1] <- gamma_M_t[t + 1] * M[t + 1]
        p_hat[t + 1] <- gamma_P_t[t + 1] * P[t + 1]
        
        if (any(!is.finite(c(M[t + 1], P[t + 1],
                             m_hat[t + 1], p_hat[t + 1])))) {
          return(NULL)
        }
      }
    }
    
    tibble(
      year       = years,
      s          = s_vec,
      gamma_M_t  = gamma_M_t,
      gamma_P_t  = gamma_P_t,
      rho_BM_t   = rho_BM_t,
      rho_BP_t   = rho_BP_t,
      rho_MP_t   = rho_MP_t,
      lambda_P_t = lambda_P_t,
      M          = M,
      P          = P,
      m_hat      = m_hat,
      p_hat      = p_hat
    )
  })
}

############################################################
## 6. Loss function (log-scale SSE)
############################################################

loss_model <- function(par_free, data_df, deg_gamma, deg_rho, use_inflows) {
  
  sim <- simulate_pipeline(par_free, data_df, deg_gamma, deg_rho, use_inflows)
  if (is.null(sim)) return(1e20)
  
  if (any(sim$m_hat <= 0) || any(sim$p_hat <= 0)) return(1e20)
  
  df_join <- data_df %>%
    dplyr::select(year, masters, phd) %>%
    dplyr::left_join(sim, by = "year")
  
  resid_m <- log(df_join$masters) - log(df_join$m_hat)
  resid_p <- log(df_join$phd)     - log(df_join$p_hat)
  
  SSE <- sum(resid_m^2 + resid_p^2, na.rm = TRUE)
  if (!is.finite(SSE)) SSE <- 1e20
  SSE
}

############################################################
## 7. Free-parameter selection from grouped degrees
############################################################

hazard_params <- function(degree) {
  out <- "eta_gM0"
  if (degree >= 1) out <- c(out, "eta_gM1")
  if (degree >= 2) out <- c(out, "eta_gM2")
  ## same degree for PhD
  out2 <- "eta_gP0"
  if (degree >= 1) out2 <- c(out2, "eta_gP1")
  if (degree >= 2) out2 <- c(out2, "eta_gP2")
  c(out, out2)
}

branch_params <- function(degree) {
  which <- c("BM", "BP", "MP")
  unlist(lapply(which, function(w) {
    out <- paste0("a_", w)
    if (degree >= 1) out <- c(out, paste0("b_", w))
    if (degree >= 2) out <- c(out, paste0("c_", w))
    out
  }))
}

free_params_from_spec <- function(deg_gamma, deg_rho, use_inflows) {
  params <- c(
    hazard_params(deg_gamma),
    branch_params(deg_rho)
  )
  if (use_inflows) {
    params <- c(params, "log_lambda_scale")
  }
  unique(params)
}

############################################################
## 8. Fit one model for given (deg_gamma, deg_rho, inflow)
############################################################

fit_one_model_spec <- function(deg_gamma, deg_rho, use_inflows,
                               data_df = pipeline_df, label = NULL,
                               n_starts = 12, start_sd = 0.5,
                               maxit = 3000, reltol = 1e-8) {

  free_params <- free_params_from_spec(deg_gamma, deg_rho, use_inflows)
  base_start  <- param_start[free_params]
  k           <- length(free_params)
  n           <- 2 * nrow(data_df)

  ## Deterministic multistart: the default start plus (n_starts - 1)
  ## perturbed starts drawn from a spec-specific seed. This guards against
  ## local minima (single-start BFGS produced logically impossible
  ## nested-model SSE orderings in earlier runs) and is reproducible
  ## regardless of parallel scheduling.
  seed_spec <- 10000 + 1000 * deg_gamma + 100 * deg_rho +
    10 * as.integer(use_inflows)
  starts <- list(base_start)
  if (n_starts > 1) {
    set.seed(seed_spec)
    for (i in seq_len(n_starts - 1)) {
      starts[[i + 1]] <- base_start + rnorm(k, sd = start_sd)
    }
  }

  run_one <- function(sv) {
    tryCatch({
      optim(
        par         = sv,
        fn          = loss_model,
        data_df     = data_df,
        deg_gamma   = deg_gamma,
        deg_rho     = deg_rho,
        use_inflows = use_inflows,
        method      = "BFGS",
        control     = list(maxit = maxit, reltol = reltol),
        hessian     = FALSE
      )
    }, error = function(e) NULL)
  }

  ## Starts run in parallel when called from the main session (e.g., the
  ## robustness refits); inside grid workers, nested futures automatically
  ## fall back to sequential, so grid behavior is unchanged.
  fits <- furrr::future_map(starts, run_one,
                            .options = furrr_options(seed = TRUE))
  fits <- fits[!vapply(fits, is.null, logical(1))]
  fits <- fits[vapply(fits, function(f) is.finite(f$value), logical(1))]

  if (length(fits) == 0) {
    cat("Error fitting model", label, ": all starts failed\n")
    fit       <- list(par = base_start, value = 1e20, convergence = 99)
    hess      <- diag(k)
    n_conv    <- 0L
    converged <- FALSE
  } else {
    n_conv <- sum(vapply(fits, function(f) f$convergence == 0, logical(1)))
    vals   <- vapply(fits, function(f) f$value, numeric(1))
    conv   <- vapply(fits, function(f) f$convergence == 0, logical(1))

    ## Selection: take the best CONVERGED start unless a non-converged one
    ## is materially better (relative improvement > 1e-4), in which case
    ## quality wins and the converged flag reflects that honestly.
    best_any <- fits[[which.min(vals)]]
    if (any(conv)) {
      vals_c    <- vals; vals_c[!conv] <- Inf
      best_conv <- fits[[which.min(vals_c)]]
      best0 <- if (best_any$value < best_conv$value * (1 - 1e-4)) best_any else best_conv
    } else {
      best0 <- best_any
    }

    ## Polish the selected solution; keep it only if it does not degrade.
    polish <- tryCatch({
      optim(
        par         = best0$par,
        fn          = loss_model,
        data_df     = data_df,
        deg_gamma   = deg_gamma,
        deg_rho     = deg_rho,
        use_inflows = use_inflows,
        method      = "BFGS",
        control     = list(maxit = maxit, reltol = reltol),
        hessian     = FALSE
      )
    }, error = function(e) NULL)
    fit <- if (!is.null(polish) && is.finite(polish$value) &&
               polish$value <= best0$value) polish else best0

    ## Converged if the final optimizer run converged, or if a converged
    ## run reached this solution up to negligible improvement.
    converged <- (fit$convergence == 0) ||
      (best0$convergence == 0 &&
         (best0$value - fit$value) <= 1e-6 * max(1e-12, abs(best0$value)))

    ## Hessian at the final parameter vector.
    hess <- tryCatch(
      optimHess(fit$par, loss_model, data_df = data_df,
                deg_gamma = deg_gamma, deg_rho = deg_rho,
                use_inflows = use_inflows),
      error = function(e) diag(k)
    )
  }

  SSE <- fit$value
  aic <- 2 * k + n * log(SSE / n)
  bic <- k * log(n) + n * log(SSE / n)

  list(
    fit           = fit,
    SSE           = SSE,
    k             = k,
    AIC           = aic,
    BIC           = bic,
    converged     = converged,
    n_starts      = length(starts),
    n_starts_conv = n_conv,
    hessian       = hess,
    free_params   = free_params
  )
}

############################################################
## 9. Build 3x3x2 grid and fit in parallel
############################################################

deg_vals <- 0:2

model_grid <- expand_grid(
  deg_gamma   = deg_vals,
  deg_rho     = deg_vals,
  use_inflows = c(FALSE, TRUE)
) %>%
  mutate(
    model_id = sprintf(
      "gamma%d_rho%d_inflow%s",
      deg_gamma, deg_rho, ifelse(use_inflows, "Y", "N")
    )
  )

cat("Total models to fit:", nrow(model_grid), "\n")  # should be 18

plan(multisession, workers = max(1, detectCores() - 1))

cat("Fitting grouped-degree grid in parallel...\n")

model_fits <- model_grid %>%
  mutate(
    fit_info = future_pmap(
      list(deg_gamma, deg_rho, use_inflows, model_id),
      function(deg_gamma, deg_rho, use_inflows, model_id) {
        fit_one_model_spec(
          deg_gamma   = deg_gamma,
          deg_rho     = deg_rho,
          use_inflows = use_inflows,
          data_df     = pipeline_df,
          label       = model_id
        )
      },
      .options = furrr_options(seed = TRUE)
    ),
    SSE           = map_dbl(fit_info, "SSE"),
    k             = map_int(fit_info, "k"),
    AIC           = map_dbl(fit_info, "AIC"),
    BIC           = map_dbl(fit_info, "BIC"),
    converged     = map_lgl(fit_info, "converged"),
    n_starts_conv = map_int(fit_info, "n_starts_conv"),
    free_params   = map(fit_info, "free_params"),
    hessian       = map(fit_info, "hessian"),
    fit_object    = map(fit_info, "fit")
  ) %>%
  arrange(AIC) %>%
  mutate(
    delta_AIC = AIC - min(AIC),
    delta_BIC = BIC - min(BIC)
  )

## NOTE: workers stay alive — the hindcast and robustness sections below
## also run in parallel. plan(sequential) is called at the end of the script.

cat("\n=== Model Comparison (all 18, ordered by AIC) ===\n")
print(model_fits %>%
        dplyr::select(model_id, deg_gamma, deg_rho, use_inflows,
                      k, SSE, AIC, delta_AIC, BIC, delta_BIC, converged,
                      n_starts_conv))

############################################################
## 10. Best model: extract parameters & uncertainty
############################################################

best_idx   <- which.min(model_fits$AIC)
best_model <- model_fits[best_idx, ]

cat("\n=== Best model by AIC ===\n")
print(best_model %>%
        dplyr::select(model_id, deg_gamma, deg_rho, use_inflows,
                      k, SSE, AIC, delta_AIC, BIC, delta_BIC, converged))

best_deg_gamma  <- best_model$deg_gamma[[1]]
best_deg_rho    <- best_model$deg_rho[[1]]
best_use_inflow <- best_model$use_inflows[[1]]

best_free_params <- best_model$free_params[[1]]
best_fit         <- best_model$fit_object[[1]]
best_hessian     <- best_model$hessian[[1]]

best_par_free <- best_fit$par
names(best_par_free) <- best_free_params

## Variance-covariance from Hessian
n_obs      <- n_data_points
k_params   <- length(best_par_free)
sigma2_hat <- best_model$SSE / ((n_obs - 2) - k_params)

hess_ginv_used <- FALSE
hess_inv <- tryCatch({
  solve(best_hessian)
}, error = function(e) {
  cat("Warning: Hessian not invertible, using generalized inverse\n")
  hess_ginv_used <<- TRUE
  ginv(best_hessian)
})

vcov_params <- 2 * sigma2_hat * hess_inv

## Check positive semi-definiteness; add ridge if needed
vcov_ridge_applied <- FALSE
eigen_vals <- eigen(vcov_params, symmetric = TRUE, only.values = TRUE)$values
if (any(eigen_vals <= 0)) {
  cat("Warning: vcov not positive definite, adding ridge regularization\n")
  vcov_ridge_applied <- TRUE
  ridge <- abs(min(eigen_vals)) + 1e-6
  vcov_params <- vcov_params + ridge * diag(nrow(vcov_params))
}

## Explicit diagnostics so any run can state whether safeguards fired
cat("\nCovariance diagnostics: generalized inverse used =", hess_ginv_used,
    "| ridge regularization applied =", vcov_ridge_applied, "\n")

se_params <- sqrt(diag(vcov_params))
names(se_params) <- best_free_params

cat("\nParameter estimates with standard errors (best model):\n")
param_table <- tibble(
  parameter = best_free_params,
  estimate  = best_par_free,
  std_error = se_params,
  t_stat    = best_par_free / se_params
)
print(param_table)

## Implied hazards at midpoint (s=0) for best model
gamma_mid_vals <- {
  par_all <- make_par_all(best_par_free)
  tf0 <- eval_time_functions(
    par_all,
    s_vec = 0,
    deg_gamma = best_deg_gamma,
    deg_rho   = best_deg_rho
  )
  c(gamma_M = tf0$gamma_M_t[1], gamma_P = tf0$gamma_P_t[1])
}
cat("\nImplied hazards at midpoint (s=0) for best model:\n")
cat("  gamma_M =", round(gamma_mid_vals["gamma_M"], 3),
    "=> avg master's duration ~", round(1/gamma_mid_vals["gamma_M"], 2), "years\n")
cat("  gamma_P =", round(gamma_mid_vals["gamma_P"], 3),
    "=> avg PhD duration ~", round(1/gamma_mid_vals["gamma_P"], 2), "years\n")

############################################################
## 11. Monte Carlo confidence bands for best model
############################################################

cat("\nComputing confidence bands via Monte Carlo...\n")

set.seed(42)
n_mc <- 1000

param_draws <- mvrnorm(n_mc, mu = best_par_free, Sigma = vcov_params)

compute_curves <- function(par_vec, data_df, deg_gamma, deg_rho, free_params) {
  names(par_vec) <- free_params
  par_all <- make_par_all(par_vec)
  tf <- eval_time_functions(par_all, data_df$s, deg_gamma, deg_rho)
  tibble(
    year    = data_df$year,
    gamma_M = tf$gamma_M_t,
    gamma_P = tf$gamma_P_t,
    rho_BM  = tf$rho_BM_t,
    rho_BP  = tf$rho_BP_t,
    rho_MP  = tf$rho_MP_t
  )
}

mc_curves <- map(1:n_mc, function(i) {
  compute_curves(param_draws[i, ], pipeline_df,
                 best_deg_gamma, best_deg_rho, best_free_params) %>%
    mutate(draw = i)
}) %>%
  bind_rows()

ci_curves <- mc_curves %>%
  group_by(year) %>%
  summarize(
    gamma_M_mean = mean(gamma_M),
    gamma_M_lo   = quantile(gamma_M, 0.025),
    gamma_M_hi   = quantile(gamma_M, 0.975),
    gamma_P_mean = mean(gamma_P),
    gamma_P_lo   = quantile(gamma_P, 0.025),
    gamma_P_hi   = quantile(gamma_P, 0.975),
    rho_BM_mean  = mean(rho_BM),
    rho_BM_lo    = quantile(rho_BM, 0.025),
    rho_BM_hi    = quantile(rho_BM, 0.975),
    rho_BP_mean  = mean(rho_BP),
    rho_BP_lo    = quantile(rho_BP, 0.025),
    rho_BP_hi    = quantile(rho_BP, 0.975),
    rho_MP_mean  = mean(rho_MP),
    rho_MP_lo    = quantile(rho_MP, 0.025),
    rho_MP_hi    = quantile(rho_MP, 0.975),
    .groups = "drop"
  )

############################################################
## 12. Simulate best model and compute residuals
############################################################

sim_best <- simulate_pipeline(
  par_free    = best_par_free,
  data_df     = pipeline_df,
  deg_gamma   = best_deg_gamma,
  deg_rho     = best_deg_rho,
  use_inflows = best_use_inflow
)

results_best <- pipeline_df %>%
  left_join(sim_best, by = "year") %>%
  left_join(ci_curves, by = "year") %>%
  mutate(
    resid_m = log(masters) - log(m_hat),
    resid_p = log(phd)     - log(p_hat)
  )

cat("\n=== Residual Diagnostics (best model) ===\n")

cat("\nMaster's residuals (log scale):\n")
cat("  Mean:", round(mean(results_best$resid_m), 4), "\n")
cat("  SD:  ", round(sd(results_best$resid_m), 4), "\n")

cat("\nPhD residuals (log scale):\n")
cat("  Mean:", round(mean(results_best$resid_p), 4), "\n")
cat("  SD:  ", round(sd(results_best$resid_p), 4), "\n")

## RMSE interpretation
total_SSE <- sum(results_best$resid_m^2) + sum(results_best$resid_p^2)
rmse_log  <- sqrt(total_SSE / n_data_points)
cat("\nOverall RMSE (log scale):", round(rmse_log, 4), "\n")
cat("Approximate relative error:", round(100 * rmse_log, 1), "%\n")

############################################################
## 13. Residual plots
############################################################

p_resid_ts <- results_best %>%
  dplyr::select(year, resid_m, resid_p) %>%
  pivot_longer(-year, names_to = "series", values_to = "residual") %>%
  mutate(series = ifelse(series == "resid_m", "Master's", "PhD")) %>%
  ggplot(aes(x = year, y = residual, color = series)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_line() +
  geom_point(size = 1.5) +
  facet_wrap(~series, ncol = 1) +
  scale_color_manual(values = c("Master's" = "#E69F00", "PhD" = "#009E73")) +
  labs(x = "Year", y = "Log residual", title = "Residual time series") +
  theme_minimal() +
  theme(legend.position = "none")

p_resid_hist <- results_best %>%
  dplyr::select(year, resid_m, resid_p) %>%
  pivot_longer(-year, names_to = "series", values_to = "residual") %>%
  mutate(series = ifelse(series == "resid_m", "Master's", "PhD")) %>%
  ggplot(aes(x = residual, fill = series)) +
  geom_histogram(bins = 15, alpha = 0.7) +
  facet_wrap(~series, ncol = 1) +
  scale_fill_manual(values = c("Master's" = "#E69F00", "PhD" = "#009E73")) +
  labs(x = "Log residual", y = "Count", title = "Residual distribution") +
  theme_minimal() +
  theme(legend.position = "none")

p_resid <- p_resid_ts | p_resid_hist
print(p_resid)
ggsave("output/residual_diagnostics_grouped.pdf", p_resid, width = 10, height = 5, device = cairo_pdf)

############################################################
## 14. Main results figure with confidence bands
############################################################

cat("\n=== Creating main results figure ===\n")

theme_panel <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position  = "bottom",
    legend.title     = element_blank()
  )

## Panel (a): Master's fit
p_a <- ggplot(results_best, aes(x = year)) +
  geom_point(aes(y = masters), size = 1.8) +
  geom_line(aes(y = m_hat)) +
  labs(x = NULL, y = "Master's per year") +
  theme_panel

## Panel (b): PhD fit
p_b <- ggplot(results_best, aes(x = year)) +
  geom_point(aes(y = phd), size = 1.8) +
  geom_line(aes(y = p_hat)) +
  labs(x = NULL, y = "PhDs per year") +
  theme_panel

## Panel (c): Branching fractions with confidence bands
p_c <- ggplot(results_best, aes(x = year)) +
  geom_ribbon(aes(ymin = rho_BM_lo, ymax = rho_BM_hi), fill = "#E69F00", alpha = 0.3) +
  geom_ribbon(aes(ymin = rho_BP_lo, ymax = rho_BP_hi), fill = "#009E73", alpha = 0.3) +
  geom_ribbon(aes(ymin = rho_MP_lo, ymax = rho_MP_hi), fill = "#CC79A7", alpha = 0.3) +
  geom_line(aes(y = rho_BM_t, color = "rho_BM")) +
  geom_line(aes(y = rho_BP_t, color = "rho_BP")) +
  geom_line(aes(y = rho_MP_t, color = "rho_MP")) +
  scale_color_manual(
    values = c("rho_BM" = "#E69F00", "rho_BP" = "#009E73", "rho_MP" = "#CC79A7"),
    labels = c("rho_BM" = expression(rho[BM]),
               "rho_BP" = expression(rho[BP]),
               "rho_MP" = expression(rho[MP]))
  ) +
  labs(x = "Year", y = "Branching fraction") +
  theme_panel

## Panel (d): Completion hazards with confidence bands
p_d <- ggplot(results_best, aes(x = year)) +
  geom_ribbon(aes(ymin = gamma_M_lo, ymax = gamma_M_hi), fill = "#E69F00", alpha = 0.3) +
  geom_ribbon(aes(ymin = gamma_P_lo, ymax = gamma_P_hi), fill = "#009E73", alpha = 0.3) +
  geom_line(aes(y = gamma_M_t, color = "gamma_M")) +
  geom_line(aes(y = gamma_P_t, color = "gamma_P")) +
  scale_color_manual(
    values = c("gamma_M" = "#E69F00", "gamma_P" = "#009E73"),
    labels = c("gamma_M" = expression(gamma[M]),
               "gamma_P" = expression(gamma[P]))
  ) +
  labs(x = "Year", y = "Completion hazard") +
  theme_panel

combined_plot <- (p_a | p_b) / (p_c | p_d) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")

print(combined_plot)
ggsave("output/results_grouped.pdf", combined_plot, width = 8, height = 7, device = cairo_pdf)

############################################################
## 15. Raw degree series (for context)
############################################################

p_raw <- pipeline_df %>%
  dplyr::select(year, bachelors, masters, phd) %>%
  pivot_longer(-year, names_to = "degree", values_to = "count") %>%
  mutate(degree = factor(degree, levels = c("bachelors", "masters", "phd"),
                         labels = c("Bachelor's", "Master's", "PhD"))) %>%
  ggplot(aes(x = year, y = count, color = degree, group = degree)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.3) +
  scale_y_log10() +
  scale_color_manual(values = c("Bachelor's" = "#0072B2", "Master's" = "#E69F00", "PhD" = "#009E73")) +
  labs(
    x = "Year", y = "Degrees awarded (log scale)",
    color = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

print(p_raw)
ggsave("output/raw_degree_series.pdf", p_raw, width = 7, height = 4, device = cairo_pdf)

############################################################
## 16. Save model comparison table
############################################################

write_csv(
  model_fits %>%
    dplyr::select(model_id, deg_gamma, deg_rho, use_inflows,
                  k, SSE, AIC, delta_AIC, BIC, delta_BIC, converged,
                  n_starts_conv),
  "output/model_comparison_grouped_degrees.csv"
)

cat("\n=== Analysis complete ===\n")
cat("Output files:\n")
cat("  - output/results_grouped.pdf (main figure)\n")
cat("  - output/residual_diagnostics_grouped.pdf\n")
cat("  - output/raw_degree_series.pdf\n")
cat("  - output/model_comparison_grouped_degrees.csv\n")

############################################################
## 17. OVERFITTING / GENERALIZATION CHECKS (REWRITTEN)
##
## Goal: a *scientifically solid* sanity check that does NOT take forever.
## Strategy:
##   (A) Rolling-origin 1-step hindcast for the dynamical model,
##       but only at a small set of cutoffs (every 5 years) and
##       with warm-start + relaxed optimizer settings (no Hessian).
##   (B) Same rolling-origin check for a non-dynamical smoother (GAM),
##       so you can say whether “dynamics beats generic smoothness.”
##   (C) Start-year robustness refits for the preferred spec.
############################################################

## (All required packages are attached at the top of the script.)

## ----------------------------------------------------------
## Helpers that match YOUR script’s definitions
## ----------------------------------------------------------

s_for_year <- function(year) (year - year_mid) / (0.5 * year_span)

tempvisa_for_year <- function(year) {
  v <- pipeline_df %>% filter(year == !!year) %>% pull(phd_tempvisa)
  if (length(v) != 1) stop("Could not find unique phd_tempvisa for year = ", year)
  v
}

## ----------------------------------------------------------
## Hindcast machinery: COLD deterministic multistart at full tolerance,
## FULLY PARALLELIZED by flattening (cutoff x start) into one task list.
## Earlier versions warm-started each training refit at the full-sample
## optimum with loose tolerances; that leaks post-cutoff information into
## the starting point and makes the per-series RMSEs strongly
## start-dependent. Cold starts keyed only to the training window remove
## the leakage.
## ----------------------------------------------------------

make_cv_starts <- function(train_max_year, free_params,
                           n_starts = 6, start_sd = 0.5) {
  base <- param_start[free_params]
  k    <- length(base)
  starts <- list(base)
  if (n_starts > 1) {
    set.seed(20000 + train_max_year)   # keyed to the training window only
    for (i in seq_len(n_starts - 1)) {
      starts[[i + 1]] <- base + rnorm(k, sd = start_sd)
    }
  }
  starts
}

## One-step-ahead prediction given fitted parameters on a training window.
predict_next_year_from_par <- function(train_df, par_free,
                                       deg_gamma, deg_rho, use_inflows) {

  sim_train <- simulate_pipeline(
    par_free    = par_free,
    data_df     = train_df,
    deg_gamma   = deg_gamma,
    deg_rho     = deg_rho,
    use_inflows = use_inflows
  )
  if (is.null(sim_train)) return(NULL)

  last_year <- max(train_df$year)
  next_year <- last_year + 1

  last_row <- sim_train %>% filter(year == last_year)
  if (nrow(last_row) != 1) return(NULL)

  M_t     <- last_row$M
  P_t     <- last_row$P
  m_hat_t <- last_row$m_hat

  # Observed bachelors at year t (for the update)
  b_t <- train_df %>% filter(year == last_year) %>% pull(bachelors)
  if (length(b_t) != 1) return(NULL)

  # Exogenous series at year t (for inflow), taken from full sample
  tempvisa_t <- tempvisa_for_year(last_year)

  # Evaluate time functions at s_t and s_{t+1}
  s_t    <- s_for_year(last_year)
  s_next <- s_for_year(next_year)

  par_all <- make_par_all(par_free)
  tf_2 <- eval_time_functions(par_all, s_vec = c(s_t, s_next),
                              deg_gamma = deg_gamma, deg_rho = deg_rho)

  gamma_M_t     <- tf_2$gamma_M_t[1]
  gamma_P_t     <- tf_2$gamma_P_t[1]
  rho_BM_t      <- tf_2$rho_BM_t[1]
  rho_BP_t      <- tf_2$rho_BP_t[1]
  rho_MP_t      <- tf_2$rho_MP_t[1]
  gamma_M_next  <- tf_2$gamma_M_t[2]
  gamma_P_next  <- tf_2$gamma_P_t[2]

  lambda_scale <- if (use_inflows) exp(par_all[["log_lambda_scale"]]) else 0
  lambda_P_t   <- lambda_scale * tempvisa_t

  # One-step stock update uses year t parameters (consistent with simulator)
  M_next <- M_t + rho_BM_t * b_t - gamma_M_t * M_t
  P_next <- P_t + rho_BP_t * b_t + rho_MP_t * m_hat_t + lambda_P_t - gamma_P_t * P_t

  # Next-year completions use year t+1 hazards (consistent with simulator)
  m_hat_next <- gamma_M_next * M_next
  p_hat_next <- gamma_P_next * P_next

  if (!is.finite(m_hat_next) || !is.finite(p_hat_next) || m_hat_next <= 0 || p_hat_next <= 0) return(NULL)

  tibble(
    train_end_year = last_year,
    test_year      = next_year,
    m_pred         = m_hat_next,
    p_pred         = p_hat_next
  )
}

make_cutoff_years <- function(years, first_train_end_year = 1990,
                              step_years = 5) {
  last_train_end_year <- years[length(years) - 1]  # must leave a T+1 test year
  cutoffs <- years[years >= first_train_end_year & years <= last_train_end_year]
  cutoffs <- cutoffs[seq(1, length(cutoffs), by = step_years)]
  ## Always include the final possible cutoff so the most recent year of
  ## data is used as a test point.
  if (!last_train_end_year %in% cutoffs) {
    cutoffs <- c(cutoffs, last_train_end_year)
  }
  cutoffs
}

rolling_origin_dyn <- function(full_df,
                               deg_gamma, deg_rho, use_inflows,
                               first_train_end_year = 1990,
                               step_years = 5,
                               n_starts = 6,
                               maxit = 3000,
                               reltol = 1e-8,
                               verbose = TRUE) {

  train_end_years <- make_cutoff_years(full_df$year,
                                       first_train_end_year, step_years)
  n_attempted <- length(train_end_years)
  free_params <- free_params_from_spec(deg_gamma, deg_rho, use_inflows)

  ## Flatten (cutoff x start) into a single task list and fit ALL of them
  ## in parallel across the available workers.
  tasks <- purrr::map(train_end_years, function(tcut) {
    starts <- make_cv_starts(tcut, free_params, n_starts = n_starts)
    purrr::map(seq_along(starts),
               function(i) list(tcut = tcut, start = starts[[i]]))
  })
  tasks <- purrr::list_flatten(tasks)

  if (verbose) cat("  fitting", length(tasks),
                   "hindcast optimizations in parallel across cutoffs:",
                   paste(train_end_years, collapse = ", "), "\n")

  fits <- furrr::future_map(tasks, function(task) {
    train_df <- full_df %>% filter(year <= task$tcut)
    if (nrow(train_df) < 15) return(NULL)
    fit <- tryCatch({
      optim(
        par         = task$start,
        fn          = loss_model,
        data_df     = train_df,
        deg_gamma   = deg_gamma,
        deg_rho     = deg_rho,
        use_inflows = use_inflows,
        method      = "BFGS",
        control     = list(maxit = maxit, reltol = reltol),
        hessian     = FALSE
      )
    }, error = function(e) NULL)
    if (is.null(fit) || !is.finite(fit$value)) return(NULL)
    list(tcut = task$tcut, fit = fit)
  }, .options = furrr_options(seed = TRUE))
  fits <- fits[!vapply(fits, is.null, logical(1))]

  ## Per cutoff: prefer converged solutions, take best SSE, then predict.
  preds <- map_dfr(train_end_years, function(tcut) {
    fits_t <- fits[vapply(fits, function(f) f$tcut == tcut, logical(1))]
    if (length(fits_t) == 0) {
      warning("Hindcast cutoff ", tcut, " failed and was dropped.")
      return(tibble())
    }
    conv <- vapply(fits_t, function(f) f$fit$convergence == 0, logical(1))
    if (any(conv)) fits_t <- fits_t[conv]
    vals <- vapply(fits_t, function(f) f$fit$value, numeric(1))
    best <- fits_t[[which.min(vals)]]$fit

    par_free <- best$par
    names(par_free) <- free_params
    train_df <- full_df %>% filter(year <= tcut)

    out <- predict_next_year_from_par(train_df, par_free,
                                      deg_gamma, deg_rho, use_inflows)
    if (is.null(out)) {
      warning("Hindcast cutoff ", tcut, " prediction failed and was dropped.")
      return(tibble())
    }
    out
  })

  if (nrow(preds) == 0) return(NULL)

  scored <- preds %>%
    left_join(full_df %>% dplyr::select(year, masters, phd), by = c("test_year" = "year")) %>%
    mutate(
      e_m = log(masters) - log(m_pred),
      e_p = log(phd)     - log(p_pred)
    )

  list(
    scored      = scored,
    cutoffs     = train_end_years,
    n_attempted = n_attempted,
    n_kept      = nrow(preds),
    rmse_m      = sqrt(mean(scored$e_m^2, na.rm = TRUE)),
    rmse_p      = sqrt(mean(scored$e_p^2, na.rm = TRUE)),
    rmse_all    = sqrt(mean(c(scored$e_m^2, scored$e_p^2), na.rm = TRUE))
  )
}

## ----------------------------------------------------------
## Rolling-origin wrapper (GAM benchmark)
## Fast and fully non-dynamical: smooth log series vs year.
## ----------------------------------------------------------

rolling_origin_gam <- function(full_df,
                               first_train_end_year = 1990,
                               step_years = 5,
                               k_smooth = 10,
                               verbose = TRUE) {

  ## Same cutoff set as the dynamical hindcast, for a like-for-like comparison
  train_end_years <- make_cutoff_years(full_df$year,
                                       first_train_end_year, step_years)
  
  preds <- map_dfr(train_end_years, function(T) {
    if (verbose) cat("  GAM hindcast fit ending", T, "...\n")
    train_df <- full_df %>% filter(year <= T)
    
    if (nrow(train_df) < 15) return(tibble())
    
    gm <- mgcv::gam(log(masters) ~ s(year, k = k_smooth), data = train_df, method = "REML")
    gp <- mgcv::gam(log(phd)     ~ s(year, k = k_smooth), data = train_df, method = "REML")
    
    next_year <- T + 1
    newdata <- tibble(year = next_year)
    
    m_pred <- exp(as.numeric(predict(gm, newdata = newdata)))
    p_pred <- exp(as.numeric(predict(gp, newdata = newdata)))
    
    if (!is.finite(m_pred) || !is.finite(p_pred) || m_pred <= 0 || p_pred <= 0) return(tibble())
    
    tibble(
      train_end_year = T,
      test_year      = next_year,
      m_pred         = m_pred,
      p_pred         = p_pred
    )
  })
  
  if (nrow(preds) == 0) return(NULL)
  
  scored <- preds %>%
    left_join(full_df %>% dplyr::select(year, masters, phd), by = c("test_year" = "year")) %>%
    mutate(
      e_m = log(masters) - log(m_pred),
      e_p = log(phd)     - log(p_pred)
    )
  
  list(
    scored   = scored,
    rmse_m   = sqrt(mean(scored$e_m^2, na.rm = TRUE)),
    rmse_p   = sqrt(mean(scored$e_p^2, na.rm = TRUE)),
    rmse_all = sqrt(mean(c(scored$e_m^2, scored$e_p^2), na.rm = TRUE))
  )
}

## ----------------------------------------------------------
## RUN SECTION 17 (preferred specification)
## ----------------------------------------------------------

cat("\n=== Section 17A: Rolling-origin 1-step hindcast (dynamical) ===\n")
dyn_cv <- rolling_origin_dyn(
  full_df     = pipeline_df,
  deg_gamma   = best_deg_gamma,
  deg_rho     = best_deg_rho,
  use_inflows = best_use_inflow,
  first_train_end_year = 1990,
  step_years = 5,
  verbose = TRUE
)

cat("\nCutoffs used:", paste(dyn_cv$cutoffs, collapse = ", "), "\n")
cat("Cutoffs attempted:", dyn_cv$n_attempted,
    "| kept:", dyn_cv$n_kept, "\n")
stopifnot(dyn_cv$n_kept == dyn_cv$n_attempted)  # no silent dropping

cat("\nDynamical RMSE (log scale):\n")
cat("  masters:", round(dyn_cv$rmse_m, 4), "\n")
cat("  phd:    ", round(dyn_cv$rmse_p, 4), "\n")
cat("  pooled: ", round(dyn_cv$rmse_all, 4), "\n")

cat("\n=== Section 17B: Rolling-origin 1-step hindcast (GAM benchmark) ===\n")
gam_cv <- rolling_origin_gam(
  full_df = pipeline_df,
  first_train_end_year = 1990,
  step_years = 5,
  k_smooth = 10,
  verbose = TRUE
)

cat("\nGAM RMSE (log scale):\n")
cat("  masters:", round(gam_cv$rmse_m, 4), "\n")
cat("  phd:    ", round(gam_cv$rmse_p, 4), "\n")
cat("  pooled: ", round(gam_cv$rmse_all, 4), "\n")

## Combine and save scored predictions (nice for an appendix/table)
cv_scored <- dyn_cv$scored %>%
  dplyr::select(train_end_year, test_year, m_pred, p_pred, masters, phd, e_m, e_p) %>%
  mutate(model = "dynamical") %>%
  bind_rows(
    gam_cv$scored %>%
      dplyr::select(train_end_year, test_year, m_pred, p_pred, masters, phd, e_m, e_p) %>%
      mutate(model = "gam")
  ) %>%
  arrange(model, test_year)

write_csv(cv_scored, "output/rolling_origin_hindcast_comparison.csv")
cat("\nWrote: rolling_origin_hindcast_comparison.csv\n")

## ----------------------------------------------------------
## Section 17C: Start-year robustness (preferred spec)
## (Use the *full* fitting routine here, but only 2–3 refits.)
## ----------------------------------------------------------

cat("\n=== Section 17C: Start-year robustness (preferred spec) ===\n")
start_years <- c(1974, 1979, 1984)

robust_tbl <- map_dfr(start_years, function(y0) {
  cat("  refit starting at", y0, "...\n")
  df2 <- pipeline_df %>% filter(year >= y0)
  
  fit2 <- fit_one_model_spec(
    deg_gamma   = best_deg_gamma,
    deg_rho     = best_deg_rho,
    use_inflows = best_use_inflow,
    data_df     = df2,
    label       = paste0("start_", y0),
    maxit       = 20000   # truncated windows have flatter objectives
  )
  
  tibble(
    start_year = y0,
    converged  = isTRUE(fit2$converged),
    k          = fit2$k,
    SSE        = fit2$SSE,
    rmse_log   = sqrt(fit2$SSE / (2 * nrow(df2)))
  )
})

print(robust_tbl)
write_csv(robust_tbl, "output/start_year_robustness_preferred_spec.csv")
cat("\nWrote: start_year_robustness_preferred_spec.csv\n")
############################################################
## 18. Stock-flow schematic of the compartmental model
##     (requested by Reviewer 1; purely diagrammatic,
##      independent of the fitted results)
############################################################

cat("\n=== Section 18: Stock-flow schematic ===\n")

sf_box <- function(xmin, xmax, ymin, ymax) {
  annotate("rect", xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
           fill = "grey93", color = "black", linewidth = 0.5)
}

## For dashed flows, draw the dashed shaft WITHOUT an arrowhead and add a
## short SOLID tip segment carrying the arrowhead, so the head is not
## rendered with a dashed outline.
arr <- arrow(length = unit(0.055, "npc"), type = "closed")

dashed_arrow <- function(x0, y0, x1, y1, tip_frac = 0.12) {
  xt <- x1 - tip_frac * (x1 - x0)
  yt <- y1 - tip_frac * (y1 - y0)
  list(
    annotate("segment", x = x0, y = y0, xend = xt, yend = yt,
             color = "black", linewidth = 0.5, linetype = "dashed"),
    annotate("segment", x = xt, y = yt, xend = x1, yend = y1,
             color = "black", linewidth = 0.5, arrow = arr)
  )
}

p_schematic <- ggplot() +
  ## Exogenous input node: observed bachelor's completions
  sf_box(0.0, 2.0, 2.1, 3.1) +
  annotate("text", x = 1.0, y = 2.78, label = "b(t)", parse = TRUE, size = 4.6, fontface = "bold") +
  annotate("text", x = 1.0, y = 2.42, label = "bachelor's completions\n(observed, exogenous)", size = 2.7) +
  ## Latent master's compartment
  sf_box(4.0, 6.2, 3.3, 4.4) +
  annotate("text", x = 5.1, y = 4.06, label = "M(t)", parse = TRUE, size = 4.6, fontface = "bold") +
  annotate("text", x = 5.1, y = 3.66, label = "latent master's stock\n(effective degree-producing)", size = 2.7) +
  ## Latent PhD compartment
  sf_box(4.0, 6.2, 0.3, 1.4) +
  annotate("text", x = 5.1, y = 1.06, label = "P(t)", parse = TRUE, size = 4.6, fontface = "bold") +
  annotate("text", x = 5.1, y = 0.66, label = "latent PhD stock\n(effective degree-producing)", size = 2.7) +
  ## Routing: b -> M
  annotate("segment", x = 2.0, y = 2.95, xend = 3.97, yend = 3.85, color = "black", linewidth = 0.6, arrow = arr) +
  annotate("text", x = 2.9, y = 3.72, label = "rho[BM](t)~b(t)", parse = TRUE, size = 3.4) +
  ## Routing: b -> P
  annotate("segment", x = 2.0, y = 2.25, xend = 3.97, yend = 1.15, color = "black", linewidth = 0.6, arrow = arr) +
  annotate("text", x = 2.8, y = 1.35, label = "rho[BP](t)~b(t)", parse = TRUE, size = 3.4) +
  ## Outflow: M -> observed master's completions
  annotate("segment", x = 6.2, y = 3.85, xend = 8.6, yend = 3.85, color = "black", linewidth = 0.6, arrow = arr) +
  annotate("text", x = 7.35, y = 4.14, label = "hat(m)(t)==gamma[M](t)~M(t)", parse = TRUE, size = 3.4) +
  annotate("text", x = 9.55, y = 3.85, label = "master's completions\nm(t) (observed)", size = 2.9) +
  ## Feed-forward: master's completions -> P
  annotate("segment", x = 7.1, y = 3.72, xend = 6.15, yend = 1.45, color = "black", linewidth = 0.6, arrow = arr) +
  annotate("text", x = 7.55, y = 2.55, label = "rho[MP](t)~hat(m)(t)", parse = TRUE, size = 3.4) +
  ## Outflow: P -> observed PhD completions
  annotate("segment", x = 6.2, y = 0.85, xend = 8.6, yend = 0.85, color = "black", linewidth = 0.6, arrow = arr) +
  annotate("text", x = 7.35, y = 1.14, label = "hat(p)(t)==gamma[P](t)~P(t)", parse = TRUE, size = 3.4) +
  annotate("text", x = 9.55, y = 0.85, label = "PhD completions\np(t) (observed)", size = 2.9) +
  ## Implicit exit from the pipeline (not modeled as a compartment)
  dashed_arrow(1.0, 2.1, 1.0, 0.95) +
  annotate("text", x = 1.0, y = 0.68, label = "implicit exit from pipeline:", size = 2.7) +
  annotate("text", x = 1.0, y = 0.44, label = "(1 - rho[BM](t) - rho[BP](t))~b(t)", parse = TRUE, size = 2.7) +
  ## Optional exogenous forcing into P (model variants with inflow term)
  dashed_arrow(3.0, 0.0, 3.97, 0.55) +
  annotate("text", x = 2.35, y = 0.12, label = "lambda~p[intl](t)~~(optional)", parse = TRUE, size = 3.0) +
  coord_cartesian(xlim = c(-0.2, 10.8), ylim = c(-0.25, 4.65), expand = FALSE) +
  theme_void()

print(p_schematic)
ggsave("output/stock_flow_schematic.pdf", p_schematic, width = 9, height = 4.2, device = cairo_pdf)
cat("Wrote: output/stock_flow_schematic.pdf\n")

plan(sequential)   # release parallel workers at end of script
