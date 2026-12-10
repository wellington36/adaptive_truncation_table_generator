suppressPackageStartupMessages({
  library(rstan)
  library(dplyr)
  library(knitr)
  library(kableExtra)
  library(COMPoissonReg)
  library(ggplot2)
  library(tidyr)
  library(purrr)
})

# ---------------- MCMC settings ----------------
iterations <- 5000L
max_iters <- 10000L
eps <- .Machine$double.eps
seed <- 123L

chains <- 4L
cores <- min(chains, parallel::detectCores())

# ---------------- RStan options ----------------
rstan_options(auto_write = TRUE)
options(mc.cores = cores)

# ---------------- Load data ----------------
data(couple, package = "COMPoissonReg")

y_obs <- couple$UPB

# ---------------- Validate raw data ---------------
stopifnot(
  is.numeric(y_obs),
  length(y_obs) > 0,
  all(is.finite(y_obs)),
  all(y_obs >= 0),
  all(y_obs == floor(y_obs))
)

# ---------------- Aggregate data ----------------
count_table <- table(y_obs)

data_df <- data.frame(
  count = as.integer(names(count_table)),
  frequency = as.integer(count_table)
) %>%
  arrange(count)

print(data_df)

# ---------------- Validate grouped data ----------------
stopifnot(
  all(is.finite(data_df$count)),
  all(is.finite(data_df$frequency)),
  all(data_df$count >= 0),
  all(data_df$frequency >= 0),
  all(data_df$count == floor(data_df$count)),
  all(data_df$frequency == floor(data_df$frequency)),
  sum(data_df$frequency) > 0,
  eps > 0,
  max_iters >= 2L
)

counts <- as.integer(data_df$count)
frequencies <- as.integer(data_df$frequency)

# ---------------- Shared Stan data ----------------
base_data <- list(
  N = length(counts),
  y = counts,
  freq = frequencies
)

# ---------------- Dataset information ----------------
cat(
  "\nTotal number of observations:",
  sum(frequencies),
  "\n"
)

cat(
  "Number of unique counts:",
  length(counts),
  "\n"
)

cat(
  "Maximum observed count:",
  max(counts),
  "\n"
)

cat(
  "Percentage of observed zeros:",
  100 * mean(y_obs == 0),
  "%\n"
)

stan_models <- list(
  fixed = rstan::stan_model(
    file = "stan/zicomp_fixed.stan"
  ),

  stt = rstan::stan_model(
    file = "stan/zicomp_stt.stan"
  ),

  bounding = rstan::stan_model(
    file = "stan/zicomp_bounding.stan"
  )
)

fit_zicomp <- function(
    method = c("fixed", "stt", "bounding"),
    fixed = 100L,
    eps = 2^(-52),
    max_iters = 10000L,
    iterations = 5000L,
    seed = 123L,
    chains = 4L,
    cores = min(chains, parallel::detectCores())
) {

  method <- match.arg(method)

  stopifnot(
    fixed >= 1L,
    fixed == floor(fixed),
    eps > 0,
    max_iters >= 2L,
    max_iters == floor(max_iters),
    iterations >= 1L
  )

  # ---------------- Prepare Stan data ----------------
  stan_data <- base_data

  if (method == "fixed") {
    stan_data$FIXED <- as.integer(fixed)

    method_label <- paste0("Fixed-", fixed)

  } else {

    stan_data$eps <- eps
    stan_data$MAX_ITERS <- as.integer(max_iters)

    method_label <- switch(
      method,
      stt = "Sum-to-Threshold",
      bounding = "Bounding Pairs"
    )
  }

  cat("\nFitting method:", method_label, "\n")

  # ---------------- Fit the model ----------------
  sampling_time <- system.time({

    fit <- rstan::sampling(
      object = stan_models[[method]],
      data = stan_data,
      seed = seed,
      refresh = floor(iterations / 5),
      iter = 2L * iterations,
      warmup = iterations,
      chains = chains,
      cores = cores,
      control = list(
        adapt_delta = 0.90,
        max_treedepth = 12
      )
    )

  })

  # ---------------- Posterior statistics ----------------
  parameters <- c("mu", "nu", "zi", "n")

  print(fit, pars = parameters)

  summary_fit <- summary(
    fit,
    pars = parameters
  )

  posterior_stats <- as.data.frame(
    summary_fit$summary
  )

  posterior_stats <- posterior_stats[
    parameters, , drop = FALSE
  ]

  # ---------------- Computational time ----------------
  chain_times <- rstan::get_elapsed_time(fit)

  avg_time_min <- mean(
    rowSums(chain_times)
  ) / 60

  wall_time_min <- unname(
    sampling_time["elapsed"]
  ) / 60

  # ESS per wall-clock minute
  ess_per_minute <- posterior_stats$n_eff /
    wall_time_min

  # ESS and Rhat are not meaningful for constant n
  constant_n <- isTRUE(
    posterior_stats["n", "sd"] == 0
  )

  if (constant_n) {

    posterior_stats["n", "n_eff"] <- NA_real_
    posterior_stats["n", "Rhat"] <- NA_real_
    posterior_stats["n", "se_mean"] <- 0

    ess_per_minute[parameters == "n"] <- NA_real_
  }

  # ---------------- Posterior summary table ----------------
  summary_table <- data.frame(
    Method = method_label,
    Parameter = parameters,
    Mean = posterior_stats$mean,
    Median = posterior_stats$`50%`,
    `95% BCI` = paste0(
      "[",
      round(posterior_stats$`2.5%`, 3),
      ", ",
      round(posterior_stats$`97.5%`, 3),
      "]"
    ),
    `Posterior SD` = posterior_stats$sd,
    MCSE = posterior_stats$se_mean,
    `ESS/minute` = ess_per_minute,
    Rhat = posterior_stats$Rhat,
    check.names = FALSE,
    row.names = NULL
  )

  # ---------------- MCMC diagnostics ----------------
  rstan::check_hmc_diagnostics(fit)

  sampler_params <- rstan::get_sampler_params(
    fit,
    inc_warmup = FALSE
  )

  n_divergent <- sum(vapply(
    sampler_params,
    function(x) sum(x[, "divergent__"]),
    numeric(1)
  ))

  n_max_treedepth <- sum(vapply(
    sampler_params,
    function(x) sum(x[, "treedepth__"] >= 12),
    numeric(1)
  ))

  # ---------------- Truncation statistics ----------------
  n_draws <- rstan::extract(
    fit,
    pars = "n"
  )$n

  truncation_stats <- data.frame(
    Method = method_label,
    Minimum = min(n_draws),
    Mean = mean(n_draws),
    Median = median(n_draws),
    SD = sd(n_draws),
    Q95 = unname(quantile(n_draws, 0.95)),
    Q99 = unname(quantile(n_draws, 0.99)),
    Maximum = max(n_draws),
    check.names = FALSE
  )

  # ---------------- Computational summary ----------------
  computational_stats <- data.frame(
    Method = method_label,
    `Average chain time (min)` = avg_time_min,
    `Wall-clock time (min)` = wall_time_min,
    `ESS/minute (mu)` = ess_per_minute[parameters == "mu"],
    `ESS/minute (nu)` = ess_per_minute[parameters == "nu"],
    `ESS/minute (zi)` = ess_per_minute[parameters == "zi"],
    Divergences = n_divergent,
    `Max treedepth hits` = n_max_treedepth,
    check.names = FALSE
  )

  # ---------------- Check truncation limit ----------------
  if (method != "fixed") {
    if (max(n_draws) >= 0.9 * max_iters) {
      warning(
        method_label,
        ": Some posterior draws require a truncation ",
        "index close to MAX_ITERS. Consider increasing ",
        "max_iters and refitting the model."
      )
    }
  }

  # ---------------- Print results ----------------
  print(summary_table)
  print(truncation_stats)
  print(computational_stats)

  # ---------------- Return results ----------------
  return(list(
    method = method_label,
    fit = fit,
    summary_table = summary_table,
    truncation_stats = truncation_stats,
    computational_stats = computational_stats,
    n_draws = n_draws,
    chain_times = chain_times,
    sampling_time = sampling_time
  ))
}

# ---------------- Fixed Truncation ----------------
res_fixed <- fit_zicomp(
  method = "fixed",
  fixed = 100L,
  iterations = iterations,
  seed = seed,
  chains = chains,
  cores = cores
)

# ---------------- Sum-to-Threshold ----------------
res_stt <- fit_zicomp(
  method = "stt",
  eps = eps,
  max_iters = max_iters,
  iterations = iterations,
  seed = seed,
  chains = chains,
  cores = cores
)

# ---------------- Bounding Pairs ----------------
res_bounding <- fit_zicomp(
  method = "bounding",
  eps = eps,
  max_iters = max_iters,
  iterations = iterations,
  seed = seed,
  chains = chains,
  cores = cores
)

# ---------------- Combine results ----------------
results <- list(
  res_fixed,
  res_stt,
  res_bounding
)

posterior_table <- bind_rows(
  lapply(results, function(x) x$summary_table)
)

posterior_table %>%
  kable(
    format = "html",
    digits = 3,
    caption = "ZI-COMP posterior summary by truncation method"
  ) %>%
  kable_styling(
    full_width = FALSE,
    bootstrap_options = c("striped", "hover")
  ) %>%
  collapse_rows(
    columns = 1,
    valign = "middle"
  )

truncation_table <- bind_rows(
  lapply(results, function(x) x$truncation_stats)
)

truncation_table %>%
  kable(
    format = "html",
    digits = 2,
    caption = "Number of evaluated summands by method"
  ) %>%
  kable_styling(
    full_width = FALSE,
    bootstrap_options = c("striped", "hover")
  )

computational_table <- bind_rows(
  lapply(results, function(x) x$computational_stats)
)

computational_table %>%
  kable(
    format = "html",
    digits = 3,
    caption = "ZI-COMP computational efficiency"
  ) %>%
  kable_styling(
    full_width = FALSE,
    bootstrap_options = c("striped", "hover")
  )

dir.create(
  "results/zicomp",
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  results,
  "results/zicomp/mcmc_results.rds"
)

write.csv(
  posterior_table,
  "results/zicomp/posterior_table.csv",
  row.names = FALSE
)

write.csv(
  truncation_table,
  "results/zicomp/truncation_table.csv",
  row.names = FALSE
)

write.csv(
  computational_table,
  "results/zicomp/computational_table.csv",
  row.names = FALSE
)

method_levels <- vapply(
  results,
  function(x) x$method,
  character(1)
)

truncation_draws <- bind_rows(
  lapply(results, function(x) {

    data.frame(
      Method = x$method,
      n = x$n_draws
    )
  })
) %>%
  mutate(
    Method = factor(Method, levels = method_levels)
  )

p_truncation <- ggplot(
  truncation_draws,
  aes(x = Method, y = n, fill = Method)
) +
  geom_boxplot(
    width = 0.5,
    outlier.alpha = 0.15
  ) +
  labs(
    x = NULL,
    y = "Number of evaluated summands",
    title = "ZI-COMP truncation behaviour"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 20,
      hjust = 1
    )
  )

print(p_truncation)

parameter_labels <- c(
  mu = "mu",
  nu = "nu",
  zi = "pi"
)

p_ess <- posterior_table %>%
  filter(Parameter %in% c("mu", "nu", "zi")) %>%
  mutate(
    Parameter = factor(
      Parameter,
      levels = c("mu", "nu", "zi")
    ),
    Method = factor(
      Method,
      levels = method_levels
    )
  ) %>%
  ggplot(
    aes(
      x = Method,
      y = `ESS/minute`,
      fill = Method
    )
  ) +
  geom_col(width = 0.65) +
  facet_wrap(
    ~ Parameter,
    scales = "free_y",
    labeller = as_labeller(
      parameter_labels,
      default = label_parsed
    )
  ) +
  labs(
    x = NULL,
    y = "ESS per wall-clock minute",
    title = "ZI-COMP MCMC computational efficiency"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 20,
      hjust = 1
    )
  )

print(p_ess)

p_time <- computational_table %>%
  mutate(
    Method = factor(
      Method,
      levels = method_levels
    )
  ) %>%
  ggplot(
    aes(
      x = Method,
      y = `Wall-clock time (min)`,
      fill = Method
    )
  ) +
  geom_col(width = 0.65) +
  geom_text(
    aes(
      label = round(`Wall-clock time (min)`, 2)
    ),
    vjust = -0.5,
    size = 4
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    x = NULL,
    y = "Wall-clock time (minutes)",
    title = "ZI-COMP computational time"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 20,
      hjust = 1
    )
  )

print(p_time)

posterior_draws <- bind_rows(
  lapply(results, function(x) {

    draws <- rstan::extract(
      x$fit,
      pars = c("mu", "nu", "zi")
    )

    data.frame(
      Method = x$method,
      mu = draws$mu,
      nu = draws$nu,
      zi = draws$zi
    )
  })
) %>%
  pivot_longer(
    cols = c(mu, nu, zi),
    names_to = "Parameter",
    values_to = "Value"
  ) %>%
  mutate(
    Method = factor(
      Method,
      levels = method_levels
    ),
    Parameter = factor(
      Parameter,
      levels = c("mu", "nu", "zi")
    )
  )

p_posterior <- ggplot(
  posterior_draws,
  aes(
    x = Value,
    colour = Method,
    linetype = Method
  )
) +
  geom_density(
    linewidth = 1.1
  ) +
  facet_wrap(
    ~ Parameter,
    scales = "free",
    labeller = as_labeller(
      parameter_labels,
      default = label_parsed
    )
  ) +
  labs(
    x = "Parameter value",
    y = "Posterior density",
    colour = "Method",
    linetype = "Method",
    title = "ZI-COMP posterior distributions"
  ) +
  theme_bw(base_size = 14) +
  theme(legend.position = "bottom")

print(p_posterior)

# ---------------- Stable log-sum-exp ----------------
log_sum_exp <- function(x) {
  m <- max(x)

  if (is.infinite(m)) {
    return(m)
  }

  m + log(sum(exp(x - m)))
}

# ---------------- COM-Poisson log-kernel ----------------
log_kernel_comp <- function(mu, nu, k) {
  log_lambda <- nu * log(mu)
  k * log_lambda - nu * lgamma(k + 1)
}

# ---------------- Normalising constant ----------------
logZ_comp <- function(
    mu,
    nu,
    method = c("fixed", "stt", "bounding"),
    fixed = 100L,
    eps = 2^(-52),
    max_iters = 10000L
) {

  method <- match.arg(method)

  stopifnot(
    is.finite(mu),
    is.finite(nu),
    mu > 0,
    nu > 0,
    eps > 0,
    fixed >= 1L,
    max_iters >= 2L
  )

  log_lambda <- nu * log(mu)

  # ---------------- Fixed Truncation ----------------
  if (method == "fixed") {
    log_terms <- log_kernel_comp(
      mu, nu, 0:(fixed - 1L)
    )

    return(list(
      logZ = log_sum_exp(sort(log_terms)),
      n = fixed
    ))
  }

  # ---------------- Adaptive methods ----------------
  storeVal <- numeric(max_iters)
  leps <- log(eps)
  i <- 2L

  storeVal[1:2] <- log_kernel_comp(
    mu, nu, 0:1
  )

  repeat {
    log_r_prev <- log_lambda -
      nu * log(i - 1)

    # ---------------- STT ----------------
    if (method == "stt") {

      if (
        storeVal[i] <= leps &&
        log_r_prev <= log(0.5)
      ) {

        return(list(
          logZ = log_sum_exp(
            sort(storeVal[seq_len(i)])
          ),
          n = i
        ))
      }

    # ---------------- Bounding Pairs ----------------
    } else if (log_r_prev < 0) {

      log_upper_bound <-
        storeVal[i] +
        log_r_prev -
        log(-expm1(log_r_prev))

      if (log_upper_bound <= log(2) + leps) {

        logS <- log_sum_exp(
          sort(storeVal[seq_len(i)])
        )

        logZ <- log_sum_exp(
          c(logS, log_upper_bound - log(2))
        )

        return(list(
          logZ = logZ,
          n = i
        ))
      }
    }

    # ---------------- Convergence verification ----------------
    if (i >= max_iters) {

      stop(
        "Stopping criterion not satisfied: ",
        "method = ", method,
        ", mu = ", mu,
        ", nu = ", nu
      )
    }

    i <- i + 1L

    storeVal[i] <-
      (i - 1) * log_lambda -
      nu * lgamma(i)
  }
}

loglik_zicomp <- function(
    mu,
    nu,
    zi,
    logZ,
    counts,
    frequencies
) {

  log_lambda <- nu * log(mu)

  log_comp_p <-
    counts * log_lambda -
    nu * lgamma(counts + 1) -
    logZ

  log_p <- numeric(length(counts))

  zero <- counts == 0

  # ---------------- Zero observations ----------------
  log_p[zero] <- log_sum_exp(
    c(
      log(zi),
      log1p(-zi) - logZ
    )
  )

  # ---------------- Positive observations ----------------
  log_p[!zero] <-
    log1p(-zi) +
    log_comp_p[!zero]

  # ---------------- Grouped log-likelihood ----------------
  active <- frequencies > 0

  sum(frequencies[active] * log_p[active])
}

loglik_error_zicomp <- function(
    zi,
    logZ_est,
    logZ_ref,
    M0,
    Mpos
) {

  # Difference in log-normalising constants
  delta <- logZ_est - logZ_ref

  # Probability that an observed zero comes from
  # the COM-Poisson component under the reference model
  log_p0_ref <- log_sum_exp(
    c(
      log(zi),
      log1p(-zi) - logZ_ref
    )
  )

  w0 <- exp(
    log1p(-zi) -
    logZ_ref -
    log_p0_ref
  )

  # Stable difference in log-probabilities of zeros
  # h(z + delta) - h(z)

  if (abs(delta) <= 0.5) {

    delta_zero <- log1p(
      w0 * expm1(-delta)
    )

  } else {

    log_p0_est <- log_sum_exp(
      c(
        log(zi),
        log1p(-zi) - logZ_est
      )
    )

    delta_zero <- log_p0_est - log_p0_ref
  }

  # Signed log-likelihood discrepancy
  M0 * delta_zero - Mpos * delta
}

# ---------------- Reference posterior draws ----------------
reference_draws <- rstan::extract(
  res_bounding$fit,
  pars = c("mu", "nu", "zi")
)

reference_draws <- data.frame(
  mu = reference_draws$mu,
  nu = reference_draws$nu,
  zi = reference_draws$zi
)

set.seed(seed)

reference_draws <- reference_draws %>%
  slice_sample(
    n = min(1000L, nrow(reference_draws))
  ) %>%
  mutate(
    Draw = row_number()
  )

# ---------------- Methods ----------------
methods <- c(
  "fixed",
  "stt",
  "bounding"
)

# ---------------- Sample sizes ----------------
M <- sum(frequencies)
M0 <- sum(frequencies[counts == 0])
Mpos <- M - M0

# ---------------- Numerical experiment ----------------
error_results <- map_dfr(
  seq_len(nrow(reference_draws)),
  function(i) {
    mu_i <- reference_draws$mu[i]
    nu_i <- reference_draws$nu[i]
    zi_i <- reference_draws$zi[i]

    # Tighter truncation reference
    ref <- logZ_comp(
      mu = mu_i,
      nu = nu_i,
      method = "bounding",
      eps = 1e-20,
      max_iters = 100000L
    )

    map_dfr(
      methods,
      function(m) {
        est <- logZ_comp(
          mu = mu_i,
          nu = nu_i,
          method = m,
          fixed = 100L,
          eps = eps,
          max_iters = max_iters
        )

        # Signed log-likelihood discrepancy
        ll_error <- loglik_error_zicomp(
          zi = zi_i,
          logZ_est = est$logZ,
          logZ_ref = ref$logZ,
          M0 = M0,
          Mpos = Mpos
        )

        data.frame(
          Draw = i,
          mu = mu_i,
          nu = nu_i,
          zi = zi_i,
          Method = m,
          logZ_ref = ref$logZ,
          logZ_est = est$logZ,
          n = est$n,
          logZ_error = est$logZ - ref$logZ,
          abs_logZ_error = abs(est$logZ - ref$logZ),
          ll_error = ll_error,
          abs_ll_error = abs(ll_error),
          ll_error_bound = M * abs(est$logZ - ref$logZ)
        )
      }
    )
  }
)

error_table <- error_results %>%
  group_by(Method) %>%
  summarise(
    Mean_n = mean(n),
    Median_n = median(n),
    Max_n = max(n),
    Mean_abs_logZ_error = mean(abs_logZ_error),
    P95_abs_logZ_error = quantile(abs_logZ_error, 0.95),
    Max_abs_logZ_error = max(abs_logZ_error),
    Mean_abs_ll_error = mean(abs_ll_error),
    P95_abs_ll_error = quantile(abs_ll_error, 0.95),
    Max_abs_ll_error = max(abs_ll_error),
    .groups = "drop"
  )

error_table %>%
  mutate(
    across(
      contains("error"),
      ~ formatC(.x, format = "e", digits = 3)
    )
  ) %>%
  kable(
    format = "html",
    digits = 3,
    caption = "ZI-COMP numerical approximation error"
  ) %>%
  kable_styling(
    full_width = FALSE,
    bootstrap_options = c("striped", "hover")
  )

FLOOR <- 1e-16

p_error <- error_results %>%
  mutate(
    error = pmax(abs_ll_error, FLOOR),

    Method = factor(
      Method,
      levels = c("fixed", "stt", "bounding"),
      labels = c(
        "Fixed-100",
        "Sum-to-Threshold",
        "Bounding Pairs"
      )
    )
  ) %>%
  ggplot(
    aes(
      x = n,
      y = error,
      colour = Method,
      shape = Method
    )
  ) +
  annotate(
    "rect",
    xmin = -Inf,
    xmax = Inf,
    ymin = FLOOR,
    ymax = FLOOR * 1.5,
    fill = "grey85",
    alpha = 0.6
  ) +
  geom_point(
    alpha = 0.3,
    size = 2
  ) +
  scale_x_log10(
    breaks = scales::breaks_log(base = 10),
    labels = scales::label_math(10^.x)
  ) +
  scale_y_log10(
    breaks = scales::breaks_log(base = 10),
    labels = scales::label_math(10^.x)
  ) +
  labs(
    x = "Number of evaluated summands",
    y = "Absolute log-likelihood discrepancy",
    colour = "Method",
    shape = "Method",
    title = "ZI-COMP accuracy versus computational effort",
    caption = "Discrepancies below 1e-16 are displayed at the plotting floor."
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom"
  )

print(p_error)

sensitivity_results <- error_results %>%
  mutate(
    # Stable calculation of the COM-Poisson
    # contribution to the probability of a zero
    w0 = plogis(log1p(-zi) - log(zi) - logZ_ref),
    M_eff = Mpos + M0 * w0,
    relative_sensitivity = M_eff / M,
    first_order_error = M_eff * abs_logZ_error
  )

sensitivity_results %>%
  filter(Method == "bounding") %>%
  summarise(
    Mean_sensitivity = mean(relative_sensitivity),
    Median_sensitivity = median(relative_sensitivity),
    Min_sensitivity = min(relative_sensitivity),
    Max_sensitivity = max(relative_sensitivity)
  )

p_sensitivity <- sensitivity_results %>%
  filter(Method == "bounding") %>%
  ggplot(
    aes(
      x = zi,
      y = relative_sensitivity,
      colour = nu
    )
  ) +
  geom_point(
    alpha = 0.5,
    size = 2
  ) +
  scale_colour_viridis_c(
    name = expression(nu)
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  labs(
    x = expression(pi),
    y = expression(M[eff] / M),
    title = "Effect of zero inflation on numerical sensitivity"
  ) +
  theme_bw(base_size = 14)

print(p_sensitivity)

comparison_n <- error_results %>%
  filter(Method %in% c("stt", "bounding")) %>%
  select(Draw, Method, n) %>%
  pivot_wider(
    names_from = Method,
    values_from = n
  ) %>%
  mutate(
    Saved_terms = stt - bounding,

    Reduction = 100 * (
      stt - bounding
    ) / stt
  )

stopifnot(
  all(comparison_n$bounding <= comparison_n$stt)
)

comparison_n %>%
  summarise(
    Mean_saved_terms = mean(Saved_terms),
    Median_saved_terms = median(Saved_terms),
    Max_saved_terms = max(Saved_terms),
    Mean_reduction = mean(Reduction),
    Max_reduction = max(Reduction),
    Percentage_BP_better = 100 * mean(Saved_terms > 0)
  )
