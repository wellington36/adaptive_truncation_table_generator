suppressPackageStartupMessages({
  library(rstan)
  library(readr)
  library(dplyr)
  library(knitr)
  library(kableExtra)
  library(ggplot2)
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

# ---------------- Read data ----------------
data_raw <- read_csv(
  "data/fertility.csv",
  show_col_types = FALSE
)

print(data_raw)

# ---------------- Validate raw data ----------------
stopifnot(
  "children" %in% names(data_raw),
  is.numeric(data_raw$children),
  all(is.finite(data_raw$children)),
  all(data_raw$children >= 0),
  all(data_raw$children == floor(data_raw$children)),
  nrow(data_raw) > 0
)

# ---------------- Aggregate data ----------------
data_df <- data_raw %>%
  count(children, name = "frequency") %>%
  rename(count = children) %>%
  arrange(count)

print(data_df)

# ---------------- Validate input ----------------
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

# Data shared by all methods
base_data <- list(
  N = length(counts),
  y = counts,
  freq = frequencies
)

cat(
  "\nTotal number of observations:",
  sum(frequencies),
  "\n"
)

stan_models <- list(
  approx = rstan::stan_model(
    file = "stan/double-poisson_approx.stan"
  ),

  fixed = rstan::stan_model(
    file = "stan/double-poisson_fixed.stan"
  ),

  stt = rstan::stan_model(
    file = "stan/double-poisson_stt.stan"
  ),

  bounding = rstan::stan_model(
    file = "stan/double-poisson_bounding.stan"
  )

)

fit_double_poisson <- function(
    method = c("approx", "fixed", "stt", "bounding"),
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
    eps > 0,
    max_iters >= 2L,
    iterations >= 1L
  )

  # ---------------- Prepare Stan data ----------------
  stan_data <- base_data

  if (method == "approx") {
    method_label <- "Approximate"

  } else if (method == "fixed") {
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
  parameters <- c("mu", "phi", "n")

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
    `ESS/minute (phi)` = ess_per_minute[parameters == "phi"],
    Divergences = n_divergent,
    `Max treedepth hits` = n_max_treedepth,
    check.names = FALSE
  )

  # ---------------- Check truncation limit ----------------
  if (method %in% c("stt", "bounding")) {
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

# ---------------- Analytical approximation ----------------
res_approx <- fit_double_poisson(
  method = "approx",
  iterations = iterations,
  seed = seed,
  chains = chains,
  cores = cores
)

# ---------------- Fixed Truncation ----------------
res_fixed <- fit_double_poisson(
  method = "fixed",
  fixed = 100L,
  iterations = iterations,
  seed = seed,
  chains = chains,
  cores = cores
)

# ---------------- Sum-to-Threshold ----------------
res_stt <- fit_double_poisson(
  method = "stt",
  eps = eps,
  max_iters = max_iters,
  iterations = iterations,
  seed = seed,
  chains = chains,
  cores = cores
)

# ---------------- Bounding Pairs ----------------
res_bounding <- fit_double_poisson(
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
  res_approx,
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
    caption = "Double Poisson posterior summary by method"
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

method_levels <- c(
  "Approximate",
  "Fixed-100",
  "Sum-to-Threshold",
  "Bounding Pairs"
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
    title = "Double Poisson truncation behaviour"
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

p_ess <- posterior_table %>%
  filter(Parameter %in% c("mu", "phi")) %>%
  mutate(
    Parameter = factor(
      Parameter,
      levels = c("mu", "phi")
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
    labeller = label_parsed
  ) +
  labs(
    x = NULL,
    y = "ESS per wall-clock minute",
    title = "Double Poisson MCMC computational efficiency"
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

computational_table <- bind_rows(
  lapply(results, function(x) x$computational_stats)
)

computational_table %>%
  kable(
    format = "html",
    digits = 3,
    caption = "Double Poisson computational efficiency"
  ) %>%
  kable_styling(
    full_width = FALSE,
    bootstrap_options = c("striped", "hover")
  )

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
    title = "Double Poisson computational time"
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

library(tidyr)

posterior_draws <- bind_rows(
  lapply(results, function(x) {

    draws <- rstan::extract(
      x$fit,
      pars = c("mu", "phi")
    )

    data.frame(
      Method = x$method,
      mu = draws$mu,
      phi = draws$phi
    )
  })
) %>%
  pivot_longer(
    cols = c(mu, phi),
    names_to = "Parameter",
    values_to = "Value"
  ) %>%
  mutate(
    Method = factor(
      Method,
      levels = method_levels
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
    labeller = label_parsed
  ) +
  labs(
    x = "Parameter value",
    y = "Posterior density",
    colour = "Method",
    linetype = "Method",
    title = "Double Poisson posterior distributions"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom"
  )

print(p_posterior)

# ---------------- Stable log-sum-exp ----------------
log_sum_exp <- function(x) {
  m <- max(x)
  if (is.infinite(m)) {
    return(m)
  }

  m + log(sum(exp(x - m)))
}

# ---------------- Double Poisson kernel ----------------
log_kernel_dp <- function(mu, phi, k) {
  out <- numeric(length(k))
  idx <- k > 0
  x <- k[idx]

  out[idx] <-
    -x +
    x * log(x) -
    lgamma(x + 1) +
    phi * x +
    phi * x * log(mu) -
    phi * x * log(x)

  out
}

# ---------------- Consecutive-term ratio ----------------
log_ratio_dp <- function(mu, phi, k) {
  if (k == 0) {
    return(phi - 1 + phi * log(mu))
  }

  phi - 1 +
    phi * log(mu) -
    phi * log(k + 1) +
    (1 - phi) * k * log1p(1 / k)
}

# ---------------- Normalising constant ----------------
logZ_dp <- function(
    mu,
    phi,
    method = c("approx", "fixed", "stt", "bounding"),
    fixed = 100L,
    eps = 2^(-52),
    max_iters = 10000L
) {

  method <- match.arg(method)

  stopifnot(
    is.finite(mu),
    is.finite(phi),
    mu > 0,
    phi > 0,
    eps > 0,
    fixed >= 1L,
    max_iters >= 2L
  )

  # Analytical approximation
  if (method == "approx") {

    return(list(
      logZ = phi * mu - 0.5 * log(phi),
      n = 0L
    ))
  }

  # Fixed truncation
  if (method == "fixed") {

    log_terms <- log_kernel_dp(
      mu,
      phi,
      0:(fixed - 1L)
    )

    return(list(
      logZ = log_sum_exp(sort(log_terms)),
      n = fixed
    ))
  }

  # Adaptive methods
  storeVal <- numeric(max_iters)

  leps <- log(eps)

  i <- 2L

  storeVal[1:2] <- log_kernel_dp(
    mu,
    phi,
    0:1
  )

  repeat {

    if (i >= 3L && phi * (i - 1) >= 1) {

      log_r_prev <- log_ratio_dp(
        mu,
        phi,
        i - 2L
      )

      if (method == "stt") {

        if (
          storeVal[i] <= leps &&
          log_r_prev <= log(0.5)
        ) {

          return(list(
            logZ = log_sum_exp(sort(storeVal[seq_len(i)])),
            n = i
          ))
        }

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
    }

    if (i >= max_iters) {

      stop(
        "Stopping criterion not satisfied: ",
        "method = ", method,
        ", mu = ", mu,
        ", phi = ", phi
      )
    }

    i <- i + 1L

    storeVal[i] <- log_kernel_dp(
      mu,
      phi,
      i - 1L
    )
  }
}

library(purrr)

reference_draws <- rstan::extract(
  res_bounding$fit,
  pars = c("mu", "phi")
)

reference_draws <- data.frame(
  mu = reference_draws$mu,
  phi = reference_draws$phi
)

set.seed(seed)

reference_draws <- reference_draws %>%
  slice_sample(
    n = min(1000L, nrow(reference_draws))
  ) %>%
  mutate(
    Draw = row_number()
  )

methods <- c(
  "approx",
  "fixed",
  "stt",
  "bounding"
)

M <- sum(frequencies)

error_results <- map_dfr(
  seq_len(nrow(reference_draws)),
  function(i) {
    mu_i <- reference_draws$mu[i]
    phi_i <- reference_draws$phi[i]

    # Numerical reference
    ref <- logZ_dp(
      mu = mu_i,
      phi = phi_i,
      method = "bounding",
      eps = 1e-20,
      max_iters = 100000L
    )

    map_dfr(
      methods,
      function(m) {

        est <- logZ_dp(
          mu = mu_i,
          phi = phi_i,
          method = m,
          fixed = 100L,
          eps = eps,
          max_iters = max_iters
        )

        data.frame(
          Draw = i,
          mu = mu_i,
          phi = phi_i,
          Method = m,
          logZ_ref = ref$logZ,
          logZ_est = est$logZ,
          n = est$n,
          logZ_error = est$logZ - ref$logZ,
          abs_logZ_error = abs(
            est$logZ - ref$logZ
          ),
          abs_ll_error = M * abs(
            est$logZ - ref$logZ
          )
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
    P95_abs_logZ_error = quantile(
      abs_logZ_error, 0.95
    ),
    Max_abs_logZ_error = max(abs_logZ_error),
    Mean_abs_ll_error = mean(abs_ll_error),
    P95_abs_ll_error = quantile(
      abs_ll_error, 0.95
    ),
    Max_abs_ll_error = max(abs_ll_error),
    .groups = "drop"
  )

error_table %>%
  kable(
    format = "html",
    digits = 8,
    caption = "Numerical approximation error at common parameter values"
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
      levels = methods,
      labels = method_levels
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
  geom_point(
    alpha = 0.3,
    size = 2
  ) +
  scale_y_log10(
    labels = scales::label_math(10^.x),
    breaks = scales::breaks_log(n = 8)
  ) +
  labs(
    x = "Number of evaluated summands",
    y = "Absolute log-likelihood discrepancy",
    colour = "Method",
    shape = "Method",
    title = "Accuracy versus computational effort"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom"
  )

print(p_error)

comparison_n <- error_results %>%
  filter(Method %in% c("stt", "bounding")) %>%
  select(Draw, Method, n) %>%
  pivot_wider(
    names_from = Method,
    values_from = n
  ) %>%
  mutate(
    Saved_terms = stt - bounding,
    Reduction = 100 * (stt - bounding) / stt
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

print(posterior_table)