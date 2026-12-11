suppressPackageStartupMessages({
  library(rstan)
  library(readr)
  library(dplyr)
  library(knitr)
  library(kableExtra)
})

# ---------------- MCMC settings ----------------
iterations <- 5000L
max_iters <- 10000L
eps <- .Machine$double.eps
seed <- 123L
fixed_n <- 100L

chains <- 4L
cores <- min(chains, parallel::detectCores())

# ---------------- RStan options ----------------
rstan_options(auto_write = TRUE)
options(mc.cores = cores)

# ---------------- Read data ----------------
data_df <- read_csv(
  "data/Shmuelli_2005.csv",
  show_col_types = FALSE
) %>%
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

stan_models <- list(
  fixed = rstan::stan_model(
    file = "stan/comp_fixed.stan"
  ),

  stt = rstan::stan_model(
    file = "stan/comp_stt.stan"
  ),

  bounding = rstan::stan_model(
    file = "stan/comp_bounding.stan"
  )
)

fit_comp <- function(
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
    eps > 0,
    max_iters >= 2L,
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
  parameters <- c("mu", "nu", "n")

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

  # ESS and Rhat are not informative for constant n
  constant_n <- isTRUE(
    posterior_stats["n", "sd"] == 0
  )

  if (constant_n) {
    posterior_stats["n", "n_eff"] <- NA_real_
    posterior_stats["n", "Rhat"] <- NA_real_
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
res_fixed_100 <- fit_comp(
  method = "fixed",
  fixed = 100L,
  iterations = iterations,
  seed = seed,
  chains = chains,
  cores = cores
)

res_fixed_3300 <- fit_comp(
  method = "fixed",
  fixed = 3300L,
  iterations = iterations,
  seed = seed,
  chains = chains,
  cores = cores
)

# ---------------- Sum-to-Threshold ----------------
res_stt <- fit_comp(
  method = "stt",
  eps = eps,
  max_iters = max_iters,
  iterations = iterations,
  seed = seed,
  chains = chains,
  cores = cores
)

# ---------------- Bounding Pairs ----------------
res_bounding <- fit_comp(
  method = "bounding",
  eps = eps,
  max_iters = max_iters,
  iterations = iterations,
  seed = seed,
  chains = chains,
  cores = cores
)

results <- list(
  res_fixed_100,
  res_fixed_3300,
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
    caption = "Posterior summary by truncation method"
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
    caption = "Computational efficiency by truncation method"
  ) %>%
  kable_styling(
    full_width = FALSE,
    bootstrap_options = c("striped", "hover")
  )

library(ggplot2)

truncation_draws <- bind_rows(
  lapply(results, function(x) {
    data.frame(
      Method = x$method,
      n = x$n_draws
    )
  })
)

truncation_draws$Method <- factor(
  truncation_draws$Method,
  levels = c(
    "Fixed-100",
    "Sum-to-Threshold",
    "Bounding Pairs"
  )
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
    title = "Truncation behaviour by method"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none"
  )

print(p_truncation)

p_ess <- posterior_table %>%
  filter(Parameter %in% c("mu", "nu")) %>%
  mutate(
    Parameter = factor(
      Parameter,
      levels = c("mu", "nu")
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
    title = "MCMC computational efficiency"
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

p_time <- ggplot(
  computational_table,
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
    title = "Computational time by truncation method"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none"
  )

print(p_time)
print(posterior_table)