library(Rmpfr)

project_root_local <- if (
  exists("project_root", inherits = TRUE)
) project_root else getwd()

source(file.path(project_root_local, "utils", "utils.R"))

bounding_pairs <- function(f, theta, M, L, eps, initial_k = 0L,
                           bucket_size = 20L, prec = 64L) {
  prec <- as.integer(prec)
  k <- as.integer(initial_k)
  M <- as.integer(M)
  L <- mpfr(L, prec)

  leps <- log(mpfr(eps, prec))
  log2 <- log(mpfr(2, prec))
  log_L <- log(L)
  log1m_L <- log1p(-L)

  converged <- FALSE
  term <- function(j) mpfr(f(theta, j), prec)

  stopifnot(M >= 1L, L >= 0, L < 1, eps > 0,
            initial_k >= 0L, bucket_size >= 1L)

  prev_term <- term(k)
  current_term <- term(k + 1L)
  k <- k + 1L

  log_terms <- c(prev_term, current_term)
  log_sum_total <- mpfr(-Inf, prec)

  while (!converged) {

    if (length(log_terms) >= bucket_size ||
        k >= M + initial_k) {

      # log(r_{n-1}) = log(a_n / a_{n-1})
      log_r_prev <- current_term - prev_term

      if (log_r_prev < 0) {

        # log(a_n * L / (1 - L))
        bound1 <- current_term +
          log_L - log1m_L

        # log(a_n * r_{n-1} / (1 - r_{n-1}))
        bound2 <- current_term +
          log_r_prev - log(-expm1(log_r_prev))

        # Lower and upper remainder bounds
        lower_bound <- min(bound1, bound2)
        upper_bound <- max(bound1, bound2)

        # log(B_max - B_min)
        log_width <- if (upper_bound == lower_bound) {
          mpfr(-Inf, prec)
        } else {
          upper_bound +
            log(-expm1(lower_bound - upper_bound))
        }

        # B_max - B_min <= 2 * eps
        converged <- log_width <= log2 + leps
      }

      log_sum_total <- logsumexp(
        c(log_terms, log_sum_total), prec = prec
      )

      log_terms <- mpfr(numeric(0), prec)
    }

    if (converged || k >= M + initial_k) {
      break
    }

    k <- k + 1L
    prev_term <- current_term
    current_term <- term(k)
    log_terms <- c(log_terms, current_term)
  }

  if (!converged) {
    stop("The stopping criterion was not reached with the given M.")
  }

  # log(S_n + (B_min + B_max) / 2)
  result <- logsumexp(
    c(
      log_sum_total,
      lower_bound - log2,
      upper_bound - log2
    ),
    prec = prec
  )

  list(iterations = k - initial_k, value = result)
}