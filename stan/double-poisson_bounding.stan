functions {

  real log_kernel(real mu, real phi, int n) {

    if (n == 0)
      return 0;

    return -n
           + n * log(n)
           - lgamma(n + 1.0)
           + phi * n
           + phi * n * log(mu)
           - phi * n * log(n);
  }

  // Logarithm of r_k = a_{k+1} / a_k
  real log_ratio(real mu, real phi, int k) {

    if (k == 0)
      return phi - 1.0 + phi * log(mu);

    return phi - 1.0
           + phi * log(mu)
           - phi * log(k + 1.0)
           + (1.0 - phi) * k * log1p(1.0 / k);
  }

  array[] real infiniteBoundingPairs(
      real mu, real phi, real epsilon, int MAX_ITERS) {

    vector[MAX_ITERS] storeVal;

    real leps = log(epsilon);
    real log2 = log(2.0);

    real log_upper_bound = positive_infinity();

    real logZ;
    real log_r_prev;

    int i = 2;
    int converged = 0;

    // Initial terms: a_0 and a_1
    storeVal[1] = log_kernel(mu, phi, 0);
    storeVal[2] = log_kernel(mu, phi, 1);

    while (1) {

      // Current mathematical index: k = i - 1
      // Previous ratio index: k - 1 = i - 2

      // Check sufficient condition for decreasing ratios
      if (i >= 3 && phi * (i - 1.0) >= 1.0) {

        log_r_prev = log_ratio(mu, phi, i - 2);

        // The remainder bounds require r_{k-1} < 1
        if (log_r_prev < 0) {

          // B_max = a_k * r_{k-1} / (1-r_{k-1})
          // B_min = 0 because L = 0

          log_upper_bound =
            storeVal[i] + log_r_prev
            - log1m_exp(log_r_prev);

          // B_max - B_min <= 2 * epsilon
          if (log_upper_bound <= log2 + leps) {

            converged = 1;
            break;
          }
        }
      }

      if (i >= MAX_ITERS) {
        break;
      }

      i += 1;

      storeVal[i] = log_kernel(mu, phi, i - 1);
    }

    // Do not return an uncertified approximation
    if (converged == 0) {

      reject("Error-bounding pairs did not converge. ",
             "MAX_ITERS = ", MAX_ITERS,
             ", mu = ", mu,
             ", phi = ", phi);
    }

    // Logarithm of the partial sum
    logZ = log_sum_exp(sort_asc(storeVal[:i]));

    // Midpoint approximation:
    // Z_hat = S_k + B_max / 2
    logZ = log_sum_exp(
      logZ,
      log_upper_bound - log2
    );

    return {logZ, 1.0 * i};
  }
}

data {
  int<lower=1> N;
  array[N] int<lower=0> y;
  array[N] int<lower=0> freq;

  real<lower=0> eps;
  int<lower=2> MAX_ITERS;
}

transformed data {

  if (eps <= 0) {
    reject("eps must be strictly positive.");
  }
}

parameters {
  real<lower=0> mu;
  real<lower=0, upper=10> phi;
}

transformed parameters {

  real logZ;

  array[2] real infiniteBPApproach =
    infiniteBoundingPairs(mu, phi, eps, MAX_ITERS);

  logZ = infiniteBPApproach[1];
}

model {

  vector[N] log_p;

  // Priors
  mu ~ normal(0, 5);
  phi ~ uniform(0, 10);

  // Log-likelihood
  for (j in 1:N) {

    log_p[j] = log_kernel(mu, phi, y[j]) - logZ;

    target += freq[j] * log_p[j];
  }
}

generated quantities {
  real n = infiniteBPApproach[2];
}
