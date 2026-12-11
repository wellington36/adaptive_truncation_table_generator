functions {

  real log_kernel(real log_lambda, real nu, int y) {
    return y * log_lambda - nu * lgamma(y + 1.0);
  }

  array[] real infiniteSumToThreshold(
      real log_lambda, real nu,
      real epsilon, int MAX_ITERS) {

    vector[MAX_ITERS] storeVal;

    real leps = log(epsilon);
    real log_M_bound = log(0.5);

    real logZ;
    real log_r_prev;

    int i = 2;
    int converged = 0;

    // Initial terms: a_0 and a_1
    storeVal[1] = log_kernel(log_lambda, nu, 0);
    storeVal[2] = log_kernel(log_lambda, nu, 1);

    while (1) {

      // Current mathematical index: k = i - 1
      // log(r_{k-1}) = log(a_k / a_{k-1})
      log_r_prev = log_lambda - nu * log(i - 1.0);

      // STT stopping criterion for L = 0:
      // a_k <= epsilon and r_{k-1} <= 0.5
      if (storeVal[i] <= leps &&
          log_r_prev <= log_M_bound) {

        converged = 1;
        break;
      }

      if (i >= MAX_ITERS) {
        break;
      }

      i += 1;

      storeVal[i] = log_kernel(log_lambda, nu, i - 1);
    }

    // Do not return an uncertified approximation
    if (converged == 0) {

      reject("Sum-to-threshold did not converge. ",
             "MAX_ITERS = ", MAX_ITERS,
             ", loglambda = ", log_lambda,
             ", nu = ", nu);
    }

    // Logarithm of the partial sum
    logZ = log_sum_exp(sort_asc(storeVal[:i]));

    // Return logZ and number of evaluated summands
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
  real<lower=0> nu;
  real<lower=0, upper=1> zi;
}

transformed parameters {

  real log_lambda = nu * log(mu);
  real logZ;

  array[2] real infiniteSTTApproach =
    infiniteSumToThreshold(
      log_lambda, nu, eps, MAX_ITERS
    );

  logZ = infiniteSTTApproach[1];
}

model {

  vector[N] log_p;

  // Priors
  mu ~ gamma(1, 1);
  nu ~ gamma(0.0625, 0.25);
  zi ~ beta(1, 1);

  // Zero-inflated COM-Poisson log-likelihood
  for (j in 1:N) {

    real log_com_poisson_p =
      log_kernel(log_lambda, nu, y[j]) - logZ;

    if (y[j] == 0) {

      log_p[j] = log_mix(
        zi, 0, log_com_poisson_p
      );

    } else {

      log_p[j] = log1m(zi) + log_com_poisson_p;
    }

    target += freq[j] * log_p[j];
  }
}

generated quantities {
  real n = infiniteSTTApproach[2];
}
