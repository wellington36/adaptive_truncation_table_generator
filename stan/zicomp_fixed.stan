functions {

  real log_kernel(real log_lambda, real nu, int y) {
    return y * log_lambda - nu * lgamma(y + 1.0);
  }

  array[] real sequential(
      real log_lambda, real nu, int FIXED) {

    vector[FIXED] storeVal;
    real logZ;

    int i = 1;

    // Initial term: a_0 = 1
    storeVal[1] = log_kernel(log_lambda, nu, 0);

    while (i < FIXED) {

      i += 1;

      storeVal[i] = log_kernel(log_lambda, nu, i - 1);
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

  int<lower=1> FIXED;
}

parameters {
  real<lower=0> mu;
  real<lower=0> nu;
  real<lower=0, upper=1> zi;
}

transformed parameters {

  real log_lambda = nu * log(mu);
  real logZ;

  array[2] real infiniteSequentialApproach =
    sequential(log_lambda, nu, FIXED);

  logZ = infiniteSequentialApproach[1];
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
  real n = infiniteSequentialApproach[2];
}
