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

  array[] real sequential(
      real mu, real phi, int FIXED) {

    vector[FIXED] storeVal;
    real logZ;

    int i = 1;

    // Initial term: a_0 = 1
    storeVal[1] = log_kernel(mu, phi, 0);

    while (i < FIXED) {

      i += 1;

      storeVal[i] = log_kernel(mu, phi, i - 1);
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
  real<lower=0, upper=10> phi;
}

transformed parameters {

  real logZ;

  array[2] real infiniteSequentialApproach =
    sequential(mu, phi, FIXED);

  logZ = infiniteSequentialApproach[1];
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
  real n = infiniteSequentialApproach[2];
}
