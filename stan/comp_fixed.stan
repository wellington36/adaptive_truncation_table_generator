functions {

  real logFunction(real loglamb, real nu, int n) {
    return (n - 1) * loglamb - nu * lgamma(n);
  }

  array[] real sequential(
      real loglamb, real nu, int FIXED) {

    vector[FIXED] storeVal;
    real logZ;

    int i = 1;

    // Initial term: a_0 = 1
    storeVal[1] = logFunction(loglamb, nu, 1);

    while (i < FIXED) {

      i += 1;
      storeVal[i] = logFunction(loglamb, nu, i);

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
}

transformed parameters {

  real logZ;
  real loglamb = nu * log(mu);

  array[2] real infiniteSequentialApproach =
    sequential(loglamb, nu, FIXED);

  logZ = infiniteSequentialApproach[1];
}

model {

  vector[N] log_p;

  // Priors
  mu ~ gamma(1, 1);
  nu ~ gamma(0.0625, 0.25);

  // Log-likelihood
  for (j in 1:N) {

    log_p[j] = y[j] * loglamb
               - nu * lgamma(y[j] + 1.0)
               - logZ;

    target += freq[j] * log_p[j];
  }
}

generated quantities {
  real n = infiniteSequentialApproach[2];
}
