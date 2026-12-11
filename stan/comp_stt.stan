functions {

  real logFunction(real loglamb, real nu, int n) {
    return (n - 1) * loglamb - nu * lgamma(n);
  }

  array[] real infiniteSumToThreshold(
      real loglamb, real nu, real epsilon, int MAX_ITERS) {

    vector[MAX_ITERS] storeVal;

    real leps = log(epsilon);
    real log_M_bound = log(0.5);
    real logZ;
    real log_r_prev;

    int i = 2;
    int converged = 0;

    // Initial terms: a_0 and a_1
    storeVal[1] = logFunction(loglamb, nu, 1);
    storeVal[2] = logFunction(loglamb, nu, 2);

    while (1) {

      // log(r_{n-1}) = log(a_n / a_{n-1})
      // Since n = i - 1:
      log_r_prev = loglamb - nu * log(i - 1.0);

      // STT stopping criterion for L = 0:
      // a_n <= epsilon and r_{n-1} <= 0.5
      if (storeVal[i] <= leps &&
          log_r_prev <= log_M_bound) {

        converged = 1;
        break;
      }

      if (i >= MAX_ITERS) {
        break;
      }

      i += 1;
      storeVal[i] = logFunction(loglamb, nu, i);
    }

    // Do not silently return an uncertified approximation
    if (converged == 0) {
      reject("Sum-to-threshold did not converge. ",
             "MAX_ITERS = ", MAX_ITERS,
             ", loglambda = ", loglamb,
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
}

transformed parameters {

  real logZ;
  real loglamb = nu * log(mu);

  array[2] real infiniteSTTApproach =
    infiniteSumToThreshold(loglamb, nu, eps, MAX_ITERS);

  logZ = infiniteSTTApproach[1];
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
  real n = infiniteSTTApproach[2];
}
