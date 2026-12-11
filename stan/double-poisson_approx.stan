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
}

data {
  int<lower=1> N;
  array[N] int<lower=0> y;
  array[N] int<lower=0> freq;
}

parameters {
  real<lower=0> mu;
  real<lower=0, upper=10> phi;
}

transformed parameters {

  // Analytical approximation of the normalising constant
  real logZ = phi * mu - 0.5 * log(phi);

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
  real n = 0.0;
}
