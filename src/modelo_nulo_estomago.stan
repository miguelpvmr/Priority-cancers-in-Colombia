data {
  int<lower=1> N;
  array[N] int<lower=0> Y;
  vector<lower=0>[N] E;
}

parameters {
  real alpha;
}

model {
  alpha ~ normal(0, 1);

  Y ~ poisson_log(log(E) + alpha);
}

generated quantities {
  vector[N] rr;
  vector[N] log_lik;

  for (i in 1:N) {
    rr[i] = exp(alpha);
    log_lik[i] = poisson_log_lpmf(Y[i] | log(E[i]) + alpha);
  }
}