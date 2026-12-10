functions {
  real icar_normal_lpdf(
    vector phi,
    array[] int node1,
    array[] int node2
  ) {
    return -0.5 * dot_self(phi[node1] - phi[node2]);
  }
}

data {
  int<lower=1> N;
  array[N] int<lower=0> Y;
  vector<lower=0>[N] E;

  vector[N] X_irca;
  vector[N] X_barreras;
  vector[N] X_agua;

  int<lower=1> N_edges;
  array[N_edges] int<lower=1, upper=N> node1;
  array[N_edges] int<lower=1, upper=N> node2;

  real<lower=0> scaling_factor;
  int<lower=1, upper=N> island;
}

parameters {
  real alpha;

  real beta_irca;
  real beta_barreras;
  real beta_agua;

  real<lower=0> sigma;
  real<lower=0, upper=1> rho;

  vector[N] phi_raw;
  vector[N] delta;
}

transformed parameters {
  vector[N] phi;
  vector[N] log_rr;
  vector[N] rr;

  phi = phi_raw - mean(phi_raw);

  log_rr =
    alpha
    + beta_irca * X_irca
    + beta_barreras * X_barreras
    + beta_agua * X_agua
    + sigma * (
        sqrt(rho / scaling_factor) * phi
        + sqrt(1 - rho) * delta
      );

  rr = exp(log_rr);
}

model {
  alpha ~ normal(0, 5);

  beta_irca ~ normal(0, 1);
  beta_barreras ~ normal(0, 1);
  beta_agua ~ normal(0, 1);

  sigma ~ student_t(3, 0, 1);
  rho ~ beta(0.5, 0.5);

  delta ~ normal(0, 1);

  target += icar_normal_lpdf(phi_raw | node1, node2);
  phi_raw[island] ~ normal(0, 1);

  Y ~ poisson_log(log(E) + log_rr);
}