functions {
    real icar_normal_lpdf(vector phi, int N, array[] int node1, array[] int node2) {
        return -0.5 * dot_self(phi[node1] - phi[node2])
               + normal_lpdf(sum(phi) | 0, 0.001 * N);
    }
}

data {
    int<lower=1> N;
    int<lower=1> N_conn;
    int<lower=1> N_edges;

    array[N] int<lower=0> Y;
    vector<lower=0>[N] E;

    array[N_conn] int<lower=0> Y_conn;
    vector<lower=0>[N_conn] E_conn;

    int<lower=0> Y_island;
    real<lower=0> E_island;

    array[N_edges] int<lower=1, upper=N_conn> node1;
    array[N_edges] int<lower=1, upper=N_conn> node2;

    real<lower=0> scaling_factor;

    array[N_conn] int<lower=1, upper=N> idx_conn;
    int<lower=1, upper=N> idx_island;

    vector[N] X_ipm;
    vector[N] X_irca;
}

parameters {
    real alpha;
    real beta_ipm;
    real beta_irca;

    real<lower=0> sigma;
    real<lower=0, upper=1> rho;

    vector[N_conn] phi_conn;
    real phi_island;

    vector[N] delta;
}

transformed parameters {
    vector[N] phi;
    vector[N] efecto_espacial;
    vector[N] log_rr;
    vector[N] rr;

    phi = rep_vector(0, N);
    phi[idx_conn] = phi_conn;
    phi[idx_island] = phi_island;

    efecto_espacial =
        sigma * (
            sqrt(rho / scaling_factor) * phi
            + sqrt(1 - rho) * delta
        );

    log_rr =
        alpha
        + beta_ipm * X_ipm
        + beta_irca * X_irca
        + efecto_espacial;

    rr = exp(log_rr);
}

model {
    alpha ~ normal(0, 5);
    beta_ipm ~ normal(0, 1);
    beta_irca ~ normal(0, 1);

    sigma ~ student_t(3, 0, 1);
    rho ~ beta(0.5, 0.5);

    phi_conn ~ icar_normal(N_conn, node1, node2);
    phi_island ~ normal(0, 1);
    delta ~ normal(0, 1);

    Y ~ poisson_log(log(E) + log_rr);
}