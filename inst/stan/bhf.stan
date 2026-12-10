// Hierarchical Bayes Battese-Harter-Fuller (nested error) model
//   y_dj = x_dj' beta + u_d + e_dj,  u_d ~ N(0, sigma_u^2),  e_dj ~ N(0, sigma_e^2)
// Part of the saeHB.unit package.
//
// The non-intercept columns of X are centred (X = X_raw - 1 xc') to decorrelate
// the intercept from the slopes; `gamma` are the coefficients on that scale and
// `beta` those on the original scale. Only the intercept differs between them;
// its prior is placed on the centred intercept (the expected response at the
// mean covariates), as in brms and rstanarm. The domain effects are
// non-centred (u = sigma_u * z). Domains without sampled units have z drawn
// from its prior, which gives the posterior predictive of their effect.
data {
  int<lower=1> n;                         // sampled units
  int<lower=1> p;                         // regression coefficients
  int<lower=1> D;                         // domains (sampled and unsampled)
  matrix[n, p] X;                         // centred design matrix
  vector[n] y;                            // responses
  array[n] int<lower=1, upper=D> dom;     // domain of each unit
  vector[p] xc;                           // centring vector (0 at the intercept)
  int<lower=0, upper=p> icol;             // intercept column (0: no intercept)
  matrix[D, p] Xbar;                      // population means of the covariates
  int<lower=0, upper=1> fpc;              // 1: finite population means
  vector<lower=0>[D] nd;                  // sample sizes
  vector<lower=0>[D] Nd;                  // population sizes (used if fpc = 1)
  vector[D] ybar_s;                       // sample means of y (0 if unsampled)
  matrix[D, p] xbar_s;                    // sample means of X (0 if unsampled)
  vector[p] beta_mean;                    // prior means of gamma
  vector<lower=0>[p] beta_sd;             // prior sds of gamma
  real<lower=0> sigma_u_scale;            // half-normal scale of sigma_u
  real<lower=0> sigma_e_scale;            // half-normal scale of sigma_e
}
parameters {
  vector[p] gamma;
  real<lower=0> sigma_u;
  real<lower=0> sigma_e;
  vector[D] z;
}
transformed parameters {
  vector[p] beta = gamma;
  if (icol > 0) {
    beta[icol] = gamma[icol] - dot_product(xc, gamma);
  }
}
model {
  gamma ~ normal(beta_mean, beta_sd);
  sigma_u ~ normal(0, sigma_u_scale);
  sigma_e ~ normal(0, sigma_e_scale);
  z ~ std_normal();
  y ~ normal_id_glm(X, sigma_u * z[dom], gamma, sigma_e);
}
generated quantities {
  vector[D] u = sigma_u * z;
  vector[D] mu;            // domain means
  real sigma2_u = square(sigma_u);
  real sigma2_e = square(sigma_e);
  for (d in 1:D) {
    real m = Xbar[d] * beta + u[d];
    if (fpc == 0) {
      mu[d] = m;
    } else {
      real r = Nd[d] - nd[d];
      if (r > 0) {
        // mean of the non-sampled units: xbar_r' beta + u_d + ebar_r
        row_vector[p] xbar_r = (Nd[d] * Xbar[d] - nd[d] * xbar_s[d]) / r;
        real m_r = xbar_r * beta + u[d] + normal_rng(0, sigma_e / sqrt(r));
        mu[d] = (nd[d] * ybar_s[d] + r * m_r) / Nd[d];
      } else {
        mu[d] = ybar_s[d];
      }
    }
  }
}
