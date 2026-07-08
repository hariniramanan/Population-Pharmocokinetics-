//Copy this onto a text file in Rstudio, and save it as oral_2cpt_lag.stan . 

functions {
  // Closed-form concentration in the central compartment at time t,
  // following a single oral dose at t=0 (t must be >= 0).
  real conc_2cpt_oral(real t, real dose, real ka, real k10, real k12, real k21, real vc) {
    real sum_k  = k10 + k12 + k21;
    real disc   = sqrt(square(sum_k) - 4 * k10 * k21);
    real alpha  = (sum_k + disc) / 2;
    real beta   = (sum_k - disc) / 2;

    real term_ka = (k21 - ka)    / ((alpha - ka)   * (beta - ka))   * exp(-ka * t);
    real term_a  = (k21 - alpha) / ((ka - alpha)   * (beta - alpha)) * exp(-alpha * t);
    real term_b  = (k21 - beta)  / ((ka - beta)    * (alpha - beta)) * exp(-beta * t);

    return (dose * ka / vc) * (term_ka + term_a + term_b);
  }
}

data {
  int<lower=1> n_ids;
  int<lower=1> n_tot;
  int<lower=1> n_fit;
  array[n_ids] int n_obs;     // observations per subject
  vector[n_ids] dose;         // dose (mg) per subject
  vector[n_ids] wt;           // weight (kg) per subject, for Vd/kg
  array[n_tot] real t_obs;    // observation times, concatenated across subjects
  vector[n_tot] c_obs;        // observed concentrations, concatenated
  array[n_fit] real t_fit;    // fine time grid for fitted curves / derived quantities
}

transformed data {
  array[n_ids] int start;
  array[n_ids] int stop;
  start[1] = 1;
  stop[1] = n_obs[1];
  for (i in 2:n_ids) {
    start[i] = start[i - 1] + n_obs[i - 1];
    stop[i]  = stop[i - 1] + n_obs[i];
  }
}

parameters {
  real<lower=0> theta_Ka;
  real<lower=0> theta_tlag;
  real<lower=0> theta_CL;
  real<lower=0> theta_Vc;
  real<lower=0> theta_Q;
  real<lower=0> theta_Vp;

  real<lower=.001> omega_Ka;
  real<lower=.001> omega_tlag;
  real<lower=.001> omega_CL;
  real<lower=.001> omega_Vc;
  real<lower=.001> omega_Q;
  real<lower=.001> omega_Vp;

  real<lower=.001> sigma;

  vector[n_ids] eta_Ka;
  vector[n_ids] eta_tlag;
  vector[n_ids] eta_CL;
  vector[n_ids] eta_Vc;
  vector[n_ids] eta_Q;
  vector[n_ids] eta_Vp;
}

transformed parameters {
  vector<lower=0>[n_ids] Ka;
  vector<lower=0>[n_ids] tlag;
  vector<lower=0>[n_ids] CL;
  vector<lower=0>[n_ids] Vc;
  vector<lower=0>[n_ids] Q;
  vector<lower=0>[n_ids] Vp;
  vector<lower=0>[n_ids] k10;
  vector<lower=0>[n_ids] k12;
  vector<lower=0>[n_ids] k21;
  vector[n_tot] c_pred;

  for (i in 1:n_ids) {
    Ka[i]   = theta_Ka   * exp(eta_Ka[i]);
    tlag[i] = theta_tlag * exp(eta_tlag[i]);
    CL[i]   = theta_CL   * exp(eta_CL[i]);
    Vc[i]   = theta_Vc   * exp(eta_Vc[i]);
    Q[i]    = theta_Q    * exp(eta_Q[i]);
    Vp[i]   = theta_Vp   * exp(eta_Vp[i]);

    k10[i] = CL[i] / Vc[i];
    k12[i] = Q[i]  / Vc[i];
    k21[i] = Q[i]  / Vp[i];

    for (j in start[i]:stop[i]) {
      real t = t_obs[j];
      if (t <= tlag[i]) {
        c_pred[j] = 0;
      } else {
        c_pred[j] = conc_2cpt_oral(t - tlag[i], dose[i], Ka[i], k10[i], k12[i], k21[i], Vc[i]);
      }
    }
  }
}

model {
  theta_Ka   ~ normal(0, 10);
  theta_tlag ~ normal(0, 5);
  theta_CL   ~ normal(0, 10);
  theta_Vc   ~ normal(0, 50);
  theta_Q    ~ normal(0, 20);
  theta_Vp   ~ normal(0, 50);
  sigma      ~ normal(0, 10);

  omega_Ka   ~ normal(0, 2);
  omega_tlag ~ normal(0, 2);
  omega_CL   ~ normal(0, 2);
  omega_Vc   ~ normal(0, 2);
  omega_Q    ~ normal(0, 2);
  omega_Vp   ~ normal(0, 2);

  eta_Ka   ~ normal(0, omega_Ka);
  eta_tlag ~ normal(0, omega_tlag);
  eta_CL   ~ normal(0, omega_CL);
  eta_Vc   ~ normal(0, omega_Vc);
  eta_Q    ~ normal(0, omega_Q);
  eta_Vp   ~ normal(0, omega_Vp);

  c_obs ~ normal(c_pred, sigma);
}

generated quantities {
  // fitted concentration-time curve on a fine grid, per subject
  array[n_ids, n_fit] real c_fit;

  // derived, subject-level PK summaries computable from single-dose data
  vector[n_ids] halflife_terminal; // terminal elimination half-life (h)
  vector[n_ids] tmax;              // time of Cmax (h)
  vector[n_ids] cmax;              // max concentration observed on t_fit grid
  vector[n_ids] auc_0_last;        // AUC(0-last), trapezoidal, single dose
  vector[n_ids] Vd_per_kg;         // apparent central Vd normalised by weight (L/kg)

  for (i in 1:n_ids) {
    for (j in 1:n_fit) {
      real t = t_fit[j];
      if (t <= tlag[i]) {
        c_fit[i, j] = 0;
      } else {
        c_fit[i, j] = conc_2cpt_oral(t - tlag[i], dose[i], Ka[i], k10[i], k12[i], k21[i], Vc[i]);
      }
    }

    // Cmax / Tmax read off the fine grid
    {
      real cm = c_fit[i, 1];
      real tm = t_fit[1];
      for (j in 2:n_fit) {
        if (c_fit[i, j] > cm) {
          cm = c_fit[i, j];
          tm = t_fit[j];
        }
      }
      cmax[i] = cm;
      tmax[i] = tm;
    }

    // terminal half-life: log-linear regression on the last 5 grid points
    {
      int n_tail = 5;
      real sx = 0;
      real sy = 0;
      real sxx = 0;
      real sxy = 0;
      for (k in 0:(n_tail - 1)) {
        int j = n_fit - k;
        real x = t_fit[j];
        real y = log(c_fit[i, j] + 1e-8);
        sx += x;
        sy += y;
        sxx += x * x;
        sxy += x * y;
      }
      real slope = (n_tail * sxy - sx * sy) / (n_tail * sxx - sx * sx);
      halflife_terminal[i] = -log(2) / slope;
    }

    // AUC(0-last) via trapezoidal rule over the fine grid (assumes C(0)=0)
    {
      real auc = 0.5 * c_fit[i, 1] * t_fit[1];
      for (j in 2:n_fit) {
        auc += 0.5 * (c_fit[i, j] + c_fit[i, j - 1]) * (t_fit[j] - t_fit[j - 1]);
      }
      auc_0_last[i] = auc;
    }

    Vd_per_kg[i] = Vc[i] / wt[i];
  }
}
