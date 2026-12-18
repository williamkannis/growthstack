//==============================================================================
//  Hierarchical growth models master script                                       
//==============================================================================

// AUTHOR: William K. Annis
// CREATED 12/16/2026

// =============================================================================
//
//  Runs models with the following growth forms (MOD):  
//  
//    * Von Bertalanffy (MOD == 1)
//    * Gompertz (MOD == 2)
//    * Logistic (MOD == 3)
//
//  and with the following effect strucutres (EFF):
//
//    * Random effects only (EFF == 1)
//    * 2nd-level categorical effects (EFF == 2)
//    * 2nd-level continuous effects (EFF == 3)
//
//  and with the following likihood functions:
//
//    * Normal (NU == 0)
//    * Student's T (NU > 0)
//
//  Script can perform normal model runs returning the following optional 
//  diagnostics or generated quantities:
//
//    * Simulated data (YREP == 1)
//    * Residuals (RESID == 1)
//    * Bayesian R2 (BAYR2 == 1)
//    * Log-likelihood (LOG_LIK == 1)
//    * Inst. growth at a certain legnth (G_LENGTH > 0)
//    * Parameter or inst. growth predictions along range of 
//      predictors (N_PRED > 0)
//
//  Script can also perform the following other analysis:
//    
//    * Prior predictive check (PRIOR == 1 & YREP == 1)
//    * K-folds cross validation (any HOLD_OUT[i] == 1; returns log_lik for 
//      held-out observations only when LOGLIK == 1)
//
// =============================================================================


functions{
  
  // Length at age function  ===================================================
  vector length_at_age(int mod, vector age, vector Linf, vector g, vector t) {
    
    int N = num_elements(age);
    vector[N] mu;
    
    // Von Bertalanffy
    if (mod == 1) {
      mu = Linf .* (1 - exp(-g .* (age - t)));
      
    // Gompertz
    } else if (mod == 2) {
      mu = Linf .* exp(-exp(-g .* (age - t)));
      
    // Logistic
    } else if (mod == 3) {
      mu = Linf./(1 + exp(-g .* (age - t)));
    }
    return mu;
  }
  
  
  // Inst. growth function  ====================================================
    vector inst_growth(int mod, real length, vector Linf, vector g) {
    
    int N = num_elements(Linf);
    vector[N] ig;
    
    // Von Bertalanffy
    if (mod == 1) {
      ig = g .* (Linf - length);
      
    // Gompertz
    } else if (mod == 2) {
      ig = g .* length .* log(Linf / length);
      
    // Logistic
    } else if (mod == 3) {
      ig = g .* length .* (1 - (length ./ Linf));
    }
    return ig;
  }
}


data {
  
  // Model options  ============================================================
  int<lower=1, upper=3> MOD;      // Model type (1=vb; 2=gz; 3=lg)
  int<lower=1, upper=3> EFF;      // Effect type (1=ran; 2=cat; 3=cont)
  int<lower=0> NU;                // students t degrees of freedom (0 = normal errors)
  int<lower=0, upper=1> PRIOR;    // 0 = full posterior; 1 = priors only
  int<lower=0, upper=1> YREP;     // Simulate data (0 = no; 1 = yes)
  int<lower=0, upper=1> PPC;      // Simulate data (0 = no; 1 = yes)
  int<lower=0, upper=1> RESID;    // Estimate residuals (0 = no; 1 = yes)
  int<lower=0, upper=1> BAYR2;    // Estimate bayesian R2 (0 = no; 1 = yes)
  int<lower=0, upper=1> LOGLIK;   // Estimate log_lik (0 = no; 1 = yes)
  
  
  // Model prior information  ==================================================
  
  // Population-level parameters
  real LINF_PRIOR_M;
  real LINF_PRIOR_SD;
  real G_PRIOR_M;
  real G_PRIOR_SD;
  real T_PRIOR_M;
  real T_PRIOR_SD;

  // Categorical and continuous coefficients
  real BETA_LINF_PRIOR_M;
  real BETA_LINF_PRIOR_SD;
  real BETA_G_PRIOR_M;
  real BETA_G_PRIOR_SD;
  real BETA_T_PRIOR_M;
  real BETA_T_PRIOR_SD;

  // Random-effect standard deviations
  real TAU_LINF_PRIOR_SD;
  real TAU_G_PRIOR_SD;
  real TAU_T_PRIOR_SD;
  real<lower=0> LKJ_ETA;

  // Residual standard deviation
  real SIGMA_LENGTH_PRIOR_SD;

  // General site and fish data  ===============================================
  int<lower=1> N;              // number of fish
  int<lower=1> N_SITES;        // number of sites
  vector[N] LENGTH;            // fish lengths
  vector[N] AGE;               // fish ages
  array[N] int<lower = 0> ID;  // site/year id
  array[N] int<lower=0, upper=1> HOLD_OUT; // 0 = train, 1 = holdout (test)
  
  
  // Second level effect data  =================================================
  int<lower=0> K;                                    // number of cont or cat
  array[EFF == 2 ? N_SITES : 0] int<lower = 0> CAT;  // categories
  matrix[N_SITES, EFF == 3 ? K : 0] X;               // cont predictor data
  
  
  // Prediction inputs  ========================================================
  real<lower=0> G_LENGTH;                  // average length of fish (inst.growth)
  int<lower=0> N_PRED;                     // length of predicton input data
  matrix[N_PRED,EFF == 3 ? K : 0] PRED_X;  // prediction input data
}


transformed data {
  
  // K-fold validation toggles  ================================================
  int N_HOLDOUT = sum(HOLD_OUT);
  int IS_KFOLD = N_HOLDOUT > 0 ? 1 : 0;
  
  
  // Model summary toggles  ====================================================
  int N_CAT = IS_KFOLD == 0 && EFF == 2 ? K : 0;
  int N_CONT = IS_KFOLD == 0 && EFF == 3 ? K : 0;
  int N_CRST = IS_KFOLD == 0 && N_PRED > 0 && EFF == 3 ? K : 0;

  
  // Model diagonsitic toggles  ================================================
  int N_YREP = IS_KFOLD == 0 && YREP == 1 ? N : 0;
  int N_YSIM = IS_KFOLD == 0 && (YREP == 1 || PPC == 1) ? N : 0;
  int N_PPC = IS_KFOLD == 0 && PRIOR == 0 && PPC == 1 ? 1 : 0;
  int N_RESID = IS_KFOLD == 0 && PRIOR == 0 && RESID == 1 ? N : 0;
  int N_R2 = IS_KFOLD == 0 && PRIOR == 0 && BAYR2 == 1 ? 1 : 0;
  int N_LOGLIK = 
    (PRIOR == 0 && LOGLIK == 1) ? (IS_KFOLD == 1 ? N_HOLDOUT : N) : 0;
}


parameters {
  
  //  Second-level effect parameters  ==========================================

  // Categorical effects
  sum_to_zero_vector[EFF == 2 ? K : 0] beta_cat_Linf;
  sum_to_zero_vector[EFF == 2 ? K : 0] beta_cat_g;
  sum_to_zero_vector[EFF == 2 ? K : 0] beta_cat_t;
  
  // Continous effects
  vector[EFF == 3 ? K : 0] beta_Linf;               
  vector[EFF == 3 ? K : 0] beta_g;  
  vector[EFF == 3 ? K : 0] beta_t;  
  
  
  // Hyperparameters  ==========================================================
  
  // Means - Linf and g1 are log-transfomred to ensure postive values
  real mu_log_Linf;  
  real mu_log_g;    
  real mu_log_t; // kept on normal scale for VB as t0 can be negative       

  // Noncentered parametization error terms
  cholesky_factor_corr[3] L_omega;  // Cholesky transformed correlation matrix
  matrix[3,N_SITES] alpha;          // standardized error
  vector<lower=0>[3] tau;           // error scaling term
  
  
  // Fish-level error terms  ===================================================
  real<lower=0> sigma_length;
}	


transformed parameters {
  
  // Random and 2nd-level effect parameters  ===================================
  
  // Site specific parameters
  vector[N_SITES] site_Linf;
  vector[N_SITES] site_g;
  vector[N_SITES] site_t;
  
  // site-level error
  matrix[3,N_SITES] site_err;  
  
  {
  // Second level effects  =====================================================
    
    // No effects for random effect only model (EFF=1)
    array[3] vector[N_SITES] site_eff = rep_array(rep_vector(0.0, N_SITES), 3); 
    
    // Categorical effects
    if(EFF == 2) {
      site_eff[1] = beta_cat_Linf[CAT];
      site_eff[2] = beta_cat_g[CAT];
      site_eff[3] = beta_cat_t[CAT];
    
    // Continous effects
    } else if(EFF ==3) {
      site_eff[1] = X * beta_Linf;
      site_eff[2] = X * beta_g;
      site_eff[3] = X * beta_t;
    }
    
  
  //  Site-level MVN random effects  ===========================================
  
    // Correlated site-level error
    site_err = diag_pre_multiply(tau,L_omega)*alpha;
  
    // Estimate site level parameters - Implies multi_normal(mu+eff, Sigma))
    site_Linf = exp(mu_log_Linf + site_eff[1] + to_vector(site_err[1]));
    site_g = exp(mu_log_g + site_eff[2] + to_vector(site_err[2]));
    if(MOD == 1) site_t = mu_log_t + site_eff[3] + to_vector(site_err[3]);
    if(MOD != 1) site_t = exp(mu_log_t + site_eff[3] + to_vector(site_err[3]));
  }
}


model {
  
  //  Model priors  ============================================================

  // Categorical effects
  if(EFF == 2) {
    
    beta_cat_Linf ~ normal(
      BETA_LINF_PRIOR_M,
      BETA_LINF_PRIOR_SD
      );
    
    beta_cat_g  ~ normal(
      BETA_G_PRIOR_M,
      BETA_G_PRIOR_SD
      ); 
    
    beta_cat_t ~ normal(
      BETA_T_PRIOR_M,
      BETA_T_PRIOR_SD
      ); 
  }
  
  // Continous effects
  if(EFF == 3) {
    
    beta_Linf ~ normal(
      BETA_LINF_PRIOR_M,
      BETA_LINF_PRIOR_SD
      );
    
    beta_g  ~ normal(
      BETA_G_PRIOR_M,
      BETA_G_PRIOR_SD
      ); 
      
    beta_t ~ normal(
      BETA_T_PRIOR_M,
      BETA_T_PRIOR_SD
      );
  }
  
  // Mean hyperpriors
  mu_log_Linf ~ normal(
    LINF_PRIOR_M, 
    LINF_PRIOR_SD
    );
    
  mu_log_g ~ normal(
    G_PRIOR_M, 
    G_PRIOR_SD
    );
  
  mu_log_t ~ normal(
    T_PRIOR_M, 
    T_PRIOR_SD
    );

  // Error hyperpriors
  L_omega ~ lkj_corr_cholesky(LKJ_ETA);
  
  to_vector(alpha) ~ normal(0, 1);  
  
  tau[1] ~ normal(0, TAU_LINF_PRIOR_SD);
  tau[2] ~ normal(0, TAU_G_PRIOR_SD);
  tau[3] ~ normal(0, TAU_T_PRIOR_SD);
  
  // Error prior
  sigma_length ~ normal(0, SIGMA_LENGTH_PRIOR_SD);
  

  //  Model Likelihood  ========================================================
  if(PRIOR == 0) {
    
    vector[N] length_hat = 
      length_at_age(MOD, AGE, site_Linf[ID], site_g[ID], site_t[ID]);
    
    for (i in 1:N) {
      if (HOLD_OUT[i] == 0) {
        if(NU == 0) LENGTH[i] ~ normal(length_hat[i], sigma_length);
        if(NU > 0) LENGTH[i] ~ student_t(NU, length_hat[i], sigma_length);
      }
    }
  }
}	


generated quantities{
  
  // Transformed parameters  ===================================================

  // retrieve correlation matrix from cholesky matrix
  corr_matrix[3] cor_mat = multiply_lower_tri_self_transpose(L_omega);

  // Tranform hyperparemter means out of log scale  
  real mu_Linf = exp(mu_log_Linf);
  real mu_g = exp(mu_log_g);
  real mu_t;
  if(MOD == 1) mu_t = mu_log_t;
  if(MOD != 1) mu_t = exp(mu_log_t);
  
  // Global inst. growth at length
  vector[G_LENGTH > 0 ? 1 : 0] mu_ig;
  if(G_LENGTH > 0) mu_ig = inst_growth(MOD, G_LENGTH, [mu_Linf]', [mu_g]');
  
  // Site inst. growth at length
  vector[G_LENGTH > 0 ? N_SITES : 0] site_ig;
  if(G_LENGTH > 0) site_ig = inst_growth(MOD, G_LENGTH, site_Linf, site_g);
  
  
  // Summarize categorical effects  ============================================
  
  // Categorical effect summary
  vector[N_CAT] cat_Linf;
  vector[N_CAT] cat_g;
  vector[N_CAT] cat_t;
  vector[G_LENGTH > 0 ? N_CAT : 0] cat_ig;
  
  if(N_CAT > 0) {
    cat_Linf = exp(mu_log_Linf + beta_cat_Linf);
    cat_g = exp(mu_log_g + beta_cat_g);
    if(MOD == 1) cat_t = mu_log_t + beta_cat_t;
    if(MOD != 1) cat_t = exp(mu_log_t + beta_cat_t);
    
    // Predict instaneous growth at mean length if specified
    if(G_LENGTH > 0) cat_ig = inst_growth(MOD, G_LENGTH, cat_Linf, cat_g);
  }
  
  
  // Summarize continous effects  ==============================================
  
  // Continous effect predictions 
  matrix[N_PRED, N_CONT] pred_Linf;
  matrix[N_PRED, N_CONT] pred_g;
  matrix[N_PRED, N_CONT] pred_t;
  matrix[G_LENGTH > 0 ? N_PRED : 0, N_CONT] pred_ig;
  
  // Effect contrasts
  vector[N_CRST] contrast_Linf;
  vector[N_CRST] contrast_g;
  vector[N_CRST] contrast_t;
  vector[G_LENGTH > 0 ? N_CRST : 0] contrast_ig;
  
  if(N_CONT > 0 && N_PRED > 0) {
    
    // Continous effect predictions based on range of predictor values
    for (i in 1:K) {
      
      // predicted growth paramters
      pred_Linf[,i] = exp(mu_log_Linf + beta_Linf[i] .* PRED_X[,i]);
      pred_g[,i] = exp(mu_log_g + beta_g[i] .* PRED_X[,i]);
      if(MOD == 1) pred_t[,i] = mu_log_t + beta_t[i] .* PRED_X[,i];
      if(MOD != 1) pred_t[,i] = exp(mu_log_t + beta_t[i] .* PRED_X[,i]);
      
      // Predict instaneous growth at mean length if specified
      if(G_LENGTH > 0) {
        pred_ig[,i] = inst_growth(MOD, G_LENGTH, pred_Linf[,i],pred_g[,i]);
      }
    }
    
    // Contrasts
    contrast_Linf = to_vector(pred_Linf[N_PRED,] - pred_Linf[1,]);
    contrast_g = to_vector(pred_g[N_PRED,] - pred_g[1,]);
    contrast_t = to_vector(pred_t[N_PRED,] - pred_t[1,]);
    if(G_LENGTH > 0) contrast_ig = to_vector(pred_ig[N_PRED,] - pred_ig[1,]);
  }
  
  
  // Model fit metrics  ========================================================
  
  vector[N_YREP] y_rep;
  vector<lower=0, upper=1>[N_PPC] ppc_mean;
  vector<lower=0, upper=1>[N_PPC] ppc_median;
  vector<lower=0, upper=1>[N_PPC] ppc_sd;
  vector<lower=0, upper=1>[N_PPC] ppc_min;
  vector<lower=0, upper=1>[N_PPC] ppc_max;
  vector<lower=0, upper=1>[N_PPC] ppc_prop_neg;
  vector[N_RESID] resid_raw;
  vector[N_RESID] resid_std;
  vector<lower=0, upper=1>[N_R2] r2_bayes;
  vector[N_LOGLIK] log_lik;
  
  {
    vector[N] length_hat = 
      length_at_age(MOD, AGE, site_Linf[ID], site_g[ID], site_t[ID]);
    
    
    // Simulate data
    vector[N_YSIM] y_sim;
    
    if(N_YSIM > 0) {
      if(NU == 0) 
        y_sim = to_vector(normal_rng(length_hat, sigma_length));
      if(NU > 0) 
        y_sim = to_vector(student_t_rng(NU, length_hat, sigma_length));
    }
    
    // Save simulated data if specified
    if(N_YREP > 0) y_rep = y_sim;
    
    if(PRIOR == 0) {  // this may not be need. CHECK
      
      // Posterior predictive check
      if(N_PPC > 0) {
        
        ppc_mean[1] = mean(y_sim) >= mean(LENGTH);
        ppc_median[1] = quantile(y_sim, 0.5) >= quantile(LENGTH, 0.5);
        ppc_sd[1] = sd(y_sim) >= sd(LENGTH);
        ppc_min[1] = min(y_sim) >= min(LENGTH);
        ppc_max[1] = max(y_sim) >= max(LENGTH);
        
        // Check if simulated data has more negative values than observed (0)
        int neg_sim = 0;
        for (i in 1:N) if (y_sim[i] < 0) neg_sim += 1;
        ppc_prop_neg[1] = (neg_sim * 1.0 / N) > 0; 
      }
      
      // Residuals
      if(N_RESID > 0) {
        
        resid_raw = LENGTH - length_hat;
  
        if (NU == 0) {
          resid_std = resid_raw / sigma_length;
        } else if (NU > 2) {
          resid_std = resid_raw / (sigma_length * sqrt(NU / (NU - 2.0)));
        } else {
          resid_std = resid_raw / sigma_length;
        }
      }
      
      // Bayesian R2 (sensu Gelmen et al., 2019)
      if (N_R2 > 0) {
        
        real var_fit = variance(length_hat);
        real var_res;
  
        if (NU == 0) {
          var_res = square(sigma_length);
        } else if (NU > 2) {
          var_res = square(sigma_length) * (NU / (NU - 2.0));
        } else {
          var_res = variance(LENGTH - length_hat);
        }
  
        r2_bayes[1] = var_fit / (var_fit + var_res);
      }
    
      // Log pointwise predictive density
      if(N_LOGLIK > 0) {
        
        int idx = 1;
        for(i in 1:N){
          if (IS_KFOLD == 0 || HOLD_OUT[i] == 1) {
            if(NU == 0)
              log_lik[idx] =
                normal_lpdf(LENGTH[i] | length_hat[i], sigma_length);
            if(NU > 0)
              log_lik[idx] =
                student_t_lpdf(LENGTH[i] | NU, length_hat[i], sigma_length);
            idx += 1;
          }
        }
      }
    }
  }
}

