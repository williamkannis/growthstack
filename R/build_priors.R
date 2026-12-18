
build_priors <- function(
    mod.form = c("vb", "gz", "lg"),
    age.df,
    prior_list = NULL
) {
  
  # Input validation ----------------------------------------------------------
  
  mod.form <- match.arg(mod.form, several.ok = TRUE)
  # fixed.effect <- match.arg(fixed.effect)  # THIS MIGTH NOT BE NECASSAYR. YOU WANT ALL PRIORS IN ALL MODELS TO SATISFIY THE SCRIPTS DATA BLOCK
  
  if (!all(c("age", "length") %in% names(age.df))) {
    stop("age.df must contain columns named 'age' and 'length'.")
  }
  
  if (any(!is.finite(age.df$age)) ||
      any(!is.finite(age.df$length))) {
    stop("Age and length must contain finite values.")
  }
  
  if (any(age.df$length <= 0)) {
    stop("Fish lengths must be positive.")
  }
  
  if (any(age.df$age < 0)) {
    stop("Age cannot contain negative values.")
  }
  
  age_range <- diff(range(age.df$age))
  
  if (age_range <= 0) {
    stop("Age must contain more than one unique value.")
  }
  
  max_length <- max(age.df$length)
  length_sd <- sd(age.df$length)
  
  if (!is.finite(length_sd) || length_sd <= 0) {
    stop("Length must have positive variation.")
  }
  
  # Helper functions ----------------------------------------------------------
  
  lognormal_prior <- function(x) {
    
    if (length(x) != 2 ||
        any(!is.finite(x)) ||
        any(x <= 0)) {
      stop("Lognormal priors require positive mean and SD.")
    }
    
    sd_log <- sqrt(log1p((x[2] / x[1])^2))
    mean_log <- log(x[1]) - 0.5 * sd_log^2
    
    c(mean = unname(mean_log), sd = unname(sd_log))
  }
  
  normal_prior <- function(x) {
    
    if (length(x) != 2 ||
        any(!is.finite(x)) ||
        x[2] <= 0) {
      stop("Normal priors require a finite mean and positive SD.")
    }
    
    c(mean = unname(x[1]), sd = unname(x[2]))
  }
  
  positive_prior <- function(x) {
    
    if (length(x) != 1 ||
        !is.finite(x) ||
        x <= 0) {
      stop("Half-normal prior scale must be positive.")
    }
    
    as.numeric(x)
  }
  
  # Data-derived defaults -----------------------------------------------------
  
  # Length at asymptote
  Linf <- c(
    mean = 1.5 * max_length,
    sd = 0.25 * max_length
  ) 

  # Growth coefficient (per day)
  g_vb <- c(
    mean = 1.5 / age_range,
    sd = 1.5 / age_range
  )
  
  g_gz <- c(
    mean = 3 / age_range,
    sd = 3 / age_range
  )
  
  g_lg <- c(
    mean = 5 / age_range,
    sd = 5 / age_range
  )
  
  # Timing parameters (days)
  t_vb <- c(
    mean = min(age.df$age) - 0.1 * age_range,
    sd = sd(age.df$age)
  )
  
  t_other <- c(
    mean = median(age.df$age),
    sd = sd(age.df$age)
  )
  
  # Residual variation in length units
  sigma_length <- 2 * length_sd
  
  # Random-effect SD defaults
  tau_Linf <- 0.5
  tau_g <- 0.5
  tau_t <- 0.5
  
  # Effect coefficient defaults
  beta <- 0.5
  
  # Model-specific defaults ---------------------------------------------------
  
  defaults <- list(
    
    vb = list(
      Linf = Linf,
      g = g_vb,
      t = t_vb,
      
      beta = list(
        Linf = c(0, beta),
        g = c(0, beta),
        t = c(0, beta*10)
      ),
      
      tau = list(
        Linf = tau_Linf,
        g = tau_g,
        t = tau_t*10
      ),
      
      lkj = 2,
      sigma_length = sigma_length
    ),
    
    gz = list(
      Linf = Linf,
      g = g_gz,
      t = t_other,
      
      beta = list(
        Linf = c(0, beta),
        g = c(0, beta),
        t = c(0, beta)
      ),
      
      tau = list(
        Linf = tau_Linf,
        g = tau_g,
        t = tau_t
      ),
      
      lkj = 2,
      sigma_length = sigma_length
    ),
    
    lg = list(
      Linf = Linf,
      g = g_lg,
      t = t_other,
      
      beta = list(
        Linf = c(0, beta),
        g = c(0, beta),
        t = c(0, beta)
      ),
      
      tau = list(
        Linf = tau_Linf,
        g = tau_g,
        t = tau_t
      ),
      
      lkj = 2,
      sigma_length = sigma_length
    )
  )
  
  # Merge custom priors -------------------------------------------------------
  
  if (!is.null(prior_list)) {
    
    if (!is.list(prior_list) || is.null(names(prior_list))) {
      stop("prior_list must be a named list.")
    }
    
    invalid_models <- setdiff(names(prior_list), mod.form)
    
    if (length(invalid_models) > 0) {
      stop(
        "Unknown or unrequested models: ",
        paste(invalid_models, collapse = ", ")
      )
    }
    
    for (mod in names(prior_list)) {
      
      if (!is.list(prior_list[[mod]])) {
        stop("Each model's priors must be a named list.")
      }
      
      invalid <- setdiff(
        names(prior_list[[mod]]),
        names(defaults[[mod]])
      )
      
      if (length(invalid) > 0) {
        stop(
          "Unknown prior groups for ", mod, ": ",
          paste(invalid, collapse = ", ")
        )
      }
      
      for (par in names(prior_list[[mod]])) {
        
        if (is.list(defaults[[mod]][[par]])) {
          
          supplied <- prior_list[[mod]][[par]]
          
          if (!is.list(supplied) || is.null(names(supplied))) {
            stop("Nested priors must be named lists.")
          }
          
          invalid_sub <- setdiff(
            names(supplied),
            names(defaults[[mod]][[par]])
          )
          
          if (length(invalid_sub) > 0) {
            stop(
              "Unknown ", par, " parameters for ", mod, ": ",
              paste(invalid_sub, collapse = ", ")
            )
          }
          
          defaults[[mod]][[par]][names(supplied)] <- supplied
          
        } else {
          
          defaults[[mod]][[par]] <- prior_list[[mod]][[par]]
        }
      }
    }
  }
  
  # Construct Stan prior lists ------------------------------------------------
  
  priors <- lapply(mod.form, function(mod) {
    
    p <- defaults[[mod]]
    
    Linf <- lognormal_prior(p$Linf)
    g <- lognormal_prior(p$g)
    
    if (mod == "vb") {
      t <- normal_prior(p$t)
    } else {
      t <- lognormal_prior(p$t)
    }
    
    beta_Linf <- normal_prior(p$beta$Linf)
    beta_g <- normal_prior(p$beta$g)
    beta_t <- normal_prior(p$beta$t)
    
    tau_Linf <- positive_prior(p$tau$Linf)
    tau_g <- positive_prior(p$tau$g)
    tau_t <- positive_prior(p$tau$t)
    
    if (length(p$lkj) != 1 ||
        !is.finite(p$lkj) ||
        p$lkj <= 0) {
      stop("LKJ prior shape must be positive.")
    }
    
    sigma_length <- positive_prior(p$sigma_length)
    
    list(
      LINF_PRIOR_M = unname(Linf["mean"]),
      LINF_PRIOR_SD = unname(Linf["sd"]),
      
      G_PRIOR_M = unname(g["mean"]),
      G_PRIOR_SD = unname(g["sd"]),
      
      T_PRIOR_M = unname(t["mean"]),
      T_PRIOR_SD = unname(t["sd"]),
      
      BETA_LINF_PRIOR_M = unname(beta_Linf["mean"]),
      BETA_LINF_PRIOR_SD = unname(beta_Linf["sd"]),
      
      BETA_G_PRIOR_M = unname(beta_g["mean"]),
      BETA_G_PRIOR_SD = unname(beta_g["sd"]),
      
      BETA_T_PRIOR_M = unname(beta_t["mean"]),
      BETA_T_PRIOR_SD = unname(beta_t["sd"]),
      
      TAU_LINF_PRIOR_SD = tau_Linf,
      TAU_G_PRIOR_SD = tau_g,
      TAU_T_PRIOR_SD = tau_t,
      
      LKJ_ETA = as.numeric(p$lkj),
      
      SIGMA_LENGTH_PRIOR_SD = sigma_length
    )
  })
  
  names(priors) <- mod.form
  
  priors
}
