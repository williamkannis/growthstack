#' Stan growth model batch run
#'
#' @description Runs multiple user-specified Bayesian hierarchical growth models 
#' of differing model forms and effect structures.
#' 
#' @param mod.form Vector containing selected growth model forms ("vb" - von 
#' Bertalanffy, "gz" - Gompertz, "lg" - Logistic). Default is c("vb","gz","lg).
#' @param nu Numeric indicating the degrees of freedom for student's t error
#' distributions of lengths. If zero is selected (default), then length error is 
#' modeled using a normal distributions
#' @param fixed.effect Character ("categorical", "continuous","random") indicating 
#' the type of second level effects present in model. Default is no second-level
#' effects (random).
#' @param sample.groups Vector containing the column names used to designate an
#' individual sampling event (e.g site and date) used for random effects. Used
#' to create a single sampling identifier.
#' @param category Name of column containing categorical predictor variable. 
#' Should contain category as a factor. Only necessary if fixed.effect == 
#' "categorical" Default is NULL.
#' @param predictors Vector with column names of chosen predictor variables. 
#' Only necessary if fixed.effect == "continuous". Default is NULL
#' @param scale T or F: scale and center predictors? Only necessary if 
#' fixed.effect == "continuous". Default is T.
#' @param linear.predictions T or F. Create predictions of growth parameters and
#' and rates across the range of linear predictor variables? Only possible if 
#' fixed.effect == "continuous". Default is F.
#' @param pred.len Number of predictions to make along range of predictor 
#' variables. Only necessary if linear.predictions == T. Default is 100.
#' @param age.df Data.frame containing age-length data for a singles species. 
#' Must have columns forindividual lengths (length), and ages (age). Additional 
#' columns for groupings are required for random effects. If second level fixed 
#' effects of selected, data must include columns for categorical groupings, or 
#' continuous predictors.
#' @param ... Additional arguments to be passed to stan. See documentation for 
#' stan function in rstan.
#' @param parallel T or F. Run multiple model forms in parallel? Warning, if T,
#' it is recommended to set the stan cores augment to zero.
#' @param mc.cores Number of cores used for parallel processing.
#' 
#' @details Reads in pre-created Stan model scripts based on user-specified 
#' growth model forms and fixed effect structures. Models are then ran with the 
#' option of parallel processing. 
#' 
#' Currently, this function can call Bayesian growth models with the three-
#' parameter von Bertalanffy, Gompertz, and logistic growth forms. Length can
#' be modeled using normally distributed errors (nu = 0) or using the student's
#' T distribution with user specified degrees of freedom (nu > 0). MORE DETAILS
#' 
#' Supported effect structures are random effects only, categorical, or continuous
#' second-level effect predictors. In all models, each growth parameter can 
#' vary based on random grouping (e.g. sampling event). For categorical second
#' level effects, random groupings are classified into higher level groups, which
#' can vary in mean growth parameters. For the continuous second-level effects, 
#' differences in random grouping growth parameters are explained by continuous
#' predictors.
#' 
#' The continuous second-level effect model can produce asymptotic length and 
#' length-standardized instantaneous growth predictions of a user-specified 
#' length along the entire range of range of each predictor variable.
#' 
#' Age-at-length and predictor data supplied as a data.frame are automatically  
#' prepared into a named list for Bayesian hierarchical growth modelling in 
#' Stan. Data are assigned a numeric group id based on 
#' user-specified groupings. Users can supply a length to compare instantaneous 
#' growth rate at set rate across groupings or predictors.
#' 
#' If selected, categorical or continuous second-level predictor variables are 
#' prepared. For categorical data, categories are transformed into a numeric 
#' categorical id. For continuous predictors, specified predictor variables are 
#' subset by group id, and optionally scaled and centered. 
#' 
#' @returns Named list containing a list of Stanfit objects for each model 
#' (model_out), a tibble linking sample id to site information (id_bridge), 
#' and mean length used for growth predictions (mean_length). If 
#' fixed.effect == "categorical", output includes an additional list containing 
#' a data.frame (category_labels) that links category names to cat_ids. If 
#' linear.predictions == T, a matrix containing the non-transformed prediction 
#' input values for each predictor (prediction_labels) is included in output 
#' for the use in plot labels.
#' 
#' @export

fit_growth <- function(
    age.df, 
    prior_check = F,
    mod.form = c("vb","gz","lg"),
    priors = NULL,
    nu=0,
    fixed.effect = c("random","categorical","continuous"),
    sample.groups,
    category = NULL, 
    predictors = NULL,  
    scale = T,
    inst.growth.pred = F,
    inst.growth.length = NULL,
    linear.predictions = F,  
    pred.len = 100,
    y_rep = F,  # mod_diag = c() then y_rep <- "y_rep" %in% mod_diag
    ppc = F,
    resid = F,
    r2_bayes = F,
    log_lik = F,
    sample_diag = F,
    ...,
    parallel = F,
    mc.cores=NULL
    ){
  
  # Input validation  ----------------------------------------------------------
  mod.form <- factor(
    match.arg(mod.form,several.ok = TRUE), 
    levels = eval(formals()$mod.form)
  )
  

  # Prepare input data  --------------------------------------------------------
  data <- .prep_stan_data(
    age.df=age.df, 
    sample.groups = sample.groups,   
    inst.growth.pred = inst.growth.pred,
    inst.growth.length = inst.growth.length,
    fixed.effect = fixed.effect,
    category = category, 
    predictors = predictors,  
    scale = scale,
    linear.predictions = linear.predictions,  
    pred.len = pred.len
  )
  
  # Model options  -------------------------------------------------------------
  
  # Prior predictive check option override
  if(prior_check == T) {
    
    # Will allow linear.prediction and other predictions for now as that may 
    # be of some use to some people. Model fit should not be performed and these
    # are hard disabled
    
    if(any(resid,r2_bayes,log_lik)){
      warning(
        'resid, r2_bayes, and log_lik will be set to FALSE for prior ',
        'predictive check'
      )
      resid <- r2_bayes <- log_lik <- FALSE
      
    }
    
    if(!y_rep) {
      warning('y_rep is always calculated during prior predictive check')
      y_rep <- TRUE
    }
    
  }
  
  # Model options
  mod_settings <- list(
    PRIOR = as.integer(prior_check),
    NU = nu,
    YREP = as.integer(y_rep),  # as.integer("y_rep" %in% mod_diag)
    RESID = as.integer(resid),
    BAYR2 = as.integer(r2_bayes),
    LOGLIK = as.integer(log_lik)
  )
  
  # Combine all input data
  input_list <-c(data,mod_settings)
  
  
  # Model priors  -------------------------------------------------------------
  
  if (is.null(prior_list)) {
    
    warning(
      "No priors supplied. Defualt priors will be supplied. See reference ",
      "for more information"
      )
    
  } 
  
  prior_list <- build_priors(mod.form, data, priors)
    
  
  ## NEED WARNING THAT SAYS WHAT PRIORS ARE DEFUALT - THAT CAN BE IN PRIOR FUNCTION
  
  
  # Run Models  ----------------------------------------------------------------
  
  # Load and compile model file
  stan_path <- system.file(
    "stan", "master_model_script.stan",
    package = "growthstack",
    mustWork = TRUE
  )
  mod <- cmdstanr::cmdstan_model(stan_path)

  # Run all Stan models (parallel option)
  if(parallel){  
    out <- parallel::mclapply(
      mod.form, 
      .mod_run,
      input_list,
      prior_list,
      ...,
      mc.cores = mc.cores
      )
  } else{
    out <- lapply(
      mod.form, 
      input_list,
      prior_list,
      ...,
      .mod_run
    )
  }
  names(out) <- paste(mod.form,fixed.effect,sep="_")
  
  # # Sampler diagnostics  -----------------------------------------------------
  
  # diag <- lapply(out,.stan_diag)
  
  # return list of model outputs and input data
  # out_diag_list <- list(out,diag)
  # names(out_diag_list) <- c("model_out","sample_diagnostics")
  # c(out_diag_list,input_list) 
  list(model_out = out,data = input_list, priors, sampler_diag)

  
}

# Model run helper  ============================================================
# Batch model run function
.mod_run <- function(m, input_list, prior_list, ...) {
  input_list$MOD <- as.integer(m)
  input_list <- c(input_list,prior_list[[m]])
  mod$sample(
    data = input_list,
    ...
  )
}

