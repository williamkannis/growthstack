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
#' @param age.df Data.frame containing age-length data for a set of species, 
#' dates, and sites. Must have columns for species name (species), individual
#' lengths (length), and ages (age). Additional columns for groupings are 
#' required for random effects. If second level fixed effects of selected, data
#' must include columns for categorical groupings, or continuous predictors.
#' @param len.df Data.frame with fish size structure. Used for average length 
#' for inst.growth comparisons across groupings. Must have columns for species 
#' names (species) and lengths (length). If NULL (default), lengths from 
#' age-length data will be used.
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
#' Stan. Data is filtered by species, assigned a numeric group id based on 
#' user-specified groupings. Mean size of that species across sites is estimated 
#' using an optional size structure data.frame for length-standardized 
#' instantaneous growth estimates. 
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


# Data prep helper function  ===================================================

## CHECK FOR LENGTH NAs


.prep_stan_data <- function(
    age.df, 
    inst.growth.pred = F,
    inst.growth.length = NULL,
    sample.groups,
    fixed.effect = c("random","categorical","continuous"),
    category = NULL, 
    predictors = NULL,  
    scale = T,
    linear.predictions = F,  
    pred.len = 100){
  
  
  
  # Validate inputs  -----------------------------------------------------------
  .validate_input_data(
    age.df = age.df,
    inst.growth.pred = inst.growth.pred,
    inst.growth.length = inst.growth.length,
    sample.groups = sample.groups,
    fixed.effect = fixed.effect,
    category = category,
    predictors = predictors,
    scale = scale,
    linear.predictions = linear.predictions,
    pred.len = pred.len
  )
  
  
  # Create factor for fixed effect input  --------------------------------------
  fixed.effect <- factor(
    match.arg(fixed.effect), 
    levels = eval(formals()$fixed.effect)
  )
  

  # Data preparation  ----------------------------------------------------------
  
  # Create numeric sample event ids
  age_format <- age.df %>% 
    dplyr::group_by(
      dplyr::across(
        tidyr::all_of(sample.groups)
        )
      ) %>% 
    dplyr::mutate(sample_id = dplyr::cur_group_id()) %>% 
    dplyr::ungroup() %>% 
    dplyr::arrange(.data$sample_id)
  n_sites <- dplyr::n_distinct(age_format$sample_id)
  
  # Create table to bridge species specific sample_ids to years and sites
  sample_id_bridge <- age_format %>% 
    dplyr::distinct(
      dplyr::across(
        tidyr::all_of(c(sample.groups,"species", "sample_id"))
        )
      )
  
  # length used to compare inst. growth rates among groupings
  # If empty, no inst. growth predictions will be made
  if(!inst.growth.pred) inst.growth.length <- 0
  
  
  # Prepare input list for Stan analysis  --------------------------------------
  input_data <- list(
    
    # General fish data
    N = nrow(age_format),
    N_SITES = n_sites,
    LENGTH = age_format$length,
    AGE = age_format$age,
    HOLD_OUT = rep(0,length(age_format$length)),
    
    # Grouping data
    ID = age_format$sample_id,
    ID_BRIDGE = sample_id_bridge,
    
    # Empty 2nd-level effect data
    EFF = as.integer(fixed.effect),
    K = 0,
    CAT = integer(0),
    X = matrix(numeric(0),nrow = n_sites,ncol = 0),
    
    # Empty prediction data
    N_PRED = 0,
    PRED_X = matrix(numeric(0),nrow = 0,ncol = 0),
    G_LENGTH = inst.growth.length
  )
  
  # Random effect data  --------------------------------------------------------
  
  # Return data if no fixed effects are indicated
  if(fixed.effect == "random") return(input_data)

  
  # Fixed effect data preparation  ---------------------------------------------
  
  # If fixed effects are specified, summarized predictor or categorical data
  # at sampling event level
  sample_df<- age_format %>% 
    dplyr::select(tidyr::all_of(c("sample_id",category,predictors))) %>% 
    dplyr::distinct() %>% 
    dplyr::arrange(.data$sample_id)
  
  
  # Categorical data  ----------------------------------------------------------
  if(fixed.effect == "categorical") {
    
    # select category grouping
    cat_id <- sample_df %>% 
      dplyr::pull(category)
    
    # if category not provided as factor, create factor
    if(!is.factor(cat_id)) cat_id <- factor(cat_id)
    
    # Create numeric id for category groupings
    cat_id <- as.integer(cat_id)
    
    # link category factor to label
    cat_bridge <- data.frame(
      cat = sample_df[[category]],
      cat_id = cat_id
    ) %>% 
      dplyr::distinct()
    
    # Add categorical data to input list
    input_data$K <- dplyr::n_distinct(cat_id)
    input_data$CAT <- cat_id
    input_data$CAT_BRIDGE <- cat_bridge

    return(input_data)
  }
  
  # Continuous data  -----------------------------------------------------------
  if(fixed.effect == "continuous"){
    
    # select predictors of choice
    x_df_raw <- sample_df[,predictors]
    
    # Scale and center ?
    if(scale) {
      x_df <- x_df_raw %>% 
        dplyr::mutate(
          dplyr::across(dplyr::everything(),~as.numeric(scale(.x)))
          )
    } else {
      x_df <- x_df_raw
    }
    
    # Add continuous data to input list
    input_data$K = ncol(x_df)
    input_data$X = as.matrix(x_df)
    input_data$X_RAW = as.matrix(x_df_raw)
  
  # Linear predictions  --------------------------------------------------------
    
    # Estimate predictions across linear predictors?
    if (linear.predictions) {
      
      # Prediction input - raw values. Use as labels for pots
      pred_x_df_raw <- apply(
        x_df_raw,
        2,
        simplify = T, 
        function(x) seq = seq(min(x),max(x),length.out = pred.len)
      )
      
      # Scaled and centered prediction input
      pred_x_df <- apply(
        x_df,
        2,
        simplify = T, 
        function(x) seq = seq(min(x),max(x),length.out = pred.len)
      )
      
      # Add prediction data to input data
      input_data$N_PRED = nrow(pred_x_df)
      input_data$PRED_X = pred_x_df
      input_data$PRED_X_RAW <- pred_x_df_raw
      
      return(input_data)
      
    } else {
      
      # If no predictions are to be made, create empty inputs for stan
      input_data$N_PRED <- 0
      input_data$PRED_X <- matrix(nrow = 0,ncol = input_data$K)
      
      return(input_data)
    }
  }
}

.validate_input_data <- function(
    age.df,
    inst.growth.pred,
    inst.growth.length,
    sample.groups,
    fixed.effect,
    category,
    predictors,
    scale,
    linear.predictions,
    pred.len
) {
  
  # Basic input validation -----------------------------------------------------
  
  if (!is.data.frame(age.df)) {
    stop("'age.df' must be a data.frame.", call. = FALSE)
  }
  
  if (nrow(age.df) == 0) {
    stop("'age.df' cannot have zero rows.", call. = FALSE)
  }
  
  logical.args <- list(
    inst.growth.pred = inst.growth.pred,
    scale = scale,
    linear.predictions = linear.predictions
  )
  
  for (i in names(logical.args)) {
    x <- logical.args[[i]]
    
    if (!is.logical(x) || length(x) != 1 || is.na(x)) {
      stop(sprintf("'%s' must be a single TRUE or FALSE value.", i),
           call. = FALSE)
    }
  }
  
  # Effect structure  ----------------------------------------------------------
  
  # FOR NOW, only allow one model structure - can update this in future
  if(length(fixed.effect) > 1){
    stop(
      "Please supply only one value for fixed.effect. If you want to run ",
      "multiple effect structures, you will need to run them seperately"
    )
  }
  fixed.effect <- match.arg(fixed.effect)
  
  
  # Required columns age.df  ---------------------------------------------------
  
  required.cols <- c("age", "length")
  
  if (!is.character(sample.groups) ||
      length(sample.groups) == 0 ||
      anyNA(sample.groups) ||
      any(!nzchar(sample.groups))) {
    stop("'sample.groups' must be a non-empty character vector of column names.",
         call. = FALSE)
  }
  
  if (anyDuplicated(sample.groups)) {
    stop("'sample.groups' cannot contain duplicate column names.",
         call. = FALSE)
  }
  
  required.cols <- unique(c(required.cols, sample.groups))
  
  missing.cols <- setdiff(required.cols, names(age.df))
  
  if (length(missing.cols) > 0) {
    stop(
      paste0(
        "The following required columns are missing from 'age.df': ",
        paste(missing.cols, collapse = ", "),
        "."
      ),
      call. = FALSE
    )
  }
  
  
  # Age and length validation --------------------------------------------------
  
  for (i in c("age", "length")) {
    x <- age.df[[i]]
    
    if (!is.numeric(x)) {
      stop(
        sprintf("Column '%s' must be numeric.", i),
        call. = FALSE
      )
    }
    
    if (any(!is.finite(x))) {
      stop(
        sprintf("Column '%s' cannot contain NA, NaN, or infinite values.", i),
        call. = FALSE
      )
    }
  }
  
  if (any(age.df$age < 0)) {
    stop("'age' cannot contain negative values.", call. = FALSE)
  }
  
  if (any(age.df$length <= 0)) {
    stop("'length' must contain only positive values.", call. = FALSE)
  }
  
  if (diff(range(age.df$age)) <= 0) {
    stop("'age' must contain variation (at least two distinct values).",
         call. = FALSE)
  }
  
  if (diff(range(age.df$length)) <= 0) {
    stop("'length' must contain variation (at least two distinct values).",
         call. = FALSE)
  }
  
  
  # Grouping variables ---------------------------------------------------------
  
  for (i in sample.groups) {
    if (anyNA(age.df[[i]])) {
      stop(
        sprintf("Grouping variable '%s' cannot contain missing values.", i),
        call. = FALSE
      )
    }
  }
  
  
  # Instantaneous growth arguments ---------------------------------------------
  
  if (!is.null(inst.growth.length)) {
    
    if(!inst.growth.pred){
      warning("inst.growth.length will ignored if inst.growth.pred is FALSE")
    }
    
    if (!is.numeric(inst.growth.length) ||
        length(inst.growth.length) != 1 ||
        !is.finite(inst.growth.length) ||
        inst.growth.length <= 0) {
      stop(
        "'inst.growth.length' must be a single positive, finite numeric value.",
        call. = FALSE
      )
    }
  }
  
  if (inst.growth.pred && is.null(inst.growth.length)) {
    stop(
      "'inst.growth.length' must be supplied when 'inst.growth.pred = TRUE'.",
      call. = FALSE
    )
  }
  
  
  # Prediction arguments -------------------------------------------------------
  
  if (!is.numeric(pred.len) ||
      length(pred.len) != 1 ||
      !is.finite(pred.len) ||
      pred.len < 1 ||
      pred.len != as.integer(pred.len)) {
    stop("'pred.len' must be a positive integer.", call. = FALSE)
  }
  
  
  # Random effects -------------------------------------------------------------
  
  if (fixed.effect == "random") {
    
    if (!is.null(category)) {
      stop(
        "'category' cannot be supplied when fixed.effect = 'random'.",
        call. = FALSE
      )
    }
    
    if (!is.null(predictors)) {
      stop(
        "'predictors' cannot be supplied when fixed.effect = 'random'.",
        call. = FALSE
      )
    }
    
    if (linear.predictions) {
      stop(
        "'linear.predictions' is not available when fixed.effect = 'random'.",
        call. = FALSE
      )
    }
  }
  
  
  # Categorical effects --------------------------------------------------------
  
  if (fixed.effect == "categorical") {
    
    if (is.null(category) ||
        !is.character(category) ||
        length(category) != 1 ||
        is.na(category) ||
        !nzchar(category)) {
      stop(
        "'category' must be a single column name when fixed.effect = 'categorical'.",
        call. = FALSE
      )
    }
    
    if (!category %in% names(age.df)) {
      stop(
        sprintf("Column '%s' specified in 'category' is not in 'age.df'.",category),
        call. = FALSE
      )
    }
    
    if (!is.null(predictors)) {
      stop(
        "'predictors' cannot be supplied when fixed.effect = 'categorical'.",
        call. = FALSE
      )
    }
    
    if (linear.predictions) {
      stop(
        "'linear.predictions' is not available when fixed.effect = 'categorical'.",
        call. = FALSE
      )
    }
    
    if (anyNA(age.df[[category]])) {
      stop(
        sprintf("Categorical variable '%s' cannot contain missing values.",
                category),
        call. = FALSE
      )
    }
    
    if (length(unique(age.df[[category]])) < 2) {
      stop(
        sprintf("Categorical variable '%s' must have at least two levels.",
                category),
        call. = FALSE
      )
    }
  }
  
  
  # Continuous effects ---------------------------------------------------------
  
  if (fixed.effect == "continuous") {
    
    if (!is.null(category)) {
      stop(
        "'category' cannot be supplied when fixed.effect = 'continuous'.",
        call. = FALSE
      )
    }
    
    if (is.null(predictors) ||
        !is.character(predictors) ||
        length(predictors) == 0 ||
        anyNA(predictors) ||
        any(!nzchar(predictors))) {
      stop(
        "'predictors' must be a non-empty character vector when fixed.effect = 'continuous'.",
        call. = FALSE
      )
    }
    
    if (anyDuplicated(predictors)) {
      stop("'predictors' cannot contain duplicate column names.",
           call. = FALSE)
    }
    
    missing.predictors <- setdiff(predictors, names(age.df))
    
    if (length(missing.predictors) > 0) {
      stop(
        paste0(
          "The following predictors are not columns in 'age.df': ",
          paste(missing.predictors, collapse = ", "),
          "."
        ),
        call. = FALSE
      )
    }
    
    for (i in predictors) {
      
      x <- age.df[[i]]
      
      if (!is.numeric(x)) {
        stop(sprintf("Predictor '%s' must be numeric.", i),
             call. = FALSE)
      }
      
      if (any(!is.finite(x))) {
        stop(
          sprintf("Predictor '%s' cannot contain NA, NaN, or infinite values.",
                  i),
          call. = FALSE
        )
      }
      
      if (length(unique(x)) < 2) {
        stop(
          sprintf("Predictor '%s' must contain at least two distinct values.",
                  i),
          call. = FALSE
        )
      }
    }
  }
  
  # Check event-level predictor consistency ------------------------------------
  
  if (fixed.effect %in% c("categorical", "continuous")) {
    
    check.cols <- if (fixed.effect == "categorical") {
      category
    } else {
      predictors
    }
    
    group.id <- interaction(
      age.df[sample.groups],
      drop = TRUE,
      lex.order = TRUE
    )
    
    for (i in check.cols) {
      
      n.values <- vapply(
        split(age.df[[i]], group.id),
        function(x) length(unique(x)),
        integer(1)
      )
      
      if (any(n.values > 1)) {
        stop(
          sprintf(
            paste0(
              "Variable '%s' must be constant within each sampling group ",
              "defined by 'sample.groups'."
            ),
            i
          ),
          call. = FALSE
        )
      }
    }
  }
  
  invisible(TRUE)
}
