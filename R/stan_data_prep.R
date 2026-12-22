#  =============================================================================
# Data prep helper function 
#  =============================================================================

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
  
  # Create table to bridge sample_ids to years and sites
  sample_id_bridge <- age_format %>% 
    dplyr::distinct(
      dplyr::across(
        tidyr::all_of(c(sample.groups, "sample_id"))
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
    fixed.effect = c("random","categorical","continuous"),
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
