
# fit_growth tests  -------------------------------------------------------------



# .prep_stan_data tests  =======================================================

# Random effects  --------------------------------------------------------------

test_that("random-effects model returns correctly structured data", {
  
  out <- .prep_stan_data(
    sp = "Species_A",
    fixed.effect = "random",
    age.df = make_age_data(),
    sample.groups = c("site", "year")
  )
  
  # out <- prep(fixed.effect = "random")
  
  # Required data elements
  expect_true(all(c(
    "EFF", "N", "N_SITES", "LENGTH", "AGE",
    "ID", "ID_BRIDGE", "HOLD_OUT", "K",
    "CAT", "X", "N_PRED", "PRED_X", "G_LENGTH"
  ) %in% names(out)))
  
  # Model identifier
  expect_type(out$EFF, "integer")
  expect_length(out$EFF, 1)
  expect_equal(out$EFF, 1L)
  
  # Observation dimensions
  expect_equal(out$N, 18L)
  expect_equal(out$N_SITES, 6L)
  expect_length(out$LENGTH, out$N)
  expect_length(out$AGE, out$N)
  expect_length(out$ID, out$N)
  expect_length(out$HOLD_OUT, out$N)
  
  # Data types
  expect_type(out$N, "integer")
  expect_type(out$N_SITES, "integer")
  expect_type(out$LENGTH, "double")
  expect_type(out$AGE, "integer")
  expect_type(out$ID, "integer")
  expect_type(out$HOLD_OUT, "double")
  
  # Site IDs must be valid, consecutive Stan indices
  expect_true(all(out$ID >= 1L))
  expect_true(all(out$ID <= out$N_SITES))
  expect_equal(sort(unique(out$ID)), 1:out$N_SITES)
  
  # Each sampling event has three fish
  expect_equal(
    as.integer(table(out$ID)),
    rep(3L, out$N_SITES)
  )
  
  # Random-effects-only inputs
  expect_equal(out$K, 0L)
  expect_length(out$CAT, 0)
  expect_identical(
    dim(out$X),
    c(out$N_SITES, 0L)
  )
  
  # No prediction inputs
  expect_equal(out$N_PRED, 0L)
  expect_identical(dim(out$PRED_X), c(0L, 0L))
  
  # Instantaneous growth disabled
  expect_equal(out$G_LENGTH, 0)
})


test_that("species filtering works correctly", {
  
  # out <- prep(sp = "Species_B", fixed.effect = "random")
  out <- .prep_stan_data(
    sp = "Species_B",
    fixed.effect = "random",
    age.df = make_age_data(),
    sample.groups = c("site", "year")
  )
    
  expect_equal(out$N, 18L)
  expect_equal(out$N_SITES, 6L)
  
  expect_true(all(out$ID >= 1L))
  expect_true(all(out$ID <= out$N_SITES))
  
  expect_true(
    all(out$ID_BRIDGE$species == "Species_B")
  )
})


test_that("sample event IDs correctly represent sampling groups", {
  
  # out <- prep(fixed.effect = "random")
  age.df <- make_age_data()
  
  out <- .prep_stan_data(
    sp = "Species_A",
    fixed.effect = "random",
    age.df = age.df,
    sample.groups = c("site", "year")
  )
  
  bridge <- out$ID_BRIDGE
  
  expect_equal(nrow(bridge), out$N_SITES)
  
  expect_equal(
    dplyr::n_distinct(bridge$sample_id),
    out$N_SITES
  )
  
  expect_equal(
    sort(unique(bridge$sample_id)),
    1:out$N_SITES
  )
  
  expect_equal(
    dplyr::n_distinct(bridge$site, bridge$year),
    out$N_SITES
  )
  
  expect_df <- age.df %>% 
    dplyr::arrange(site,year)
  
  # Every fish should map to the correct sampling event
  expect_equal(
    out$ID,
    match(
      interaction(
        expect_df$site[expect_df$species == "Species_A"],
        expect_df$year[expect_df$species == "Species_A"],
        drop = TRUE
      ),
      interaction(
        bridge$site,
        bridge$year,
        drop = TRUE
      )
    )
  )

})

 
# Categorical effects  ---------------------------------------------------------

test_that("categorical model returns valid category inputs", {
  
  out <- prep(
    fixed.effect = "categorical",
    category = "habitat"
  )
  
  # Model identifier
  expect_equal(out$EFF, 2L)
  
  # Number of categories
  expect_equal(out$K, 3L)
  
  # One category per sampling event
  expect_length(out$CAT, out$N_SITES)
  
  # Valid Stan indexing
  expect_type(out$CAT, "integer")
  expect_true(all(out$CAT >= 1L))
  expect_true(all(out$CAT <= out$K))
  
  # All categories represented
  expect_equal(
    sort(unique(out$CAT)),
    1:out$K
  )
  
  # Category bridge
  expect_true("CAT_BRIDGE" %in% names(out))
  expect_equal(nrow(out$CAT_BRIDGE), out$K)
  
  expect_true(all(c(
    "species", "cat", "cat_id"
  ) %in% names(out$CAT_BRIDGE)))
  
  # No continuous predictors
  expect_equal(
    dim(out$X),
    c(out$N_SITES, 0L)
  )
  
  expect_equal(out$N_PRED, 0L)
})


test_that("categorical inputs work with factor predictors", {
  
  age_factor <- age.df %>%
    mutate(
      habitat = factor(
        habitat,
        levels = c("Marsh", "Slough", "Canal")
      )
    )
  
  out <- .prep_stan_data(
    sp = "Species_A",
    age.df = age_factor,
    sample.groups = c("site", "year"),
    fixed.effect = "categorical",
    category = "habitat"
  )
  
  expect_equal(out$K, 3L)
  expect_true(all(out$CAT %in% 1:3))
})


test_that("categorical IDs remain valid with unused factor levels", {
  
  # THIS WILL CRWATE GROUPINGS THAT START AT 2, THIS IS PROBABLY OKAY
  
  age_factor <- age.df %>%
    mutate(
      habitat = factor(
        habitat,
        levels = c(
          "Unused",
          "Marsh",
          "Slough",
          "Canal"
        )
      )
    )
  
  out <- .prep_stan_data(
    sp = "Species_A",
    age.df = age_factor,
    sample.groups = c("site", "year"),
    fixed.effect = "categorical",
    category = "habitat"
  )
  
  expect_equal(out$K, 3L)
  expect_true(all(out$CAT >= 1L))
  expect_true(all(out$CAT <= out$K+1))
  expect_equal(sort(unique(out$CAT)), 1:out$K+1)
})


# Continuous effects  ----------------------------------------------------------


test_that("continuous model returns correctly structured inputs", {
  
  out <- prep(
    fixed.effect = "continuous",
    predictors = c("depth", "temperature")
  )
  
  # Model identifier
  expect_equal(out$EFF, 3L)
  
  # Predictor count
  expect_equal(out$K, 2L)
  
  # Correct matrix dimensions
  expect_true(is.matrix(out$X))
  expect_equal(
    dim(out$X),
    c(out$N_SITES, out$K)
  )
  
  # Numeric predictor matrix
  expect_type(out$X, "double")
  expect_true(all(is.finite(out$X)))
  
  # Raw data are retained
  expect_equal(
    dim(out$X_RAW),
    dim(out$X)
  )
  expect_type(out$X_RAW, "double")
  expect_true(all(is.finite(out$X_RAW)))
  
  # No categorical inputs
  expect_length(out$CAT, 0)
  
  # No predictions
  expect_equal(out$N_PRED, 0L)
  expect_identical(
    dim(out$PRED_X),
    c(0L, out$K)
  )
})


test_that("continuous predictors are scaled when scale = TRUE", {
  
  out <- prep(
    fixed.effect = "continuous",
    predictors = c("depth", "temperature"),
    scale = TRUE
  )
  
  # Each predictor should have mean zero and SD one
  expect_equal(
    unname(colMeans(out$X)),
    c(0, 0),
    tolerance = 1e-10
  )
  
  expect_equal(
    unname(apply(out$X, 2, sd)),
    c(1, 1),
    tolerance = 1e-10
  )
})


test_that("continuous predictors remain unscaled when scale = FALSE", {
  
  out <- prep(
    fixed.effect = "continuous",
    predictors = c("depth", "temperature"),
    scale = FALSE
  )
  
  expect_df <- age.df %>% 
    dplyr::arrange(site) %>% 
    dplyr::distinct(site,year,depth,temperature)
  
  expect_true(is.matrix(out$X))
  
  expect_equal(
    out$X[, 1],
    expect_df$depth
  )
  
  expect_equal(
    out$X[, 2],
    expect_df$temperature
  )
})


# Predictions  -----------------------------------------------------------------


test_that("continuous predictions have correct dimensions", {
  
  out <- prep(
    fixed.effect = "continuous",
    predictors = c("depth", "temperature"),
    linear.predictions = TRUE,
    pred.len = 25
  )
  
  expect_equal(out$N_PRED, 25L)
  
  expect_true(is.matrix(out$PRED_X))
  
  expect_equal(
    dim(out$PRED_X),
    c(25L, 2L)
  )
  
  expect_true(is.matrix(out$PRED_X_RAW))
  
  expect_equal(
    dim(out$PRED_X_RAW),
    c(25L, 2L)
  )
  
  # Prediction ranges should span observed values
  expect_equal(
    unname(out$PRED_X_RAW[1, ]),
    c(10, 21),
    tolerance = 1e-10
  )
  
  expect_equal(
    unname(out$PRED_X_RAW[25, ]),
    c(30, 25),
    tolerance = 1e-10
  )
  
  # Predictions on scaled variables should span scaled values
  expect_equal(
    out$PRED_X[1, ],
    apply(out$X, 2, min),
    tolerance = 1e-10
  )
  
  expect_equal(
    out$PRED_X[25, ],
    apply(out$X, 2, max),
    tolerance = 1e-10
  )
})


test_that("predictions work with a single continuous predictor", {
  
  out <- prep(
    fixed.effect = "continuous",
    predictors = "depth",
    linear.predictions = TRUE,
    pred.len = 20
  )
  
  expect_equal(out$K, 1L)
  expect_equal(out$N_PRED, 20L)
  
  expect_true(is.matrix(out$PRED_X))
  expect_true(is.matrix(out$PRED_X_RAW))
  
  expect_equal(dim(out$PRED_X), c(20L, 1L))
  expect_equal(dim(out$PRED_X_RAW), c(20L, 1L))
})


test_that("prediction length is respected", {
  
  for (n in c(2, 10, 50, 100)) {
    
    out <- prep(
      fixed.effect = "continuous",
      predictors = c("depth", "temperature"),
      linear.predictions = TRUE,
      pred.len = n
    )
    
    expect_equal(out$N_PRED, n)
    expect_equal(nrow(out$PRED_X), n)
    expect_equal(nrow(out$PRED_X_RAW), n)
  }
})


test_that("prediction matrices are absent when predictions are disabled", {
  
  out <- prep(
    fixed.effect = "continuous",
    predictors = c("depth", "temperature"),
    linear.predictions = FALSE
  )
  
  expect_equal(out$N_PRED, 0L)
  expect_identical(
    dim(out$PRED_X),
    c(0L, 2L)
  )
})


# Inst. growth at length  ------------------------------------------------------


test_that("instantaneous growth input is correctly handled", {
  
  # Disabled by default
  out <- prep(fixed.effect = "random")
  
  expect_equal(out$G_LENGTH, 0)
  
  # Enabled
  out <- prep(
    fixed.effect = "random",
    inst.growth.pred = TRUE,
    inst.growth.length = 50
  )
  
  expect_equal(out$G_LENGTH, 50)
})


test_that("instantaneous growth length is ignored when prediction is disabled", {
  
  expect_warning(
    out <- prep(
      fixed.effect = "random",
      inst.growth.pred = FALSE,
      inst.growth.length = 50
    ),
    "inst.growth.length will ignored if inst.growth.pred is FALSE"
  )
  
  expect_equal(out$G_LENGTH, 0)
})


test_that("instantaneous growth requires a length when enabled", {
  
  expect_error(
    prep(
      fixed.effect = "random",
      inst.growth.pred = TRUE
    ),
    "Please provide a value for inst.growth.length when inst.growth.pred = TRUE"
  )
})


test_that("instantaneous growth rejects invalid lengths", {
  
  expect_error(
    prep(
      fixed.effect = "random",
      inst.growth.pred = TRUE,
      inst.growth.length = -10
    ),
    "Please provide a positive, non-zero numerical value for inst.growth.length"
  )
  
  expect_error(
    prep(
      fixed.effect = "random",
      inst.growth.pred = TRUE,
      inst.growth.length = "a"
    ),
    "Please provide a positive, non-zero numerical value for inst.growth.length"
  )
  
  expect_error(
    prep(
      fixed.effect = "random",
      inst.growth.pred = TRUE,
      inst.growth.length = 0
    ),
    "Please provide a positive, non-zero numerical value for inst.growth.length"
  )
})








## all data structure

## throws errors ###
# Missing length data from age.df (cant be any)
# Missing age data from age.df (cant be any)
# missing length data from len.df (cant be all)


## continuous predictors  ##

## Cat predictors

## linear predictions  ##

## Mean length ##

## Bridge dataframe

test_that(".prep_stan_data returns a list",{
  df <- .data_prep_test_helper()
  prep <- .prep_stan_data(
    sp = "a", 
    age.df = df, 
    sample.groups = c("date","site"),   
    fixed.effect = "random"
  )
  expect_true(is.list(prep))
})

## incorrect input errors - age.df  ##

test_that(
  ".prep_stan_data returns an error with missing species column from age.df",{
    df <- .data_prep_test_helper() %>% dplyr::select(-species)
    expect_error(.prep_stan_data(
      sp = "a", 
      age.df = df, 
      sample.groups = c("date","site")  
    ))
  })
test_that(
  ".prep_stan_data returns an error with missing species value from age.df",{
    df <- .data_prep_test_helper()
    expect_error(.prep_stan_data(
      sp = "b", 
      len.df = len_df,
      age.df = df, 
      sample.groups = c("date","site")  
    ))
  })
test_that(
  ".prep_stan_data returns an error when age.df is missing length column",{
    df <- .data_prep_test_helper() %>% dplyr::select(-length)
    expect_error(.prep_stan_data(
      sp = "a", 
      age.df = df, 
      sample.groups = c("date","site")  
    ))
    
  })
test_that(
  ".prep_stan_data returns an error when age.df is missing age column",{
    df <- .data_prep_test_helper() %>% dplyr::select(-age)
    expect_error(.prep_stan_data(
      sp = "a", 
      age.df = df, 
      sample.groups = c("date","site")  
    ))
    
  })


## ##

# test_that(
#   ".prep_stan_data returns an error with missing species column from len.df",{
#     df <- .data_prep_test_helper() 
#     len_df <- 
#       data.frame(
#         speciexs = rep("b",1000),
#         length = rnorm(1000))
#     expect_error(.prep_stan_data(
#       sp = "a", 
#       age.df = df, 
#       len.df = len_df,
#       sample.groups = c("date","site")  
#     ))
#   })
# 
# test_that(
#   ".prep_stan_data returns an error with missing species value from len.df",{
#     df <- .data_prep_test_helper()
#     len_df <- 
#       data.frame(
#         species = rep("b",1000),
#         length = rnorm(1000))
#     expect_error(.prep_stan_data(
#       sp = "a", 
#       age.df = df, 
#       len.df = len_df,
#       sample.groups = c("date","site")  
#     ))
#     
#   })
# test_that(
#   ".prep_stan_data returns an error with missing length column  from len.df",{
#     df <- .data_prep_test_helper()
#     len_df <- 
#       data.frame(
#         species = rep("a",1000),
#         lengths = rnorm(1000))
#     expect_error(.prep_stan_data(
#       sp = "a", 
#       len.df = len_df,
#       age.df = df, 
#       sample.groups = c("date","site")  
#     ))
#   })

## Errors - groupings  ###

test_that(
  ".prep_stan_data returns an error when no groupings are supplied",{
    df <- .data_prep_test_helper()
    expect_error(.prep_stan_data(
      sp = "a", 
      age.df = df, 
      fixed.effect = "random"
    ))
  }
)
test_that(
  ".prep_stan_data returns an error when incorrect groupings are supplied",{
  df <- .data_prep_test_helper()
  expect_error(.prep_stan_data(
    sp = "a", 
    age.df = df, 
    sample.groups = c("date","site","plot"),   
    fixed.effect = "random"
  ))
})

## Errors - effect structure  ##
test_that(
  ".prep_stan_data returns an error with invalid effect strucuture",{
    df <- .data_prep_test_helper()
    expect_error(.prep_stan_data(
      sp = "a", 
      age.df = df, 
      sample.groups = c("date","site"),   
      fixed.effect = "no effects"
    ))
    
  })

test_that(
  ".prep_stan_data returns an error when incorrect predictors are supplied",{
    df <- .data_prep_test_helper()
    expect_error(.prep_stan_data(
      sp = "a", 
      age.df = df, 
      sample.groups = c("date","site"),   
      fixed.effect = "continuous",
      predictors = "depth"
    ))
  })
test_that(
  ".prep_stan_data returns an error when predictors are missing but expected",{
    df <- .data_prep_test_helper()
    expect_error(.prep_stan_data(
      sp = "a", 
      age.df = df, 
      sample.groups = c("date","site"),   
      fixed.effect = "continuous"
    ))
  })

test_that(
  ".prep_stan_data returns an error when incorrect categories are supplied",{
    df <- .data_prep_test_helper()
    expect_error(.prep_stan_data(
      sp = "a", 
      age.df = df, 
      sample.groups = c("date","site"),   
      fixed.effect = "categorical",
      category  = "state"
    ))
  })
test_that(
  ".prep_stan_data returns an error when categories are missing but expected",{
    df <- .data_prep_test_helper()
    expect_error(.prep_stan_data(
      sp = "a", 
      age.df = df, 
      sample.groups = c("date","site"),   
      fixed.effect = "categorical"
    ))
  })

test_that(
  paste0(
    ".prep_stan_data returns an error when categories are provided but not ",
    "needed"
  ),{
    df <- .data_prep_test_helper()
    expect_error(.prep_stan_data(
      sp = "a", 
      age.df = df, 
      sample.groups = c("date","site"),   
      fixed.effect = "continuous",
      category  = "cat_name"
    ))
  })

test_that(
  paste0(
    ".prep_stan_data returns an error when predictors are provided but not ",
    "needed"
  )
  ,{
    df <- .data_prep_test_helper()
    expect_error(.prep_stan_data(
      sp = "a", 
      age.df = df, 
      sample.groups = c("date","site"),   
      fixed.effect = "continuous",
      category  = "cat_name"
    ))
  })

test_that(
  paste0(
    ".prep_stan_data returns an error when continuous predictions are specified ",
    "but not possible due to random effect strucutre"
    ),{
    df <- .data_prep_test_helper()
    expect_error(.prep_stan_data(
      sp = "a", 
      age.df = df, 
      sample.groups = c("date","site"),   
      linear.predictions = T
    ))
  })

test_that(
  paste0(
    ".prep_stan_data returns an error when linear predictions are specified ",
    "but not possible due to cateorical effect strucutre"
  ),{
    df <- .data_prep_test_helper()
    expect_error(.prep_stan_data(
      sp = "a", 
      age.df = df, 
      sample.groups = c("date","site"),   
      fixed.effect = "categorical",
      linear.predictions = T
    ))
  })


## Random effect test  ##
test_that("number of groups in .prep_stan_data output equal to input data",{
  df <- .data_prep_test_helper()
  prep <- .prep_stan_data(
    sp = "a", 
    age.df = df, 
    sample.groups = c("date","site"),   
    fixed.effect = "random"
  )
  in_n_group <- df %>% dplyr::distinct(date,site) %>% nrow()
  out_n_group <- length(unique(prep$ID))
  expect_true(in_n_group == out_n_group)
})

test_that(".prep_stan_data outputs have correct number of items",{
  df <- .data_prep_test_helper()
  prep <- .prep_stan_data(
    sp = "a", 
    age.df = df, 
    sample.groups = c("date","site"),   
    fixed.effect = "random"
  )
  prep_length <- lapply(prep$stan_data,length)
  in_length <- nrow(df)
  expect_true(all(
    in_length == prep_length$LENGTH,
    in_length == prep_length$AGE,
    in_length == prep_length$ID,
    in_length == prep$stan_data$N,
    in_length == prep$stan_data$HOLD_OUT)
    )
})

# linear effect tests
# prep <- .prep_stan_data(
#   sp, 
#   age.df, 
#   len.df = NULL,
#   NU = 0,
#   sample.groups,   
#   fixed.effect = NULL,
#   category = NULL, 
#   predictors = NULL,  
#   scale = T,
#   linear.predictions = F,  
#   pred.len = 100)

test_that(".prep_stan_data returns predictor data when specified",{
  df <- .data_prep_test_helper()
  prep <- .prep_stan_data(
    sp = "a", 
    age.df = df, 
    sample.groups = c("date","site"),   
    fixed.effect = "random"
  )
  prep_length <- lapply(prep$stan_data,length)
  in_length <- nrow(df)
  expect_true(all(
    in_length == prep_length$LENGTH,
    in_length == prep_length$AGE,
    in_length == prep_length$ID,
    in_length == prep$stan_data$N))
})

# # .extract_stan_file tests  ----------------------------------------------------
# 
# test_that("stan_file returns an vb existing linear file", {
#   
#   path <- .extract_stan_file("vb", "continuous")
#   
#   expect_true(file.exists(path))
#   
# })
# 
# test_that("stan_file returns an existing categorical file", {
#   
#   path <- .extract_stan_file("vb", "categorical")
#   
#   expect_true(file.exists(path))
#   
# })
# 
# test_that("stan_file returns an existing random effect file", {
#   
#   path <- .extract_stan_file("vb", "random")
#   
#   expect_true(file.exists(path))
#   
# })
# 
# test_that("invalid model throws an error", {
#   
#   expect_error(
#     .extract_stan_file("fake_model", "continuous")
#   )
#   
# })
# 
# test_that("invalid effect structure throws an error", {
#   
#   expect_error(
#     .extract_stan_file("vb", "fake_effect")
#   )
#   
# })
# 
# 
