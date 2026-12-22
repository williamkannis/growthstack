# ==============================================================================
# .prep_stan_data tests
# ==============================================================================


# Helper functions  ============================================================
make_age_data <- function() {
  
  expand.grid(
    site = c("Site_1", "Site_2", "Site_3"),
    year = c(2020, 2021),
    fish = 1:3,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  ) %>%
    dplyr::mutate(
      length = 40 + fish * 5 + site_index(site) * 2 +
        (year - 2020) * 3,
      age = fish,
      habitat = case_when(
        site == "Site_1" ~ "Marsh",
        site == "Site_2" ~ "Slough",
        TRUE ~ "Canal"
      ),
      depth = case_when(
        site == "Site_1" ~ 10,
        site == "Site_2" ~ 20,
        TRUE ~ 30
      ),
      temperature = 20 + (year - 2020) * 2 +
        site_index(site)
    ) %>%
    dplyr::select(-fish)
}

site_index <- function(x) {
  match(x, c("Site_1", "Site_2", "Site_3"))
}

age.df <- make_age_data()

# Common arguments
common_args <- list(
  age.df = age.df,
  sample.groups = c("site", "year")
)


# Helper to call the function
prep <- function(...) {
  dots <- list(...)
  args <- common_args
  args[names(dots)] <- dots
  do.call(.prep_stan_data,args)
}


# Random effects  ==============================================================

test_that("random-effects model returns correctly structured data", {
  
  out <- prep(fixed.effect = "random")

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
  expect_equal(out$N, 18L)
  expect_equal(out$N_SITES, 6L)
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

test_that("sample event IDs correctly represent sampling groups", {
  
  out <- prep(fixed.effect = "random")
  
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
        expect_df$site,
        expect_df$year,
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


# Categorical effects  =========================================================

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
    "cat", "cat_id"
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
  
  out <- prep(
    age.df = age_factor,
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
  
  out <- prep(
    age.df = age_factor,
    fixed.effect = "categorical",
    category = "habitat"
    )

  expect_equal(out$K, 3L)
  expect_true(all(out$CAT >= 1L))
  expect_true(all(out$CAT <= out$K+1))
  expect_equal(sort(unique(out$CAT)), 1:out$K+1)
})


# Continuous effects  ==========================================================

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


# Predictions  =================================================================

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


# Inst. growth at length  ======================================================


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

