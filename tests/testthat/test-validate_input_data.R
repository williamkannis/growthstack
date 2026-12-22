# ==============================================================================
# .validate_input_data tests
# ==============================================================================


# Test data  ===================================================================
library(testthat)
library(dplyr)

make_prep_validation_data <- function() {
  expand.grid(
    site = c("Site_1", "Site_2", "Site_3"),
    year = c(2020, 2021),
    fish = seq_len(3),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  ) %>% 
    mutate(
      age = as.numeric(fish),
      length = 40 + fish * 5 +
        match(site, c("Site_1", "Site_2", "Site_3")) * 2 +
        (year - 2020) * 3,
      habitat = case_when(
        site == "Site_1" ~ "Marsh",
        site == "Site_2" ~ "Slough",
        TRUE ~ "Canal"
      ),
      depth = as.numeric(match(site, c("Site_1", "Site_2", "Site_3")) * 10),
      temperature = as.numeric(
        20 + (year - 2020) * 2 +
          match(site, c("Site_1", "Site_2", "Site_3"))
      )
    ) %>% 
    select(-fish)
}

prep_validation_data <- make_prep_validation_data()

# These defaults match the argument order of .validate_prep_stan_data().
# Species is deliberately absent: the function no longer filters by species.
common_args <- list(
  age.df = prep_validation_data,
  inst.growth.pred = FALSE,
  inst.growth.length = NULL,
  sample.groups = c("site", "year"),
  fixed.effect = "random",
  category = NULL,
  predictors = NULL,
  scale = TRUE,
  linear.predictions = FALSE,
  pred.len = 100L
)

validate_prep <- function(...) {
  dots <- list(...)
  args <- common_args
  args[names(dots)] <- dots
  do.call(.validate_input_data, args)
}


# General validation  ==========================================================

test_that("age.df must be a non-empty data frame", {
  expect_error(validate_prep(age.df = NULL), "data.frame")
  expect_error(validate_prep(age.df = list(age = 1, length = 2)), "data.frame")
  expect_error(validate_prep(age.df = prep_validation_data[0, ]), "zero rows")
})

test_that("age.df must contain age, length, and sample-group columns", {
  expect_error(
    validate_prep(age.df = select(prep_validation_data, -age)),
    "age"
  )
  
  expect_error(
    validate_prep(age.df = dplyr::select(prep_validation_data, -length)),
    "length"
  )
  
  expect_error(
    validate_prep(sample.groups = "not_a_column"),
    "not_a_column"
  )
})

test_that("sample.groups must be a non-empty character vector without duplicates", {
  expect_error(validate_prep(sample.groups = NULL), "sample.groups")
  expect_error(validate_prep(sample.groups = character()), "sample.groups")
  expect_error(validate_prep(sample.groups = NA_character_), "sample.groups")
  expect_error(
    validate_prep(sample.groups = c("site", "site")),
    "duplicate"
  )
})

test_that("age and length must be numeric, finite, and biologically valid", {
  bad <- prep_validation_data
  bad$age <- as.character(bad$age)
  expect_error(validate_prep(age.df = bad), "age.*numeric")
  
  bad <- prep_validation_data
  bad$length <- as.character(bad$length)
  expect_error(validate_prep(age.df = bad), "length.*numeric")
  
  bad <- prep_validation_data
  bad$age[1] <- NA_real_
  expect_error(validate_prep(age.df = bad), "age")
  
  bad <- prep_validation_data
  bad$length[1] <- Inf
  expect_error(validate_prep(age.df = bad), "length")
  
  bad <- prep_validation_data
  bad$age[1] <- -1
  expect_error(validate_prep(age.df = bad), "negative")
  
  bad <- prep_validation_data
  bad$length[1] <- 0
  expect_error(validate_prep(age.df = bad), "positive")
})

test_that("age and length must each contain variation", {
  bad <- prep_validation_data
  bad$age <- 2
  expect_error(validate_prep(age.df = bad), "age.*variation")
  
  bad <- prep_validation_data
  bad$length <- 50
  expect_error(validate_prep(age.df = bad), "length.*variation")
})

test_that("sample-group columns cannot contain missing values", {
  bad <- prep_validation_data
  bad$site[1] <- NA_character_
  expect_error(validate_prep(age.df = bad), "site")
})


# Logical and prediction arguments  ============================================

test_that("logical arguments must be single non-missing logical values", {
  for (arg in c("inst.growth.pred", "scale", "linear.predictions")) {
    expect_error(
      do.call(validate_prep, setNames(list("yes"), arg))
    )
    expect_error(
      do.call(validate_prep, setNames(list(c(TRUE, FALSE)), arg))
    )
    expect_error(
      do.call(validate_prep, setNames(list(NA), arg))
    )
  }
})

test_that("pred.len must be a positive integer", {
  invalid <- list(0, -1, 2.5, "100", NA_real_, Inf, c(10, 20))
  
  for (x in invalid) {
    expect_error(validate_prep(pred.len = x), "pred.len")
  }
  
  expect_silent(validate_prep(pred.len = 100L))
})


# Instantaneous growth arguments  ==============================================

test_that("instantaneous growth prediction requires a valid length", {
  expect_error(
    validate_prep(inst.growth.pred = TRUE, inst.growth.length = NULL),
    "inst.growth.length"
  )
  
  for (x in list(-1, 0, Inf, NA_real_, "50", c(40, 50))) {
    expect_error(
      validate_prep(inst.growth.pred = TRUE, inst.growth.length = x),
      "inst.growth.length"
    )
  }
  
  expect_silent(
    validate_prep(inst.growth.pred = TRUE, inst.growth.length = 50)
  )
})

test_that("instantaneous growth length is ignored when prediction is disabled", {
  
  expect_warning(
    validate_prep(
      fixed.effect = "random",
      inst.growth.pred = FALSE,
      inst.growth.length = 50
    ),
    "inst.growth.length will ignored if inst.growth.pred is FALSE"
  )
})




# Fixed-effect specification  ==================================================

test_that("fixed.effect accepts only one supported model structure", {
  expect_error(validate_prep(fixed.effect = "unsupported"))
  expect_error(validate_prep(fixed.effect = character()))
  expect_error(
    validate_prep(fixed.effect = c("random", "continuous")),
    "only one value"
  )
  
  expect_silent(validate_prep(fixed.effect = "random"))
})

test_that("random effects reject category, predictors, and linear predictions", {
  expect_error(
    validate_prep(category = "habitat"),
    "category"
  )
  
  expect_error(
    validate_prep(predictors = "depth"),
    "predictors"
  )
  
  expect_error(
    validate_prep(linear.predictions = TRUE),
    "linear.predictions"
  )
})


# Categorical effects  =========================================================

test_that("categorical effects require one valid category column", {
  expect_error(
    validate_prep(fixed.effect = "categorical"),
    "category"
  )
  
  expect_error(
    validate_prep(
      fixed.effect = "categorical",
      category = c("habitat", "site")
    ),
    "category"
  )
  
  expect_error(
    validate_prep(
      fixed.effect = "categorical",
      category = NA_character_
    ),
    "category"
  )
  
  expect_error(
    validate_prep(
      fixed.effect = "categorical",
      category = "not_a_column"
    ),
    "not_a_column"
  )
})

test_that("categorical effects reject continuous predictors and linear predictions", {
  expect_error(
    validate_prep(
      fixed.effect = "categorical",
      category = "habitat",
      predictors = "depth"
    ),
    "predictors"
  )
  
  expect_error(
    validate_prep(
      fixed.effect = "categorical",
      category = "habitat",
      linear.predictions = TRUE
    ),
    "linear.predictions"
  )
})

test_that("categorical variable must be non-missing and have at least two levels", {
  bad <- prep_validation_data
  bad$habitat[1] <- NA_character_
  
  expect_error(
    validate_prep(
      age.df = bad,
      fixed.effect = "categorical",
      category = "habitat"
    ),
    "habitat"
  )
  
  bad <- prep_validation_data
  bad$habitat <- "Marsh"
  
  expect_error(
    validate_prep(
      age.df = bad,
      fixed.effect = "categorical",
      category = "habitat"
    ),
    "two levels"
  )
})


# Continuous effects  ==========================================================

test_that("continuous effects require one or more predictor names", {
  expect_error(
    validate_prep(fixed.effect = "continuous"),
    "predictors"
  )
  
  expect_error(
    validate_prep(
      fixed.effect = "continuous",
      predictors = character()
    ),
    "predictors"
  )
  
  expect_error(
    validate_prep(
      fixed.effect = "continuous",
      predictors = NA_character_
    ),
    "predictors"
  )
  
  expect_error(
    validate_prep(
      fixed.effect = "continuous",
      predictors = c("depth", "depth")
    ),
    "duplicate"
  )
})

test_that("continuous effects reject category and unknown predictor columns", {
  expect_error(
    validate_prep(
      fixed.effect = "continuous",
      predictors = "depth",
      category = "habitat"
    ),
    "category"
  )
  
  expect_error(
    validate_prep(
      fixed.effect = "continuous",
      predictors = "not_a_column"
    ),
    "not_a_column"
  )
})

test_that("continuous predictors must be numeric and finite", {
  bad <- prep_validation_data
  bad$depth <- as.character(bad$depth)
  
  expect_error(
    validate_prep(
      age.df = bad,
      fixed.effect = "continuous",
      predictors = "depth"
    ),
    "depth.*numeric"
  )
  
  bad <- prep_validation_data
  bad$depth[1] <- NA_real_
  
  expect_error(
    validate_prep(
      age.df = bad,
      fixed.effect = "continuous",
      predictors = "depth"
    ),
    "depth"
  )
  
  bad <- prep_validation_data
  bad$depth[1] <- Inf
  
  expect_error(
    validate_prep(
      age.df = bad,
      fixed.effect = "continuous",
      predictors = "depth"
    ),
    "depth"
  )
})

test_that("continuous predictors must vary", {
  bad <- prep_validation_data
  bad$depth <- 10
  
  expect_error(
    validate_prep(
      age.df = bad,
      fixed.effect = "continuous",
      predictors = "depth"
    ),
    "two distinct values"
  )
})

test_that("categorical and continuous predictors must be constant within sample groups", {
  bad <- prep_validation_data
  bad$depth[1] <- 999
  
  expect_error(
    validate_prep(
      age.df = bad,
      fixed.effect = "continuous",
      predictors = "depth"
    ),
    "constant within each sampling group"
  )
  
  bad <- prep_validation_data
  bad$habitat[1] <- "Other"
  
  expect_error(
    validate_prep(
      age.df = bad,
      fixed.effect = "categorical",
      category = "habitat"
    ),
    "constant within each sampling group"
  )
})


# Valid combinations  ==========================================================

test_that("valid random, categorical, and continuous specifications pass", {
  expect_silent(validate_prep(fixed.effect = "random"))
  
  expect_silent(
    validate_prep(
      fixed.effect = "categorical",
      category = "habitat"
    )
  )
  
  expect_silent(
    validate_prep(
      fixed.effect = "continuous",
      predictors = "depth"
    )
  )
  
  expect_silent(
    validate_prep(
      fixed.effect = "continuous",
      predictors = c("depth", "temperature")
    )
  )
})
