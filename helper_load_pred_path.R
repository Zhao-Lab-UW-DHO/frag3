library(tidyverse)
library(tidymodels)
library(glmnet)
library(doSNOW)
library(themis)

options(scipen=999)

nfold <- 10
nthread <- 10

###############################################################
####################### Model Functions #######################
###############################################################

trainmodel <- function(
    x,
    y,
    seed2use = 1,
    tunenfold = nfold,
    tunenthreads = nthread,
    wt = FALSE,
    sample_weights = NULL,
    patient_id = NULL,
    #alpha_grid = c(0.1, 0.25, 0.5, 0.75, 0.9)
    alpha_grid = 0,
    nlambda = 30
) {
  
  x <- as.matrix(x)
  y <- as.matrix(y)
  
  storage.mode(x) <- "double"
  storage.mode(y) <- "double"
  
  stopifnot(
    nrow(x) == nrow(y),
    ncol(y) == 1,
    !anyNA(x),
    !anyNA(y),
    all(is.finite(x)),
    all(is.finite(y)),
    sd(y[, 1]) > 0
  )
  
  # Optional sample weighting
  if (wt) {
    if (is.null(sample_weights)) {
      stop("Provide sample_weights when wt = TRUE")
    }
    
    stopifnot(length(sample_weights) == nrow(x))
    
    sample_weights <- as.numeric(sample_weights)
    sample_weights <- sample_weights / mean(sample_weights)
    
  } else {
    sample_weights <- NULL
  }
  
  # Create CV folds
  set.seed(seed2use)
  
  if (!is.null(patient_id)) {
    
    stopifnot(length(patient_id) == nrow(x))
    
    patients <- unique(patient_id)
    
    if (length(patients) < tunenfold) {
      stop("Fewer patients than CV folds")
    }
    
    patient_folds <- sample(
      rep(seq_len(tunenfold), length.out = length(patients))
    )
    
    foldid <- patient_folds[match(patient_id, patients)]
    
  } else {
    
    foldid <- sample(
      rep(seq_len(tunenfold), length.out = nrow(x))
    )
    
  }
  
  # Parallel workers
  cl <- parallel::makeCluster(tunenthreads)
  doSNOW::registerDoSNOW(cl)
  
  on.exit({
    parallel::stopCluster(cl)
    foreach::registerDoSEQ()
  }, add = TRUE)
  
  # Tune alpha and lambda
  cv_fits <- lapply(alpha_grid, function(a) {
    
    glmnet::cv.glmnet(
      x = x,
      y = as.numeric(y[, 1]),
      family = "gaussian",
      alpha = a,
      foldid = foldid,
      weights = sample_weights,
      type.measure = "mse",
      standardize = TRUE,
      nlambda = nlambda,
      parallel = TRUE,
      keep = TRUE
    )
    
  })
  
  # Summarize tuning results
  tuning_results <- tibble(
    alpha = alpha_grid,
    lambda = purrr::map_dbl(cv_fits, "lambda.min"),
    cv_mse = purrr::map_dbl(
      cv_fits,
      ~ min(.x$cvm, na.rm = TRUE)
    )
  )
  
  best_idx <- which.min(tuning_results$cv_mse)
  
  return(list(
    final_fit = cv_fits[[best_idx]],
    best_params = tuning_results[best_idx, ],
    tuning_results = tuning_results,
    gene_names = colnames(y),
    feature_names = colnames(x),
    foldid = foldid
  ))
}


predictmodel <- function(
    modelfit,
    x,
    y = NULL,
    sample_names = NULL,
    lambda = "lambda.min",
    pathway = colnames(y)[1]
) {
  
  x <- as.matrix(x)
  
  if (is.null(sample_names)) {
    sample_names <- as.character(seq_len(nrow(x)))
  }
  
  pred <- tibble(
    sample_name = sample_names,
    gene = pathway,
    pred = as.numeric(
      predict(
        modelfit,
        newx = x,
        s = lambda
      )
    )
  )
  
  if (!is.null(y)) {
    pred <- pred %>%
      mutate(actual = as.numeric(y))
  }
  
  return(pred)
  
}
