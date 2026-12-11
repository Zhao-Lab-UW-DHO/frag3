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
    ncol(y) >= 2,
    !anyNA(x),
    !anyNA(y),
    all(is.finite(x)),
    all(is.finite(y))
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
      y = y,
      family = "mgaussian",
      alpha = a,
      foldid = foldid,
      weights = sample_weights,
      type.measure = "mse",
      standardize = TRUE,
      standardize.response = TRUE,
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
    lambda = "lambda.min"
) {
  
  x <- as.matrix(x)
  
  # Predict all response genes
  pred_array <- predict(
    modelfit,
    newx = x,
    s = lambda
  )
  
  # Samples x genes
  pred_matrix <- pred_array[, , 1]
  
  pred <- as_tibble(pred_matrix) %>%
    mutate(
      sample_name = if (is.null(sample_names)) {
        as.character(seq_len(nrow(x)))
      } else {
        sample_names
      }
    ) %>%
    pivot_longer(
      cols = -sample_name,
      names_to = "gene",
      values_to = "pred"
    )
  
  # Include actual TPM values when provided
  if (!is.null(y)) {
    
    actual <- as_tibble(as.matrix(y)) %>%
      mutate(sample_name = pred$sample_name[!duplicated(pred$sample_name)]) %>%
      pivot_longer(
        cols = -sample_name,
        names_to = "gene",
        values_to = "actual"
      )
    
    pred <- pred %>%
      left_join(actual, by = c("sample_name", "gene"))
    
  }
  
  pred %>%
    relocate(sample_name, gene)
}
