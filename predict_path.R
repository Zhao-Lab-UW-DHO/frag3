library(tidyverse)
library(tidymodels)
library(glmnet)
library(doSNOW)
library(themis)

# Uses RMSE as optimizing parameter
source("helper_load_pred_path.R")

# Rscript [script.R] [gene] [metric] [feature]

args <- commandArgs(trailingOnly = TRUE)

# gene_to_predict <- args[1]
feature_to_use <- args[1]
regions <- args[2]
comm_panel <- args[3]
pathway <- args[4]

remove_zeros <- FALSE
only_high_purity_ctf <- FALSE
log_TPM <- FALSE
split_prop <- 0.5


# Commercial Panels
tempus_genes <- read_tsv("data/comm_panels/tempus_xF.tsv", col_types = cols()) %>% pull(gene)
f1_genes <- read_tsv("data/comm_panels/foundationOneCDx.tsv", col_types = cols()) %>% pull(gene)
guardant_genes <- read_tsv("data/comm_panels/guardant360CDx.tsv", col_types = cols()) %>% pull(gene)

genes2keep <- read_rds('data/genes2keep.rds')

comm_panel_genes <- switch(
  comm_panel,
  "UW" = genes2keep,
  "tempus" = tempus_genes,
  "f1" = f1_genes,
  "guardant" = guardant_genes
)

# Filter for genes in gene panels
genes2keep <- genes2keep[genes2keep %in% comm_panel_genes]


# Combined fragmentomcis RNAseq data
frag_rna_combined <- read_rds("data/frag_exons_rna_combined.rds")

# RNA-seq data
# rnaseq_tpm <- read_rds("/mnt/Scratch01/pR_frag_pipeline_troubleshoot/metadata/clean_aucell10_all_20260803.rds")
rnaseq_tpm <- read_rds("data/aucell.rds")

rnaseq_tpm <- rnaseq_tpm %>% 
  dplyr::select(Sample, all_of(pathway))

# RNA-seq data sample filtered
ctdna_rna_sample_matching <- frag_rna_combined %>% 
  dplyr::count(sample_name, sequencingID.rna) %>% 
  dplyr::select(-n)

rnaseq_tpm_filtered <- rnaseq_tpm %>% 
  filter(Sample %in% ctdna_rna_sample_matching$sequencingID.rna) %>% 
  left_join(ctdna_rna_sample_matching, by = c("Sample" = "sequencingID.rna")) %>% 
  relocate(sample_name) %>% 
  dplyr::select(-Sample)

# CTC purity data
purity_data <- read_rds("data/ctc_purity_categories.rds")

# ctdna fraction data
ctdna_fraction_bin <- read_tsv("data/sample_ctDNA_fractions.tsv") %>% 
  filter(call_mode == "paired") %>%
  arrange(Sample) %>% 
  dplyr::select(sample_name = Sample, ctDNA_fraction = ctDNA_Fraction) %>% 
  mutate(
    ctdna_bin = cut(
      ctDNA_fraction,
      breaks = c(0, 0.01, 0.1, 1),
      labels = c("0 - 0.01", "0.01 - 0.1", "0.1 - 1"),
      include.lowest = TRUE
    )
  )

# Sample metadata
sample_matching_info <- read_tsv("data/sample_matching_info.tsv") %>% 
  filter(has.rna %in% c("high_purity", "low_purity", "no_CTCs"))

sample_metadata <- sample_matching_info %>% 
  dplyr::select(sample_name = sequencingID.cf, patientID, tissue) %>% 
  mutate(tissue = ifelse(tissue == "multiple_prostate_gastric", "prostate", tissue))


if (regions == "TSS") {
  only_TSS <- TRUE
  only_exons <- FALSE
}

if (regions == "exons") {
  only_TSS <- FALSE
  only_exons <- TRUE
}

if (regions == "all") {
  only_TSS <- FALSE
  only_exons <- FALSE
}

# prefilter data for V2 and remove extra data
if (comm_panel == "UW") {
  frag_rna_combined_simple <- frag_rna_combined %>%
    filter(capture.library.cf == "V2") %>% 
    dplyr::select(sample_name, feature:exon, tpm:full_gene_depth, fragma) %>% 
    dplyr::select(-strand) %>% 
    filter(!is.na(tpm))
} else {
  frag_rna_combined_simple <- frag_rna_combined %>%
    filter(gene %in% genes2keep) %>% 
    filter(capture.library.cf == "V2") %>% 
    dplyr::select(sample_name, feature:exon, tpm:full_gene_depth, fragma) %>% 
    dplyr::select(-strand) %>% 
    filter(!is.na(tpm))
}


samples_to_exclude_no_TSS_signal <- frag_rna_combined_simple %>% 
  filter(exon == "TSS") %>% 
  filter(depth == 0) %>% 
  dplyr::count(sample_name) %>% 
  pull(sample_name)

samples_to_exclude_mismatch <- read_rds("data/samples_to_remove_gl_mismatch_n1_20261210.rds") 
#  pull(cfdna_sample)

frag_rna_combined_simple <- frag_rna_combined_simple %>% 
  filter(!(sample_name %in% samples_to_exclude_no_TSS_signal)) %>%
  filter(!(sample_name %in% samples_to_exclude_mismatch))

if (only_TSS & only_exons) {
  stop("Error: cannot set both only_TSS and only_exons to TRUE")
}

if (only_TSS) {
  frag_rna_combined_simple <- frag_rna_combined_simple %>% 
    filter(exon == "TSS")
}


# Recreate TPM Expression Matrix
expression_data <- rnaseq_tpm_filtered %>%
  filter(sample_name %in% frag_rna_combined_simple$sample_name) %>% 
  arrange(sample_name)

if (remove_zeros) {
  expression_data <- expression_data %>% 
    filter(tpm > 0) %>% 
    arrange(sample_name)
  
  frag_rna_combined_simple <- frag_rna_combined_simple %>%
    filter(sample_name %in% expression_data$sample_name) %>% 
    arrange(sample_name)
}

# need to come after expression data is extracted
if (only_exons) {
  frag_rna_combined_simple <- frag_rna_combined_simple %>% 
    filter(exon != "TSS")
}

if (log_TPM) {
  expression_data <- expression_data %>%
    mutate(across(-sample_name, ~ log10(.x + 1)))
}

expression_data <- expression_data %>%
  filter(is.finite(.data[[pathway]]))

samples_for_ml <- frag_rna_combined_simple %>% 
  dplyr::count(sample_name) %>% 
  pull(sample_name)

samples_for_ml_with_purity <- purity_data %>% 
  filter(sample_name %in% samples_for_ml) %>% 
  left_join(sample_metadata, by = c("sample_name")) %>% 
  left_join(ctdna_fraction_bin, by = c("sample_name")) %>% 
  mutate(combo_group = interaction(ctc_purity, tissue))

if (only_high_purity_ctf) {
  samples_for_ml_with_purity <- samples_for_ml_with_purity %>% 
    filter(ctDNA_fraction >= 0.1) %>% 
    filter(ctc_purity == "high_purity")
}

# Filter for samples with AUCell data
samples_for_ml_with_purity <- samples_for_ml_with_purity %>% 
  filter(sample_name %in% expression_data$sample_name)

# perform training/testing split
set.seed(11)
data_split_xp <- group_initial_split(data = samples_for_ml_with_purity, 
                                     group = patientID,
                                     prop = split_prop)
training_xp_samples <- training(data_split_xp) %>% pull(sample_name)
validation_xp_samples <- testing(data_split_xp) %>% pull(sample_name)

stopifnot(length(intersect(training_xp_samples, validation_xp_samples)) == 0)

###############################################################
#################### Prepare Matrices #########################
###############################################################

# Build fragmentomics feature matrix
if (feature_to_use != "allfeatures") {
  
  feature_data <- frag_rna_combined_simple %>%
    pivot_longer(
      cols = c(depth:fragma),
      names_to = "metric",
      values_to = "value"
    ) %>%
    filter(metric == feature_to_use) %>%
    dplyr::select(sample_name, feature, value) %>%
    pivot_wider(
      names_from = feature,
      values_from = value
    )
  
} else {
  
  feature_data <- frag_rna_combined_simple %>%
    pivot_longer(
      cols = c(depth:fragma),
      names_to = "metric",
      values_to = "value"
    ) %>%
    filter(metric != "full_gene_depth") %>%
    mutate(feature = str_c(feature, metric, sep = "_")) %>%
    dplyr::select(sample_name, feature, value) %>%
    pivot_wider(
      names_from = feature,
      values_from = value
    )
  
}

# Keep only samples with expression and feature data
ml_data <- feature_data %>%
  inner_join(expression_data, by = "sample_name")

# Record predictor and outcome column names
feature_cols <- setdiff(names(feature_data), "sample_name")
gene_cols <- setdiff(names(expression_data), "sample_name")

# Split by previously assigned samples
training_data <- ml_data %>%
  filter(sample_name %in% training_xp_samples) %>%
  arrange(sample_name)

validation_data <- ml_data %>%
  filter(sample_name %in% validation_xp_samples) %>%
  arrange(sample_name)

# Remove predictors that are missing or constant
# in the training data
feature_cols <- feature_cols[
  vapply(training_data[feature_cols], function(x) {
    all(is.finite(x)) && length(unique(x)) > 1
  }, logical(1))
]

# Remove predictors that are missing in validation
# (alternatively, impute using training-derived values)
feature_cols <- feature_cols[
  vapply(validation_data[feature_cols], function(x) {
    all(is.finite(x))
  }, logical(1))
]

stopifnot(length(feature_cols) > 0)
stopifnot(length(gene_cols) == 1)

# Construct X matrices: samples x fragmentomics features
x_train <- training_data %>%
  dplyr::select(all_of(feature_cols)) %>%
  as.matrix()

x_validation <- validation_data %>%
  dplyr::select(all_of(feature_cols)) %>%
  as.matrix()

# Construct Y matrices: samples x genes
y_train <- training_data %>%
  dplyr::select(all_of(gene_cols)) %>%
  as.matrix()

y_validation <- validation_data %>%
  dplyr::select(all_of(gene_cols)) %>%
  as.matrix()

# Verify matrix alignment
stopifnot(
  nrow(x_train) == nrow(y_train),
  nrow(x_validation) == nrow(y_validation),
  identical(colnames(x_train), colnames(x_validation)),
  identical(colnames(y_train), colnames(y_validation)),
  !anyNA(y_train),
  !anyNA(y_validation)
)

print(str_c("Training samples: ", nrow(x_train)))
print(str_c("Validation samples: ", nrow(x_validation)))
print(str_c("Fragmentomics features: ", ncol(x_train)))
print(str_c("Genes to predict: ", ncol(y_train)))


###############################################################
####################### Train Model ###########################
###############################################################

nthread <- 10
nfold <- 10

# Match patient IDs to the training matrix
train_patient_id <- samples_for_ml_with_purity %>%
  dplyr::select(sample_name, patientID) %>%
  distinct() %>%
  right_join(
    training_data %>% dplyr::select(sample_name),
    by = "sample_name"
  ) %>%
  arrange(match(sample_name, training_data$sample_name)) %>%
  pull(patientID)

stopifnot(
  length(train_patient_id) == nrow(x_train),
  !anyNA(train_patient_id)
)

print(str_c(Sys.time(), " Training model for ", pathway))

model_fit <- trainmodel(
  x = x_train,
  y = y_train,
  seed2use = 1,
  tunenfold = nfold,
  tunenthreads = nthread,
  wt = FALSE,
  patient_id = train_patient_id,
  #alpha_grid = c(0.1, 0.25, 0.5, 0.75, 0.9)
  alpha_grid = 0
)

print(model_fit$best_params)


print(str_c(Sys.time(), " Predicting Data for ", comm_panel, " ", feature_to_use, " ", regions))

cv_fit <- model_fit$final_fit

lambda_idx <- which.min(
  abs(cv_fit$lambda - cv_fit$lambda.min)
)

preds_training <- tibble(
  sample_name = training_data$sample_name,
  gene = pathway,
  metric = feature_to_use,
  features = regions,
  panel = comm_panel,
  actual = as.numeric(y_train),
  pred = cv_fit$fit.preval[, lambda_idx]
)

preds_validation <- predictmodel(
  modelfit = model_fit$final_fit,
  x = x_validation,
  y = y_validation,
  sample_names = validation_data$sample_name,
  pathway = pathway
) %>%
  mutate(
    metric = feature_to_use,
    features = regions,
    panel = comm_panel
  ) %>%
  relocate(
    sample_name, gene, metric, features, panel, actual, pred
  )

out_prefix <- str_c("output/", feature_to_use, "_", regions, "_", comm_panel, "_", pathway)

saveRDS(model_fit$final_fit, str_c(out_prefix, "_glmnet_mgauss_final_model.rds"))
# saveRDS(best_params, str_c("output/", gene_to_predict, "_", feature_to_use, "_best_params.rds"))
saveRDS(preds_training, str_c(out_prefix, "_glmnet_mgauss_preds_training.rds"))
saveRDS(preds_validation, str_c(out_prefix, "_glmnet_mgauss_preds_validation.rds"))
