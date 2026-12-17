# 05_classification.R
# Purpose: Develop molecular subgroup classification models (supervised machine learning)
# Classification Question: Can medulloblastoma molecular subgroups be classified 
# using gene expression profiles, 
# and which transcriptional features distinguish them?
# Input: cleaned_data.rds, data_splits.rds
# Output: Trained models, CV results and selected hyperparameters

# 1. Project setup

source("scripts/00_setup.R")

library(glmnet)
library(ggplot2)

# 2. Load training data

cleaned_data <- readRDS("checkpoints/cleaned_data.rds")
data_splits <- readRDS("checkpoints/data_splits.rds")

x_train <- cleaned_data$expression[
  data_splits$train_ids, , drop = FALSE
]

y_train <- cleaned_data$sample_metadata[
  data_splits$train_ids, "subgroup"
]

cv_folds <- data_splits$cv_folds[rownames(x_train)]

stopifnot(
  identical(rownames(x_train), names(cv_folds)),
  length(y_train) == nrow(x_train),
  !anyNA(y_train),
  !anyNA(cv_folds),
  setequal(cv_folds, 1:5),
  length(intersect(
    rownames(x_train), data_splits$test_ids
  )) == 0
)

# 3. Classification performance metrics

classification_metrics <- function(
    actual, predicted, class_levels = subgroup_levels) {
  
  cm <- table(
    actual = factor(actual, levels = class_levels),
    predicted = factor(predicted, levels = class_levels)
  )
  
  true_positive <- diag(cm)
  recall <- true_positive / rowSums(cm)
  
  f1 <- 2 * true_positive /
    (rowSums(cm) + colSums(cm))
  
  c(
    accuracy = sum(true_positive) / sum(cm),
    balanced_accuracy = mean(recall),
    macro_F1 = mean(f1)
  )
}

# 4. Majority-class baseline

baseline_predictions <- rep(NA_character_, nrow(x_train))

for (fold in 1:5) {
  
  fit_index <- which(cv_folds != fold)
  val_index <- which(cv_folds == fold)
  
  majority_class <- names(
    which.max(table(y_train[fit_index]))
  )
  
  baseline_predictions[val_index] <- majority_class
}

baseline_metrics <- classification_metrics(
  y_train,
  baseline_predictions
)

print(baseline_metrics)

# 5. Define model hyperparameters

alpha_values <- c(
  Ridge = 0,
  ElasticNet = 0.5,
  LASSO = 1
)

# Logarithmically spaced regularization strengths
lambda_grid <- 10^seq(2, -3, by = -0.2)

# Initialize result containers
tuning_results <- list()
best_settings <- list()
trained_models <- list()

cv_predictions <- data.frame(
  sample_id = rownames(x_train),
  subgroup = y_train,
  cv_fold = unname(cv_folds),
  Majority = baseline_predictions
)

# 6. Cross-validation and model training

for (model_name in names(alpha_values)) {
  
  message("Training ", model_name, " classifier.")
  
  alpha <- alpha_values[[model_name]]
  
  # Store validation predictions for every lambda
  predictions <- matrix(
    NA_character_,
    nrow = nrow(x_train),
    ncol = length(lambda_grid)
  )
  
  for (fold in 1:5) {
    
    fit_index <- which(cv_folds != fold)
    val_index <- which(cv_folds == fold)
    
    # Standardization is estimated from fitting samples only
    fit <- glmnet(
      x = x_train[fit_index, , drop = FALSE],
      y = y_train[fit_index],
      family = "multinomial",
      alpha = alpha,
      lambda = lambda_grid,
      standardize = TRUE
    )
    
    # Confirm that the complete lambda grid was fitted
    stopifnot(
      isTRUE(all.equal(fit$lambda, lambda_grid))
    )
    
    predictions[val_index, ] <- predict(
      fit,
      newx = x_train[val_index, , drop = FALSE],
      type = "class"
    )
  }
  
  stopifnot(
    !anyNA(predictions),
    all(predictions %in% subgroup_levels)
  )
  
  # Evaluate pooled out-of-fold predictions
  scores <- t(vapply(
    seq_along(lambda_grid),
    function(j) {
      classification_metrics(
        y_train,
        predictions[, j]
      )
    },
    numeric(3)
  ))
  
  model_results <- data.frame(
    model = model_name,
    alpha = alpha,
    lambda = lambda_grid,
    scores
  )
  
  tuning_results[[model_name]] <- model_results
  
  # Select lambda using macro F1-score
  best_index <- which.max(model_results$macro_F1)
  
  best_lambda <- lambda_grid[best_index]
  
  best_settings[[model_name]] <- model_results[
    best_index, , drop = FALSE
  ]
  
  cv_predictions[[model_name]] <- predictions[, best_index]
  
  # Check whether the optimum is at a grid boundary
  if (best_index %in% c(1, length(lambda_grid))) {
    warning(model_name, ": optimal lambda is at a grid boundary.")
  }
  
  # Refit using all training samples
  final_fit <- glmnet(
    x = x_train,
    y = y_train,
    family = "multinomial",
    alpha = alpha,
    lambda = lambda_grid,
    standardize = TRUE
  )
  
  stopifnot(
    isTRUE(all.equal(final_fit$lambda, lambda_grid))
  )
  
  trained_models[[model_name]] <- list(
    fit = final_fit,
    alpha = alpha,
    lambda = best_lambda
  )
}

# 7. Compare cross-validation performance
# Accuracy: overall percentage of correct predictions across all samples
# Balanced accuracy: average of recall (sensitivity) calculated separately for each class
# but ignores precision (false positives)
# Macro_F1: Average of the F1 score (harmonic mean of precision and recall) 
# calculated separately for each class.

tuning_summary <- do.call(rbind, tuning_results)

baseline_summary <- data.frame(
  model = "Majority",
  alpha = NA_real_,
  lambda = NA_real_,
  accuracy = unname(baseline_metrics["accuracy"]),
  balanced_accuracy = unname(
    baseline_metrics["balanced_accuracy"]
  ),
  macro_F1 = unname(baseline_metrics["macro_F1"])
)

model_summary <- rbind(
  baseline_summary,
  do.call(rbind, best_settings)
)

rownames(model_summary) <- NULL

model_summary <- model_summary[
  order(model_summary$macro_F1, decreasing = TRUE),
]

print(model_summary)

# 8. Count selected expression features

# A feature is retained if its coefficient is non-zero
# for at least one molecular subgroup.
selected_feature_counts <- data.frame(
  model = names(trained_models),
  n_features = vapply(
    trained_models,
    function(model) {
      
      coefficients <- coef(
        model$fit,
        s = model$lambda
      )
      
      active_features <- Reduce(
        "|",
        lapply(coefficients, function(x) {
          as.vector(x[-1, 1]) != 0
        })
      )
      
      sum(active_features)
    },
    integer(1)
  )
)

print(selected_feature_counts)

# 9. Save classification results

write.csv(
  tuning_summary,
  "results/tables/classification_tuning.csv",
  row.names = FALSE
)

write.csv(
  model_summary,
  "results/tables/classification_cv_summary.csv",
  row.names = FALSE
)

write.csv(
  cv_predictions,
  "results/tables/classification_cv_predictions.csv",
  row.names = FALSE
)

write.csv(
  selected_feature_counts,
  "results/tables/classification_feature_counts.csv",
  row.names = FALSE
)

# 10. Save trained classification models

classification_models <- list(
  models = trained_models,
  feature_ids = colnames(x_train),
  subgroup_levels = subgroup_levels,
  majority_class = names(which.max(table(y_train))),
  cv_summary = model_summary
)

saveRDS(
  classification_models,
  "results/models/classification_models.rds"
)

##########################################################

# 11. Create scan-date-grouped cross-validation folds

scan_metadata <- readRDS("checkpoints/scan_metadata.rds")

scan_metadata <- scan_metadata[
  match(rownames(x_train), scan_metadata$sample_id),
]

stopifnot(
  identical(rownames(x_train), scan_metadata$sample_id),
  !anyNA(scan_metadata$scan_date)
)

scan_batch <- factor(scan_metadata$scan_date)

group_counts <- table(scan_batch, y_train)

target_counts <- matrix(
  colSums(group_counts) / 5,
  nrow = 5,
  ncol = ncol(group_counts),
  byrow = TRUE
)

# Balance subgroup representation without splitting scan dates
set.seed(random_seed)

best_score <- Inf

for (i in 1:1000) {
  
  assignment <- sample(
    rep(1:5, length.out = nrow(group_counts))
  )
  
  fold_counts <- rowsum(group_counts, assignment)
  
  score <- sum(
    (fold_counts - target_counts)^2 / target_counts
  )
  
  if (all(fold_counts > 0) && score < best_score) {
    best_score <- score
    best_assignment <- assignment
  }
}

stopifnot(is.finite(best_score))

grouped_folds <- best_assignment[as.integer(scan_batch)]
names(grouped_folds) <- rownames(x_train)

stopifnot(
  all(rowSums(table(scan_batch, grouped_folds) > 0) == 1),
  all(table(grouped_folds, y_train) > 0)
)

print(table(grouped_folds, y_train))

# 12. LASSO scan-date-grouped cross-validation

grouped_predictions <- matrix(
  NA_character_,
  nrow = nrow(x_train),
  ncol = length(lambda_grid)
)

for (fold in 1:5) {
  
  fit_index <- which(grouped_folds != fold)
  val_index <- which(grouped_folds == fold)
  
  fit <- glmnet(
    x = x_train[fit_index, , drop = FALSE],
    y = y_train[fit_index],
    family = "multinomial",
    alpha = 1,
    lambda = lambda_grid,
    standardize = TRUE
  )
  
  stopifnot(
    isTRUE(all.equal(fit$lambda, lambda_grid))
  )
  
  grouped_predictions[val_index, ] <- predict(
    fit,
    newx = x_train[val_index, , drop = FALSE],
    type = "class"
  )
}

stopifnot(
  !anyNA(grouped_predictions),
  all(grouped_predictions %in% subgroup_levels)
)

grouped_scores <- t(vapply(
  seq_along(lambda_grid),
  function(j) {
    classification_metrics(
      y_train,
      grouped_predictions[, j]
    )
  },
  numeric(3)
))

grouped_results <- data.frame(
  lambda = lambda_grid,
  grouped_scores
)

best_grouped_index <- which.max(grouped_results$macro_F1)

best_grouped <- grouped_results[
  best_grouped_index, , drop = FALSE
]

if (best_grouped_index %in% c(1, length(lambda_grid))) {
  warning("Optimal grouped CV lambda is at a grid boundary.")
}

# 13. Compare cross-validation strategies

cv_comparison <- rbind(
  data.frame(
    method = "Stratified CV",
    best_settings[["LASSO"]][, c(
      "lambda", "accuracy",
      "balanced_accuracy", "macro_F1"
    )]
  ),
  data.frame(
    method = "Scan-date-grouped CV",
    best_grouped
  )
)

rownames(cv_comparison) <- NULL

print(cv_comparison)

# 14. Save sensitivity analysis results

grouped_cv_assignments <- data.frame(
  sample_id = rownames(x_train),
  subgroup = y_train,
  scan_date = scan_metadata$scan_date,
  cv_fold = unname(grouped_folds),
  predicted = grouped_predictions[, best_grouped_index]
)

write.csv(
  grouped_cv_assignments,
  "results/tables/grouped_cv_predictions.csv",
  row.names = FALSE
)

write.csv(
  grouped_results,
  "results/tables/grouped_cv_tuning.csv",
  row.names = FALSE
)

write.csv(
  cv_comparison,
  "results/tables/classification_cv_comparison.csv",
  row.names = FALSE
)

saveRDS(
  grouped_folds,
  "checkpoints/grouped_cv_folds.rds"
)

# 15. Save cross-validation confusion matrices

for (model_name in c("Majority", "Ridge", "ElasticNet", "LASSO")) {
  
  cm <- table(
    Actual = factor(y_train, levels = subgroup_levels),
    Predicted = factor(
      cv_predictions[[model_name]],
      levels = subgroup_levels
    )
  )
  
  write.csv(
    as.matrix(cm),
    file.path(
      "results/tables",
      paste0("cv_confusion_matrix_", model_name, ".csv")
    )
  )
}


# 16. LASSO feature selection stability
# Fit the model 50 times (5 folds | 10 repeats each)
# Times selected	| Selection frequency |	Interpretation
#         50/50	         100%	             Completely consistent
#         45/50	          90%	             Very consistent

lasso_lambda <- trained_models[["LASSO"]]$lambda

n_repeats <- 10
n_folds <- 5
n_fits <- n_repeats * n_folds

# Identify features with non-zero coefficients in any subgroup
get_selected_features <- function(model, lambda) {
  
  coefficients <- coef(model, s = lambda)
  
  active <- Reduce(
    "|",
    lapply(coefficients, function(x) {
      as.vector(x[-1, 1]) != 0
    })
  )
  
  rownames(coefficients[[1]])[-1][active]
}

# Generate repeated stratified fold assignments
fold_assignments <- matrix(
  NA_integer_,
  nrow = nrow(x_train),
  ncol = n_repeats,
  dimnames = list(
    rownames(x_train),
    paste0("repeat_", seq_len(n_repeats))
  )
)

# Retain the original CV folds for the first repetition
fold_assignments[, 1] <- cv_folds

# Use a different seed to avoid reproducing the original folds
set.seed(random_seed + 1L)

for (r in 2:n_repeats) {
  
  fold_assignments[, r] <- caret::createFolds(
    y_train,
    k = n_folds,
    list = FALSE
  )
}

# Verify that partitions are distinct regardless of fold numbering
canonical_folds <- apply(
  fold_assignments, 2,
  function(x) match(x, unique(x))
)

stopifnot(
  !anyNA(fold_assignments),
  anyDuplicated(t(canonical_folds)) == 0L
)

# Record feature selection across all model fits
feature_selection <- matrix(
  FALSE,
  nrow = ncol(x_train),
  ncol = n_fits,
  dimnames = list(
    colnames(x_train),
    paste0("fit_", seq_len(n_fits))
  )
)

# Retain the regularization path up to the optimized lambda
stability_lambda_grid <- lambda_grid[
  lambda_grid >= lasso_lambda
]

for (r in seq_len(n_repeats)) {
  
  # Verify that every fold contains all molecular subgroups
  stopifnot(
    all(table(
      factor(fold_assignments[, r], levels = seq_len(n_folds)),
      y_train
    ) > 0)
  )
  
  for (fold in seq_len(n_folds)) {
    
    fit_id <- (r - 1) * n_folds + fold
    
    message("Feature stability: fit ", fit_id, " of ", n_fits)
    
    fit_index <- which(fold_assignments[, r] != fold)
    
    stability_fit <- glmnet(
      x = x_train[fit_index, , drop = FALSE],
      y = y_train[fit_index],
      family = "multinomial",
      alpha = 1,
      lambda = stability_lambda_grid,
      standardize = TRUE
    )
    
    stopifnot(
      isTRUE(all.equal(
        stability_fit$lambda,
        stability_lambda_grid
      ))
    )
    
    selected_features <- get_selected_features(
      stability_fit,
      lasso_lambda
    )
    
    feature_selection[selected_features, fit_id] <- TRUE
  }
}

# Identify features selected by the full training model
full_model_features <- get_selected_features(
  trained_models[["LASSO"]]$fit,
  lasso_lambda
)

# Align gene annotations with expression features
gene_annotation <- cleaned_data$gene_annotation[
  match(
    rownames(feature_selection),
    cleaned_data$gene_annotation$probe_id
  ),
]

stopifnot(
  identical(
    gene_annotation$probe_id,
    rownames(feature_selection)
  )
)

# Calculate feature selection frequencies
feature_stability <- data.frame(
  gene_annotation,
  selection_count = rowSums(feature_selection),
  selection_frequency = rowMeans(feature_selection),
  selected_in_full_model =
    rownames(feature_selection) %in% full_model_features
)

# Retain features selected at least once or by the full model
feature_stability <- feature_stability[
  feature_stability$selection_count > 0 |
    feature_stability$selected_in_full_model,
]

# Rank features by selection frequency
feature_stability <- feature_stability[
  order(
    -feature_stability$selection_count,
    -feature_stability$selected_in_full_model
  ),
]

rownames(feature_stability) <- NULL

# Save feature stability results
write.csv(
  feature_stability,
  "results/tables/lasso_feature_stability.csv",
  row.names = FALSE
)

# Save repeated fold assignments for reproducibility
write.csv(
  data.frame(
    sample_id = rownames(x_train),
    fold_assignments
  ),
  "results/tables/stability_fold_assignments.csv",
  row.names = FALSE
)

# Save individual feature selection results
saveRDS(
  feature_selection,
  "checkpoints/lasso_feature_selection.rds"
)


# 17. Reduced gene panel investigation
# identify a point beyond which adding more
# genes provides little improvement in predictive performance

lasso_fit <- trained_models[["LASSO"]]$fit

lasso_panel_results <- tuning_results[["LASSO"]]

# Count selected features at each regularization strength
lasso_panel_results$n_features <- vapply(
  lasso_panel_results$lambda,
  function(lambda) {
    length(get_selected_features(lasso_fit, lambda))
  },
  integer(1)
)

# Save the relationship between panel size and CV performance
write.csv(
  lasso_panel_results,
  "results/tables/lasso_panel_performance.csv",
  row.names = FALSE
)

print(lasso_panel_results)

# Plot the relationship between feature count and performance
p_lasso_panel <- ggplot(
  lasso_panel_results,
  aes(x = n_features, y = 100 * macro_F1)
) +
  geom_line(colour = "#0077BB", linewidth = 0.8) +
  geom_point(colour = "#0077BB", size = 2) +
  geom_hline(
    yintercept = 100 * max(lasso_panel_results$macro_F1),
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_text(
    data = subset(
      lasso_panel_results,
      n_features %in% c(20, 48, 113)
    ),
    aes(label = n_features),
    vjust = -1.2,
    size = 3.5
  ) +
  scale_x_continuous(breaks = seq(0, 140, by = 20)) +
  scale_y_continuous(
    limits = c(0, 105),
    breaks = seq(0, 100, by = 25)
  ) +
  labs(
    title = "LASSO model sparsity and performance",
    x = "Number of selected features (full training fit)",
    y = "Cross-validated macro F1-score (%)"
  ) +
  theme_classic(base_size = 12)

print(p_lasso_panel)
# most of the predictive information can be
# captured using a relatively small subset (48) of expression features

# 18. Save candidate LASSO configurations

panel_sizes <- c(48, 113)

panel_settings <- lasso_panel_results[
  match(panel_sizes, lasso_panel_results$n_features),
]

stopifnot(
  identical(
    as.integer(panel_settings$n_features),
    as.integer(panel_sizes)
  )
)

panel_settings$model <- paste0(
  "LASSO_", panel_settings$n_features
)

panel_settings$role <- c(
  "Preferred parsimonious model",
  "Best CV performance"
)

write.csv(
  panel_settings,
  "results/tables/lasso_candidate_panels.csv",
  row.names = FALSE
)

classification_models$panel_settings <- panel_settings
classification_models$preferred_model <- "LASSO_48"

# 19. Group3 versus Group4 classification

binary_levels <- c("Group3", "Group4")

binary_index <- y_train %in% binary_levels

x_binary <- x_train[binary_index, , drop = FALSE]

y_binary <- factor(
  y_train[binary_index],
  levels = binary_levels
)

binary_folds <- cv_folds[binary_index]

stopifnot(
  all(table(binary_folds, y_binary) > 0)
)

# Generate out-of-fold predictions
binary_predictions <- matrix(
  NA_character_,
  nrow = nrow(x_binary),
  ncol = length(lambda_grid)
)

binary_baseline <- rep(NA_character_, nrow(x_binary))

for (fold in 1:5) {
  
  fit_index <- which(binary_folds != fold)
  val_index <- which(binary_folds == fold)
  
  binary_baseline[val_index] <- names(
    which.max(table(y_binary[fit_index]))
  )
  
  fit <- glmnet(
    x = x_binary[fit_index, , drop = FALSE],
    y = y_binary[fit_index],
    family = "binomial",
    alpha = 1,
    lambda = lambda_grid,
    standardize = TRUE
  )
  
  stopifnot(
    isTRUE(all.equal(fit$lambda, lambda_grid))
  )
  
  binary_predictions[val_index, ] <- predict(
    fit,
    newx = x_binary[val_index, , drop = FALSE],
    type = "class"
  )
}

stopifnot(
  !anyNA(binary_predictions),
  all(binary_predictions %in% binary_levels)
)

# Evaluate candidate regularization strengths
binary_scores <- t(vapply(
  seq_along(lambda_grid),
  function(j) {
    classification_metrics(
      y_binary,
      binary_predictions[, j],
      binary_levels
    )
  },
  numeric(3)
))

binary_results <- data.frame(
  lambda = lambda_grid,
  binary_scores
)

best_binary_index <- which.max(binary_results$macro_F1)

best_binary <- binary_results[
  best_binary_index, , drop = FALSE
]

binary_lambda <- best_binary$lambda

if (best_binary_index %in% c(1, length(lambda_grid))) {
  warning("Optimal binary lambda is at a grid boundary.")
}

# Refit on all Group3 and Group4 training samples
binary_fit <- glmnet(
  x = x_binary,
  y = y_binary,
  family = "binomial",
  alpha = 1,
  lambda = lambda_grid,
  standardize = TRUE
)

stopifnot(
  isTRUE(all.equal(binary_fit$lambda, lambda_grid))
)

binary_n_features <- sum(
  as.vector(coef(binary_fit, s = binary_lambda))[-1] != 0
)

# Save binary confusion matrix
binary_cm <- table(
  Actual = y_binary,
  Predicted = factor(
    binary_predictions[, best_binary_index],
    levels = binary_levels
  )
)

write.csv(
  as.matrix(binary_cm),
  "results/tables/cv_confusion_matrix_Group3_Group4.csv"
)

# Save cross-validation predictions and performance
binary_cv_predictions <- data.frame(
  sample_id = rownames(x_binary),
  subgroup = y_binary,
  Majority = binary_baseline,
  LASSO = binary_predictions[, best_binary_index]
)

write.csv(
  binary_cv_predictions,
  "results/tables/binary_cv_predictions.csv",
  row.names = FALSE
)

write.csv(
  binary_results,
  "results/tables/binary_classification_tuning.csv",
  row.names = FALSE
)

binary_summary <- rbind(
  data.frame(
    model = "Majority",
    lambda = NA_real_,
    as.list(classification_metrics(
      y_binary, binary_baseline, binary_levels
    )),
    n_features = 0
  ),
  data.frame(
    model = "LASSO",
    best_binary,
    n_features = binary_n_features
  )
)

write.csv(
  binary_summary,
  "results/tables/binary_classification_cv_summary.csv",
  row.names = FALSE
)

# Store the fitted binary model
classification_models$binary_model <- list(
  fit = binary_fit,
  lambda = binary_lambda,
  levels = binary_levels,
  majority_class = names(which.max(table(y_binary))),
  cv_summary = binary_summary
)

print(binary_summary)
print(binary_cm)

# 20. Save final classification models and gene coefficients

lasso_coefficients <- coef(
  trained_models[["LASSO"]]$fit,
  s = lasso_lambda
)

lasso_gene_results <- feature_stability[
  feature_stability$selected_in_full_model,
]

for (subgroup in names(lasso_coefficients)) {
  
  lasso_gene_results[[paste0("coefficient_", subgroup)]] <-
    as.numeric(
      lasso_coefficients[[subgroup]][
        lasso_gene_results$probe_id, 1
      ]
    )
}

write.csv(
  lasso_gene_results,
  "results/tables/lasso_selected_genes.csv",
  row.names = FALSE
)

saveRDS(
  classification_models,
  "results/models/classification_models.rds"
)

# Export features and coefficients of the preferred LASSO model

preferred_panel <- subset(
  classification_models$panel_settings,
  model == classification_models$preferred_model
)

lasso_fit <- trained_models[["LASSO"]]$fit

preferred_features <- get_selected_features(
  lasso_fit,
  preferred_panel$lambda
)

preferred_gene_results <- cleaned_data$gene_annotation[
  match(
    preferred_features,
    cleaned_data$gene_annotation$probe_id
  ),
]

stopifnot(
  identical(
    preferred_gene_results$probe_id,
    preferred_features
  ),
  nrow(preferred_gene_results) == preferred_panel$n_features
)

preferred_coefficients <- coef(
  lasso_fit,
  s = preferred_panel$lambda
)

for (subgroup in names(preferred_coefficients)) {
  
  preferred_gene_results[[paste0("coefficient_", subgroup)]] <-
    as.numeric(
      preferred_coefficients[[subgroup]][
        preferred_features, 1
      ]
    )
}

write.csv(
  preferred_gene_results,
  "results/tables/lasso_48_selected_genes.csv",
  row.names = FALSE
)
message("Classification model development completed successfully.")


