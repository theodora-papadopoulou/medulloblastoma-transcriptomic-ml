# 07_model_evaluation.R
# Purpose: Evaluate finalized classification models on held-out samples

# 1. Project setup

source("scripts/00_setup.R")

library(glmnet)
library(ggplot2)

theme_set(theme_classic(base_size = 12))

# 2. Load test data and trained models

cleaned_data <- readRDS("checkpoints/cleaned_data.rds")
data_splits <- readRDS("checkpoints/data_splits.rds")

classification_models <- readRDS(
  "results/models/classification_models.rds"
)

x_test <- cleaned_data$expression[
  data_splits$test_ids,
  classification_models$feature_ids,
  drop = FALSE
]

y_test <- factor(
  cleaned_data$sample_metadata[
    data_splits$test_ids, "subgroup"
  ],
  levels = subgroup_levels
)

stopifnot(
  identical(colnames(x_test), classification_models$feature_ids),
  identical(rownames(x_test), data_splits$test_ids),
  length(intersect(
    data_splits$train_ids,
    data_splits$test_ids
  )) == 0,
  !anyNA(y_test),
  all(is.finite(x_test))
)

# 3. Generate multiclass test predictions

test_predictions <- data.frame(
  sample_id = rownames(x_test),
  subgroup = y_test,
  Majority = classification_models$majority_class
)

for (model_name in names(classification_models$models)) {
  
  model <- classification_models$models[[model_name]]
  
  test_predictions[[model_name]] <- as.vector(
    predict(
      model$fit,
      newx = x_test,
      s = model$lambda,
      type = "class"
    )
  )
}

# Evaluate the preferred parsimonious LASSO configuration
panel_settings <- classification_models$panel_settings

preferred_panel <- subset(
  panel_settings,
  model == classification_models$preferred_model
)

stopifnot(nrow(preferred_panel) == 1)

test_predictions[[preferred_panel$model]] <- as.vector(
  predict(
    classification_models$models[["LASSO"]]$fit,
    newx = x_test,
    s = preferred_panel$lambda,
    type = "class"
  )
)

# 4. Generate Group3 versus Group4 test predictions

binary_model <- classification_models$binary_model

binary_index <- y_test %in% binary_model$levels

binary_test_predictions <- data.frame(
  sample_id = rownames(x_test)[binary_index],
  subgroup = y_test[binary_index],
  Majority = binary_model$majority_class,
  LASSO = as.vector(
    predict(
      binary_model$fit,
      newx = x_test[binary_index, , drop = FALSE],
      s = binary_model$lambda,
      type = "class"
    )
  )
)

# 5. Calculate classification performance

evaluate_models <- function(predictions, class_levels) {
  
  model_names <- setdiff(
    names(predictions),
    c("sample_id", "subgroup", "cv_fold")
  )
  
  summaries <- list()
  subgroup_results <- list()
  confusion_matrices <- list()
  
  for (model_name in model_names) {
    
    actual <- factor(
      predictions$subgroup,
      levels = class_levels
    )
    
    predicted <- factor(
      predictions[[model_name]],
      levels = class_levels
    )
    
    stopifnot(
      !anyNA(actual),
      !anyNA(predicted)
    )
    
    cm <- table(
      Actual = actual,
      Predicted = predicted
    )
    
    tp <- diag(cm)
    
    recall <- tp / rowSums(cm)
    
    precision <- ifelse(
      colSums(cm) > 0,
      tp / colSums(cm),
      NA_real_
    )
    
    f1 <- 2 * tp / (rowSums(cm) + colSums(cm))
    
    summaries[[model_name]] <- data.frame(
      model = model_name,
      n_samples = sum(cm),
      accuracy = sum(tp) / sum(cm),
      balanced_accuracy = mean(recall),
      macro_F1 = mean(f1),
      n_incorrect = sum(cm) - sum(tp)
    )
    
    subgroup_results[[model_name]] <- data.frame(
      model = model_name,
      subgroup = class_levels,
      support = as.vector(rowSums(cm)),
      sensitivity = as.vector(recall),
      precision = as.vector(precision),
      F1 = as.vector(f1)
    )
    
    confusion_matrices[[model_name]] <- data.frame(
      model = model_name,
      as.data.frame(cm)
    )
  }
  
  list(
    summary = do.call(rbind, summaries),
    subgroup = do.call(rbind, subgroup_results),
    confusion = do.call(rbind, confusion_matrices)
  )
}

# Evaluate multiclass and binary models separately
test_results <- evaluate_models(
  test_predictions,
  subgroup_levels
)

binary_test_results <- evaluate_models(
  binary_test_predictions,
  binary_model$levels
)

print(test_results$summary)
print(binary_test_results$summary)

# 6. Save test evaluation results

write.csv(
  test_predictions,
  "results/tables/classification_test_predictions.csv",
  row.names = FALSE
)

write.csv(
  binary_test_predictions,
  "results/tables/binary_test_predictions.csv",
  row.names = FALSE
)

save_evaluation <- function(results, prefix) {
  
  for (result_name in names(results)) {
    
    write.csv(
      results[[result_name]],
      file.path(
        "results/tables",
        paste0(prefix, "_", result_name, ".csv")
      ),
      row.names = FALSE
    )
  }
}

save_evaluation(test_results, "classification_test")
save_evaluation(binary_test_results, "binary_test")

# 7. Figure export function

save_figure <- function(plot, filename, width = 8, height = 6) {
  
  ggsave(
    file.path("results/figures", paste0(filename, ".png")),
    plot = plot,
    width = width,
    height = height,
    dpi = figure_dpi
  )
  
  ggsave(
    file.path("results/figures", paste0(filename, ".pdf")),
    plot = plot,
    width = width,
    height = height
  )
}

# 8. Confusion matrix plotting function

plot_confusion <- function(results, plot_title, class_levels) {
  
  results$Actual <- factor(
    results$Actual,
    levels = rev(class_levels)
  )
  
  results$Predicted <- factor(
    results$Predicted,
    levels = class_levels
  )
  
  # Normalize by actual subgroup size
  results$proportion <- results$Freq / ave(
    results$Freq,
    results$model,
    results$Actual,
    FUN = sum
  )
  
  ggplot(
    results,
    aes(x = Predicted, y = Actual, fill = proportion)
  ) +
    geom_tile(colour = "grey90") +
    geom_text(
      aes(label = Freq, colour = proportion > 0.5),
      size = 3.5,
      show.legend = FALSE
    ) +
    scale_colour_manual(
      values = c("FALSE" = "black", "TRUE" = "white")
    ) +
    scale_fill_gradient(
      low = "white",
      high = "#0077BB",
      limits = c(0, 1),
      labels = function(x) paste0(100 * x, "%")
    ) +
    facet_wrap(~model) +
    coord_equal() +
    labs(
      title = plot_title,
      x = "Predicted subgroup",
      y = "Actual subgroup",
      fill = "Proportion"
    )
}

# 9. Cross-validation confusion matrices

cv_data <- read.csv(
  "results/tables/classification_cv_predictions.csv"
)

grouped_data <- read.csv(
  "results/tables/grouped_cv_predictions.csv"
)

cv_data$LASSO_grouped <- grouped_data$predicted[
  match(cv_data$sample_id, grouped_data$sample_id)
]

cv_results <- evaluate_models(cv_data, subgroup_levels)

p_cv <- plot_confusion(
  cv_results$confusion,
  "Cross-validation confusion matrices",
  subgroup_levels
)

save_figure(p_cv, "13_cv_confusion_matrices", 10, 7)

# 10. Held-out test confusion matrices

p_test <- plot_confusion(
  test_results$confusion,
  "Held-out test confusion matrices",
  subgroup_levels
)

save_figure(p_test, "14_test_confusion_matrices", 10, 7)

# 11. Binary classification confusion matrices

binary_cv_data <- read.csv(
  "results/tables/binary_cv_predictions.csv"
)

binary_cv_results <- evaluate_models(
  binary_cv_data,
  binary_model$levels
)

binary_cv_cm <- binary_cv_results$confusion
binary_cv_cm$model <- paste("CV:", binary_cv_cm$model)

binary_test_cm <- binary_test_results$confusion
binary_test_cm$model <- paste("Test:", binary_test_cm$model)

p_binary <- plot_confusion(
  rbind(binary_cv_cm, binary_test_cm),
  "Group3 versus Group4 classification",
  binary_model$levels
)

save_figure(p_binary, "15_binary_confusion_matrices")

# 12. Feature selection stability plot

feature_stability <- read.csv(
  "results/tables/lasso_feature_stability.csv"
)

top_features <- head(feature_stability, 20)

# Use Ensembl IDs when gene symbols are unavailable
top_features$gene_label <- ifelse(
  is.na(top_features$hgnc_symbol) |
    top_features$hgnc_symbol == "",
  top_features$ensembl_id,
  top_features$hgnc_symbol
)

top_features$gene_label <- factor(
  top_features$gene_label,
  levels = rev(unique(top_features$gene_label))
)

p_stability <- ggplot(
  top_features,
  aes(
    x = 100 * selection_frequency,
    y = gene_label
  )
) +
  geom_col(fill = "#0077BB", width = 0.7) +
  geom_vline(
    xintercept = 80,
    linetype = "dashed",
    colour = "grey50"
  ) +
  scale_x_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, by = 20)
  ) +
  labs(
    title = "LASSO feature selection stability",
    subtitle = "Top 20 features across 50 model fits",
    x = "Selection frequency (%)",
    y = NULL
  )

save_figure(p_stability, "16_lasso_feature_stability")

# 13. Compare cross-validation and held-out test performance

cv_summary <- classification_models$cv_summary

# Include the preferred 48-feature LASSO configuration
cv_summary <- rbind(
  cv_summary[, c("model", "macro_F1")],
  preferred_panel[, c("model", "macro_F1")]
)

# Combine cross-validation and test results
performance_comparison <- rbind(
  data.frame(
    cv_summary,
    evaluation = "Cross-validation"
  ),
  data.frame(
    test_results$summary[, c("model", "macro_F1")],
    evaluation = "Held-out test"
  )
)

# Exclude the baseline to visualize differences between trained models
performance_comparison <- subset(
  performance_comparison,
  model != "Majority"
)

performance_comparison$model <- factor(
  performance_comparison$model,
  levels = c("Ridge", "ElasticNet", "LASSO", "LASSO_48"),
  labels = c("Ridge", "Elastic Net", "LASSO (113)", "LASSO (48)")
)

p_performance <- ggplot(
  performance_comparison,
  aes(
    x = model,
    y = 100 * macro_F1,
    colour = evaluation,
    shape = evaluation
  )
) +
  geom_point(
    size = 3,
    position = position_dodge(width = 0.4)
  ) +
  scale_colour_manual(
    values = c(
      "Cross-validation" = "#0077BB",
      "Held-out test" = "#EE7733"
    )
  ) +
  scale_y_continuous(breaks = seq(90, 100, by = 2)) +
  coord_cartesian(ylim = c(90, 100)) +
  labs(
    title = "Classification performance",
    subtitle = "Cross-validation versus held-out testing",
    x = NULL,
    y = "Macro F1-score (%)",
    colour = NULL,
    shape = NULL,
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom")

print(p_performance)

save_figure(
  p_performance,
  "17_classification_performance"
)
# Theoretical note
# cross-validation: done during training to decide which model to build 
# held-out testing: done during testin to evaluate the selected model's performance 

message("Classification model evaluation completed successfully.")
