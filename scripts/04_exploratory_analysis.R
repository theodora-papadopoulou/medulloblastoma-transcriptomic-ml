# 04_exploratory_analysis.R
# Purpose: Visual quality control and exploratory data analysis (EDA)
# Input: cleaned_data.rds and data_splits.rds
# Output: Figures and descriptive statistics

# 1. Project setup

source("scripts/00_setup.R")

library(ggplot2)

theme_set(theme_classic(base_size = 12))

# 2. Load training data only

cleaned_data <- readRDS("checkpoints/cleaned_data.rds")
data_splits <- readRDS("checkpoints/data_splits.rds")

x_train <- cleaned_data$expression[
  data_splits$train_ids, , drop = FALSE
]

metadata_train <- cleaned_data$sample_metadata[
  data_splits$train_ids, , drop = FALSE
]

gene_annotation <- cleaned_data$gene_annotation

stopifnot(
  identical(rownames(x_train), rownames(metadata_train)),
  nrow(x_train) == length(data_splits$train_ids),
  length(intersect(
    rownames(x_train), data_splits$test_ids
  )) == 0
)

# 3. Shared figure export function

# Saves every figure in PNG and PDF formats
# Can also be ommitted and performed manually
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

# 4. Expression density plot

# Estimate the expression distribution of each training sample
# To xamine whether expression distributions are comparable across tumour samples
# The original researchers performed RMA normalization, therefore
# relatively consistent overall distributions are expected

density_data <- do.call(rbind, lapply(
  seq_len(nrow(x_train)),
  function(i) {
    d <- density(
      x_train[i, ],
      from = min(x_train),
      to = max(x_train)
    )
    
    data.frame(
      sample_id = rownames(x_train)[i],
      subgroup = metadata_train$subgroup[i],
      expression = d$x,
      density = d$y
    )
  }
))

p_density <- ggplot(
  density_data,
  aes(x = expression, y = density,
      group = sample_id, colour = subgroup)
) +
  geom_line(alpha = 0.1, linewidth = 0.4) +
  scale_colour_manual(values = subgroup_colors) +
  labs(
    title = "Gene expression distributions",
    subtitle = "Training samples (n = 612)",
    x = "Log2 expression",
    y = "Density",
    colour = "Subgroup"
  ) +
  guides(colour = guide_legend(
    override.aes = list(alpha = 1)
  ))

save_figure(p_density, "01_expression_density")

# 5. Sample expression boxplots

# Calculate boxplot statistics for each training sample
box_stats <- t(apply(x_train, 1, function(x) {
  boxplot.stats(x, do.out = FALSE)$stats
}))

sample_qc <- data.frame(
  sample_id = rownames(x_train),
  subgroup = metadata_train$subgroup,
  lower_whisker = box_stats[, 1],
  lower_hinge = box_stats[, 2],
  median = box_stats[, 3],
  upper_hinge = box_stats[, 4],
  upper_whisker = box_stats[, 5]
)

# Group samples by molecular subgroup for readability
sample_qc <- sample_qc[order(sample_qc$subgroup), ]
sample_qc$sample_index <- seq_len(nrow(sample_qc))

p_boxplot <- ggplot(
  sample_qc,
  aes(
    x = sample_index,
    colour = subgroup
  )
) +
  geom_linerange(
    aes(ymin = lower_hinge, ymax = upper_hinge),
    linewidth = 0.3,
    alpha = 0.5
  ) +
  geom_point(
    aes(y = median),
    size = 0.5
  ) +
  scale_colour_manual(values = subgroup_colors) +
  labs(
    title = "Sample expression quality control",
    subtitle = "Median and interquartile range",
    x = "Training samples ordered by subgroup",
    y = "Log2 expression",
    colour = "Subgroup"
  )

save_figure(p_boxplot, "02_sample_expression_qc", width = 12)

write.csv(
  sample_qc,
  "results/tables/sample_expression_qc.csv",
  row.names = FALSE
)

# 6. Gene expression variance

# Measure expression variability across training samples
gene_variance <- apply(x_train, 2, var)

variance_data <- data.frame(
  probe_id = names(gene_variance),
  variance = as.numeric(gene_variance)
)

# 7. Principal component analysis (PCA)
# This dataset has 21,641 features. Therefore direct visualization of individual
# tumour expression profiles is not practical
# PCA creates new variables (principal compontents, PCs) that capture major sources of variation
# PC1 captures the greatest variance, while PC2 captures the greatest remaining variance orthogonal to PC1.

# Use the 2,000 most variable features for exploratory PCA only
top_variable_genes <- names(
  sort(gene_variance, decreasing = TRUE)
)[1:2000]

pca_result <- prcomp(
  x_train[, top_variable_genes, drop = FALSE],
  center = TRUE,                     # Subtracts the mean of each feature
  scale. = FALSE,                    # Preserves differences in expression variance
  rank. = 5
)

variance_explained <- 100 * pca_result$sdev^2 /
  sum(pca_result$sdev^2)

pca_scores <- data.frame(
  sample_id = rownames(x_train),
  subgroup = metadata_train$subgroup,
  pca_result$x
)

p_pca <- ggplot(
  pca_scores,
  aes(x = PC1, y = PC2,
      colour = subgroup, shape = subgroup)
) +
  geom_point(size = 2, alpha = 0.8) +
  scale_colour_manual(values = subgroup_colors) +
  scale_shape_manual(values = subgroup_shapes) +
  labs(
    title = "Principal component analysis",
    subtitle = "2,000 most variable expression features",
    x = sprintf("PC1 (%.1f%%)", variance_explained[1]),
    y = sprintf("PC2 (%.1f%%)", variance_explained[2]),
    colour = "Subgroup",
    shape = "Subgroup"
  )

save_figure(p_pca, "03_pca")

write.csv(
  pca_scores,
  "results/tables/pca_scores.csv",
  row.names = FALSE
)
# Examine explained variance across principal components
pca_variance <- data.frame(
  component = seq_along(variance_explained),
  explained_variance = variance_explained,
  cumulative_variance = cumsum(variance_explained)
)

# Scree plot of the first 30 principal components
p_scree <- ggplot(
  head(pca_variance, 30),
  aes(x = component, y = explained_variance)
) +
  geom_line(colour = "#0077BB") +
  geom_point(colour = "#0077BB", size = 2) +
  labs(
    title = "PCA scree plot",
    x = "Principal component",
    y = "Explained variance (%)"
  )

save_figure(p_scree, "10_pca_scree")

p_cumulative <- ggplot(
  pca_variance,
  aes(x = component, y = cumulative_variance)
) +
  geom_line(colour = "#0077BB") +
  geom_hline(
    yintercept = c(80, 90, 95),
    linetype = "dashed",
    colour = "grey50"
  ) +
  labs(
    title = "Cumulative explained variance",
    x = "Number of principal components",
    y = "Cumulative explained variance (%)"
  )

save_figure(p_cumulative, "11_pca_cumulative_variance")

# Number of components needed to reach each threshold (80%, 90%, 95%)
#> which(pca_variance$cumulative_variance >= 80)[1]
#[1] 63
#> which(pca_variance$cumulative_variance >= 90)[1]
#[1] 164
#> which(pca_variance$cumulative_variance >= 95)[1]
#[1] 274

write.csv(
  pca_variance,
  "results/tables/pca_explained_variance.csv",
  row.names = FALSE
)
# 8. Sample correlation heatmap
# Pearson correlation: linear similarity between two samples' gene expression profiles
# +1	Perfect positive correlation
#  0	No linear correlation
# −1	Perfect negative correlation

# Arrange samples by molecular subgroup
ordered_ids <- sample_qc$sample_id
ordered_subgroups <- sample_qc$subgroup

sample_correlation <- cor(
  t(x_train[ordered_ids, , drop = FALSE]),
  method = "pearson"
)

n_samples <- nrow(sample_correlation)

correlation_data <- data.frame(
  sample_1 = rep(seq_len(n_samples), times = n_samples),
  sample_2 = rep(seq_len(n_samples), each = n_samples),
  correlation = as.vector(sample_correlation)
)

# Subgroup sizes in plotted order
subgroup_sizes <- as.integer(table(ordered_subgroups))
subgroup_names <- names(table(ordered_subgroups))

# Boundary positions between subgroup blocks
boundary_positions <- cumsum(subgroup_sizes)

# Midpoints for subgroup labels
subgroup_midpoints <- boundary_positions - subgroup_sizes / 2

# Remove the final boundary because it is the outer border
internal_boundaries <- boundary_positions[-length(boundary_positions)]

p_heatmap <- ggplot(
  correlation_data,
  aes(x = sample_1, y = sample_2, fill = correlation)
) +
  geom_raster() +
  geom_vline(
    xintercept = internal_boundaries + 0.5,
    colour = "white",
    linewidth = 0.5
  ) +
  geom_hline(
    yintercept = internal_boundaries + 0.5,
    colour = "white",
    linewidth = 0.5
  ) +
  scale_fill_viridis_c() +
  scale_x_continuous(
    breaks = subgroup_midpoints,
    labels = subgroup_names,
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = subgroup_midpoints,
    labels = subgroup_names,
    expand = c(0, 0)
  ) +
  coord_equal() +
  labs(
    title = "Sample correlation heatmap",
    subtitle = "Pearson correlation across all expression features",
    x = "Training samples ordered by subgroup",
    y = "Training samples ordered by subgroup",
    fill = "Correlation"
  )

save_figure(p_heatmap, "04_sample_correlation")

# 9. Molecular subgroup distribution

subgroup_summary <- as.data.frame(
  table(metadata_train$subgroup)
)

names(subgroup_summary) <- c("subgroup", "count")

p_subgroup <- ggplot(
  subgroup_summary,
  aes(x = subgroup, y = count, fill = subgroup)
) +
  geom_col(width = 0.7) +
  geom_text(aes(label = count), vjust = -0.5) +
  scale_fill_manual(values = subgroup_colors) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.1))
  ) +
  labs(
    title = "Molecular subgroup distribution",
    x = "Molecular subgroup",
    y = "Number of training samples"
  ) +
  theme(legend.position = "none")

save_figure(p_subgroup, "05_subgroup_distribution")         # Showed class imbalance

# 10. Gene expression variance distribution
# Variance: how much the expression of a gene (feature) changes across tumour samples

p_variance <- ggplot(
  variance_data,
  aes(x = variance)
) +
  geom_histogram(
    bins = 60,
    fill = "#0077BB",
    colour = "white"
  ) +
  labs(
    title = "Gene expression variance distribution",
    x = "Expression variance",
    y = "Number of features"
  )

save_figure(p_variance, "06_gene_variance")

# 11. MYC expression across molecular subgroups

myc_probe <- gene_annotation$probe_id[
  which(gene_annotation$hgnc_symbol == "MYC")
]

stopifnot(
  length(myc_probe) == 1,
  myc_probe %in% colnames(x_train)
)

myc_data <- data.frame(
  sample_id = rownames(x_train),
  subgroup = metadata_train$subgroup,
  MYC = x_train[, myc_probe]
)

p_myc <- ggplot(
  myc_data,
  aes(x = subgroup, y = MYC, fill = subgroup)
) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA) +
  geom_jitter(
    position = position_jitter(
      width = 0.15,
      height = 0,
      seed = random_seed
    ),
    size = 1.2,
    alpha = 0.4
  ) +
  scale_fill_manual(values = subgroup_colors) +
  labs(
    title = "MYC expression across molecular subgroups",
    x = "Molecular subgroup",
    y = "MYC log2 expression"
  ) +
  theme(legend.position = "none")

save_figure(p_myc, "07_myc_expression")

# 12. Inspect descriptive statistics

print(summary(gene_variance))
print(variance_explained[1:5])
print(range(sample_correlation))

print(aggregate(
  MYC ~ subgroup,
  data = myc_data,
  FUN = mean
))

message("Exploratory data analysis completed successfully.")
