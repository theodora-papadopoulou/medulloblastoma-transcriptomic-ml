# 03b_batch_effect_exploration.R
# Purpose: Investigate potential batch effects using recorded scan dates
# Input: cleaned_data.rds, data_splits.rds and raw CEL files
# Output: Scan metadata, batch assessment tables and figures
# Use training data only (avoid/minimize leakage)

library(ggplot2)

# 1. Project setup

source("scripts/00_setup.R")

# 2. Load training sample metadata

cleaned_data <- readRDS("checkpoints/cleaned_data.rds")
data_splits <- readRDS("checkpoints/data_splits.rds")

metadata_train <- cleaned_data$sample_metadata[
  data_splits$train_ids, , drop = FALSE
]

# 3. Download raw CEL archive

raw_url <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/",
  "GSE85nnn/GSE85217/suppl/GSE85217_RAW.tar"
)

raw_path <- "data/raw/GSE85217_RAW.tar"

# Extend timeout for the large archive
options(timeout = 7200)

if (!file.exists(raw_path)) {
  temporary_path <- paste0(raw_path, ".part")
  
  download_status <- download.file(
    raw_url,
    temporary_path,
    mode = "wb",
    method = "libcurl"
  )
  
  stopifnot(
    download_status == 0,
    file.size(temporary_path) > 0
  )
  
  stopifnot(file.rename(temporary_path, raw_path))
}

# 4. Extract training CEL files only

cel_directory <- "data/raw/cel"

dir.create(
  cel_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

archive_files <- untar(raw_path, list = TRUE)

cel_filenames <- basename(metadata_train$supplementary_file)

file_indices <- match(
  cel_filenames,
  basename(archive_files)
)

stopifnot(
  !anyNA(file_indices),
  !anyDuplicated(file_indices)
)

training_cel_files <- archive_files[file_indices]

cel_paths <- file.path(
  cel_directory,
  training_cel_files
)

if (!all(file.exists(cel_paths))) {
  untar(
    raw_path,
    files = training_cel_files,
    exdir = cel_directory
  )
}

stopifnot(
  all(file.exists(cel_paths)),
  all(file.size(cel_paths) > 0)
)

# 5. Extract recorded scanner timestamps

scan_timestamps <- vapply(
  cel_paths,
  function(path) {
    header <- affyio::read.celfile.header(
      path,
      info = "full"
    )
    
    timestamp <- header$ScanDate
    
    if (length(timestamp) != 1L ||
        is.na(timestamp) ||
        !nzchar(timestamp)) {
      return(NA_character_)
    }
    
    as.character(timestamp)
  },
  character(1)
)

# 6. Extract candidate batch identifiers

batch_pattern <- "^GSM[0-9]+_HTHuGene11_([^_]+)_.*$"

stopifnot(all(grepl(batch_pattern, cel_filenames)))

candidate_batch <- sub(
  batch_pattern,
  "\\1",
  cel_filenames
)

# 7. Create scan metadata table

scan_metadata <- data.frame(
  sample_id = metadata_train$title,
  geo_accession = metadata_train$geo_accession,
  subgroup = metadata_train$subgroup,
  cel_filename = cel_filenames,
  candidate_batch = candidate_batch,
  scan_timestamp = unname(scan_timestamps)
)

# Extract calendar dates from UTC timestamps
scan_metadata$scan_date <- as.Date(
  substr(scan_metadata$scan_timestamp, 1, 10),
  format = "%Y-%m-%d"
)

# Interpret the first six filename digits as MMDDYY
scan_metadata$filename_date <- as.Date(
  substr(scan_metadata$candidate_batch, 1, 6),
  format = "%m%d%y"
)

scan_metadata$date_difference <- as.numeric(
  scan_metadata$scan_date -
    scan_metadata$filename_date
)

# 8. Validate and save metadata

stopifnot(
  nrow(scan_metadata) == length(data_splits$train_ids),
  identical(scan_metadata$sample_id, data_splits$train_ids),
  !anyDuplicated(scan_metadata$sample_id)
)

saveRDS(
  scan_metadata,
  "checkpoints/scan_metadata.rds"
)

write.csv(
  scan_metadata,
  "data/metadata/GSE85217_scan_metadata.csv",
  row.names = FALSE
)

# 9. Inspect retrieved scan metadata

print(head(scan_metadata))
print(sum(is.na(scan_metadata$scan_date)))
print(range(scan_metadata$scan_date, na.rm = TRUE))
print(length(unique(na.omit(scan_metadata$scan_date))))
print(summary(scan_metadata$date_difference))

message("Scan metadata acquisition completed successfully.")


# 10. Examine molecular subgroup distribution across scan dates


theme_set(theme_classic(base_size = 12))

# Use recorded scan dates as proxy indicators of technical batches
scan_metadata$scan_batch <- factor(scan_metadata$scan_date)

stopifnot(!anyNA(scan_metadata$scan_batch))

scan_batch_counts <- table(scan_metadata$scan_batch)

scan_subgroup_table <- table(
  scan_metadata$scan_batch,
  scan_metadata$subgroup
)

print(scan_subgroup_table)
print(summary(as.numeric(scan_batch_counts)))

write.csv(
  as.data.frame.matrix(scan_subgroup_table),
  "results/tables/scan_date_subgroup_distribution.csv"
)

# 11. Principal component analysis

# Restrict the analysis to training samples
x_train <- cleaned_data$expression[
  data_splits$train_ids, , drop = FALSE
]

stopifnot(
  identical(rownames(x_train), scan_metadata$sample_id)
)

# Use the 2,000 most variable features for exploratory PCA
gene_variance <- apply(x_train, 2, var)

top_variable_genes <- names(
  sort(gene_variance, decreasing = TRUE)
)[1:2000]

batch_pca <- prcomp(
  x_train[, top_variable_genes, drop = FALSE],
  center = TRUE,
  scale. = FALSE,
  rank. = 5
)

batch_data <- data.frame(
  sample_id = scan_metadata$sample_id,
  subgroup = scan_metadata$subgroup,
  scan_batch = scan_metadata$scan_batch,
  batch_pca$x
)

# Exclude singleton scan dates from the diagnostic analysis only
# Singleton: a group with only one observation
# Singleton here describes a date on which only one of the training samples was scanned

batch_data <- droplevels(
  batch_data[
    batch_data$scan_batch %in%
      names(scan_batch_counts[scan_batch_counts > 1]),
  ]
)

print(dim(batch_data))

# 12. Statistical assessment of potential batch effects

# Assess scan-date associations after adjusting for molecular subgroup
batch_results <- do.call(rbind, lapply(
  paste0("PC", 1:5),
  function(pc) {
    
    model1 <- lm(
      reformulate("subgroup", response = pc),
      data = batch_data
    )
    
    model2 <- lm(
      reformulate(
        c("subgroup", "scan_batch"),
        response = pc
      ),
      data = batch_data
    )
    
    # Check that the model coefficients are identifiable
    stopifnot(!anyNA(coef(model2)))
    
    comparison <- anova(model1, model2)
    
    data.frame(
      component = pc,
      n_samples = nrow(batch_data),
      n_batches = nlevels(batch_data$scan_batch),
      subgroup_R2 = summary(model1)$r.squared,
      combined_R2 = summary(model2)$r.squared,
      partial_R2 = 1 - deviance(model2) / deviance(model1),
      p_value = comparison$`Pr(>F)`[2]
    )
  }
))

# Adjust for testing five principal components
batch_results$adjusted_p <- p.adjust(
  batch_results$p_value,
  method = "BH"
)

print(batch_results)

write.csv(
  batch_results,
  "results/tables/batch_effect_assessment.csv",
  row.names = FALSE
)

# 13. Visualize subgroup distribution across scan dates

p_scan_batch <- ggplot(
  scan_metadata,
  aes(x = scan_batch, fill = subgroup)
) +
  geom_bar() +
  scale_fill_manual(values = subgroup_colors) +
  labs(
    title = "Molecular subgroup distribution across scan dates",
    subtitle = "Recorded CEL header scan dates",
    x = "Scan date",
    y = "Number of samples",
    fill = "Subgroup"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5
    )
  )

ggsave(
  "results/figures/08_scan_date_distribution.png",
  p_scan_batch,
  width = 14,
  height = 6,
  dpi = figure_dpi
)

ggsave(
  "results/figures/08_scan_date_distribution.pdf",
  p_scan_batch,
  width = 14,
  height = 6
)

# 14. Visualize additional variance associated with scan date

p_batch_variance <- ggplot(
  batch_results,
  aes(x = component, y = 100 * partial_R2)
) +
  geom_col(fill = "#0077BB", width = 0.7) +
  geom_text(
    aes(label = sprintf("%.1f%%", 100 * partial_R2)),
    vjust = -0.5
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "Scan-date effects on PCA scores",
    subtitle = "Adjusted for molecular subgroup",
    x = "Principal component",
    y = "Residual variance explained (%)"
  )

ggsave(
  "results/figures/09_batch_variance.png",
  p_batch_variance,
  width = 8,
  height = 6,
  dpi = figure_dpi
)

ggsave(
  "results/figures/09_batch_variance.pdf",
  p_batch_variance,
  width = 8,
  height = 6
)

# Stat. sign. association for PC2 (partial R² = 0.1264; Benjamini–Hochberg adjusted p = 0.0138).
# Note: experimental batch identifiers were not available (or not found) 
# Scan dates are used as proxy indicators, 
# and because of potential confounding with molecular subgroup membership, 
# no batch correction was applied here. 
# Residual technical variation cannot be excluded based on these results.

message("Batch effect exploration completed successfully.")

