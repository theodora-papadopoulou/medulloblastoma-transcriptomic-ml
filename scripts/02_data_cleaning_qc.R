# 02_data_cleaning_qc.R
# Purpose: Clean, validate and align expression data and metadata
# Input:   Original expression file and sample_metadata.rds
# Output:  cleaned_data.rds and quality-control summary

#######################################
# NOTE ON NORMALIZATION
# Original data were quality-controlled using arrayQualityMetrics
# and normalized using Robust Multi-array Average (RMA).
# Expression values are already on a log2 scale.
# Therefore, additional normalization or log2 transformation is not applied here.
# Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2261600
#######################################

# 1. Project setup

source("scripts/00_setup.R")

# 2. Load data

expression_path <- file.path(
  "data/raw",
  "GSE85217_M_exp_763_MB_SubtypeStudy_TaylorLab.txt.gz"
)

stopifnot(
  file.exists(expression_path),
  file.exists("checkpoints/sample_metadata.rds")
)

expression_data <- read.delim(
  expression_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

sample_metadata <- readRDS(
  "checkpoints/sample_metadata.rds"
)

# 3. Verify dataset dimensions

print(dim(expression_data))
print(dim(sample_metadata))

stopifnot(
  nrow(expression_data) == 21641,
  ncol(expression_data) == 768,
  nrow(sample_metadata) == 763
)

# 4. Separate gene annotations from expression measurements

annotation_columns <- c(
  "Probe.Set.Name",
  "Description",
  "EnsemblGeneID_from_ensemblv77",
  "HGNC_symbol_from_ensemblv77",
  "HGNC_ID_from_ensemblv77"
)

stopifnot(
  identical(names(expression_data)[1:5], annotation_columns)
)

gene_annotation <- expression_data[, annotation_columns]

# Simplify column names without changing annotation values
names(gene_annotation) <- c(
  "probe_id",
  "description",
  "ensembl_id",
  "hgnc_symbol",
  "hgnc_id"
)

expression_values <- expression_data[, -c(1:5)]

# 5. Verify and align sample identifiers

sample_ids <- colnames(expression_values)

stopifnot(
  !anyNA(sample_metadata$title),
  !anyDuplicated(sample_ids),
  !anyDuplicated(sample_metadata$title),
  setequal(sample_ids, sample_metadata$title)
)

# Reorder metadata to match the expression dataset
sample_metadata <- sample_metadata[
  match(sample_ids, sample_metadata$title),
  , drop = FALSE
]

rownames(sample_metadata) <- sample_metadata$title

stopifnot(
  identical(sample_ids, sample_metadata$title)
)

# 6. Check gene identifiers

# Count missing or empty identifiers
missing_symbols <- sum(
  is.na(gene_annotation$hgnc_symbol) |
    trimws(gene_annotation$hgnc_symbol) == ""
)

missing_ensembl <- sum(
  is.na(gene_annotation$ensembl_id) |
    trimws(gene_annotation$ensembl_id) == ""
)

# Count duplicated non-missing gene symbols
valid_symbols <- gene_annotation$hgnc_symbol[
  !is.na(gene_annotation$hgnc_symbol) &
    trimws(gene_annotation$hgnc_symbol) != ""
]

duplicate_symbols <- sum(duplicated(valid_symbols))

# Probe identifiers must be unique
duplicate_probes <- sum(
  duplicated(gene_annotation$probe_id)
)

print(missing_symbols)
print(missing_ensembl)
print(duplicate_symbols)
print(duplicate_probes)

stopifnot(
  !anyNA(gene_annotation$probe_id),
  all(trimws(gene_annotation$probe_id) != ""),
  duplicate_probes == 0
)

# 7. Check expression values

# All expression columns must contain numerical values
stopifnot(
  all(vapply(expression_values, is.numeric, logical(1)))
)

missing_expression <- sum(is.na(expression_values))

# Transpose: rows = samples, columns = expression features
expression_matrix <- t(as.matrix(expression_values))

colnames(expression_matrix) <- gene_annotation$probe_id

# Check for infinite and missing values
nonfinite_expression <- sum(!is.finite(expression_matrix))

print(missing_expression)
print(nonfinite_expression)

# Inspect expression range
print(range(expression_matrix, finite = TRUE))

# 8. Verify molecular subgroup annotations

sample_metadata$subgroup <- factor(
  sample_metadata[["subgroup:ch1"]],
  levels = subgroup_levels
)

subgroup_counts <- table(
  sample_metadata$subgroup,
  useNA = "always"
)

print(subgroup_counts)

# Verify subgroup counts against Cavalli et al. (2017)
stopifnot(
  !anyNA(sample_metadata$subgroup),
  identical(
    as.integer(table(sample_metadata$subgroup)),
    c(70L, 223L, 144L, 326L)
  )
)

# 9. Identify MYC expression features

myc_annotation <- gene_annotation[
  which(gene_annotation$hgnc_symbol == "MYC"),
  , drop = FALSE
]

print(myc_annotation)

# 10. Generate quality-control summary

qc_summary <- data.frame(
  metric = c(
    "Number of samples",
    "Number of expression features",
    "Duplicate sample identifiers",
    "Duplicate probe identifiers",
    "Duplicate gene symbols",
    "Missing HGNC symbols",
    "Missing Ensembl identifiers",
    "Missing expression values",
    "Non-finite expression values",
    "Missing subgroup labels",
    "MYC expression features"
  ),
  value = c(
    nrow(expression_matrix),
    ncol(expression_matrix),
    sum(duplicated(sample_ids)),
    duplicate_probes,
    duplicate_symbols,
    missing_symbols,
    missing_ensembl,
    missing_expression,
    nonfinite_expression,
    sum(is.na(sample_metadata$subgroup)),
    nrow(myc_annotation)
  )
)

print(qc_summary)

write.csv(
  qc_summary,
  "results/tables/data_qc_summary.csv",
  row.names = FALSE
)

# 11. Final validation checkpoint

stopifnot(
  nrow(expression_matrix) == 763,
  ncol(expression_matrix) == nrow(gene_annotation),
  identical(
    rownames(expression_matrix),
    rownames(sample_metadata)
  ),
  identical(
    colnames(expression_matrix),
    gene_annotation$probe_id
  ),
  nonfinite_expression == 0,
  nrow(myc_annotation) > 0
)

# 12. Save cleaned dataset checkpoint

cleaned_data <- list(
  expression = expression_matrix,
  gene_annotation = gene_annotation,
  sample_metadata = sample_metadata
)

saveRDS(
  cleaned_data,
  "checkpoints/cleaned_data.rds"
)

message("Data cleaning and quality control completed successfully.")
