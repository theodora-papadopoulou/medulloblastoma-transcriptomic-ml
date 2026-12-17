# 03_data_partitioning.R
# Purpose: Create reproducible training, testing and CV partitions
# Input: checkpoints/cleaned_data.rds
# Output: data_splits.rds and partition summary tables

# 1. Project setup

source("scripts/00_setup.R")

library(caret)

# 2. Load cleaned data

stopifnot(file.exists("checkpoints/cleaned_data.rds"))

cleaned_data <- readRDS("checkpoints/cleaned_data.rds")

sample_metadata <- cleaned_data$sample_metadata
sample_ids <- rownames(cleaned_data$expression)
subgroups <- sample_metadata$subgroup

stopifnot(
  identical(sample_ids, rownames(sample_metadata)),
  !anyNA(subgroups),
  !anyDuplicated(sample_ids)
)

# 3. Stratified training/test split
# Split the dataset into training (80% of original) and test (20% of original) datasets

# Preserve molecular subgroup proportions
set.seed(random_seed)

train_index <- as.vector(
  createDataPartition(
    subgroups,                      # The categorical variable used for stratification
    p = 0.8,                        # ~80% of each subgroup is selected
    list = FALSE                   # Returns the selected row indices as a matrix rather than a list
  )
)

test_index <- setdiff(
  seq_along(sample_ids),
  train_index
)

train_ids <- sample_ids[train_index]
test_ids <- sample_ids[test_index]

# 4. Validate training/test partitions

stopifnot(
  length(intersect(train_ids, test_ids)) == 0,
  setequal(c(train_ids, test_ids), sample_ids),
  length(train_ids) + length(test_ids) == length(sample_ids)
)

# 5. Create stratified cross-validation folds
# In this dataset a fold is one subset of patients (tumor samples)
# specifically, one column-wise slice of the expression matrix
# This step is important for classification and unbalanced data:
# Every training run sees a representative mix of classes
# Prevents from accidentally having zero rare cases in some folds
# Every fold keeps roughly the same class proportions as the full dataset

# Generate folds exclusively within the training dataset
set.seed(random_seed)

cv_folds <- createFolds(
  subgroups[train_index],
  k = 5,
  list = FALSE
)

# Associate fold assignments with sample identifiers
names(cv_folds) <- train_ids

cv_summary <- table(cv_folds, subgroups[train_index])

print(cv_summary)     # Each validation fold contains 121–123 samples, 
                      # all four subgroups (WNT, SHH, Group3/4) are represented in every fold

stopifnot(
  length(cv_folds) == length(train_ids),
  setequal(cv_folds, 1:5),
  all(cv_summary > 0)
)

# 6. Generate partition summary

partition_summary <- data.frame(
  subgroup = subgroup_levels,
  total = as.integer(table(subgroups)),
  training = as.integer(table(subgroups[train_index])),
  testing = as.integer(table(subgroups[test_index]))
)

partition_summary$training_pct <- round(
  100 * partition_summary$training /
    partition_summary$total, 2
)

partition_summary$testing_pct <- round(
  100 * partition_summary$testing /
    partition_summary$total, 2
)

print(partition_summary)           # 612 out of 763 samples in training dataset

write.csv(
  partition_summary,
  "results/tables/data_partition_summary.csv",
  row.names = FALSE
)

# 7. Record individual sample assignments

sample_partitions <- data.frame(
  sample_id = sample_ids,
  subgroup = subgroups,
  partition = ifelse(
    sample_ids %in% train_ids,
    "training",
    "testing"
  ),
  cv_fold = NA_integer_
)

# Assign CV folds to training samples only
sample_partitions$cv_fold[train_index] <- cv_folds

write.csv(
  sample_partitions,
  "results/tables/sample_partitions.csv",
  row.names = FALSE
)

# 8. Final validation

stopifnot(
  !anyNA(sample_partitions$cv_fold[train_index]),
  all(is.na(sample_partitions$cv_fold[test_index])),
  all(partition_summary$training > 0),
  all(partition_summary$testing > 0)
)

# 9. Save data partition checkpoint

data_splits <- list(
  train_ids = train_ids,
  test_ids = test_ids,
  cv_folds = cv_folds,
  random_seed = random_seed
)

saveRDS(
  data_splits,
  "checkpoints/data_splits.rds"
)

message("Data partitioning completed successfully.")
