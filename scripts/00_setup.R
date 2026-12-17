# 00_setup.R
# Purpose: Initialize project structure and shared settings
# 1. Verify project root 
# Prevents accidentally creating files outside the project
stopifnot(length(list.files(pattern = "\\.Rproj$")) > 0)


# 2. Create project directories 

directories <- c(
  "data/raw",
  "data/processed",
  "data/metadata",
  "scripts",
  "checkpoints",
  "results/figures",
  "results/tables",
  "results/models",
  "docs"
)

for (directory in directories) {
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# 3. Package installation

# Bioconductor version compatible with R 4.4.1
renv::settings$bioconductor.version("3.20")

# CRAN packages
cran_packages <- c(
  "readr", "dplyr", "tidyr", "ggplot2",
  "caret", "glmnet", "ranger", "FNN",
  "BiocManager"
)

# Bioconductor packages
bioc_packages <- c("GEOquery", "limma", "Biobase", "affyio")

# Install missing CRAN packages
missing_cran <- setdiff(
  cran_packages, rownames(installed.packages())
)

if (length(missing_cran) > 0) {
  renv::install(missing_cran)
}

# Install missing Bioconductor packages
missing_bioc <- setdiff(
  bioc_packages, rownames(installed.packages())
)

if (length(missing_bioc) > 0) {
  renv::install(paste0("bioc::", missing_bioc))
}

# Validate package availability
required_packages <- c(cran_packages, bioc_packages)

stopifnot(
  all(vapply(required_packages, requireNamespace,
             logical(1), quietly = TRUE))
)

message("All required packages are available.")

# 4. Reproducibility settings 

random_seed <- 123
set.seed(random_seed)


# 5. Molecular subgroup configuration 

subgroup_levels <- c("WNT", "SHH", "Group3", "Group4")


# 6. Visualization settings 

# Paul Tol Vibrant: colourblind-friendly palette
subgroup_colors <- c(
  "WNT"    = "#0077BB",
  "SHH"    = "#EE7733",
  "Group3" = "#009988",
  "Group4" = "#EE3377"
)

# Distinct point shapes for additional accessibility
# Improves readability beyond colour alone
subgroup_shapes <- c(
  "WNT"    = 16,
  "SHH"    = 17,
  "Group3" = 15,
  "Group4" = 18
)

# Figure resolution
figure_dpi <- 300


# 7. Validation checkpoint 

stopifnot(
  all(dir.exists(directories)),
  identical(names(subgroup_colors), subgroup_levels),
  identical(names(subgroup_shapes), subgroup_levels)
)

message("Project setup completed successfully.")
