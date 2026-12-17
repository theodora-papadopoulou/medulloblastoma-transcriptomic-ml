# 01_data_acquisition.R
# Purpose: Retrieve original gene expression data and metadata
# Input:   NCBI GEO accession GSE85217
# Output:  Expression file and sample metadata checkpoint

# 1. Project setup

source("scripts/00_setup.R")

library(GEOquery)

# 2. Dataset configuration
# Original dataset: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85217
# GEO download documentation: https://www.ncbi.nlm.nih.gov/geo/info/download.html
geo_accession <- "GSE85217"

geo_url <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/",
  "GSE85nnn/GSE85217/suppl/"
)

expression_filename <- 
  "GSE85217_M_exp_763_MB_SubtypeStudy_TaylorLab.txt.gz"

expression_path <- file.path(
  "data/raw", expression_filename
)

expression_url <- paste0(geo_url, expression_filename)

# Allow sufficient time for large file downloads
options(timeout = 1800)

# 3. Download gene expression data

# Skip downloading if the original file already exists
if (!file.exists(expression_path)) {
  
  temporary_path <- paste0(expression_path, ".part")
  
  download_status <- download.file(
    url = expression_url,
    destfile = temporary_path,
    mode = "wb"
  )
  
  stopifnot(
    download_status == 0,
    file.size(temporary_path) > 0
  )
  
  stopifnot(file.rename(temporary_path, expression_path))
  
} else {
  message("Expression file already exists.")
}

# 4. Retrieve sample metadata
# Obtain sample annotations directly from GEO.

metadata_checkpoint <- "checkpoints/sample_metadata.rds"

if (!file.exists(metadata_checkpoint)) {
  
  geo_data <- getGEO(
    geo_accession,
    GSEMatrix = TRUE,
    getGPL = FALSE,
    destdir = "data/raw"
  )
  
# Confirm that the dataset contains one platform
  stopifnot(length(geo_data) == 1)
  
  sample_metadata <- Biobase::pData(geo_data[[1]])
  
} else {
  
  sample_metadata <- readRDS(metadata_checkpoint)
  
  message("Sample metadata checkpoint loaded.")
}

# 5. Validation checks
# Checks sample count, identifier uniqueness and file availability

stopifnot(
  file.exists(expression_path),
  file.size(expression_path) > 0,
  nrow(sample_metadata) == 763,
  !anyDuplicated(rownames(sample_metadata))
)

# 6. Save sample metadata

saveRDS(sample_metadata, metadata_checkpoint)

write.csv(
  sample_metadata,
  "data/metadata/GSE85217_sample_metadata.csv",
  row.names = TRUE
)

# 7. Inspect retrieved data

# Expression file size in MB
file.size(expression_path) / 1024^2

# Metadata dimensions
dim(sample_metadata)

# Available metadata variables
colnames(sample_metadata)

# Inspect sample identifiers
head(rownames(sample_metadata))

# Identify potential subgroup annotation columns
grep(
  "subgroup|subtype",
  colnames(sample_metadata),
  value = TRUE,
  ignore.case = TRUE
)

message("Data acquisition completed successfully.")
