library(SpotSweeper)
library(SpatialExperiment)
library(DropletUtils)
library(here)
library(VisiumIO)
library(dplyr)
library(arrow)
library(escheR)
library(ggrastr)

base_dir <- here(
  "Visium_HD_Human_Colon_Cancer_P5_binned_outputs"
)

spe <- TENxVisiumHD(
  spacerangerOut = base_dir,
  processing = "filtered", 
  format = "h5",           
  images = "lowres",       
  bin_size = "008"         
) |> import()

# colnames(colData(spe))

metadata = read_parquet(here("other_data", "P5CRC_Metadata.parquet"))
metadata = metadata[metadata$tissue == '1',]
cd <- as.data.frame(colData(spe))
cd <- cd %>%
  left_join(
    metadata[, c("barcode", "tissue", "DeconvolutionClass", "DeconvolutionLabel1")],
    by = c("barcode")
  )
colData(spe) <- DataFrame(cd)

run_outlier <- function(spe, save_name) {
  colnames(colData(spe))
  spe <- spe[, spe$in_tissue == 1]
  
  # change from gene id to gene names
  rownames(spe) <- rowData(spe)$Symbol
  
  # identifying the mitochondrial transcripts
  is.mito <- rownames(spe)[grepl("^MT-", rownames(spe))]
  
  # calculating QC metrics for each spot using scuttle
  spe <- scuttle::addPerCellQCMetrics(spe, subsets = list(Mito = is.mito))
  colnames(colData(spe))
  
  print("Starting lib size")
  # library size
  spe <- localOutliers(spe,
                       metric = "sum",
                       direction = "lower",
                       log = TRUE,
                       workers = -1
  )
  
  print("Starting UQ genes")
  # unique genes
  spe <- localOutliers(spe,
                       metric = "detected",
                       direction = "lower",
                       log = TRUE,
                       workers = -1
  )
  
  print("Starting MT %")
  # mitochondrial percent
  spe <- localOutliers(spe,
                       metric = "subsets_Mito_percent",
                       direction = "higher",
                       log = FALSE,
                       workers = -1
  )
  
  # combine all outliers into "local_outliers" column
  spe$local_outliers <- as.logical(spe$sum_outliers) |
    as.logical(spe$detected_outliers) |
    as.logical(spe$subsets_Mito_percent_outliers)
  
  saveRDS(spe$local_outliers, save_name)
}  
  
run_outlier(spe, "all_outliers_P5CRC.rds")

keep <- colData(spe)$DeconvolutionClass == "singlet" &
  !is.na(colData(spe)$DeconvolutionLabel1)

spe_filtered <- spe[, keep]
run_outlier(spe_filtered, "deconv_outliers_P5CRC.rds")