suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(grid)
  library(SpotSweeper)
  library(SpatialExperiment)
  library(DropletUtils)
  library(here)
  library(VisiumIO)
  library(arrow)
  library(escheR)
  library(ggrastr)
})

# -------------------------
# User-editable settings
# -------------------------
na_label     <- "NA"   # used only if there are missing cell types
deconv       <- FALSE  
base_dir     <- here("Visium_HD_Human_Colon_Cancer_P1_binned_outputs")

# -------------------------
# Input data
# -------------------------
spe <- TENxVisiumHD(
  spacerangerOut = base_dir,
  processing = "filtered", 
  format = "h5",           
  images = "lowres",       
  bin_size = "008"         
) |> import()

metadata = read_parquet(here("other_data", "P1CRC_Metadata.parquet"))
metadata = metadata[metadata$tissue == '1',]

rownames(spe) <- rowData(spe)$Symbol
is.mito <- rownames(spe)[grepl("^MT-", rownames(spe))]
spe <- scuttle::addPerCellQCMetrics(spe, subsets = list(Mito = is.mito))
cd <- as.data.frame(colData(spe))
cd$sum_log <- log1p(cd$sum)
cd$detected_log <- log1p(cd$detected)

cd <- cd %>%
  left_join(
    metadata[, c("barcode", "tissue", "DeconvolutionClass", "DeconvolutionLabel1")],
    by = c("barcode")
  )
colData(spe) <- DataFrame(cd)

if (deconv) {
  keep <- colData(spe)$DeconvolutionClass == "singlet" &
    !is.na(colData(spe)$DeconvolutionLabel1)
  spe_filtered <- spe[, keep]
  
  cd <- as.data.frame(colData(spe_filtered))
  outliers <- readRDS("deconv_outliers_P1CRC.rds")
  cd$outliers <- outliers
  CD_df <- as.data.frame(cd)
} else {
  outliers <- readRDS("all_outliers_P1CRC.rds")
  cd$outliers <- outliers
  CD_df <- as.data.frame(cd)
}

CD_df$DeconvolutionLabel1[is.na(CD_df$DeconvolutionLabel1)] <- "NA"

test_outlier_enrichment <- function(df, cell_type) {
  # Build 2x2 contingency table
  in_type <- df$DeconvolutionLabel1 == cell_type
  
  tbl <- matrix(
    c(
      sum(df$outliers[in_type] == 1, na.rm = TRUE),   # outliers in chosen type
      sum(df$outliers[in_type] == 0, na.rm = TRUE),   # non-outliers in chosen type
      sum(df$outliers[!in_type] == 1, na.rm = TRUE),  # outliers in others
      sum(df$outliers[!in_type] == 0, na.rm = TRUE)   # non-outliers in others
    ),
    nrow = 2,
    byrow = TRUE
  )
  
  # One-sided Fisher's exact test
  test <- fisher.test(tbl, alternative = "greater")
  
  return(list(
    p_value = test$p.value,
    odds_ratio = test$estimate,
    table = tbl
  ))
}

test_celltype_qc <- function(df, cell_type) {
  
  # Define groups
  in_type <- df$DeconvolutionLabel1 == cell_type
  
  # Extract vectors and remove NAs
  sumlog_in <- df$sum_log[in_type]
  sumlog_out <- df$sum_log[!in_type]
  
  mito_in <- df$subsets_Mito_percent[in_type]
  mito_out <- df$subsets_Mito_percent[!in_type]
  
  sumlog_in <- sumlog_in[!is.na(sumlog_in)]
  sumlog_out <- sumlog_out[!is.na(sumlog_out)]
  
  mito_in <- mito_in[!is.na(mito_in)]
  mito_out <- mito_out[!is.na(mito_out)]
  
  # Wilcoxon rank-sum tests
  # H1: chosen cell type has LOWER sum_log
  sumlog_test <- wilcox.test(
    sumlog_in,
    sumlog_out,
    alternative = "less"
  )
  
  # H1: chosen cell type has HIGHER mito %
  mito_test <- wilcox.test(
    mito_in,
    mito_out,
    alternative = "greater"
  )
  
  return(list(
    
    sum_log = list(
      p_value = sumlog_test$p.value,
      median_in_type = median(sumlog_in),
      median_other = median(sumlog_out)
    ),
    
    mito_percent = list(
      p_value = mito_test$p.value,
      median_in_type = median(mito_in),
      median_other = median(mito_out)
    )
    
  ))
}
