library(SpotSweeper)
library(SpatialExperiment)
library(DropletUtils)
library(here)
library(VisiumIO)
library(dplyr)
library(arrow)
library(escheR)
library(ggrastr)

deconv <- TRUE

suffix <- "all"
if (deconv) {
  suffix <- "deconv"
}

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

if (deconv) {
  metadata = read_parquet(here("other_data", "P5CRC_Metadata.parquet"))
  metadata = metadata[metadata$tissue == '1',]
  cd <- as.data.frame(colData(spe))
  cd <- cd %>%
    left_join(
      metadata[, c("barcode", "tissue", "DeconvolutionClass", "DeconvolutionLabel1")],
      by = c("barcode")
    )
  colData(spe) <- DataFrame(cd)
  
  keep <- colData(spe)$DeconvolutionClass == "singlet" &
    !is.na(colData(spe)$DeconvolutionLabel1)
  spe <- spe[, keep]
  
  cd <- as.data.frame(colData(spe))
  outliers <- readRDS("deconv_outliers_P5CRC.rds")
  cd$outliers <- outliers
  colData(spe) <- DataFrame(cd)
  
} else {
  metadata = read_parquet(here("other_data", "P5CRC_Metadata.parquet"))
  metadata = metadata[metadata$tissue == '1',]
  cd <- as.data.frame(colData(spe))
  cd <- cd %>%
    left_join(
      metadata[, c("barcode", "tissue", "DeconvolutionClass", "DeconvolutionLabel1")],
      by = c("barcode")
    )
  
  outliers <- readRDS("all_outliers_P5CRC.rds")
  cd$outliers <- outliers
  colData(spe) <- DataFrame(cd)
}

save_spe_celltypes_highres <- function(
    spe,
    filename = "visium_hd_celltypes.png",
    celltype_col = "DeconvolutionLabel1",
    outlier_col = "outliers",
    point_size = 0.25,     # small to avoid overlap
    outlier_size = 0.35,
    dpi = 800,             # high resolution
    width = 10,
    height = 10,
    y_reverse = TRUE
) {
  stopifnot(inherits(spe, "SpatialExperiment"))
  
  library(ggplot2)
  library(ggrastr)
  
  cd <- as.data.frame(colData(spe))
  
  if (!celltype_col %in% names(cd)) {
    stop("Missing cell type column: ", celltype_col)
  }
  if (!outlier_col %in% names(cd)) {
    stop("Missing outlier column: ", outlier_col)
  }
  
  coords <- as.data.frame(spatialCoords(spe))
  coords <- coords[, 1:2, drop = FALSE]
  colnames(coords) <- c("x", "y")
  
  df <- cbind(coords, cd)
  
  df[[celltype_col]] <- as.factor(df[[celltype_col]])
  
  lev <- levels(df[[celltype_col]])
  
  pal <- setNames(
    grDevices::hcl.colors(length(lev), "Dark 3"),
    lev
  )
  
  # ---- rasterized plot ----
  p <- ggplot(df, aes(x = x, y = y)) +
    ggrastr::geom_point_rast(
      aes(color = .data[[celltype_col]]),
      size = point_size,
      raster.dpi = dpi
    ) +
    scale_color_manual(values = pal, name = "Cell type") +
    coord_fixed()
  
  if (y_reverse) {
    p <- p + scale_y_reverse()
  }
  
  # ---- outliers overlay ----
  out <- df[df[[outlier_col]] %in% TRUE, ]
  
  if (nrow(out) > 0) {
    p <- p +
      geom_point(
        data = out,
        aes(x = x, y = y),
        inherit.aes = FALSE,
        shape = 1,
        color = "red",
        size = outlier_size,
        stroke = 0.4
      )
  }
  
  p <- p +
    theme_void() +
    theme(legend.position = "right") +
    guides(
      color = guide_legend(
        override.aes = list(size = 4)
      )
    )
  
  # ---- save only ----
  ggplot2::ggsave(
    filename = filename,
    plot = p,
    width = width,
    height = height,
    dpi = dpi,
    limitsize = FALSE
  )
  
  invisible(filename)
}

rownames(spe) <- rowData(spe)$Symbol

# identifying the mitochondrial transcripts
is.mito <- rownames(spe)[grepl("^MT-", rownames(spe))]

# calculating QC metrics for each spot using scuttle
spe <- scuttle::addPerCellQCMetrics(spe, subsets = list(Mito = is.mito))
cd <- as.data.frame(colData(spe))

cd$sum_log <- log1p(cd$sum)
cd$detected_log <- log1p(cd$detected)
colData(spe) <- DataFrame(cd)

save_spe_celltypes_highres(spe, here("plots", sprintf("P5_CRC_spotsweeper_%s.png", suffix)))

p <- plotQCmetrics(spe, metric = "sum_log", outliers = "outliers", point_size = 0.25, 
              colors = c("#1F77B4", "#FFD700"), stroke = 0.35) +
  ggtitle("Local Outliers against Total UMI Counts")
ggsave(here("plots", sprintf("P5_sum_log_outliers_%s.png", suffix)), plot = p)

p <- plotQCmetrics(spe, metric = "detected_log", outliers = "outliers", point_size = 0.25, 
              colors = c("#1F77B4", "#FFD700"), stroke = 0.35) +
  ggtitle("Local Outliers against # Detected Genes")
ggsave(here("plots", sprintf("P5_detected_log_outliers_%s.png", suffix)), plot = p)

p <- plotQCmetrics(spe, metric = "subsets_Mito_percent", outliers = "outliers", point_size = 0.25, 
              colors = c("#1F77B4", "#FFD700"), stroke = 0.35) +
  ggtitle("Local Outliers against Mito %")
ggsave(here("plots", sprintf("P5_mito_percent_outliers_%s.png", suffix)), plot = p)