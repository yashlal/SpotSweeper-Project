# celltype_outlier_summary.R
#
# Creates:
#   1) Bar plot of number of outliers by cell type
#   2) Bar plot of percent of each cell type that are outliers
#   3) Bar plot of percent of the total sample in each cell type
#   4) A one-page text summary with total outliers and percent of total rows
#
# The same cell-type color palette is reused in every plot.
# Palette order is based on alphabetical cell-type levels, with any NA values
# recoded to "Unknown" and placed at the end.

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
celltype_col <- "DeconvolutionLabel1"
outlier_col  <- "outliers"
na_label     <- "NA"   # used only if there are missing cell types
out_pdf      <- here("plots", "P5_celltype_outlier_summary_deconv.pdf")
deconv       <- TRUE  
base_dir     <- here("Visium_HD_Human_Colon_Cancer_P5_binned_outputs")

width        <- 10
height       <- 10

# -------------------------
# Input data
# -------------------------
# CD can be a DataFrame (e.g. from S4Vectors) or a data.frame.
# Convert it once to a plain data.frame.
spe <- TENxVisiumHD(
  spacerangerOut = base_dir,
  processing = "filtered", 
  format = "h5",           
  images = "lowres",       
  bin_size = "008"         
) |> import()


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
  spe_filtered <- spe[, keep]
  
  cd <- as.data.frame(colData(spe_filtered))
  outliers <- readRDS("deconv_outliers_P5CRC.rds")
  cd$outliers <- outliers
  CD_df <- as.data.frame(cd)
  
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
  CD_df <- as.data.frame(cd)
}


if (!celltype_col %in% names(CD_df)) {
  stop("Missing cell type column in CD: ", celltype_col)
}
if (!outlier_col %in% names(CD_df)) {
  stop("Missing outlier column in CD: ", outlier_col)
}

# -------------------------
# Helpers
# -------------------------
# Robust logical conversion for TRUE/FALSE columns that may be logical,
# character, or factor.
to_logical_safe <- function(x) {
  if (is.logical(x)) return(x)
  x_chr <- trimws(tolower(as.character(x)))
  x_chr %in% c("true", "t", "1", "yes", "y")
}

# Build a clean cell-type vector and a named color palette that is shared
# across all plots.
prepare_celltype_palette <- function(celltype_vec, na_label = "Unknown") {
  x <- as.character(celltype_vec)
  has_na <- anyNA(x)
  x[is.na(x)] <- na_label
  
  # Alphabetical ordering for the real cell types; Unknown (if present) is last.
  lev <- sort(unique(x))
  if (has_na && !(na_label %in% lev)) {
    lev <- c(lev, na_label)
  }
  
  pal <- setNames(grDevices::hcl.colors(length(lev), "Dark 3"), lev)
  
  list(
    values  = x,
    levels  = lev,
    palette = pal
  )
}

# -------------------------
# Shared palette levels
# -------------------------
palette_info <- prepare_celltype_palette(CD_df[[celltype_col]], na_label = na_label)
celltype_levels <- palette_info$levels
pal <- palette_info$palette

# -------------------------
# Prepare CD for summaries / plots
# -------------------------
CD_df[[celltype_col]] <- as.character(CD_df[[celltype_col]])
CD_df[[celltype_col]][is.na(CD_df[[celltype_col]])] <- na_label
CD_df[[celltype_col]] <- factor(CD_df[[celltype_col]], levels = celltype_levels)
CD_df[[outlier_col]] <- to_logical_safe(CD_df[[outlier_col]])

# Make an explicit factor-complete table of cell types so that zero-count
# groups still appear in the bar plots.
cd_counts_base <- CD_df %>%
  mutate(celltype = factor(.data[[celltype_col]], levels = celltype_levels)) %>%
  group_by(celltype) %>%
  summarise(
    total_rows = n(),
    outliers   = sum(.data[[outlier_col]], na.rm = TRUE),
    .groups    = "drop"
  ) %>%
  complete(
    celltype = factor(celltype_levels, levels = celltype_levels),
    fill = list(total_rows = 0, outliers = 0)
  ) %>%
  mutate(
    percent_outliers = ifelse(total_rows > 0, 100 * outliers / total_rows, 0),
    percent_total_sample = 100 * total_rows / nrow(CD_df)
  )

# -------------------------
# Summary numbers
# -------------------------
total_rows <- nrow(CD_df)
total_outliers <- sum(CD_df[[outlier_col]], na.rm = TRUE)
percent_total_outliers <- ifelse(total_rows > 0, 100 * total_outliers / total_rows, NA_real_)

# -------------------------
# Plot helpers
# -------------------------
make_bar_plot <- function(dat, yvar, title, ylab) {
  ggplot(dat, aes(x = celltype, y = .data[[yvar]], fill = celltype)) +
    geom_col(width = 0.8, color = NA) +
    scale_fill_manual(values = pal, drop = FALSE) +
    coord_flip() +
    labs(
      title = title,
      x = "Cell type",
      y = ylab
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold"),
      axis.text.y = element_text(size = 9)
    )
}

# -------------------------
# Bar plots
# -------------------------
p_count <- make_bar_plot(
  cd_counts_base,
  yvar = "outliers",
  title = "Number of Outliers by Cell Type",
  ylab = "Number of outliers"
)

p_percent_outliers <- make_bar_plot(
  cd_counts_base,
  yvar = "percent_outliers",
  title = "Percent of Each Cell Type That Are Outliers",
  ylab = "Percent outliers (%)"
)

p_percent_total <- make_bar_plot(
  cd_counts_base,
  yvar = "percent_total_sample",
  title = "Percent of Total Sample in Each Cell Type",
  ylab = "Percent of total rows (%)"
)

# -------------------------
# Save everything together in one PDF
# -------------------------
pdf(out_pdf, width = width, height = height)

print(p_count)
print(p_percent_outliers)
print(p_percent_total)

# Text summary page
grid.newpage()
grid.text(
  paste0(
    "Summary\n\n",
    "Total rows: ", total_rows, "\n",
    "Total outliers: ", total_outliers, "\n",
    "Percent of total rows that are outliers: ",
    format(round(percent_total_outliers, 2), nsmall = 2), "%\n"
  ),
  x = 0.5, y = 0.5,
  gp = gpar(fontsize = 18, fontface = "bold")
)

dev.off()

message("Saved PDF: ", out_pdf)