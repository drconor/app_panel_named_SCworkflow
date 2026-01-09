#!/usr/bin/env Rscript

# Wrapper script to parse App Panel parameters and render the RMD
# Converts underscore parameter names to dot notation for R functions

suppressPackageStartupMessages({
  library(optparse)
  library(rmarkdown)
})

## Define all command-line options matching App Panel parameters
option_list <- list(
  # Process Raw Data parameters
  make_option("--organism", type="character", default="Mouse",
              help="Organism: Human or Mouse [default: %default]"),
  make_option("--sample_metadata_table", type="character", 
              default="",
              help="Path to sample metadata file (auto-discover if empty) [default: auto-discover]"),
  make_option("--sample_name_column", type="character", default="Sample_Name",
              help="Column name for sample identifiers [default: %default]"),
  make_option("--rename_col", type="character", default="Rename",
              help="Column name for new sample names [default: %default]"),
  make_option("--keep", type="character", default="True",
              help="Keep matching samples [default: %default]"),
  make_option("--file_filter_regex", type="character", default="",
              help="Regex pattern for filtering"),
  make_option("--split_h5", type="character", default="False",
              help="Split H5 files [default: %default]"),
  make_option("--cell_hash", type="character", default="False",
              help="Cell hashing enabled [default: %default]"),
  make_option("--do_normalize_data", type="character", default="True",
              help="Normalize data [default: %default]"),
  
  # Filter QC parameters
  make_option("--min_cells", type="character", default="20",
              help="Min cells per gene [default: %default]"),
  make_option("--filter_vdj_genes", type="character", default="False",
              help="Filter VDJ genes [default: %default]"),
  make_option("--nfeature_limits_lower", type="character", default="",
              help="nFeature lower limit"),
  make_option("--nfeature_limits_upper", type="character", default="",
              help="nFeature upper limit"),
  make_option("--mad_nfeature_limits_lower", type="character", default="5",
              help="nFeature MAD lower [default: %default]"),
  make_option("--mad_nfeature_limits_upper", type="character", default="5",
              help="nFeature MAD upper [default: %default]"),
  make_option("--ncounts_limits_lower", type="character", default="",
              help="nCount lower limit"),
  make_option("--ncounts_limits_upper", type="character", default="",
              help="nCount upper limit"),
  make_option("--mad_ncounts_limits_lower", type="character", default="5",
              help="nCount MAD lower [default: %default]"),
  make_option("--mad_ncounts_limits_upper", type="character", default="5",
              help="nCount MAD upper [default: %default]"),
  make_option("--mitoch_limits_upper", type="character", default="25",
              help="Mitochondrial upper limit [default: %default]"),
  make_option("--mad_mitoch_limits_upper", type="character", default="3",
              help="Mitochondrial MAD upper [default: %default]"),
  make_option("--mad_complexity_limits_lower", type="character", default="5",
              help="Complexity MAD lower [default: %default]"),
  make_option("--n_topgenes", type="character", default="20",
              help="Top N genes [default: %default]"),
  make_option("--mad_topNgenes_limits_lower", type="character", default="5",
              help="Top N genes MAD lower [default: %default]"),
  make_option("--mad_topNgenes_limits_upper", type="character", default="5",
              help="Top N genes MAD upper [default: %default]"),
  make_option("--do_doublets_filter", type="character", default="True",
              help="Filter doublets [default: %default]"),
  
  # Combine & Normalize parameters
  make_option("--npcs", type="character", default="21",
              help="Number of PCs [default: %default]"),
  make_option("--sct_level", type="character", default="Merged",
              help="SCT level [default: %default]"),
  make_option("--vars_to_regress", type="character", default="percent.mt",
              help="Variables to regress [default: %default]"),
  make_option("--nfeatures", type="character", default="2000",
              help="Number of variable features [default: %default]"),
  make_option("--selection_method", type="character", default="vst",
              help="Variable features method [default: %default]"),
  make_option("--draw_umap", type="character", default="True",
              help="Draw UMAP [default: %default]"),
  make_option("--draw_tsne", type="character", default="True",
              help="Draw tSNE [default: %default]"),
  make_option("--seed_for_pca", type="character", default="42",
              help="PCA seed [default: %default]"),
  make_option("--seed_for_tsne", type="character", default="1",
              help="tSNE seed [default: %default]"),
  make_option("--seed_for_umap", type="character", default="42",
              help="UMAP seed [default: %default]"),
  make_option("--clust_res_low", type="character", default="0.2",
              help="Clustering resolution low [default: %default]"),
  make_option("--clust_res_high", type="character", default="1.2",
              help="Clustering resolution high [default: %default]"),
  make_option("--clust_res_bin", type="character", default="0.2",
              help="Clustering resolution step [default: %default]"),
  make_option("--var_threshold", type="character", default="0.1",
              help="Variance threshold [default: %default]"),
  make_option("--jackstraw", type="character", default="False",
              help="Run JackStraw [default: %default]"),
  make_option("--jackstraw_dims", type="character", default="5",
              help="JackStraw dimensions [default: %default]"),
  make_option("--project_name", type="character", default="scRNAProject",
              help="Project name [default: %default]")
)

opt_parser <- OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

## Helper functions
str_to_bool <- function(x) {
  if (is.null(x) || x == "" || tolower(x) == "false" || tolower(x) == "f") {
    return(FALSE)
  } else if (tolower(x) == "true" || tolower(x) == "t") {
    return(TRUE)
  } else {
    return(as.logical(x))
  }
}

str_to_num_or_na <- function(x) {
  if (is.null(x) || x == "" || toupper(x) == "NA") {
    return(NA)
  } else {
    return(as.numeric(x))
  }
}

str_to_vector <- function(x) {
  if (is.null(x) || x == "") {
    return(c())
  } else {
    # Split by comma and trim whitespace
    return(trimws(unlist(strsplit(x, ","))))
  }
}

## Auto-discover metadata file from /data
auto_discover_metadata <- function() {
  cat("Auto-discovering metadata file from /data...\n")
  
  # Search for .txt or .csv files recursively in ../data
  metadata_files <- list.files(
    path = "../data", 
    pattern = "\\.(txt|csv)$", 
    full.names = TRUE, 
    recursive = TRUE,
    ignore.case = TRUE
  )
  
  if (length(metadata_files) == 0) {
    cat("  No metadata files found (.txt or .csv)\n")
    return(NULL)
  }
  
  # Prefer files with "metadata" or "sample" in the name
  priority_files <- metadata_files[grepl("metadata|sample", metadata_files, ignore.case = TRUE)]
  
  if (length(priority_files) > 0) {
    selected_file <- priority_files[1]
  } else {
    selected_file <- metadata_files[1]
  }
  
  cat("  Found metadata file:", selected_file, "\n")
  return(selected_file)
}

# Auto-discover metadata if not provided or empty
if (is.null(opt$sample_metadata_table) || opt$sample_metadata_table == "") {
  opt$sample_metadata_table <- auto_discover_metadata()
}

cat("=== SCWorkflow Analysis - Parameter Configuration ===\n\n")

## Create configuration list with converted parameter names (underscore to dot)
config <- list(
  # Process Raw Data (convert to dot notation for R functions)
  organism = opt$organism,
  sample.metadata.table = if(opt$sample_metadata_table == "") NULL else opt$sample_metadata_table,
  sample.name.column = if(opt$sample_name_column == "") NULL else opt$sample_name_column,
  rename.col = if(opt$rename_col == "") NULL else opt$rename_col,
  keep = str_to_bool(opt$keep),
  file.filter.regex = str_to_vector(opt$file_filter_regex),
  split.h5 = str_to_bool(opt$split_h5),
  cell.hash = str_to_bool(opt$cell_hash),
  do.normalize.data = str_to_bool(opt$do_normalize_data),
  
  # Filter QC
  min.cells = as.numeric(opt$min_cells),
  filter.vdj.genes = str_to_bool(opt$filter_vdj_genes),
  nfeature.limits = c(str_to_num_or_na(opt$nfeature_limits_lower), 
                      str_to_num_or_na(opt$nfeature_limits_upper)),
  mad.nfeature.limits = c(str_to_num_or_na(opt$mad_nfeature_limits_lower),
                          str_to_num_or_na(opt$mad_nfeature_limits_upper)),
  ncounts.limits = c(str_to_num_or_na(opt$ncounts_limits_lower),
                     str_to_num_or_na(opt$ncounts_limits_upper)),
  mad.ncounts.limits = c(str_to_num_or_na(opt$mad_ncounts_limits_lower),
                         str_to_num_or_na(opt$mad_ncounts_limits_upper)),
  mitoch.limits = c(NA, str_to_num_or_na(opt$mitoch_limits_upper)),
  mad.mitoch.limits = c(NA, str_to_num_or_na(opt$mad_mitoch_limits_upper)),
  complexity.limits = c(NA, NA),
  mad.complexity.limits = c(str_to_num_or_na(opt$mad_complexity_limits_lower), NA),
  topNgenes.limits = c(NA, NA),
  mad.topNgenes.limits = c(str_to_num_or_na(opt$mad_topNgenes_limits_lower),
                           str_to_num_or_na(opt$mad_topNgenes_limits_upper)),
  n.topgnes = as.numeric(opt$n_topgenes),  
  do.doublets.fitler = str_to_bool(opt$do_doublets_filter),  
  
  # Combine & Normalize
  npcs = as.numeric(opt$npcs),
  SCT.level = opt$sct_level,
  vars.to.regress = str_to_vector(opt$vars_to_regress),
  nfeatures = as.numeric(opt$nfeatures),
  low.cut = 0.1,  # Fixed value from original
  high.cut = 8,  # Fixed value from original
  low.cut.disp = 1,  # Fixed value from original
  high.cut.disp = 100000,  # Fixed value from original
  selection.method = opt$selection_method,
  only.var.genes = FALSE,  # Fixed value from original 
  draw.umap = str_to_bool(opt$draw_umap),
  draw.tsne = str_to_bool(opt$draw_tsne),
  seed.for.pca = as.numeric(opt$seed_for_pca),
  seed.for.tsne = as.numeric(opt$seed_for_tsne),
  seed.for.umap = as.numeric(opt$seed_for_umap),
  clust.res.low = as.numeric(opt$clust_res_low),
  clust.res.high = as.numeric(opt$clust_res_high),
  clust.res.bin = as.numeric(opt$clust_res_bin),
  methods.pca = NULL,  # Fixed value from original
  var.threshold = as.numeric(opt$var_threshold),
  jackstraw = str_to_bool(opt$jackstraw),
  jackstraw.dims = as.numeric(opt$jackstraw_dims),
  exclude.sample = NULL,  # Fixed value from original
  project.name = opt$project_name,
  cell.hashing.data = FALSE  # Fixed value from original
)

# Print configuration summary
cat("Configuration Summary:\n")
cat("  Organism:", config$organism, "\n")
cat("  Normalize data:", config$do.normalize.data, "\n")
cat("  Min cells per gene:", config$min.cells, "\n")
cat("  Number of PCs:", config$npcs, "\n")
cat("  Project name:", config$project.name, "\n\n")

# Save configuration to RDS for the RMD to read
saveRDS(config, file = "../scratch/config.rds")
cat("Configuration saved to /scratch/config.rds\n\n")

# Render the RMarkdown file
cat("=== Rendering RMarkdown Report ===\n")
rmarkdown::render(
  input = "SCWorkflow-QC.Rmd",
  output_file = "../results/SCWorkflow-QC-Report.html",
  output_dir = "../results"
)

cat("\n=== Analysis Complete ===\n")
cat("Report saved to: ../results/SCWorkflow-QC-Report.html\n")
