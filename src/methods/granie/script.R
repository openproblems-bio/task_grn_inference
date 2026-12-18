set.seed(42)
options(future.globals.maxSize = 8 * 1024^3)  # 8 GiB — needed for large datasets (e.g. DOGMA 79k cells)
# anndata.zarr -> temporary h5ad, read with the usual anndata::read_h5ad
read_zarr <- function(path) {
  tmp <- tempfile(fileext = ".h5ad")
  # string columns -> object: anndata 0.10 cannot write pandas string arrays to h5ad
  reticulate::py_run_string(sprintf("import anndata as ad
a = ad.read_zarr('%s')
for d in (a.obs, a.var):
    d.index = d.index.astype(object)
    for c in d.columns:
        s = d[c]
        if s.dtype == 'category': d[c] = s.cat.set_categories(s.cat.categories.astype(object))
        elif s.dtype == 'string': d[c] = s.astype(object)
a.write_h5ad('%s')", path, tmp))
  anndata::read_h5ad(tmp)
}
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Signac))
suppressPackageStartupMessages(library(Matrix))
library(GRaNIEverse)
library(GRaNIE)
suppressPackageStartupMessages(library(qs))
suppressPackageStartupMessages(library(BSgenome.Hsapiens.UCSC.hg38))
suppressPackageStartupMessages(library(EnsDb.Hsapiens.v86))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(SummarizedExperiment))

# library(zellkonverter)


suppressPackageStartupMessages(library(reticulate))
# reticulate::install_miniconda()
suppressPackageStartupMessages(library(anndata))
# py_install("anndata")
# anndata <- import("anndata")


## VIASH START
par <- list(
  input_train = "resources_test/task_grn_inference/op/train.anndata.zarr",
  input_train_atac = "resources_test/task_grn_inference/op/train_atac.anndata.zarr",
  preprocessing_clusteringMethod = 1, # Seurat::FindClusters: (1 = original Louvain algorithm, 2 = Louvain algorithm with multilevel refinement, 3 = SLM algorithm, 4 = Leiden algorithm)
  preprocessing_clusterResolution = 14, # Typically between 5 and 20
  preprocessing_RNA_nDimensions = 50, # Default 50
  genomeAssembly = "hg38",
  GRaNIE_corMethod = "spearman",
  GRaNIE_includeSexChr = TRUE,
  GRaNIE_promoterRange = 250000,
  GRaNIE_TF_peak_fdr_threshold = 0.2,
  GGRaNIE_peak_gene_fdr_threshold = 0.2,
  num_workers = 4,
  peak_gene = "output/granie/peak_gene.csv", # not yet implemented, should I?
  output= "output/granie/h5ad",
  useWeightingLinks = FALSE,
  forceRerun = TRUE,
  temp_dir = "output/granie/"
)
## VIASH END

args <- commandArgs(trailingOnly = TRUE)
for (i in seq_along(args)) {
  if (args[i] == "--rna" && (i+1) <= length(args)) {
    par$input_train <- args[i+1]
  } else if (args[i] == "--atac" && (i+1) <= length(args)) {
    par$input_train_atac <- args[i+1]
  } 
  else if (args[i] == "--prediction" && (i+1) <= length(args)) {
    par$output <- args[i+1]
  } else if (args[i] == "--temp_dir" && (i+1) <= length(args)) {
    par$temp_dir <- args[i+1]
  }
}

cat("Content of par list:")
str(par)

#### STANDARD ASSIGNMENTS ###
file_seurat = paste0(par$temp_dir, "/seurat_granie.qs")


if (!dir.exists(par$temp_dir)) {
  dir.create(par$temp_dir, recursive = TRUE)
}


#########################
# Downloading resources #
#########################
file_hocomoco_v12 = "https://s3.embl.de/zaugg-web/GRaNIE/TFBS/hg38/PWMScan_HOCOMOCOv12_H12INVIVO.tar.gz"
destfile <- paste0(par$temp_dir, "/PWMScan_HOCOMOCOv12_H12INVIVO.tar.gz")
if (!file.exists(destfile)) {
  options(timeout = 1200)
  download.file(file_hocomoco_v12, destfile)
}
# Define the directory to extract the files to
exdir <- paste0(par$temp_dir, "/PWMScan_HOCOMOCOv12_H12INVIVO") 
GRaNIE_TFBSFolder = paste0(exdir, "/H12INVIVO")
if (!file.exists(GRaNIE_TFBSFolder)) {
  untar(destfile, exdir = exdir)
}

if (par$genomeAssembly == "hg38"){
  file_RNA_URL = "https://s3.embl.de/zaugg-web/GRaNIEverse/features_RNA_hg38.tsv.gz"

} else if (par$genomeAssembly == "mm10") {
  file_RNA_URL = "https://s3.embl.de/zaugg-web/GRaNIEverse/features_RNA_mm10.tsv.gz"
}

file_RNA <- paste0(par$temp_dir, "/features_RNA_", par$genomeAssembly, ".tsv.gz")
if (!file.exists(file_RNA)) {
  options(timeout = 1200)
  download.file(file_RNA_URL, file_RNA)
}

print('Donwnloading resources finished')

###################
# Preprocess data #
###################

if (par$forceRerun | !file.exists(file_seurat)) {
 # read rna 
  adata <- read_zarr(par$input_train)
  if (is.null(adata$X)) { py <- reticulate::r_to_py(adata); py$X <- py$layers$get('counts')$astype('float64') }  # int counts -> X
  dataset_id <- adata$uns$dataset_id

  rna <- t(adata$X)  # Transpose to match R's column-major order
  rna <- Matrix(rna)
  rownames(rna) <- adata$var_names
  colnames(rna) <- adata$obs_names

 seurat_object <- CreateSeuratObject(count = rna, project = "PBMC", min.cells = 1, min.features = 1, assay = "RNA")
 
 print('Seurat object created for rna')
 # RangedSummarizedExperiment for atac
  adata <- read_zarr(par$input_train_atac)
  if (is.null(adata$X)) { py <- reticulate::r_to_py(adata); py$X <- py$layers$get('counts')$astype('float64') }  # int counts -> X
  counts <- t(adata$X)  # Transpose to match R's column-major order
  rownames(counts) <- rownames(adata$var)
  colnames(counts) <- rownames(adata$obs)
  colData <- as.data.frame(adata$obs)
  atac <- SummarizedExperiment(
    assays = list(counts = Matrix(counts)),
    colData = colData,
    # rowData = rowData
    rowRanges = GRanges(adata$var$seqname,
    IRanges(adata$var$ranges))
  )

rownames(atac) <- paste(as.character(seqnames(atac)), as.character(ranges(atac)), sep=':')
print('Seurat object created for atac')
 
 # Extract counts and metadata from the RangedSummarizedExperiment
  atac_counts <- assays(atac)$counts
  
  rownames(atac_counts) =  paste0(seqnames(rowRanges(atac)) %>% as.character(), ":", start(rowRanges(atac)), "-", end(rowRanges(atac)))
  
  # Create a ChromatinAssay
  chrom_assay <- CreateChromatinAssay(
   counts = atac_counts,
   sep = c(":", "-"),
   genome = 'hg38',
   fragments = NULL,
   min.cells = 1,
   min.features = 1,
   colData = DataFrame(colData(atac))
  )
  print('ChromatinAssay created')
  
  annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
    
  print('Annotations created')
  
  seqlevelsStyle(annotations) <- "UCSC"
  genome(annotations) <- par$genomeAssembly
  Annotation(chrom_assay) <- annotations
 
  # Unify cells
  # Identify the common cells between the RNA and ATAC assays
  common_cells <- intersect(colnames(seurat_object[["RNA"]]), colnames(chrom_assay))
  
  # Subset RNA object first (so the Seurat object only contains common cells)
  seurat_object <- subset(seurat_object, cells = common_cells)
  # Subset the Seurat object to include only the common cells
  chrom_assay <- subset(chrom_assay, cells = common_cells)

  seurat_object[["peaks"]] = chrom_assay
  
  stopifnot(identical(colnames(seurat_object), colnames(seurat_object[["RNA"]])))
  stopifnot(identical(colnames(seurat_object), colnames(seurat_object[["peaks"]])))
  
  # Save dataset_id in Seurat object metadata
  seurat_object@misc$dataset_id <- dataset_id
  qs::qsave(seurat_object, paste0(par$temp_dir, "seurat_granie.qs" ) )
    
} else {

  seurat_object = qs::qread(file_seurat)
  # Retrieve dataset_id from Seurat object if it was saved previously
  if (!is.null(seurat_object@misc$dataset_id)) {
    dataset_id <- seurat_object@misc$dataset_id
  } else {
    # If not found in Seurat object, read from original RNA file
    adata <- read_zarr(par$input_train)
    if (is.null(adata$X)) { py <- reticulate::r_to_py(adata); py$X <- py$layers$get('counts')$astype('float64') }  # int counts -> X
    dataset_id <- adata$uns$dataset_id
  }
  
}

output_seuratProcessed = paste0(par$temp_dir, "/seuratObject.qs")

print('Preprocessing finished')
###################
# Preprocess data #
###################

# Take output from preprocessing steps
GRaNIE_file_peaks = paste0(par$temp_dir, "/atac.pseudobulkFromClusters_res", par$preprocessing_clusterResolution, "_mean.tsv.gz")
GRaNIE_file_rna = paste0(par$temp_dir, "/rna.pseudobulkFromClusters_res", par$preprocessing_clusterResolution, "_mean.tsv.gz")
GRaNIE_file_metadata = paste0(par$temp_dir, "/metadata_res", par$preprocessing_clusterResolution, "_mean.tsv.gz")

if (file.exists(GRaNIE_file_peaks) & file.exists(GRaNIE_file_metadata) & file.exists(GRaNIE_file_rna) & !par$forceRerun) {
  
  cat("Preprocessing skipped because all files already exist anf forceRerun = TRUE.")
  
} else {
  # Subsample to 20k cells to stay within GRaNIEverse's hardcoded 2 GiB future.globals limit
  max_cells <- 20000L
  if (ncol(seurat_object) > max_cells) {
    set.seed(42)
    keep <- sample(colnames(seurat_object), max_cells)
    seurat_object <- subset(seurat_object, cells = keep)
    cat(sprintf("Subsampled Seurat object to %d cells for GRaNIE\n", max_cells))
  }
  seurat_object = prepareSeuratData_GRaNIE(seurat_object, 
                                           outputDir = par$temp_dir,
                                           saveSeuratObject = TRUE,
                                           genome = par$genomeAssembly,
                                           assayName_RNA = "RNA", normRNA = "SCT", nDimensions_RNA = par$preprocessing_RNA_nDimensions, recalculateVariableFeatures = NULL,
                                           assayName_ATAC_raw = "peaks", 
                                           normATAC = "LSI", LSI_featureCutoff = "q0", nDimensions_ATAC = 50, dimensionsToIgnore_LSI_ATAC = 1,
                                           integrationMethod = "WNN", WNN_knn = 20,
                                           pseudobulk_source = "cluster",
                                           countAggregation = "mean",
                                           clusteringAlgorithm = par$preprocessing_clusteringMethod, 
                                           clusterResolutions = par$preprocessing_clusterResolution,
                                           minCellsPerCluster = 25,
                                           forceRerun = TRUE
      )
  
}

print('Data preprocessing finished')


##############
# Run GRaNIE #
##############

GRN = runGRaNIE(
  dir_output = par$temp_dir,
  datasetName = "undescribed",
  GRaNIE_file_peaks,
  GRaNIE_file_rna,
  GRaNIE_file_metadata,
  TFBS_source = "custom",
  TFBS_folder = GRaNIE_TFBSFolder,
  genomeAssembly = par$genomeAssembly,
  normalization_peaks = "none",
  idColumn_peaks = "peakID",
  normalization_rna = "none",
  idColumn_RNA = "ENSEMBL",
  includeSexChr = par$GRaNIE_includeSexChr,
  minCV = 0,
  minNormalizedMean_peaks = NULL,
  minNormalizedMean_RNA = NULL,
  minSizePeaks = 5,
  corMethod = par$GRaNIE_corMethod,
  promoterRange = par$GRaNIE_promoterRange,
  useGCCorrection = FALSE,
  TF_peak.fdr.threshold = par$GRaNIE_TF_peak_fdr_threshold,
  peak_gene.fdr.threshold = par$GRaNIE_peak_gene_fdr_threshold,
  runTFClassification = FALSE,
  runNetworkAnalyses = FALSE,
  nCores = 4,
  forceRerun = TRUE
)

# Post-process GRN
connections.df = getGRNConnections(GRN, 
                                   include_TF_gene_correlations = TRUE, 
                                   include_peakMetadata = TRUE, 
                                   include_TFMetadata = TRUE, 
                                   include_geneMetadata = TRUE)

final.df = connections.df %>%
  dplyr::select(TF.name, gene.name, TF_gene.r) %>%
  dplyr::rename(source = TF.name, target = gene.name)

if (par$useWeightingLinks) {
  final.df = dplyr::mutate(final.df, weight = abs(.data$TF_gene.r))
} else {
  final.df = dplyr::mutate(final.df, weight = 1)
}

net = final.df %>%
  dplyr::select(source, target, weight) 


cat("Output GRN\n")
print(head(net))
net$weight <- as.character(net$weight)
if (!is.data.frame(net)) {
    stop("Error: 'net' is not a dataframe")
}


cat("Dataset ID being saved:", dataset_id, "\n")

output <- AnnData(
  X = matrix(nrow = 0, ncol = 0),
  uns = list(
    method_id = "granie",
    dataset_id = dataset_id,
    prediction = net[, c("source", "target", "weight")]
  )
)

print(output)
cat("Checking output$uns$dataset_id:", output$uns$dataset_id, "\n")
reticulate::r_to_py(output)$write_zarr(par$output)
quit(status = 0)  # force clean exit before R/reticulate cleanup triggers harmless parse errors
