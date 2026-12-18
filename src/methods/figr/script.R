library(dplyr)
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
library(FNN)
library(chromVAR)
library(doParallel)
library(anndata)
library(FigR)
library(BSgenome.Hsapiens.UCSC.hg38)
library(SummarizedExperiment)


Sys.setenv("AWS_ACCESS_KEY_ID" = "",
           "AWS_SECRET_ACCESS_KEY" = "",
           "AWS_DEFAULT_REGION" = "us-west-2")  # Update to the correct region
# library(Seurat)
# install.packages("bspm", repos="https://cran.r-project.org") #TOOD: check this

## VIASH START
par <- list(
  input_train = "resources_test/task_grn_inference/op/train.anndata.zarr",
  input_train_atac = "resources_test/task_grn_inference/op/train_atac.anndata.zarr",
  temp_dir =  "output/figr/",
  cell_topic = "resources_test/grn_benchmark/prior/cell_topic_op.csv",
  num_workers = 5,
  n_topics = 48,
  peak_gene = "output/figr/peak_gene.csv",
  output= "output/figr/figr.h5ad"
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
  }
}

dir.create(par$temp_dir, recursive = TRUE, showWarnings = TRUE)

adata <- read_zarr(par$input_train)
if (is.null(adata$X)) { py <- reticulate::r_to_py(adata); py$X <- py$layers$get('counts')$astype('float64') }  # int counts -> X
dataset_id = adata$uns$dataset_id

# default local path
par$cell_topic <- paste0(par$temp_dir, sprintf("cell_topic_%s.csv", dataset_id))

# attempt to download via aws.s3
download_success <- FALSE
if (requireNamespace("aws.s3", quietly = TRUE)) {
  library(aws.s3)
  
  # S3 object key (relative to bucket)
  s3_object <- sprintf("resources/grn/grn_benchmark/prior/cell_topic_%s.csv", dataset_id)
  
  # download the file
  res <- save_object(
    object = s3_object, 
    bucket = "openproblems-data",
    file = par$cell_topic,
    use_https = TRUE, 
    check_region = FALSE
  )
  
  if (!is.null(res)) {
    download_success <- TRUE
    message("Downloaded cell_topic from S3")
  }
}

# fallback if download failed
if (!download_success) {
  par$cell_topic <- sprintf("resources/grn_benchmark/prior/cell_topic_%s.csv", dataset_id)
  message("Using local cell_topic file")
}

print(par$cell_topic)
# ensure par$cell_topic is a character string
if (!is.character(par$cell_topic) || length(par$cell_topic) != 1) {
  stop("par$cell_topic is not a valid string")
}

# check that the file exists
if (!file.exists(par$cell_topic)) {
  stop(paste("Error: cell_topic file does not exist at", par$cell_topic))
}

par$n_topics <- ncol(read.csv(par$cell_topic, row.names = 1))
print(sprintf("Number of topics: %d", par$n_topics))

# ---------------- create summary experiment for rna 

rna <- t(adata$X)  # Transpose to match R's column-major order
rna <- Matrix(rna)
rownames(rna) <- adata$var_names
colnames(rna) <- adata$obs_names


# ---------------- create summary experiment for atac 
adata <- read_zarr(par$input_train_atac)
if (is.null(adata$X)) { py <- reticulate::r_to_py(adata); py$X <- py$layers$get('counts')$astype('float64') }  # int counts -> X
counts <- t(adata$X)  # Transpose to match R's column-major order
rownames(counts) <- rownames(adata$var)
colnames(counts) <- rownames(adata$obs)
colData <- as.data.frame(adata$obs)

# rowData <- as.data.frame(adata$var)
atac <- SummarizedExperiment(
  assays = list(counts = Matrix(counts)),
  colData = colData,
  # rowData = rowData
  rowRanges = GRanges(adata$var$seqname,
  IRanges(adata$var$ranges))
)

rownames(atac) <- paste(as.character(seqnames(atac)), as.character(ranges(atac)), sep=':')

test_flag = FALSE
if (test_flag) {
  common_cells <- intersect(colnames(rna), colnames(atac))
  if (length(common_cells) > 2000) {
    selected_cells <- sample(common_cells, 2000)
  } else {
    selected_cells <- common_cells  # Keep all if less than 2000
  }
  rna <- rna[, selected_cells]
  atac <- atac[, selected_cells]
  print(dim(rna))
  print(dim(atac))


}
# ---------------- figr pipeline

colnames(atac) <- gsub("-", "", colnames(atac))
colnames(rna) <- gsub("-", "", colnames(rna))

cellknn_func <- function(par) {
  ## load cell topic probabilities and create cell-cluster matrix
  cell_topic <- read.csv(paste0(par$cell_topic), row.names = 1)
  print(dim(cell_topic))
  # Derive cell kNN using this
  cellkNN <- get.knn(cell_topic, k=par$n_topics)$nn.index
  rownames(cellkNN) <- rownames(cell_topic)
  saveRDS(cellkNN, paste0(par$temp_dir, "cellkNN.rds"))
}

## Step1: Peak-gene association testing
peak_gene_func <- function(par){
  
  common_cells <- intersect(colnames(atac), colnames(rna))
  rna = rna[,common_cells]
  atac = atac[,common_cells]
  print(dim(atac))
  print(dim(rna))
  cisCorr <- FigR::runGenePeakcorr(ATAC.se = atac,
                            RNAmat = rna,
                            genome = "hg38", # One of hg19, mm10 or hg38 
                            nCores = par$num_workers,
                            p.cut = NULL, # Set this to NULL and we can filter later
                            n_bg = 100)
  write.csv(cisCorr, paste0(par$temp_dir, "cisCorr.csv"), row.names = TRUE)
  write.csv(cisCorr, par$peak_gene, row.names = TRUE) # for the peak gene analysis later
}

## Step 2: create DORCs and smooth them 
dorc_genes_func <- function(par){
  cisCorr = read.csv(paste0(par$temp_dir, "cisCorr.csv"))
  cisCorr.filt <- cisCorr %>% filter(pvalZ <= 0.05)

  allGenes = unique(cisCorr.filt$Gene) 
  dorcMat <- getDORCScores(ATAC.se = atac, # Has to be same SE as used in previous step
                          dorcTab = cisCorr.filt,
                          geneList = allGenes,
                          nCores = par$num_workers)
  cellkNN = readRDS(paste0(par$temp_dir, "cellkNN.rds"))

  # Smooth dorc scores using cell KNNs (k=n_topics)
  n_topics = par$n_topics
  common_cells <- intersect(rownames(cellkNN), colnames(rna))

  cellkNN = cellkNN[common_cells,]
  dorcMat = dorcMat[,common_cells]
  rna <- rna[, common_cells]
  cat('cellKNN dim:', dim(cellkNN), '\n')
  cat('dorcMat dim:', dim(dorcMat), '\n')
  cat('rna dim:', dim(rna), '\n')
  cellkNN[cellkNN > ncol(dorcMat)] <- 1  # this is for test purposes
  dorcMat.s <- smoothScoresNN(NNmat = cellkNN, mat = dorcMat, nCores = par$num_workers) 
  cat('dorcMat.s completed')
  # Smooth RNA using cell KNNs
  # This takes longer since it's all genes
  matching_indices <- match(colnames(rna), rownames(cellkNN))
  cellkNN_ordered <- cellkNN[matching_indices, ]


  RNAmat.s <- smoothScoresNN(NNmat = cellkNN_ordered, mat = rna, nCores = par$num_workers)
  # RNAmat.s <- rna
  cat('RNAmat.s completed')
  # get peak gene connection
  write.csv(cisCorr.filt, paste0(par$temp_dir, "cisCorr.filt.csv"))
  saveRDS(RNAmat.s, paste0(par$temp_dir, "RNAmat.s.RDS"))
  saveRDS(dorcMat.s, paste0(par$temp_dir, "dorcMat.s.RDS"))
}

## TF-gene associations
tf_gene_association_func <- function(par){
  cisCorr.filt = read.csv(paste0(par$temp_dir, "cisCorr.filt.csv"))
  RNAmat.s = readRDS(paste0(par$temp_dir, "RNAmat.s.RDS"))
  dorcMat.s = readRDS(paste0(par$temp_dir, "dorcMat.s.RDS"))

  # - for test purposes
  zero_var_rows <- which(apply(dorcMat.s, 1, var, na.rm = TRUE) == 0)
  if (length(zero_var_rows) > 0) {
    dorcMat.s <- dorcMat.s[-zero_var_rows, ]  # Remove zero-variance rows
  }

  figR.d <- runFigRGRN(ATAC.se = atac, # Must be the same input as used in runGenePeakcorr()
                      dorcTab = cisCorr.filt, # Filtered peak-gene associations
                      genome = "hg38",
                      dorcMat = dorcMat.s,
                      rnaMat = RNAmat.s, 
                      nCores = par$num_workers)

  write.csv(figR.d, paste0(par$temp_dir, "figR.d.csv"))
}

extract_peak_gene_func <- function(par) {
  # Read the CSV file
  peak_gene_figr <- read.csv(paste0(par$temp_dir, "cisCorr.filt.csv"))
  
  # Calculate the number of peak ranges for each gene
  peak_gene_figr_n <- aggregate(PeakRanges ~ Gene, data = peak_gene_figr, length)
  
  # Calculate the max and median values
  max_peak_gene_figr_n <- max(peak_gene_figr_n$PeakRanges)
  median_peak_gene_figr_n <- median(peak_gene_figr_n$PeakRanges)
  
  # Print the results
  cat("In the peak-gene associations: number of CIS", length(unique(peak_gene_figr$PeakRanges)), 
      ", gene", length(unique(peak_gene_figr$Gene)), "\n")
  cat("Number of DORC genes", sum(peak_gene_figr_n$PeakRanges >= 10), "\n")
  
  # Select relevant columns and rename them
  peak_gene_figr <- peak_gene_figr[, c("PeakRanges", "Gene")]
  colnames(peak_gene_figr) <- c("peak", "target")
  
  # Write the result to a CSV file
  # if (par$peak_gene != ""){
  #   write.csv(peak_gene_figr, file = par$peak_gene, row.names = FALSE)
  # }
  
}

filter_net <- function(par) {
  # Read the CSV file
  net <- read.csv(paste0(par$temp_dir, "figR.d.csv"))

  # Filter those that have a Score of 0
  net <- subset(net, Score != 0)
  
  # Filter based on enrichment
  net <- subset(net, Enrichment.P < 0.05)
  
  # Filter based on correlation
  # net <- subset(net, Corr.P < 0.05)
  
  
  # Subset columns
  net <- net[, c("Motif", "DORC", "Score")]
  
  # Reset row names (equivalent to resetting the index in Python)
  rownames(net) <- NULL
  
  # Rename columns
  colnames(net) <- c("source", "target", "weight")
  
  # Write the result to a CSV file
  #TODO: make anndata and add dataset_id
  cat("Output GRN\n")
  print(head(net))
  net$weight <- as.character(net$weight)
  if (!is.data.frame(net)) {
      stop("Error: 'net' is not a dataframe")
  }

  output <- AnnData(
    X = matrix(nrow = 0, ncol = 0),
    uns = list(
      method_id = "figr",
      dataset_id = dataset_id,
      prediction = net[, c("source", "target", "weight")]
    )
  )

  print(output)
  print(par$output)
  print(output$uns$dataset_id)
  reticulate::r_to_py(output)$write_zarr(par$output)
  # reticulate::r_to_py(output)$write_zarr(par$output)
}




cellknn_func(par)
print('1: cellknn_func finished')
peak_gene_func(par)
print('2: peak_gene_func finished')
dorc_genes_func(par)
print('3: dorc_genes_func finished')
tf_gene_association_func(par)
print('4: tf_gene_association_func finished')
extract_peak_gene_func(par)
print('5: extract_peak_gene_func finished')
filter_net(par)