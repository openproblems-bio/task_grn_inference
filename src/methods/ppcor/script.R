library(ppcor)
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
for k in a.layers:  # dense: R anndata fails on sparse dimnames; script densifies anyway
    if hasattr(a.layers[k], 'toarray'): a.layers[k] = a.layers[k].toarray()
a.write_h5ad('%s')", path, tmp))
  anndata::read_h5ad(tmp)
}
library(anndata)
library(dplyr)

## VIASH START
par <- list(
  input_train = 'resources_test/task_grn_inference/op/train.anndata.zarr',
  output = 'output/ppcor.h5ad',
  input_tf_all = 'resources_test/task_grn_inference/prior/tf_all.csv',
  max_n_links = 50000,
  max_cells = 25000
)
## VIASH END
args <- commandArgs(trailingOnly = TRUE)

for (i in seq_along(args)) {
  if (args[i] == "--rna" && (i+1) <= length(args)) {
    par$input_train <- args[i+1]
  } else if (args[i] == "--prediction" && (i+1) <= length(args)) {
    par$output <- args[i+1]
  } else if (args[i] == "--layer" && (i+1) <= length(args)) {
    par$layer <- args[i+1]
  }
}



# input expression data
tf_names <- scan(par$input_tf_all, what = "", sep = "\n")

ad <- read_zarr(par$input_train)
dataset_id = ad$uns$dataset_id

# Determine which layer to use: prefer 'normalized', then 'lognorm', 'X_norm', else error
if (!is.null(ad$layers[["normalized"]])) {
  layer <- "normalized"
} else if (!is.null(ad$layers[["lognorm"]])) {
  layer <- "lognorm"
} else if (!is.null(ad$layers[["X_norm"]])) {
  layer <- "X_norm"
} else {
  stop(paste0("Error in dataset '", dataset_id, "': Neither 'lognorm' nor 'X_norm' layer found in AnnData object."))
}

# Get expression data
if (is.null(layer)) {
  inputExpr <- ad$X
} else {
  inputExpr <- ad$layers[[layer]]
  # If the specified layer doesn't exist, throw error
  if (is.null(inputExpr)) {
    stop(paste0("Error in dataset '", dataset_id, "': Layer '", layer, "' not found in AnnData object."))
  }
}

# Additional check to ensure we have data
if (is.null(inputExpr)) {
  stop(paste0("Error in dataset '", dataset_id, "': Could not extract expression data from AnnData object. Both X and specified layer are NULL."))
}

geneNames <- colnames(inputExpr)
colnames(inputExpr) <- c(geneNames)
X <- as.matrix(inputExpr)

# Subsample cells if too many — pcor is O(n_cells^2) in memory
MAX_CELLS <- par$max_cells
if (nrow(X) > MAX_CELLS) {
  set.seed(42)
  X <- X[sample(nrow(X), MAX_CELLS), ]
  cat(sprintf("Subsampled to %d cells for ppcor\n", MAX_CELLS))
}

# Run GRN inference method
pcorResults = pcor(x = X, method="pearson")

# Save results
df = data.frame(
    index = 1:length(pcorResults$estimate),
    source = geneNames[c(row(pcorResults$estimate))],
    target = geneNames[c(col(pcorResults$estimate))],
    weight = c(pcorResults$estimate)
)
df <- df[order(df$weight, decreasing=TRUE),]

# Remove self-interactions
df_filtered <- df[df$source != df$target,]

# Filter to keep only connections where the source is a TF
df_filtered <- df_filtered %>% filter(source %in% tf_names)

# Reset index
df_filtered$index = 1:nrow(df_filtered)

# Keep top links
net <- head(df_filtered, par$max_n_links)

# Save results

cat("Output GRN\n")
print(head(net))
net$weight <- as.character(net$weight)
if (!is.data.frame(net)) {
    stop("Error: 'net' is not a dataframe")
}


output <- AnnData(
  X = matrix(nrow = 0, ncol = 0),
  uns = list(
    method_id = "ppcor",
    dataset_id = dataset_id,
    prediction = net[, c("source", "target", "weight")]
  )
)

print(output)
reticulate::r_to_py(output)$write_zarr(par$output)
print("Finished.")
