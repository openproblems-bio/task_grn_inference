import os
import sys
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

## VIASH START
par = {
    "input_train": "resources_test/task_grn_inference/op/train.anndata.zarr",
    "input_tf_all": "resources_test/task_grn_inference/prior/tf_all.csv",
    "output": "output/geneformer/prediction.anndata.zarr",
    "model": "Geneformer-V2-104M",
    
    "max_n_links": 50000,
    "batch_size": 16,
    "temp_dir": "output/geneformer",
    "file_dir": "src/methods/geneformer",
    "num_genes": 5000,
    "max_cells": 2000,
}
meta = {'resources_dir': 'src/methods/geneformer', 'name': 'geneformer'}
sys.path.append('src/utils')  # util.py (local runs)
## VIASH END

sys.path.append(meta["resources_dir"])
from util import parse_args, efficient_melting
from helper import main

par = parse_args(par)

if __name__ == "__main__":
    dataset_id = ad.read_zarr(par['input_train']).uns['dataset_id']
    net = main(par)
    output = ad.AnnData(
        X=None,
        uns={
            "method_id": "geneformer",
            "dataset_id": dataset_id,
            "prediction": net[["source", "target", "weight", "cell_type"]],
        },
    )
    output.write_zarr(par["output"])
