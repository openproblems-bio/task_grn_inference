import os
import pandas as pd
import numpy as np
import anndata as ad
import scanpy as sc
from tqdm import tqdm
from scipy.stats import spearmanr
from sklearn.preprocessing import StandardScaler
import scanpy as sc 
import sys

## VIASH START
par = {
    'input_train': 'resources_test/task_grn_inference/op/train.anndata.zarr',
    'input_rna_all': 'resources_test/task_grn_inference/op/rna_all.anndata.zarr',
    'input_tf_all': 'resources_test/task_grn_inference/prior/tf_all.csv',
    'output': 'output/positive_control.anndata.zarr',
    'max_n_links': 50000,
    'seed': 32,
}
meta = {
    'resources_dir': 'src/utils',
    'name': 'positive_control',
}
## VIASH END
sys.path.append(meta["resources_dir"])
from util import parse_args, corr_net, manage_layer
par = parse_args(par)

if __name__ == '__main__':
    adata = ad.read_zarr(par["input_rna_all"])
    par['layer'] = manage_layer(adata, par)
    tf_all = np.loadtxt(par["input_tf_all"], dtype=str)
    dataset_id = adata.uns['dataset_id']
    net = corr_net(adata, tf_all, par)
    print('Shape of the network:', net.shape)
    print(net.sort_values('weight', ascending=False, key=abs).head(10))

    print('Output GRN')
    net = net.astype(str)
    output = ad.AnnData(
        X=None,
        uns={
            "method_id": meta['name'],
            "dataset_id": adata.uns['dataset_id'],
            "prediction": net[["source", "target", "weight"]]
        }
    )
    output.write_zarr(par['output'])
