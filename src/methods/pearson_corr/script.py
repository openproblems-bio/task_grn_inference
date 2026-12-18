
import anndata as ad 
import pandas as pd
import os
import numba
numba.config.CACHE = False
import scanpy as sc 
import sys
import numpy as np

## VIASH START
par = {
    'input_train': 'resources_test/task_grn_inference/op/train.anndata.zarr',
    'input_tf_all': 'resources_test/task_grn_inference/prior/tf_all.csv',
    'output': 'output/pearson_corr.anndata.zarr',
    'max_n_links': 50000,
    'seed': 32,
}
meta = {
    'resources_dir': 'src/utils',
    'name': 'pearson_corr',
}
## VIASH END

sys.path.append(meta["resources_dir"])
from util import corr_net, parse_args, manage_layer
par = parse_args(par)

def main(par):
    adata = ad.read_zarr(par["input_train"])
    par['layer'] = manage_layer(adata, par)
    tf_all = np.loadtxt(par["input_tf_all"], dtype=str)
    dataset_id = adata.uns['dataset_id']
    net = corr_net(adata, tf_all, par)

    print('Output GRN')
    print('Shape of the network:', net.shape)
    print(net.sort_values('weight', ascending=False, key=abs).head(10))
    print(net['source'].nunique(), 'TFs')
    print('Num neg signs?:', (net['weight'] < 0).sum())
    net = net.astype(str)
    output = ad.AnnData(
        X=None,
        uns={
            "method_id": meta['name'],
            "dataset_id": adata.uns['dataset_id'],
            "prediction": net[["source", "target", "weight"]]
        }
    )
    return output

if __name__ == '__main__':
    output = main(par)
    output.write_zarr(par['output'])

