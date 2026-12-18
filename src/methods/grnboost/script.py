import os
import anndata
import numpy as np
import pandas as pd
import subprocess
import ast
import requests
import scipy.sparse as sp
import sys
import anndata as ad



## VIASH START
par = {
  'input_train': 'resources_test/task_grn_inference/op/train.anndata.zarr',
  "input_tf_all": 'resources_test/task_grn_inference/prior/tf_all.csv',
  'output': 'output/grnboost.anndata.zarr',
  'temp_dir': 'output/grnboost2',
  'num_workers': 20,
  'seed': "32",
  'max_cells': 25000
}
meta = {'resources_dir': 'src/methods/grnboost', 'name': 'grnboost'}
sys.path.append('src/utils')  # util.py (local runs)
## VIASH END

sys.path.append(meta["resources_dir"])
from util import process_links, parse_args
from helper import format_data, run_grn

par = parse_args(par)

def main(par):
  os.makedirs(par['temp_dir'], exist_ok=True)
  print(par)
  par['expr_mat_adjacencies'] =  os.path.join(par['temp_dir'], "expr_mat_adjacencies.tsv")
  par['expression_data'] = os.path.join(par['temp_dir'], "expression_data.tsv")
  
  format_data(par)
  run_grn(par)
  network = pd.read_csv(par['expr_mat_adjacencies'], sep='\t') 
  network.rename(columns={'TF': 'source', 'importance': 'weight'}, inplace=True)
  network.reset_index(drop=True, inplace=True)
  network = process_links(network, par)
  return network
  
if __name__=='__main__':
  dataset_id = ad.read_zarr(par['input_train']).uns['dataset_id']
  net = main(par)
  
  net['weight'] = net['weight'].astype(str)
  output = ad.AnnData(X=None, uns={"method_id": "grnboost", "dataset_id": dataset_id, "prediction": net[["source", "target", "weight"]]})
  output.write_zarr(par['output'])



