import os
import anndata
import numpy as np
import pandas as pd
import scipy.sparse
import portia as pt
from tqdm import tqdm
import anndata as ad
import sys
import argparse


## VIASH START
par = {
  'input_train': 'resources_test/task_grn_inference/op/train.anndata.zarr',
  'input_tf_all': 'resources_test/task_grn_inference/prior/tf_all.csv',
  'output': 'output/portia.csv',
  'max_n_links': 50000,
  'donor_specific': False,
  'temp_dir': 'output/portia',
  'max_cells': 25000
}
meta = {'resources_dir': 'src/utils', 'name': 'portia'}
## VIASH END

sys.path.append(meta["resources_dir"])
from util import parse_args, process_links
par = parse_args(par)


def main(par):
  print('Reading data')
  adata_rna = anndata.read_zarr(par['input_train'])
  if adata_rna.X is None: adata_rna.X = adata_rna.layers['counts']

  gene_names = adata_rna.var_names
  X = adata_rna.X.toarray() if scipy.sparse.issparse(adata_rna.X) else adata_rna.X

  # Subsample cells if too many
  MAX_CELLS = par['max_cells']
  if X.shape[0] > MAX_CELLS:
      rng = np.random.default_rng(42)
      idx = rng.choice(X.shape[0], MAX_CELLS, replace=False)
      X = X[idx]
      print(f"Subsampled to {MAX_CELLS} cells for portia")

  # Load list of putative TFs
  tfs = np.loadtxt(par['input_tf_all'], dtype=str)
  tf_names = [gene_name for gene_name in gene_names if (gene_name in tfs)]
  tf_idx = np.asarray([i for i, gene_name in enumerate(gene_names) if gene_name in tf_names], dtype=int)


  print('Inferring grn')
  dataset = pt.GeneExpressionDataset()
  
  for exp_id, data in enumerate(X):
      dataset.add(pt.Experiment(exp_id, data))
  
  M_bar = pt.run(dataset, tf_idx=tf_idx, method='no-transform')
  ranked_scores = pt.rank_scores(M_bar, gene_names, limit=par['max_n_links'])
  sources, targets, weights = zip(*[(gene_a, gene_b, score) for gene_a, gene_b, score in ranked_scores])

  grn = pd.DataFrame({'source':sources, 'target':targets, 'weight':weights})
  print(grn.shape)
  grn = grn[grn.source.isin(tf_names)]

  grn = process_links(grn, par)

  return grn


if __name__ == '__main__':
    dataset_id = ad.read_zarr(par['input_train']).uns['dataset_id']

    os.makedirs(par['temp_dir'], exist_ok=True)
    adata = ad.read_zarr(par['input_train'])

    net = main(par)

    print('Output GRN')
    net['weight'] = net['weight'].astype(str)
    output = ad.AnnData(X=None, uns={"method_id": 'portia', "dataset_id": dataset_id, "prediction": net[["source", "target", "weight"]]})
    output.write_zarr(par['output'])
