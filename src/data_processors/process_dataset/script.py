import os
import sys
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

## VIASH START
par = {
    'dataset_id': 'op',
    'input_rna': 'resources_test/grn_benchmark/inference_data/op_rna.h5ad',
    'input_atac': 'resources_test/grn_benchmark/inference_data/op_atac.h5ad',
    'input_evaluation': 'resources_test/grn_benchmark/evaluation_data/op_bulk.h5ad',
    'input_evaluation_de': None,
    'input_evaluation_sc': None,
    'input_rna_all': None,
    'input_train_sc': None,
    'input_tf_all': 'resources_test/grn_benchmark/prior/tf_all.csv',
    'metric_ids': ['regression', 'tf_binding'],
    'output_train': 'output/op/train.h5ad',
    'output_train_atac': 'output/op/train_atac.h5ad',
    'output_solution': 'output/op/solution.h5ad',
    'output_solution_de': None,
    'output_solution_sc': None,
    'output_rna_all': None,
    'output_train_sc': None,
    'output_ws_background': None,
}
meta = {'resources_dir': 'src/data_processors/process_dataset', 'cpus': None}
## VIASH END
sys.path.append(meta['resources_dir'])
from helper import ws_background

NORM_LAYERS = ('X_norm', 'lognorm')


def is_integer(x):
    d = x.data if sp.issparse(x) else np.asarray(x).ravel()
    return bool(np.allclose(d, np.round(d)))


def standardise(adata, dataset_id, with_counts=True, with_normalized=True):
    """Rename the dataset-specific normalized layer to `normalized`; counts are
    `layers['counts']` or X when X holds integers; otherwise counts are omitted."""
    layers = {}
    if with_normalized:
        src = next((l for l in NORM_LAYERS if l in adata.layers), None)
        if src is None:
            raise ValueError(f'None of {NORM_LAYERS} found in layers {list(adata.layers)}')
        norm = adata.layers[src]
        layers['normalized'] = norm.astype(np.float64)
    if with_counts:
        counts = adata.layers['counts'] if 'counts' in adata.layers else (adata.X if is_integer(adata.X) else None)
        if counts is not None:
            layers['counts'] = counts.astype(np.int32)
    uns = {k: v for k, v in adata.uns.items() if isinstance(v, str)}
    uns['dataset_id'] = dataset_id
    uns.setdefault('normalization_id', 'lognorm')
    if uns['normalization_id'] == 'logorm':  # typo in some source files
        uns['normalization_id'] = 'lognorm'
    return layers, uns


def build(adata, dataset_id, uns_extra=None, **kw):
    layers, uns = standardise(adata, dataset_id, **kw)
    uns.update(uns_extra or {})
    obs = adata.obs.copy()
    obs.index = obs.index.astype(str)
    return ad.AnnData(obs=obs, var=adata.var.copy(), layers=layers, uns=uns)


dataset_id = par['dataset_id']
metric_ids = par['metric_ids']
# inputs required by specific metrics
for metric, arg in [('tf_recovery', 'input_evaluation_de'), ('ws_distance', 'input_evaluation_sc'), ('ws_distance', 'input_tf_all')]:
    assert metric not in metric_ids or par.get(arg), f'{metric} needs --{arg} ({dataset_id})'

print('>> train (RNA)', flush=True)
build(ad.read_h5ad(par['input_rna']), dataset_id).write_h5ad(par['output_train'], compression='gzip')

if par.get('input_atac') and par.get('output_train_atac'):
    print('>> train (ATAC)', flush=True)
    atac = ad.read_h5ad(par['input_atac'])
    build(atac, dataset_id, with_normalized=False).write_h5ad(par['output_train_atac'], compression='gzip')

print('>> solution', flush=True)
build(ad.read_h5ad(par['input_evaluation']), dataset_id, with_counts=False,
      uns_extra={'metric_ids': list(metric_ids)}).write_h5ad(par['output_solution'], compression='gzip')

if par.get('input_rna_all') and par.get('output_rna_all'):
    print('>> rna_all', flush=True)
    build(ad.read_h5ad(par['input_rna_all']), dataset_id, with_counts=False).write_h5ad(par['output_rna_all'], compression='gzip')

if par.get('input_train_sc') and par.get('output_train_sc'):
    print('>> train (sc)', flush=True)
    build(ad.read_h5ad(par['input_train_sc']), dataset_id).write_h5ad(par['output_train_sc'], compression='gzip')

if par.get('input_evaluation_sc') and par.get('output_solution_sc'):
    print('>> solution (sc)', flush=True)
    solution_sc = build(ad.read_h5ad(par['input_evaluation_sc']), dataset_id, with_counts=False)
    solution_sc.write_h5ad(par['output_solution_sc'], compression='gzip')

    if par.get('output_ws_background'):
        print('>> ws background', flush=True)
        assert par.get('input_tf_all'), '--input_tf_all is needed for the WS background'
        ws_background(solution_sc, np.loadtxt(par['input_tf_all'], dtype=str),
                      num_workers=meta.get('cpus') or len(os.sched_getaffinity(0))
                      ).to_csv(par['output_ws_background'], index=False)

if par.get('input_evaluation_de') and par.get('output_solution_de'):
    print('>> solution (DE)', flush=True)
    de = ad.read_h5ad(par['input_evaluation_de'])
    de.uns['dataset_id'] = dataset_id
    de.uns.setdefault('normalization_id', 'lognorm')
    de.write_h5ad(par['output_solution_de'], compression='gzip')
