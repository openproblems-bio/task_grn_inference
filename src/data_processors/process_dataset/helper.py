import multiprocessing as mp
import numpy as np
import pandas as pd
from scipy.sparse import issparse
from scipy.stats import wasserstein_distance

_data = {}  # inherited by the forked workers, so the matrix is not copied per task


def _dense(x):
    return x.toarray() if issparse(x) else np.asarray(x)


def _process_tf(tf):
    ctrl = _data['ctrl']
    pert = _dense(_data['X'][_data['perturbation'] == tf])
    distances = [wasserstein_distance(ctrl[:, i], pert[:, i]) for i in range(ctrl.shape[1])]
    return pd.DataFrame({'source': tf, 'target': _data['genes'], 'ws_distance': distances})


def ws_background(adata, tf_all, num_workers=1):
    """Wasserstein distance between control and TF-perturbed cells, for every perturbed TF and gene."""
    perturbation = adata.obs['perturbation'].astype(str).to_numpy()
    if 'is_control' in adata.obs:
        is_control = adata.obs['is_control'].to_numpy().astype(bool)
    else:
        is_control = perturbation == 'non-targeting'
    assert is_control.any(), 'No control cells found'
    perturbation[is_control] = 'control'
    tfs = np.intersect1d(perturbation, tf_all)
    assert len(tfs) > 0, 'No perturbed TFs found'
    X = adata.layers['normalized']
    X = X.tocsr() if issparse(X) else X
    _data.update(X=X, ctrl=_dense(X[is_control]), perturbation=perturbation, genes=adata.var_names.to_numpy())
    with mp.get_context('fork').Pool(min(num_workers, len(tfs))) as pool:
        return pd.concat(pool.map(_process_tf, tfs), ignore_index=True)
