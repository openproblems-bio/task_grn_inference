import sys

import anndata as ad
import numpy as np
import pandas as pd

## VIASH START
par = {
    'input_predictions': ['resources_test/task_grn_inference/norman/prediction.anndata.zarr'],
    'input_tf_all': 'resources_test/task_grn_inference/prior/tf_all.csv',
    'input_solution': 'resources_test/task_grn_inference/norman/solution.anndata.zarr',
    'output_regulators_consensus': 'output/regulators_consensus.csv',
    'output_ws_consensus': 'output/ws_consensus.csv',
}
meta = {'resources_dir': 'src/utils'}
## VIASH END

sys.path.append(meta['resources_dir'])
from util import process_links

solution = ad.read_zarr(par['input_solution'])
genes = solution.var_names
predictions = [ad.read_zarr(path).uns['prediction'] for path in par['input_predictions']]

# regulators consensus: quantiles across models of the number of regulators per gene
counts = []
for prediction in predictions:
    net = process_links(prediction.copy(), {})
    net = net[net['source'].isin(genes) & net['target'].isin(genes) & (net['weight'] != 0)]
    counts.append(net.groupby('target').size().reindex(genes, fill_value=0))
thetas = [0, 0.25, 0.5, 0.75, 1]
values = np.round(np.quantile(np.array(counts), thetas, axis=0)).astype(int)
pd.DataFrame(
    [(gene, theta, values[j, i]) for i, gene in enumerate(genes) for j, theta in enumerate(thetas)],
    columns=['gene', 'theta', 'value'],
).to_csv(par['output_regulators_consensus'], index=False)

# WS consensus: quantiles across models of the number of targets per perturbed TF
if par['output_ws_consensus'] and 'ws_distance' in solution.uns['metric_ids']:
    nets = [process_links(p.copy(), {'tf_all': par['input_tf_all']}) for p in predictions]
    n_edges = pd.concat(net.assign(model=i) for i, net in enumerate(nets))
    n_edges = n_edges[n_edges['source'].isin(solution.obs['perturbation'])]
    n_edges = n_edges.groupby(['source', 'model']).size().groupby('source').quantile([0.25, 0.75])
    n_edges.astype(int).rename_axis(['gene', 'theta']).rename('value').reset_index().to_csv(
        par['output_ws_consensus'], index=False)
