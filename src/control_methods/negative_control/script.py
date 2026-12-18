import pandas as pd
import anndata as ad
import numpy as np
import sys

## VIASH START
par = {
    'input_train': 'resources_test/task_grn_inference/op/train.anndata.zarr',
    'input_solution': 'resources_test/task_grn_inference/op/solution.anndata.zarr',
    'input_tf_all': 'resources_test/task_grn_inference/prior/tf_all.csv',
    'output': 'output/negative_control.anndata.zarr',
    'max_n_links': 50000,
    'seed': 32,
}
meta = {
    'resources_dir': 'src/utils',
    'name': 'negative_control',
}
## VIASH END

sys.path.append(meta["resources_dir"])
from util import parse_args, process_links

par = parse_args(par)


print('Reading input data')
rna = ad.read_zarr(par["input_train"])
gene_names = rna.var_names.to_numpy()
tf_all = np.loadtxt(par['input_tf_all'], dtype=str)

n_tf = 500
tfs = tf_all[:n_tf]

def create_negative_control(gene_names) -> np.ndarray:
    ratio = [.98, .01, 0.01]
    
    net = np.random.choice([0, -1, 1], size=((len(gene_names), n_tf)),p=ratio)
    net = pd.DataFrame(net, index=gene_names, columns=tfs)
    return net

print('Inferring GRN')
np.random.seed(par['seed'])
net = create_negative_control(gene_names)
pivoted_net = net.reset_index().melt(id_vars='index', var_name='source', value_name='weight')
pivoted_net = pivoted_net.rename(columns={'index': 'target'})
pivoted_net = pivoted_net[pivoted_net['weight'] != 0]
pivoted_net = process_links(pivoted_net, par)

print('Output GRN')
pivoted_net['weight'] = pivoted_net['weight'].astype(str)
output = ad.AnnData(
    X=None,
    uns={
        "method_id": meta['name'],
        "dataset_id": rna.uns['dataset_id'],
        "prediction": pivoted_net[["source", "target", "weight"]]
    }
)
output.write_zarr(par['output'])

