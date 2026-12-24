import sys

## VIASH START
par = {
    'input_prediction': 'resources/results/op/op.pearson_corr.pearson_corr.prediction.h5ad',
    'input_solution': 'resources/grn_benchmark/evaluation_data/op_bulk.h5ad',
    'input_tf_all': 'resources/grn_benchmark/prior/tf_all.csv',
    'input_ground_truth_unibind': 'resources/grn_benchmark/ground_truth/PBMC_unibind.csv',
    'input_ground_truth_chipatlas': 'resources/grn_benchmark/ground_truth/PBMC_chipatlas.csv',
    'input_ground_truth_remap': 'resources/grn_benchmark/ground_truth/PBMC_remap.csv',
    'output_detailed_metrics': False,
    'output': 'output/score.h5ad',
}
meta = {'resources_dir': 'src/utils'}
## VIASH END

sys.path.append(meta['resources_dir'])
from helper import main
from util import legacy_keys, parse_args, require, save_metric_score

par = legacy_keys(par)
if len(sys.argv) > 1:  # local run scripts
    par = parse_args(par)

if __name__ == '__main__':
    require(par, 'tf_all')
    require(par, 'ground_truth_unibind', 'ground_truth_chipatlas', 'ground_truth_remap')
    output = main(par)
    print(output)
    save_metric_score(output, par)
