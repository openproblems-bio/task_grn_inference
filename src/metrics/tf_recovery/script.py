import sys

## VIASH START
par = {
    'input_prediction': 'resources/results/op/op.pearson_corr.pearson_corr.prediction.h5ad',
    'input_solution': 'resources/grn_benchmark/evaluation_data/op_bulk.h5ad',
    'input_solution_de': 'resources/grn_benchmark/evaluation_data/op_de.h5ad',
    'input_tf_all': 'resources/grn_benchmark/prior/tf_all.csv',
    'num_workers': 20,
    'output': 'output/score.h5ad',
}
meta = {'resources_dir': 'src/utils'}
## VIASH END

sys.path.append(meta['resources_dir'])
from helper import main
from util import legacy_keys, parse_args, require, save_metric_score

par = parse_args(legacy_keys(par))

if __name__ == '__main__':
    require(par, 'evaluation_data_de')
    output = main(par)
    print(output)
    save_metric_score(output, par)
