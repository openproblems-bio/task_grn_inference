import sys

## VIASH START
par = {
    'input_prediction': 'resources/results/300BCG/300BCG.pearson_corr.pearson_corr.prediction.h5ad',
    'input_solution': 'resources/grn_benchmark/evaluation_data/300BCG_bulk.h5ad',
    'input_tf_all': 'resources/grn_benchmark/prior/tf_all.csv',
    'input_regulators_consensus': 'resources/grn_benchmark/prior/regulators_consensus_300BCG.csv',
    'reg_type': 'ridge',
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
    require(par, 'regulators_consensus')
    require(par, 'tf_all')
    _, output = main(par)
    print(output)
    save_metric_score(output, par)
