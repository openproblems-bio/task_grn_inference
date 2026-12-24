import sys

## VIASH START
par = {
    'input_prediction': 'resources/results/replogle/replogle.negative_control.negative_control.prediction.h5ad',
    'input_solution': 'resources/grn_benchmark/evaluation_data/replogle_bulk.h5ad',
    'input_ws_consensus': 'resources/grn_benchmark/prior/ws_consensus_replogle.csv',
    'input_ws_background': 'resources/grn_benchmark/prior/ws_distance_background_replogle.csv',
    'output': 'output/score.h5ad',
}
meta = {'resources_dir': 'src/utils'}
## VIASH END

sys.path.append(meta['resources_dir'])
from helper import main
from util import legacy_keys, parse_args, require, save_metric_score

par = parse_args(legacy_keys(par))

if __name__ == '__main__':
    require(par, 'ws_consensus')
    require(par, 'ws_distance_background')
    _, output = main(par)
    print(output)
    save_metric_score(output, par)
