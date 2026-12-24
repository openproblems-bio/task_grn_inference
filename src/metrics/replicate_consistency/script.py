import argparse
import sys

## VIASH START
par = {
    'input_prediction': 'resources/results/op/op.grnboost.grnboost.prediction.h5ad',
    'input_solution': 'resources/grn_benchmark/evaluation_data/op_bulk.h5ad',
    'input_tf_all': 'resources/grn_benchmark/prior/tf_all.csv',
    'num_workers': 20,
    'min_targets': 5,
    'output': 'output/score.h5ad',
}
meta = {'resources_dir': 'src/utils'}
## VIASH END

sys.path.append(meta['resources_dir'])
from helper import main
from util import legacy_keys, save_metric_score

par = legacy_keys(par)
parser = argparse.ArgumentParser()  # local run scripts
for flag in ['prediction', 'evaluation_data', 'score']:
    parser.add_argument(f'--{flag}')
parser.add_argument('--num_workers', type=int)
parser.add_argument('--min_targets', type=int)
par.update({k: v for k, v in vars(parser.parse_args()).items() if v is not None})

if __name__ == '__main__':
    output = main(par)
    print(output)
    save_metric_score(output, par)
