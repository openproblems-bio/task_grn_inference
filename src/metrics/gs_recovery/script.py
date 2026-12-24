import sys

## VIASH START
par = {
    'input_prediction': 'resources/results/op/op.pearson_corr.pearson_corr.prediction.h5ad',
    'input_solution': 'resources/grn_benchmark/evaluation_data/op_bulk.h5ad',
    'input_tf_all': 'resources/grn_benchmark/prior/tf_all.csv',
    'input_genesets': ['resources/grn_benchmark/prior/pathways/hallmark_2020.gmt', 'resources/grn_benchmark/prior/pathways/kegg_2021.gmt', 'resources/grn_benchmark/prior/pathways/reactome_2022.gmt', 'resources/grn_benchmark/prior/pathways/go_bp_2023.gmt', 'resources/grn_benchmark/prior/pathways/bioplanet_2019.gmt', 'resources/grn_benchmark/prior/pathways/wikipathways_2019.gmt'],
    'num_workers': 20,
    'fdr_threshold': 0.05,
    'min_pathway_size': 5,
    'max_pathway_size': 500,
    'min_targets': 10,
    'max_targets': 100,
    'ulm_baseline_method': 'zero_centered',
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
    require(par, 'input_genesets', 'geneset_hallmark_2020')
    output = main(par)
    print(output)
    save_metric_score(output, par)
