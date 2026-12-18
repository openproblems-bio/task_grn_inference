#!/bin/bash
# Build the test resources (op + norman) in resources_test/task_grn_inference/ with the task's own
# components, then store them as a Lamin collection (referenced in _viash.yaml).
# ENGINE=native to run without docker; --no-store to skip the Lamin upload.
set -e
cd "$(git rev-parse --show-toplevel)"

OUT=resources_test/task_grn_inference
IN=$OUT/inputs  # subsets of the full data; also the inputs of the legacy-format metrics
ENGINE=${ENGINE:-docker}
run() { viash run src/$1/config.vsh.yaml --engine $ENGINE -- "${@:2}"; }

python scripts/create_resources/subset_test_inputs.py $IN

# priors are copied as-is
mkdir -p $OUT/prior $OUT/ground_truth
cp resources_test/grn_benchmark/prior/tf_all.csv $OUT/prior/
cp -r resources_test/grn_benchmark/prior/pathways $OUT/prior/
cp resources_test/grn_benchmark/ground_truth/PBMC.csv $OUT/ground_truth/PBMC_unibind.csv

# process datasets
run data_processors/process_dataset --dataset_id op --metric_ids 'regression;tf_binding' \
  --input_rna $IN/op/rna.h5ad --input_atac $IN/op/atac.h5ad \
  --input_evaluation $IN/op/evaluation.h5ad --input_rna_all $IN/op/rna_all.h5ad \
  --output_train $OUT/op/train.anndata.zarr --output_train_atac $OUT/op/train_atac.anndata.zarr \
  --output_solution $OUT/op/solution.anndata.zarr --output_rna_all $OUT/op/rna_all.anndata.zarr
run data_processors/process_dataset --dataset_id norman --metric_ids 'regression;tf_recovery;ws_distance' \
  --input_rna $IN/norman/rna.h5ad --input_evaluation $IN/norman/evaluation.h5ad --input_rna_all $IN/norman/rna_all.h5ad \
  --input_evaluation_de $IN/norman/evaluation_de.h5ad --input_evaluation_sc $IN/norman/evaluation_sc.h5ad \
  --input_tf_all $OUT/prior/tf_all.csv \
  --output_train $OUT/norman/train.anndata.zarr --output_solution $OUT/norman/solution.anndata.zarr \
  --output_rna_all $OUT/norman/rna_all.anndata.zarr --output_solution_de $OUT/norman/solution_de.anndata.zarr \
  --output_solution_sc $OUT/norman/solution_sc.anndata.zarr --output_ws_background $OUT/norman/ws_background.csv

# example prediction + regression consensus per dataset
for ds in op norman; do
  run methods/pearson_corr --input_train $OUT/$ds/train.anndata.zarr --input_tf_all $OUT/prior/tf_all.csv \
    --output $OUT/$ds/prediction.anndata.zarr
  python src/metrics/regression/consensus/script.py --dataset $ds --evaluation_data $IN/$ds/evaluation.h5ad \
    --predictions $OUT/$ds/prediction.anndata.zarr --regulators_consensus $OUT/$ds/regulators_consensus.csv
done

# ws consensus (norman); the script finds predictions by file name
MODELS=$(mktemp -d -p temp)
ln -s "$PWD/$OUT/norman/prediction.anndata.zarr" $MODELS/norman.pearson_corr.pearson_corr.prediction.anndata.zarr
python src/metrics/ws_distance/consensus/script.py --dataset norman --models_dir $MODELS --models pearson_corr \
  --evaluation_data_sc $IN/norman/evaluation_sc.h5ad --tf_all $OUT/prior/tf_all.csv --ws_consensus $OUT/norman/ws_consensus.csv
rm -r $MODELS

# example score
run metrics/regression --prediction $OUT/op/prediction.anndata.zarr --evaluation_data $IN/op/evaluation.h5ad \
  --regulators_consensus $OUT/op/regulators_consensus.csv --tf_all $OUT/prior/tf_all.csv --score $OUT/op/score.h5ad

[[ " $* " == *" --no-store "* ]] || python scripts/create_resources/store_test_resources.py $OUT
