import pandas as pd
import anndata as ad
import sys
import os

## VIASH START
par = {
  "input_train": "resources_test/task_grn_inference/op/train.anndata.zarr",
  "input_train_atac": "resources_test/task_grn_inference/op/train_atac.anndata.zarr",
  "base_grn": 'output/celloracle/base_grn.csv',
  "annotated_peaks": 'output/celloracle/annotated_peaks.csv',
  "temp_dir": 'output/celloracle/',
  "num_workers": 10,
  "max_n_links": 50000,
  "output": "output/celloracle.anndata.zarr"}
meta = {'resources_dir': 'src/methods/celloracle', 'name': 'celloracle'}
## VIASH END
import argparse
argparser = argparse.ArgumentParser()
argparser.add_argument('--rna', type=str, help='Path to the input RNA data in h5ad format.')
argparser.add_argument('--atac', type=str, help='Path to the input ATAC data in h5ad format.')
argparser.add_argument('--prediction', type=str, help='Path to the output prediction in h5ad format.')
argparser.add_argument('--annotated_peaks', type=str, default=par['annotated_peaks'], help='Path to store the annotated peaks.')
argparser.add_argument('--temp_dir', type=str, default=par['temp_dir'], help='Temp directory for intermediate files.')
args = argparser.parse_args()
if args.rna is not None:
    par['input_train'] = args.rna
if args.atac is not None:
    par['input_train_atac'] = args.atac
if args.prediction is not None:
    par['output'] = args.prediction
par['temp_dir'] = args.temp_dir


sys.path.append(meta["resources_dir"])
from helper import main 
os.makedirs(par['temp_dir'], exist_ok=True)

 
if 'base_grn' not in par:
    par['base_grn'] = f"{par['temp_dir']}/base_grn.csv" 
if 'links' not in par:
    par['links'] = f"{par['temp_dir']}/links.celloracle.links"

if __name__ == '__main__':
    dataset_id = ad.read_zarr(par['input_train']).uns['dataset_id']
    net = main(par)

    print('Write output to file', flush=True)
    net['weight'] = net['weight'].astype(str)
    output = ad.AnnData(X=None, uns={"method_id": 'celloracle', "dataset_id": dataset_id, "prediction": net})
    output.write_zarr(par['output'])



