import pandas as pd
import anndata as ad
import sys
import os
import requests

# Fix OpenBLAS threading issue
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'

## VIASH START
par = {
  "input_train": "resources_test/task_grn_inference/op/train.anndata.zarr",
  "input_train_atac": "resources_test/task_grn_inference/op/train_atac.anndata.zarr",
  "temp_dir": 'output/scglue_new/',
  "num_workers": 20,
  "output": "output/scglue_new/scglue.anndata.zarr",
  "max_n_links": 50000,
  "nes_threshold": 0,
  "rank_threshold": 10000,
  "top_n_targets": 100,
  'normalize': False,
  'extend_range': 150000
}
meta = {'resources_dir': 'src/methods/scglue', 'name': 'scglue'}
sys.path.append('src/utils')  # util.py (local runs)
## VIASH END

import sys



par['annotation_file'] = f"{par['temp_dir']}/gencode.v45.annotation.gtf.gz"
# par['motif_file'] = f"{par['temp_dir']}/JASPAR2022-hg38.bed.gz"
par['motif_file'] = f"{par['temp_dir']}/ENCODE-TF-ChIP-hg38.bed.gz"
# par['motif_file'] = f"output/db/jaspar_encode.bed.gz"

sys.path.append(meta["resources_dir"])
from helper import main 
from util import parse_args, process_links
par = parse_args(par)


if __name__ == '__main__':
    adata = ad.read_zarr(par['input_train'])
    
    print(par)
    net = main(par)

    print('Write output to file', flush=True)
    dataset_id = adata.uns['dataset_id']
    net = net.astype(str)
    output = ad.AnnData(X=None, uns={"method_id": 'scglue', "dataset_id": dataset_id, "prediction": net[["source", "target", "weight"]]})
    output.write_zarr(par['output'])




