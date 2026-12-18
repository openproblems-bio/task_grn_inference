
import sys 
import os
import anndata as ad
import pandas as pd
import requests
## VIASH START
par = {
  'input_train': 'resources_test/task_grn_inference/op/train.anndata.zarr',
  'input_train_atac': 'resources_test/task_grn_inference/op/train_atac.anndata.zarr',
  'input_tf_all': 'resources_test/task_grn_inference/prior/tf_all.csv',
  'output': 'output/scenicplus.anndata.zarr',
  'temp_dir': 'output/tempdir',
  'max_n_links': 50000,
  'seed': 32,
  'qc': False,
  'num_workers': 20,
  'scplus_mdata': None,
  'cell_topic': None,
  'grn_extended': None,
}
meta = {'resources_dir': 'src/methods/scenicplus', 'name': 'scenicplus'}
sys.path.append('src/utils')  # util.py (local runs)
## VIASH END

sys.path.append(meta["resources_dir"])
from helper import download_databases, process_peak, run_cistopic, process_topics, preprocess_rna, snakemake_pipeline, post_process 
from util import parse_args, process_links
par = parse_args(par)

def print_memory_usage():
    import psutil

    process = psutil.Process(os.getpid())
    mem_info = process.memory_info().rss / (1024 * 1024)  # Convert to MB
    print(f"Memory usage: {mem_info:.2f} MB")

def main(par):
    # - set pathes
    par['cistopic_object'] = f'{par["temp_dir"]}/cistopic_object.pkl'
    par['DB_PATH'] = os.path.join('output', 'db')
    os.makedirs(par['DB_PATH'], exist_ok=True)
    par['motif_annotation'] = os.path.join(par['DB_PATH'], 'motifs-v10-nr.hgnc-m0.00001-o0.0.tbl')
    par['RANKINGS_DB_PATH'] = os.path.join(par['DB_PATH'], 'db.regions_vs_motifs.rankings.feather')
    par['SCORES_DB_PATH']= os.path.join(par['DB_PATH'], 'db.regions_vs_motifs.scores.feather')
    par['blacklist_path'] = os.path.join(par['DB_PATH'], 'hg38-blacklist.v2.bed')
    par['atac_dir'] = os.path.join(par['temp_dir'], 'atac')
    par['fragments_dict'] = os.path.join(par['temp_dir'], 'fragments_dict.json')
    par['MALLET_PATH'] = os.path.join(par['temp_dir'], 'Mallet-202108', 'bin', 'mallet')
    par['chromsizes'] = f"{par['temp_dir']}/chromsizes.tsv"
    par['annotation_file'] = os.path.join(par['temp_dir'], 'gene_annotation.gtf')
    os.makedirs(par['atac_dir'], exist_ok=True)

    print('------- download_databases -------')
    download_databases(par)
    print_memory_usage()
    print('------- process_peak -------')
    process_peak(par)
    print_memory_usage()
    print('------- run_cistopic -------')
    run_cistopic(par)
    print_memory_usage()
    print('------- process_topics -------')
    process_topics(par)
    print_memory_usage()
    print('------- preprocess_rna -------')
    preprocess_rna(par)
    print_memory_usage()
    print('------- snakemake_pipeline -------')
    snakemake_pipeline(par)
    print_memory_usage()
    print('------- post_process -------')
    net = post_process(par)
    return net
if __name__ == '__main__':
    os.makedirs(par['temp_dir'], exist_ok=True)
    if 'scplus_mdata' not in par or par['scplus_mdata'] is None:
        par['scplus_mdata'] = os.path.join(par['temp_dir'], 'scplus_mdata.h5mu')
    if 'cell_topic' not in par or par['cell_topic'] is None:
        par['cell_topic'] = os.path.join(par['temp_dir'], 'cell_topic.csv')
    if 'grn_extended' not in par or par['grn_extended'] is None:
        par['grn_extended'] = os.path.join(par['temp_dir'], 'grn_extended.csv')

    net = main(par)
    dataset_id = ad.read_zarr(par['input_train']).uns['dataset_id']
    output = ad.AnnData(X=None, uns={"method_id": meta['name'], "dataset_id": dataset_id, "prediction": net[["source", "target", "weight"]]})
    output.write_zarr(par['output'])
