"""Store the files made by test_resources.sh as one Lamin collection; prints its uri for _viash.yaml."""
import sys
from pathlib import Path
import lamindb as ln

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'resources_test/task_grn_inference')
KEY = 'resources_test/task_grn_inference'
FILES = [
    'inputs/op/rna.h5ad', 'inputs/op/atac.h5ad', 'inputs/op/evaluation.h5ad', 'inputs/op/rna_all.h5ad',
    'inputs/norman/rna.h5ad', 'inputs/norman/evaluation.h5ad', 'inputs/norman/rna_all.h5ad',
    'inputs/norman/evaluation_de.h5ad', 'inputs/norman/evaluation_sc.h5ad',
    'prior/tf_all.csv', 'ground_truth/PBMC_unibind.csv',
    *[f'prior/pathways/{p.name}' for p in sorted((OUT / 'prior/pathways').glob('*.gmt'))],
    *[f'op/{f}' for f in ['train.anndata.zarr', 'train_atac.anndata.zarr', 'solution.anndata.zarr', 'rna_all.anndata.zarr',
                          'prediction.anndata.zarr', 'regulators_consensus.csv', 'score.h5ad']],
    *[f'norman/{f}' for f in ['train.anndata.zarr', 'solution.anndata.zarr', 'rna_all.anndata.zarr', 'solution_de.anndata.zarr',
                              'solution_sc.anndata.zarr', 'ws_background.csv', 'prediction.anndata.zarr',
                              'regulators_consensus.csv', 'ws_consensus.csv']],
]
missing = [f for f in FILES if not (OUT / f).exists()]
assert not missing, f'missing: {missing}'

ln.connect('openproblems-bio/openproblems-staging')  # port 6543: run on a login node
ln.track(path=__file__)
arts = []
for f in FILES:
    a = ln.Artifact(str(OUT / f), key=f'{KEY}/{f}', description=f'geneRNIB test resource: {f}')
    if a.key != f'{KEY}/{f}':  # same content stored under another key
        a = ln.Artifact(str(OUT / f), key=f'{KEY}/{f}', description=f'geneRNIB test resource: {f}', skip_hash_lookup=True)
    arts.append(a.save())
c = ln.Collection(arts, key=KEY, description='geneRNIB test resources (op, norman), made by scripts/create_resources/test_resources.sh', skip_hash_lookup=True).save()
print(f'lamin://openproblems-bio/openproblems-staging/collection/{c.uid}')
ln.finish()
