import pandas as pd
import anndata as ad
import numpy as np
from tqdm import tqdm
import scipy.sparse as sp

def naming_convention(dataset, method): 
    if (dataset in ['replogle', 'parsescience', 'xaira_HEK293T']) & (method in ['scprint']):
        dataset = f'{dataset}_sc'
    return f'{dataset}.{method}.{method}.prediction.h5ad'

def binarize_weight(weight):
    if weight > 0:
        return 1
    elif weight < 0:
        return -1
    else:
        return 0

def manage_layer(adata, par):
    dataset = adata.uns['dataset_id']
    if 'layer' in par:
        layer = par['layer']
    else:
        if 'normalized' in adata.layers:
            layer = 'normalized'
        elif 'lognorm' in adata.layers:
            layer = 'lognorm'
        elif 'X_norm' in adata.layers:
            layer = 'X_norm'
        else:
            raise ValueError('No layer specified and no default layer found (lognorm or X_norm)')
    if layer not in adata.layers:
        if ('X_norm' in adata.layers) & (dataset in ['adamson', 'norman', 'nakatake']):
            layer = 'X_norm'
            print(f'Layer {par["layer"]} not found, using X_norm instead')
        else:
            raise ValueError(f'Layer {par["layer"]} not found in the data. Available layers: {list(adata.layers.keys())}')
    return layer
def read_adata(path, backed=None):
    return ad.read_zarr(path) if str(path).endswith('.zarr') else ad.read_h5ad(path, backed=backed)

def legacy_keys(par):
    """Maps the metric argument names to the keys used by the metric helpers and local run scripts."""
    names = dict(input_prediction='prediction', input_solution='evaluation_data',
                 input_solution_de='evaluation_data_de', input_solution_sc='evaluation_data_sc',
                 input_tf_all='tf_all', input_regulators_consensus='regulators_consensus',
                 input_ws_consensus='ws_consensus', input_ws_background='ws_distance_background',
                 input_ground_truth_unibind='ground_truth_unibind',
                 input_ground_truth_chipatlas='ground_truth_chipatlas',
                 input_ground_truth_remap='ground_truth_remap', output='score')
    for new, old in names.items():
        if new in par:
            par[old] = par[new]
    return par

def require(par, *keys):
    """Exits with code 99 if none of the given inputs is provided."""
    if not any(par.get(key) for key in keys):
        print(f'Missing input: {" or ".join(keys)}', flush=True)
        raise SystemExit(99)

def save_metric_score(output, par):
    solution = read_adata(par['evaluation_data'], backed='r')
    format_save_score(output, read_adata(par['prediction']).uns['method_id'], solution.uns['dataset_id'],
                      par['score'], solution.uns.get('normalization_id'))

def read_prediction(par):
    adata = read_adata(par['prediction'])
    net = adata.uns['prediction']
    processed_net = process_links(net, par)
    return processed_net

def format_save_score(output, method_id, dataset_id, score_file, normalization_id=None):
    pd.set_option('display.max_columns', None)
    print('Write output to file', flush=True)

    if not isinstance(output, pd.DataFrame):
        raise ValueError("Expected 'output' to be a pandas DataFrame.")

    metric_ids = output.columns.tolist()
    metric_values = output.to_numpy().astype(float)[0]  # assuming single row of metrics

    

    adata = ad.AnnData(
        X=np.empty((0, 0)),
        uns={
            "dataset_id": dataset_id,
            "method_id": method_id,
            "metric_ids": metric_ids,
            "metric_values": metric_values  # store as numpy array directly
        }
    )

    if normalization_id is not None:
        adata.uns['normalization_id'] = normalization_id

    adata.write_h5ad(score_file, compression='gzip')
    print('Completed', flush=True)

def parse_args(par):
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--rna', type=str, help='Path to the input RNA data in h5ad format.')
    parser.add_argument('--rna_all', type=str, help='Path to the input RNA all data in h5ad format.')
    parser.add_argument('--atac', type=str, help='Path to the input ATAC data in h5ad format.')
    parser.add_argument('--prediction', type=str, help='Path to the output prediction in h5ad format.')
    parser.add_argument('--score', type=str, help='Path to the output score in h5ad format.')
    parser.add_argument('--layer', type=str)
    parser.add_argument('--temp_dir', type=str)
    parser.add_argument('--tf_all', type=str)
    parser.add_argument('--skeleton', type=str)
    parser.add_argument('--apply_skeleton', action='store_true')
    parser.add_argument('--apply_tf', action='store_true')
    parser.add_argument('--max_n_links', type=int)
    parser.add_argument('--reg_type', type=str)
    parser.add_argument('--num_workers', type=int)
    parser.add_argument('--regulators_consensus', type=str)
    parser.add_argument('--evaluation_data', type=str)
    parser.add_argument('--ws_consensus', type=str)
    parser.add_argument('--ws_distance_background', type=str)
    parser.add_argument('--group_specific', type=str)
    parser.add_argument('--cv_groups', type=str, help='obs column to use as CV group labels (e.g. cell_type_orig)')
    parser.add_argument('--evaluation_data_de', type=str)
    parser.add_argument('--evaluation_data_sc', type=str)
    parser.add_argument('--ground_truth_unibind', type=str)
    parser.add_argument('--ground_truth_chipatlas', type=str)
    parser.add_argument('--ground_truth_remap', type=str)
    parser.add_argument('--geneset_hallmark_2020', type=str, default='resources/grn_benchmark/prior/pathways/hallmark_2020.gmt', help='Hallmark 2020 geneset GMT file')
    parser.add_argument('--geneset_kegg_2021', type=str, default='resources/grn_benchmark/prior/pathways/kegg_2021.gmt', help='KEGG 2021 geneset GMT file')
    parser.add_argument('--geneset_reactome_2022', type=str, default='resources/grn_benchmark/prior/pathways/reactome_2022.gmt', help='Reactome 2022 geneset GMT file')
    parser.add_argument('--geneset_go_bp_2023', type=str, default='resources/grn_benchmark/prior/pathways/go_bp_2023.gmt', help='GO BP 2023 geneset GMT file')
    parser.add_argument('--geneset_bioplanet_2019', type=str, default='resources/grn_benchmark/prior/pathways/bioplanet_2019.gmt', help='BioPlanet 2019 geneset GMT file')
    parser.add_argument('--geneset_wikipathways_2019', type=str, default='resources/grn_benchmark/prior/pathways/wikipathways_2019.gmt', help='WikiPathways 2019 geneset GMT file')
    parser.add_argument('--output_detailed_metrics', action='store_true', default=True, help='Output detailed metrics')
    
    
    parser.add_argument('--n_top_genes', type=int)
    args = parser.parse_args()
    for k, v in vars(args).items():
        if v is not None:
            par[k] = v
    par['n_top_genes'] = par.get('n_top_genes') or 3000
    # old flags used by the run_local.sh scripts, for components on the new API
    for old, new in dict(rna='input_train', rna_all='input_rna_all', atac='input_train_atac',
                         tf_all='input_tf_all', prediction='output').items():
        if getattr(args, old) is not None and new in par:
            par[new] = getattr(args, old)
    return par

def verbose_print(verbose_level, message, level):
    if level <= verbose_level:
        print(message)


def verbose_tqdm(iterable, desc, level, verbose_level):
    if level <= verbose_level:
        return tqdm(iterable, desc=desc)
    else:
        return iterable  # Return the iterable without a progress bar


def basic_qc(
    adata, min_genes_per_cell=200, max_genes_per_cell=5000, min_cells_per_gene=10
):

    mt = adata.var_names.str.startswith("MT-")
    print("shape before ", adata.shape)
    # 1. stats
    total_counts = adata.X.sum(axis=1)
    n_genes_by_counts = (adata.X > 0).sum(axis=1)
    # mt_frac = adata[:, mt].X.sum(axis=1) / total_counts

    low_gene_filter = n_genes_by_counts < min_genes_per_cell
    high_gene_filter = n_genes_by_counts > max_genes_per_cell
    # mt_filter = mt_frac > max_mt_frac

    if False:
        print(
            f"Cells  after filtering for low_gene: {(~low_gene_filter).sum()}, high_gene: {(~high_gene_filter).sum()}", flush=True
        )
    # 2. Filter cells
    # print(f'Number of cells removed: below min gene {low_gene_filter.sum()}, exceed max gene {high_gene_filter.sum()}')
    mask_cells = (~low_gene_filter) & (~high_gene_filter)
    #  (~mt_filter)
    # 3. Filter genes
    n_cells = (adata.X != 0).sum(axis=0)
    mask_genes = n_cells > min_cells_per_gene
    adata_f = adata[mask_cells, mask_genes]
    print("shape after ", adata_f.shape)
    return adata_f


def process_links(net, par):
    def print_verbose(message):
        if verbose > 0:
            print(message)
    verbose = 1
    if 'verbose' in par:
        verbose = par['verbose']

    print_verbose('Original net shape: ' + str(net.shape))
    if 'cell_type' in net.columns:
        print_verbose('Prediction contains cell type specific links. ')
    net_org = net.copy()
    cols = ["source", "target", "weight"]
    supp_cols = []

    if 'group_specific' in par and par['group_specific'] is not None:
        if par['group_specific'] in net.columns:
            supp_cols.append(par['group_specific'])
            
    # Check for symmetric links
    def per_group_process(net):
        flipped = net.rename(columns={"source": "target", "target": "source"})
        merged = net.merge(flipped, on=cols, how="inner")
        if not merged.empty:
            print_verbose("Warning: The network contains at least one symmetric link.")
        net["source"] = net["source"].astype(str)
        net["target"] = net["target"].astype(str)
        net = net[net["source"] != net["target"]]
        
        # Aggregate duplicates by mean weight
        net["weight"] = pd.to_numeric(net["weight"], errors='coerce')
        net = net.groupby(["source", "target"], as_index=False)["weight"].mean()
        
        print_verbose(f"Network shape after cleaning: {net.shape}")
        # Limit the number of links
        max_links = par.get("max_n_links", 50000)
        # sort by absolute weight descending
        net = net.reindex(net["weight"].abs().sort_values(ascending=False).index).head(max_links)
        print_verbose(f"Network shape applying max_n_links: {net.shape}")
        return net
    print_verbose('Supplementary columns for grouping: ' + str(supp_cols))
    if len(supp_cols) == 0:
        net = per_group_process(net)
    else:
        print_verbose('Processing group-specific networks for: ' + str(supp_cols))
        net_store = []
        for sup_col in supp_cols:
            print_verbose(f"Processing group: {sup_col}")
            net = net_org[net_org[par['group_specific']] == sup_col]
            net = per_group_process(net)
            net[par['group_specific']] = sup_col
            net_store.append(net)
        net = pd.concat(net_store)
        net = net.reset_index(drop=True)
        print_verbose(f"Final network shape after group-specific processing: {net.shape}")
    # Filter sources to TFs only if tf_all is provided (consistent across all metrics).
    # This ensures non-TF sources (e.g. in reversed GRNs) are excluded everywhere.
    if par.get('tf_all') and par.get('apply_tf', True):
        tf_all = np.loadtxt(par['tf_all'], dtype=str, delimiter=',', skiprows=1)
        before = len(net)
        net = net[net['source'].isin(tf_all)]
        print_verbose(f"Network shape after TF-source filter: {net.shape} (removed {before - len(net)} non-TF edges)")
    # print(net)
    return net


def efficient_melting(net, gene_names, tf_all=None, symmetric=True):
    """Efficiently converts a network matrix into a DataFrame. If symmetric, only the upper triangle is considered.
    If not symmetric, all nonzero values are considered and rows are treated as source.
    If tf_all is not None, only the interactions with source as TFs are kept.
    """
    if symmetric:
        upper_triangle_indices = np.triu_indices_from(net, k=1)
        sources = np.array(gene_names)[upper_triangle_indices[0]]
        targets = np.array(gene_names)[upper_triangle_indices[1]]
        weights = net[upper_triangle_indices]
    else:
        row_indices, col_indices = np.where(net != 0)  # Extract all nonzero values
        sources = np.array(gene_names)[row_indices]
        targets = np.array(gene_names)[col_indices]
        weights = net[row_indices, col_indices]
    if tf_all is not None:
        mask_tf = np.isin(sources, tf_all)
        sources = sources[mask_tf]
        targets = targets[mask_tf]
        weights = weights[mask_tf]

    data = np.column_stack((sources, targets, weights))
    net_df = pd.DataFrame(data, columns=["source", "target", "weight"])

    return net_df


def corr_net(adata, tf_all, par) -> pd.DataFrame:
    # - read data
    X = adata.layers[par['layer']]
    if hasattr(X, "todense"):
        X = X.todense().A
    # - remove genes with 0 standard deviation
    gene_std = np.std(X, axis=0)
    nonzero_std_genes = gene_std > 0
    X = X[:, nonzero_std_genes]
    gene_names = adata[:, nonzero_std_genes].var_names.to_numpy()
    # - calculate correlation
    corr_type = par.get("corr_type", "pearson")
    if corr_type == "pearson":
        net = np.corrcoef(X.T)
    elif corr_type == "spearman":
        from scipy.stats import spearmanr
        rho, _ = spearmanr(X, axis=0)  # (n_genes x n_genes)
        net = rho
    else:
        raise ValueError(f"Unknown corr_type: {corr_type}")
    # - melt the matrix
    net = efficient_melting(net, gene_names, symmetric=True)

    # - subset to known TFs
    if par.get("apply_tf_methods", True):
        tf_all = np.intersect1d(tf_all, gene_names)
        net = net[net["source"].isin(tf_all)]

    # - process links: size control
    net = process_links(net, par)
    net = net.reset_index(drop=True)

    return net


def read_gmt(file_path: str) -> dict[str, list[str]]:
    """Reas gmt file and returns a dict of gene"""
    gene_sets = {}
    with open(file_path, "r") as file:
        for line in file:
            parts = line.strip().split("\t")
            gene_set_name = parts[0]
            gene_set_description = parts[1]
            genes = parts[2:]
            gene_sets[gene_set_name] = {
                "description": gene_set_description,
                "genes": genes,
            }
    return gene_sets


def read_gene_annotation(annotation_file):
    """
    Read the gene annotation file and extract TSS
    """

    gtf_columns = [
        "chromosome",
        "source",
        "feature",
        "start",
        "end",
        "score",
        "strand",
        "frame",
        "attributes",
    ]
    gtf_df = pd.read_csv(
        annotation_file, sep="\t", comment="#", names=gtf_columns, low_memory=False
    )

    gtf_df["gene_name"] = gtf_df["attributes"].str.extract(r'gene_name "([^"]+)"')

    # Keep only gene-level annotations
    annotation_df = gtf_df[gtf_df["feature"] == "gene"][
        ["chromosome", "start", "end", "strand", "gene_name"]
    ]

    # Compute TSS
    annotation_df["TSS"] = annotation_df.apply(
        lambda x: x["start"] if x["strand"] == "+" else x["end"], axis=1
    )

    return annotation_df[["chromosome", "start", "end", "TSS", "strand", "gene_name"]]



def add_gene_id(adata):
    df_annot = fetch_gene_info()[['gene_id']]
    genes_1 = df_annot.index 
    genes_2 = adata.var.index
    common_genes = genes_1.intersection(genes_2)
    assert len(common_genes) > 0, "No common genes between annotation and adata.var"
    merged = adata.var.merge(df_annot, left_index=True, right_index=True, how='left')
    valid_genes = merged.dropna().index
    adata = adata[:, valid_genes].copy()
    adata.var = merged.loc[valid_genes]
    return adata
def fetch_gene_info():
    import os, pandas as pd
    cache = 'resources/grn_benchmark/prior/gene_info_biomart.csv'
    if os.path.exists(cache):
        return pd.read_csv(cache, index_col=0)

    try:
        from pybiomart import Server
        server = Server(host="http://www.ensembl.org")
        dataset = server.marts["ENSEMBL_MART_ENSEMBL"].datasets["hsapiens_gene_ensembl"]
        df = dataset.query(attributes=["ensembl_gene_id", "external_gene_name",
                                        "chromosome_name", "start_position", "end_position"])
        df.columns = ["gene_id", "gene_name", "chr", "start", "end"]
        df = df.groupby("gene_name").filter(lambda x: len(x) == 1)
        df.set_index("gene_name", inplace=True)
        return df
    except Exception:
        import mygene
        mg = mygene.MyGeneInfo()
        res = mg.query('_exists_:symbol AND taxid:9606',
                       fields='symbol,ensembl.gene', species='human',
                       size=20000, as_dataframe=True)
        res = res[['symbol', 'ensembl.gene']].dropna()
        res = res[res['ensembl.gene'].apply(lambda x: isinstance(x, str))]
        res = res.drop_duplicates('symbol').set_index('symbol')
        res.index.name = 'gene_name'
        res.columns = ['gene_id']
        return res

def download_annotation(par):
    import os
    import requests

    if not os.path.exists(par['annotation_file']):
        print("Downloading prior started")
        response = requests.get("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_45/gencode.v45.annotation.gtf.gz")
        if response.status_code == 200:
            with open(par['annotation_file'], 'wb') as file:
                file.write(response.content)
            print(f"File downloaded and saved to {par['annotation_file']}")
        else:
            print(f"Failed to download the gencode.v45.annotation.gtf.gz. Status code: {response.status_code}")
        print("Downloading prior ended")

def read_gtf_as_df(gtf_path: str) -> pd.DataFrame:
    """
    Read a GTF/GFF3 file (plain or gzipped) and return gene-level annotation
    with TSS included.

    Returns
    -------
    pd.DataFrame
        Columns: ['Chromosome', 'Start', 'End', 'Strand', 'Gene', 'Transcription_Start_Site']
    """
    import gzip
    import pandas as pd

    rows = []

    # Open file with automatic gzip detection
    if gtf_path.endswith(".gz"):
        f = gzip.open(gtf_path, "rt")
    else:
        try:
            f = open(gtf_path, "r", encoding="utf-8")
            f.readline()
            f.seek(0)
        except UnicodeDecodeError:
            f = gzip.open(gtf_path, "rt")

    for line in f:
        if line.startswith("#"):
            continue
        parts = line.strip().split("\t")
        if parts[2] != "gene":
            continue
        chrom, start, end, strand = parts[0], int(parts[3]), int(parts[4]), parts[6]

        # attributes
        attr_str = parts[8]
        attrs = {}
        for attr in attr_str.strip().split(";"):
            if attr.strip() == "":
                continue
            key, value = attr.strip().split(" ", 1)
            attrs[key] = value.strip('"')

        gene_name = attrs.get("gene_name", attrs.get("gene_id", ""))

        # Compute TSS
        tss = start if strand == "+" else end

        rows.append([chrom, start, end, strand, gene_name, tss])

    f.close()

    df = pd.DataFrame(
        rows,
        columns=["Chromosome", "Start", "End", "Strand", "Gene", "Transcription_Start_Site"]
    )
    return df


from typing import List

import numpy as np


class WeightedDegree(object):

    def __init__(self, node_idx: int, degree: int, weight: float):
        """Class used to sort nodes by in-degree or out-degree.

        Ties are broken by using the weights from the GRN.

        Args:
            node_idx
            degree: in-degree or out-degree of a node.
            weight: sum of weights of incoming or outcoming edges.
        """
        self.node_idx: int = int(node_idx)
        self.degree: int = int(degree)
        self.weight: float = float(weight)

    def __lt__(self, other: "WeightedDegree") -> bool:
        if self.degree < other.degree:
            return True
        elif self.degree == other.degree:
            return self.weight < other.weight
        else:
            return False

    def __eq__(self, other: "WeightedDegree") -> bool:
        return (self.degree == other.degree) and (self.weight == other.weight)

    @staticmethod
    def from_grn(A: np.ndarray, incoming: bool = True) -> List["WeightedDegree"]:
        if not incoming:
            A = A.T
        D = (A != 0)
        degrees = np.sum(D, axis=0)
        weights = np.sum(A, axis=0)
        return [WeightedDegree(i, degrees[i], weights[i]) for i in range(len(degrees))]

def create_grn_baseline(A):
    """
    Optimized deterministic baseline for a directed simple graph.
    Preserves in/out degree sequences of A (A may be weighted/signed; nonzeros indicate edges).
    Returns a weighted B with degree-preserving shuffled topology and reassigned weights.
    
    Optimizations:
    - Vectorized degree calculations
    - Pre-allocated arrays
    - Reduced nested loops
    - Early termination conditions
    """
    # Ensure no self-regulation
    A = np.copy(A)
    np.fill_diagonal(A, 0)
    n = A.shape[0]
    
    # Vectorized degree calculations
    A_binary = (A != 0).astype(np.int32)
    in_deg = A_binary.sum(axis=0)
    out_deg = A_binary.sum(axis=1)
    in_wgt = np.abs(A).sum(axis=0)
    out_wgt = np.abs(A).sum(axis=1)
    
    # Create sorting keys for deterministic ordering
    # Primary: degree (desc), Secondary: weight (desc), Tertiary: index (asc)
    in_order = np.lexsort((np.arange(n), -in_wgt, -in_deg))
    out_order = np.lexsort((np.arange(n), -out_wgt, -out_deg))
    
    # Pre-allocate baseline structure
    B = np.zeros_like(A)
    residual_in_deg = in_deg.copy()
    
    # Build topology (edges without weights)
    for u in out_order:
        k = out_deg[u]
        if k == 0:
            continue
            
        # Vectorized selection of valid targets
        valid_mask = (residual_in_deg > 0) & (np.arange(n) != u) & (B[u, :] == 0)
        valid_targets = np.where(valid_mask)[0]
        
        if len(valid_targets) < k:
            # Simple fallback: take what we can get
            k = len(valid_targets)
        
        if k > 0:
            # Sort by residual in-degree (prefer high-degree nodes)
            target_order = np.argsort(-residual_in_deg[valid_targets])[:k]
            picks = valid_targets[target_order]
            
            # Place edges
            B[u, picks] = 1
            residual_in_deg[picks] -= 1
    
    np.fill_diagonal(B, 0)
    
    # Assign weights deterministically
    # Cache initial degrees for target ranking
    init_in_deg = in_deg.copy()
    init_in_wgt = in_wgt.copy()
    
    # Process each source node
    for u in range(n):
        # Get original weights from A
        orig_mask = (A[u, :] != 0)
        if not orig_mask.any():
            continue
            
        orig_targets = np.where(orig_mask)[0]
        W = A[u, orig_targets]
        
        # Sort weights by |magnitude| desc, then value, then index
        order_w = np.lexsort((orig_targets, W, -np.abs(W)))
        W_sorted = W[order_w]
        
        # Get new targets from B
        new_targets = np.where(B[u, :] == 1)[0]
        if len(new_targets) == 0:
            continue
            
        # Rank new targets by original graph importance
        target_keys = np.lexsort((new_targets, -init_in_wgt[new_targets], -init_in_deg[new_targets]))
        targets_ranked = new_targets[target_keys]
        
        # Match counts
        n_weights = min(len(W_sorted), len(targets_ranked))
        if n_weights > 0:
            B[u, targets_ranked[:n_weights]] = W_sorted[:n_weights]
    
    return B



def compute_overall_scores(scores_all, final_metrics, datasets, modality_groups=None):
    """
    Compute overall scores for ranking GRN models.

    Display columns (per-metric and per-dataset):
      1. Per-dataset min-max normalization of each metric (negatives clipped to 0).
      2. Average normalized scores across datasets per metric, then re-normalize to [0,1].
      3. Average normalized scores across metrics per dataset, then re-normalize to [0,1].

    Overall score (modality-balanced):
      1. For each (dataset, metric) pair, rank methods by percentile (1 = best).
      2. Per modality group, take the median percentile rank across applicable pairs.
      3. overall_score = mean of modality medians (only over modalities where method has data).
      This ensures multiomics and transcriptomics datasets contribute equally regardless
      of how many datasets exist in each modality.
      If modality_groups is None, falls back to a flat median across all (dataset, metric) pairs.

    Parameters
    ----------
    scores_all : pd.DataFrame
        Long-ish frame with columns ['dataset', 'model', <metric cols>...].
    final_metrics : list of str
        Metrics that passed applicability criteria (used for overall_score).
    datasets : list of str
        Known dataset names.
    modality_groups : dict, optional
        Mapping of modality name -> list of dataset names, e.g.
        {'Multiomics': ['op', 'MSCIC'], 'Transcriptomics': ['norman', ...]}.
        If provided, overall_score is the mean of per-modality median ranks.

    Returns
    -------
    df_scores : pd.DataFrame
        Index = model name. Columns = per-metric scores + per-dataset scores + 'overall_score'.
    """
    all_metrics = [c for c in scores_all.columns if c not in ('dataset', 'model')]

    def normalize_scores_per_dataset(df):
        df = df.set_index('model')
        original_missing = df.isna()
        df[df < 0] = 0
        for col in df.columns:
            col_min, col_max = df[col].min(), df[col].max()
            if col_max > col_min:
                df[col] = (df[col] - col_min) / (col_max - col_min)
            else:
                df[col] = 0
        df[original_missing] = float('nan')
        return df

    df_all_n = scores_all.groupby('dataset').apply(normalize_scores_per_dataset).reset_index()

    # --- per-metric aggregation (for display) ---
    df_metrics = (
        df_all_n.groupby('model')
        .apply(lambda df: df.drop('dataset', axis=1).mean(skipna=True))
    )
    for col in df_metrics.columns:
        original_nans = df_metrics[col].isna()
        col_min, col_max = df_metrics[col].min(), df_metrics[col].max()
        if col_max > col_min:
            df_metrics[col] = (df_metrics[col] - col_min) / (col_max - col_min)
        else:
            df_metrics[col] = 0
        df_metrics.loc[original_nans, col] = float('nan')

    # --- per-dataset aggregation (for display) ---
    df_datasets = (
        df_all_n.groupby('model')
        .apply(lambda df: df.set_index('dataset')[all_metrics].T.mean(skipna=True))
        .reset_index()
    )
    df_datasets = df_datasets.pivot(index='model', columns='dataset', values=0)
    for col in df_datasets.columns:
        original_nans = df_datasets[col].isna()
        col_min, col_max = df_datasets[col].min(), df_datasets[col].max()
        if col_max > col_min:
            df_datasets[col] = (df_datasets[col] - col_min) / (col_max - col_min)
        else:
            df_datasets[col] = 0
        df_datasets.loc[original_nans, col] = float('nan')

    df_scores = pd.concat([df_metrics, df_datasets], axis=1)
    df_scores = df_scores.dropna(axis=1, how='all')

    if df_scores.index.duplicated().any():
        df_scores = df_scores.groupby(df_scores.index).mean()

    # --- overall_score: modality-balanced median percentile rank ---
    def _median_pct_rank(dataset_list):
        """Return per-method median percentile rank across (dataset x metric) pairs."""
        records = []
        sub = scores_all[scores_all['dataset'].isin(dataset_list)]
        for dataset, grp in sub.groupby('dataset'):
            grp = grp.set_index('model')
            for metric in final_metrics:
                if metric not in grp.columns:
                    continue
                col = grp[metric].dropna()
                if col.empty:
                    continue
                for method, r in col.rank(ascending=True, pct=True).items():
                    records.append({'model': method, 'rank': r})
        if not records:
            return pd.Series(dtype=float)
        return pd.DataFrame(records).groupby('model')['rank'].median()

    if modality_groups is not None:
        # Step 1: median rank per modality group
        modality_medians = {
            mod: _median_pct_rank(ds_list)
            for mod, ds_list in modality_groups.items()
        }
        # Step 2: mean across modalities where method has data
        all_methods = set().union(*[s.index for s in modality_medians.values()])
        overall = {}
        for method in all_methods:
            scores = [s[method] for s in modality_medians.values()
                      if method in s.index and pd.notna(s[method])]
            if scores:
                overall[method] = sum(scores) / len(scores)
        overall = pd.Series(overall)
    else:
        overall = _median_pct_rank([d for d in scores_all['dataset'].unique() if d in datasets])

    # normalize to [0,1]
    r_min, r_max = overall.min(), overall.max()
    if r_max > r_min:
        overall = (overall - r_min) / (r_max - r_min)
    df_scores['overall_score'] = overall
    return df_scores


# ── Benchmark utilities ────────────────────────────────────────────────────────

def plot_heatmap(scores, ax=None, name='', fmt='0.02f', cmap="viridis"):
    import matplotlib.pyplot as plt
    import seaborn

    if ax is None:
        _, ax = plt.subplots(1, 1, figsize=(4, 4))

    scores = scores.apply(pd.to_numeric, errors='coerce')

    def safe_normalize(x):
        x_min, x_max = np.nanmin(x), np.nanmax(x)
        if np.isnan(x_min) or np.isnan(x_max) or x_max == x_min:
            return pd.Series([0.5] * len(x), index=x.index)
        return (x - x_min) / (x_max - x_min)

    scores_normalized = scores.apply(safe_normalize, axis=0).round(2)
    seaborn.heatmap(scores_normalized, ax=ax, square=False, cbar=False,
                    annot=True, fmt=fmt, vmin=0, vmax=1, cmap=cmap)

    for text, (i, j) in zip(ax.texts, np.ndindex(scores.shape)):
        value = scores.iloc[i, j]
        if pd.isna(value):
            text.set_text('NaN')
        elif isinstance(value, (np.int64, int)):
            text.set_text(f'{value:d}')
        else:
            text.set_text(f'{value:.2f}')

    ax.tick_params(left=False, bottom=False)
    ax.xaxis.set_tick_params(width=0)
    ax.yaxis.set_tick_params(width=0)
    ax.set_title(name, pad=10)
    ax.xaxis.set_label_position('top')
    ax.xaxis.tick_top()
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='left')


def read_yaml(file_path):
    """Parse score_uns.yaml into a wide-format DataFrame (dataset, model as index cols)."""
    import yaml
    with open(file_path) as f:
        data = yaml.safe_load(f)
    rows = []
    for entry in data:
        if not isinstance(entry, dict):
            continue
        dataset_id = entry.get('dataset_id', '')
        method_id = entry.get('method_id', '')
        if dataset_id == 'missing' or dataset_id == 'None':
            continue
        for mid, mval in zip(entry.get('metric_ids', []), entry.get('metric_values', [])):
            if mval != 'None':
                try:
                    rows.append({'dataset': dataset_id, 'model': method_id,
                                 'metric': mid, 'value': float(mval)})
                except (ValueError, TypeError):
                    pass
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    wide = df.pivot_table(index=['dataset', 'model'], columns='metric',
                          values='value').reset_index()
    wide.columns.name = ''
    return wide
