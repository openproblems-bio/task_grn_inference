"""
This file centralizes the grouping specifications used across metrics.
"""

METHODS = ['positive_control', 'pearson_corr', 'grnboost', 'ppcor', 'portia', 'scenic', 'geneformer', 'scgpt', 'scenicplus', 'celloracle', 'figr', 'granie', 'scglue', 'scprint', 'negative_control']



DATASET_INFO = {
        "op": {
            "cell_type": "PBMC",
            "perturbation_type": "Drugs",
            "Inference data": " sc",
            'Measurement time': "24 hours",
            "Modality": 'Multiomics',
            "has_raw_counts": True,
        },
        # "ibd_uc": {
        #     "cell_type": "PBMC",
        #     "perturbation_type": "Chemicals/ bacteria",
        #     "Inference data": "sc",
        #     'Measurement time': "24 hours",
        #     "Modality": 'Multiomics',
        #     "has_raw_counts": True,
        # },
        # "ibd_cd": {
        #     "cell_type": "PBMC",
        #     "perturbation_type": "Chemicals/ bacteria",
        #     "Inference data": "sc",
        #     'Measurement time': "24 hours",
        #     "Modality": 'Multiomics',
        #     "has_raw_counts": True,
        # },
        "300BCG": {
            "cell_type": "PBMC",
            "perturbation_type": "Chemicals",
            "Inference data": "sc",
            'Measurement time': 'T0 and 3 months',
            "Modality": 'Transcriptomics',
            "has_raw_counts": True,
        },
        "parsebioscience": {
            "cell_type": "PBMC",
            "perturbation_type": "Cytokines",
            "Inference data": " sc/bulk",
            'Measurement time': "24 hours",
            "Modality": 'Transcriptomics',
            "has_raw_counts": False,
        },
        "xaira_HEK293T": {
            "cell_type": "HEK293T",
            "perturbation_type": "Knockout",
            "Inference data": " sc/bulk",
            'Measurement time': "7 days",
            "Modality": 'Transcriptomics',
            "has_raw_counts": True,
        },
        "xaira_HCT116": {
            "cell_type": "HCT116",
            "perturbation_type": "Knockout",
            "Inference data": " sc/bulk",
            'Measurement time': "7 days",
            "Modality": 'Transcriptomics',
            "has_raw_counts": True,
        },
        "replogle": {
            "cell_type": "K562",
            "perturbation_type": "Knockout",
            "Inference data": " sc/bulk",
            'Measurement time': "7 days",
            "Modality": 'Transcriptomics',
            "has_raw_counts": True,
        },
        "nakatake": {
            "cell_type": "SEES3 (PSC)",
            "perturbation_type": "Overexpression",
            "Inference data": "bulk",
            'Measurement time': "2 days",
            "Modality": 'Transcriptomics',
            "has_raw_counts": False,
        },
        "norman": {
            "cell_type": "K562",
            "perturbation_type": "Activation",
            "Inference data": "sc",
            'Measurement time': "7 days",
            "Modality": 'Transcriptomics',
            "has_raw_counts": True,
        },
        "adamson": {
            "cell_type": "K562",
            "perturbation_type": "Knockout",
            "Inference data": "sc",
            'Measurement time': "7 days",
            "Modality": 'Transcriptomics',
            "has_raw_counts": True,
        },
        "MSCIC": {
            "cell_type": "BMMC",
            "perturbation_type": "Observational",
            "Inference data": "sc",
            'Measurement time': "NA",
            "Modality": 'Multiomics',
            "n_donors": 10,
            "has_raw_counts": True,
            "n_inference_cells": 29284,
            "n_eval_cells": 26444,
            "technology": "10x Multiome (snRNA + snATAC)",
            "source": "NeurIPS 2021 Open Problems (GSE194122)",
        },
        "soundlife": {
            "cell_type": "CD4T",
            "perturbation_type": "Observational",
            "Inference data": "sc",
            'Measurement time': "Year 1 Day 0 → Year 2 Day 0",
            "Modality": 'Transcriptomics',
            "n_donors": 10,
            "has_raw_counts": True,
            "n_inference_cells": 25000,
            "n_eval_cells": 25000,
            "source": "SoundLife flu-vaccination longitudinal cohort",
        },
        "soundlife_vaccine": {
            "cell_type": "B",
            "perturbation_type": "Vaccination",
            "Inference data": "sc",
            'Measurement time': "Year 1 Day 0+7 → Year 1+2 Day 90",
            "Modality": 'Transcriptomics',
            "n_donors": 10,
            "has_raw_counts": True,
            "n_inference_cells": 30151,
            "n_eval_cells": 28447,
            "source": "SoundLife flu-vaccination longitudinal cohort",
        },
    }

DATASET_GROUPS = {
    "op": {
        "match": ["plate_name", "donor_id", "cell_type", "well"],
        "loose_match": ["plate_name", "donor_id", "cell_type"],
        'anchors': ['donor_id', 'plate_name'], # Anchors are preanalytical/technical variables (cell type should not be an anchor)
        "cv": ["perturbation", "cell_type"],
        "rc_tf_ac": ["perturbation", "cell_type"]
    },
    "parsebioscience": {
        "match": ["donor_id", "cell_type", "well"],
        "loose_match": ["donor_id", "cell_type"],
        'anchors': ["donor_id"],
        "cv": ["perturbation", "cell_type"],
        "rc_tf_ac": ["perturbation", "cell_type"]
    },
    "300BCG": {
        "match": ["donor_id", "cell_type"],
        "loose_match": ["cell_type"],  
        'anchors': ["donor_id"],
        "cv": ["perturbation", "cell_type"],
        "rc_tf_ac": ["perturbation", "cell_type"]
    },
    # "ibd_uc": {
    #     'anchors': ['donor_id'],
    #     "match": ["donor_id", "cell_type"],
    #     "loose_match": ["donor_id", "cell_type"],
    #     "cv": ["perturbation", "cell_type"],
    #     "rc_tf_ac": ["perturbation", "cell_type"]
    # },
    # "ibd_cd": {
    #     'anchors': ['donor_id'],
    #     "match": ["donor_id", "cell_type"],
    #     "loose_match": ["donor_id", "cell_type"],
    #     "cv": ["perturbation", "cell_type"],
    #     "rc_tf_ac": ["perturbation", "cell_type"]
    # },
    "replogle": {
        "match": ["perturbation"],
        "loose_match": ["perturbation"],
        "cv": ["perturbation"],
    },
    "norman": {
        "match": ["perturbation"],
        "loose_match": ["perturbation"],
        "cv": ["perturbation"],
    },
    "xaira_HEK293T": {
        "match": ["perturbation"],
        "loose_match": ["perturbation"],
        "cv": ["perturbation"],
    },
    "xaira_HCT116": {
        "match": ["perturbation"],
        "loose_match": ["perturbation"],
        "cv": ["perturbation"],
    },
    "nakatake": {
        "match": ["perturbation"],
        "loose_match": ["perturbation"],
        "cv": ["perturbation"],
    },
     "norman": {
        "match": ["perturbation"],
        "loose_match": ["perturbation"],
        "cv": ["perturbation"],
    },
    #  "adamson": {
    #     "match": ["perturbation"],
    #     "loose_match": ["perturbation"],
    #     "cv": ["perturbation"],
    # },
    "MSCIC": {
        'rc_tf_ac': ["cell_type"]
    },
    "soundlife": {
        'rc_tf_ac':  ["cell_type"]
    },
    "soundlife_vaccine": {
        'rc_tf_ac':  ["cell_type"]
    },

}

DATASETS = list(DATASET_GROUPS.keys())

DATASETS_CELLTYPES = {
    "replogle": "K562",
    "norman": "K562",
    # "adamson": "K562",
    "xaira_HEK293T": "HEK293T",
    "xaira_HCT116": "HCT116",
    "op": "PBMC",
    "parsebioscience": "PBMC",
    "300BCG": "PBMC",
    "ibd_uc": "PBMC",
    "ibd_cd": "PBMC",
    "nakatake": "", #TODO: fix this
    "MSCIC": "BMMC",
    "soundlife": "PBMC",
    "soundlife_vaccine": "PBMC",
}

DATASETS_METRICS = {
    'replogle': ['regression', 'ws_distance', 'tf_recovery', 'tf_binding', 'sem', 'gs_recovery', 'vc'],
    # 'adamson': ['regression',  'tf_binding', 'sem', 'gs_recovery'],
    'norman': ['regression', 'ws_distance', 'tf_binding', 'gs_recovery', 'vc', 'tf_recovery'],
    'nakatake': ['regression', 'gs_recovery', 'vc'],  # sem removed: only 5 control samples, scores below threshold
    'op': ['regression', 'vc', 'replicate_consistency', 'tf_binding', 'sem',  'gs_recovery'],
    '300BCG': ['regression', 'vc', 'replicate_consistency', 'tf_binding', 'gs_recovery'],  # sem excluded: single perturbation condition (LPS only) forces CV to cross cell-type boundaries; learned TF shocks are cell-type-specific and cannot transfer
    # 'ibd_uc': ['regression', 'tf_binding', 'gs_recovery', 'replicate_consistency'],
    # 'ibd_cd': ['regression', 'tf_binding', 'gs_recovery', 'replicate_consistency'],
    'parsebioscience': ['regression', 'vc', 'replicate_consistency', 'tf_binding', 'sem',  'gs_recovery'],
    'xaira_HEK293T': ['regression', 'ws_distance', 'tf_recovery', 'tf_binding', 'sem', 'gs_recovery', 'vc'],
    'xaira_HCT116': ['regression', 'ws_distance', 'tf_recovery', 'tf_binding', 'sem', 'gs_recovery', 'vc'],
    'MSCIC': ['regression', 'gs_recovery', 'replicate_consistency'],
    'soundlife': ['regression', 'replicate_consistency', 'tf_binding', 'gs_recovery'],
    'soundlife_vaccine': ['regression', 'replicate_consistency', 'tf_binding', 'gs_recovery']
}

# CV group column for datasets that use cell type as CV split (no perturbation data). if not given, uses perturbation column by default
DATASETS_CV_GROUPS = {
    'MSCIC': 'donor_id',
    'soundlife': 'donor_id',
    'soundlife_vaccine': 'donor_id',
}

# Inputs of process_datasets. rna and rna_all: always. evaluation: evaluation_data/{ds}_{format}.h5ad.
# DE (tf_recovery) and evaluation_sc (ws_distance) follow from DATASETS_METRICS.
DATASETS_INPUTS = {
    'op':                {'evaluation': 'bulk', 'atac': True},
    '300BCG':            {'evaluation': 'bulk', 'train_sc': True},
    'parsebioscience':   {'evaluation': 'bulk', 'train_sc': True},
    'nakatake':          {'evaluation': 'bulk'},
    'replogle':          {'evaluation': 'bulk', 'train_sc': True},
    'norman':            {'evaluation': 'bulk', 'train_sc': True},
    'xaira_HEK293T':     {'evaluation': 'bulk', 'train_sc': True},
    'xaira_HCT116':      {'evaluation': 'bulk', 'train_sc': True},
    'MSCIC':             {'evaluation': 'sc', 'atac': True},
    'soundlife':         {'evaluation': 'sc'},
    'soundlife_vaccine': {'evaluation': 'sc'},
}


METRICS_DATASETS = {}
for dataset, metrics in DATASETS_METRICS.items():
    for metric in metrics:
        METRICS_DATASETS.setdefault(metric, []).append(dataset)

METRICS = [
       'r_precision', 'r_recall', 
       'ws_precision', 'ws_recall', 
       'vc', 
       'sem', 
    #    'sem_raw',
       't_rec_precision', 't_rec_recall',
    #    't_rec_f1',
       'replicate_consistency',       
    #    'tfb_precision', 'tfb_recall',  
       'tfb_f1',
    #    'gs_precision', 'gs_recall', 
       'gs_f1',
       ]
    
METRIC_THRESHOLDS = {
    # Regression metrics: R2-based, meaningful if > 0.001
    'r_precision': 0.001,
    'r_recall': 0.001,
    
    # Wasserstein distance metrics: meaningful if > 0.5
    'ws_precision': 0.5,
    'ws_recall': 0.5,
    
    # Virtual cell: R2-based, meaningful if > 0.01
    'vc': 0.01,
    
    # SEM (Structural Equation Modeling): R2-based, meaningful if > 0.01
    'sem': 0.01,
    
    # TF recovery metrics: t-statistics, meaningful if > 2.0 (p<0.05)
    't_rec_precision': 2.0,
    't_rec_recall': 2.0,
    
    # Replicate consistency: meaningful if > 0.3
    'replicate_consistency': 0.3,
    
    # TF binding F1: meaningful if > 0.05
    'tfb_f1': 0.05,
    
    # Gene set recovery F1: meaningful if > 0.05
    'gs_f1': 0.05,
}
surrogate_names = {
    # -- methods
    'scprint': 'scPRINT',
    'collectri': 'CollectRI',
    'scenicplus':'Scenic+', 
    'celloracle':'CellOracle', 
    'figr':'FigR',
    'grnboost2':'GRNBoost2',
    'grnboost':'GRNBoost2',
    'ppcor':'PPCOR',
    'portia':'Portia',
    'baseline':'Baseline',
    'cov_net': 'Pearson cov',
    'granie':'GRaNIE',
    'scglue':'scGLUE',
    'pearson_corr': 'Pearson Corr.',
    'scenic': 'Scenic',
    'positive_control':'Positive Ctrl',
    'negative_control':'Negative Ctrl',
    'scgpt': 'scGPT',
    # 'spearman_corr': 'Spearman Corr.',  # excluded from analysis
    'geneformer': 'Geneformer',

    # -- metrics
    'regression': 'Regression',
    'tf_recovery': 'TF Recovery',
    'r_precision': "Regression (precision)", 
    'r_recall': "Regression (recall)", 
    'r_f1': "Regression (F1)",
    'r_raw': "Regression (raw)",
    'ws_precision': "WS (precision)", 
    'ws_recall': "WS (recall)", 
    'ws_distance': "WS distance", 
    'ws_f1': "WS (F1)",
    'ws_raw': "WS (raw)",
    'sem': 'SEM',
    't_rec_precision': 'TF recovery (precision)',
    't_rec_recall': 'TF recovery (recall)',
    't_rec_f1': 'TF recovery (F1)',
    'replicate_consistency': 'Replicate consistency',
    'anchor_regression': 'Anchor regression',
    'vc': 'Virtual cell',
    'tfb_precision': 'TF binding (precision)',
    'tfb_recall': 'TF binding (recall)',
    'tfb_f1': 'TF binding',
    'tf_binding': 'TF binding',
    'gs_precision': 'GS (precision)',
    'gs_recall': 'GS (recall)',
    'gs_f1': 'Gene sets recovery',
    'gs_recovery': 'Gene sets recovery',

    # -- datasets
    'op':'OPSCA',
    'nakatake': 'Nakatake', 
    'norman': 'Norman', 
    # 'adamson':'Adamson', 
    'replogle': 'Replogle',
    'xaira_HCT116': 'Xaira:HCT116',
    'xaira_HEK293T': 'Xaira:HEK293T',
    'parsebioscience': 'ParseBioscience',
    'ibd_uc': 'IBD:UC',
    'ibd_cd': 'IBD:CD',
    '300BCG': '300BCG',
    'MSCIC': 'MSCIC',
    'soundlife': 'SoundLife',
    'soundlife_vaccine': 'SoundLife:Vaccine',
    }

def generate_config_env(output_path='src/utils/config.env'):
    """Generate a simple env-style config file with dataset-specific configurations."""
    
    with open(output_path, 'w') as f:
        f.write("# Auto-generated dataset configuration\n")
        f.write("# Format: DATASET_VARIABLE=value\n\n")
        
        # Global lists
        f.write("# Global lists (comma-separated)\n")
        f.write(f'METHODS="{",".join(METHODS)}"\n')
        f.write(f'METRICS="{",".join(METRICS)}"\n')
        f.write(f'DATASETS="{",".join(DATASETS)}"\n')
        
        # Cell types
        f.write("\n# Cell types\n")
        for dataset, cell_type in DATASETS_CELLTYPES.items():
            var_name = f"CELLTYPE_{dataset}"
            f.write(f'{var_name}="{cell_type}"\n')
        
        # CV groups (for datasets without perturbation data, e.g. MSCIC)
        f.write("\n# CV group columns\n")
        for dataset, cv_col in DATASETS_CV_GROUPS.items():
            var_name = f"CV_GROUPS_{dataset}"
            f.write(f'{var_name}="{cv_col}"\n')
    
        for dataset, metrics in DATASETS_METRICS.items():
            var_name = f"METRICS_{dataset}"
            metrics_str = ",".join(metrics)
            f.write(f'{var_name}="{metrics_str}"\n')

        f.write("\n# process_datasets inputs\n")
        for dataset, inputs in DATASETS_INPUTS.items():
            f.write(f'EVALUATION_{dataset}="{inputs["evaluation"]}"\n')
            for k in ('atac', 'train_sc'):
                if inputs.get(k):
                    f.write(f'{k.upper()}_{dataset}=1\n')

    print(f"Config file generated at: {output_path}")
    return output_path


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description='Generate dataset configuration')
    parser.add_argument('--output', type=str, default='src/utils/config.env',
                       help='Output path for the config file')
    args = parser.parse_args()
    
    generate_config_env(args.output)

