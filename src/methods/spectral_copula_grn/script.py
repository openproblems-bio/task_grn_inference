import os
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.special import ndtri
from sklearn.decomposition import TruncatedSVD
from sklearn.preprocessing import normalize

## VIASH START
par = {
    "rna": "resources_test/grn_benchmark/inference_data/op_rna.h5ad",
    "tf_all": "resources_test/grn_benchmark/prior/tf_all.csv",
    "prediction": "output/spectral_copula_grn.h5ad",
    "max_n_links": 50000,
    "layer": "lognorm",
    "seed": 32,
    "dataset_id": "op",
    "apply_tf_methods": True,
    "num_workers": 2,
    "temp_dir": "output/temdir",
}
meta = {
    "name": "spectral_copula_grn",
}
## VIASH END


def _extract_expression_matrix(adata: ad.AnnData, req_layer: str | None = None, max_cells: int = 25000, seed: int = 0) -> np.ndarray:
    if req_layer and req_layer in adata.layers:
        X = adata.layers[req_layer]
    elif "lognorm" in adata.layers:
        X = adata.layers["lognorm"]
    elif "X_norm" in adata.layers:
        X = adata.layers["X_norm"]
    elif "normalized" in adata.layers:
        X = adata.layers["normalized"]
    else:
        X = adata.X

    n_obs = X.shape[0]
    if n_obs > max_cells:
        rng = np.random.RandomState(seed)
        idx = np.sort(rng.choice(n_obs, size=max_cells, replace=False))
        X = X[idx]

    if sp.issparse(X):
        X = X.toarray()
    X = np.asarray(X, dtype=np.float32)
    if not np.all(np.isfinite(X)):
        X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
    if X.size > 0 and float(np.max(X)) > 35.0 and float(np.min(X)) >= 0.0:
        lib = X.sum(axis=1, keepdims=True)
        X = np.log1p(X * (10000.0 / np.maximum(lib, 1.0))).astype(np.float32)
    return X


def _zscore_cols(X: np.ndarray, inplace: bool = False) -> tuple[np.ndarray, np.ndarray]:
    n = float(X.shape[0])
    mu = X.mean(axis=0, dtype=np.float64)
    sq_sum = np.zeros(X.shape[1], dtype=np.float64)
    mu32 = mu.astype(np.float32)
    for s in range(0, X.shape[0], 2048):
        blk = X[s : s + 2048] - mu32[None, :]
        sq_sum += np.einsum("ij,ij->j", blk, blk, dtype=np.float64)
    var = sq_sum / max(n, 1.0)
    valid = var > 1e-10
    inv_sd = np.where(valid, 1.0 / np.sqrt(np.where(valid, var, 1.0)), 0.0).astype(np.float32)
    if inplace:
        X -= mu32[None, :]
        X *= inv_sd[None, :]
        return X, valid
    Z = (X - mu32[None, :]) * inv_sd[None, :]
    return Z.astype(np.float32, copy=False), valid


def _oracle_shrinkage_alpha(Z_tf: np.ndarray) -> float:
    n, p = Z_tf.shape
    if n <= 3 or p <= 1:
        return 0.35
    S = (Z_tf.T @ Z_tf).astype(np.float64) / float(n)
    tr_s = np.trace(S)
    tr_s2 = float(np.sum(S * S))
    num = (1.0 - 2.0 / p) * tr_s2 + tr_s * tr_s
    den = (n + 1.0 - 2.0 / p) * (tr_s2 - (tr_s * tr_s) / p)
    if den <= 1e-12:
        return 0.35
    return float(np.clip(num / den, 0.08, 0.75))


def _tf_direct_and_partial(
    Z: np.ndarray,
    tf_idx: np.ndarray,
    valid_gene: np.ndarray,
    alpha_floor: float = 0.28,
    alpha_mult: float = 3.0,
) -> tuple[np.ndarray, np.ndarray]:
    n, G = Z.shape
    T = len(tf_idx)
    if T == 0 or n <= 1:
        z = np.zeros((T, G), dtype=np.float32)
        return z, z

    Z_tf = Z[:, tf_idx]
    S_tg = (Z_tf.T @ Z).astype(np.float64) / float(n)
    C = S_tg.copy()
    C[:, ~valid_gene] = 0.0
    C[~valid_gene[tf_idx], :] = 0.0
    C[np.arange(T), tf_idx] = 0.0

    if n == 2:
        c32 = np.clip(C, -1.0, 1.0).astype(np.float32)
        return c32, c32

    S_tt = (Z_tf.T @ Z_tf).astype(np.float64) / float(n)
    base_alpha = _oracle_shrinkage_alpha(Z_tf)
    alpha = float(np.clip(max(alpha_floor, base_alpha * alpha_mult), alpha_floor, 0.80))

    S_reg = (1.0 - alpha) * S_tt
    np.fill_diagonal(S_reg, np.diag(S_reg) + alpha)
    S_tg_reg = (1.0 - alpha) * S_tg

    Theta = np.linalg.solve(S_reg, np.eye(T, dtype=np.float64))
    diag_th = np.maximum(np.diag(Theta), 1e-10)
    B = Theta @ S_tg_reg

    r2_g = np.clip(np.sum(S_tg_reg * B, axis=0), 0.0, 0.85)
    resid_sd_g = np.sqrt(1.0 - r2_g)
    P = B / (np.sqrt(diag_th)[:, None] * resid_sd_g[None, :])

    P_tt = -Theta / np.sqrt(np.outer(diag_th, diag_th))
    np.fill_diagonal(P_tt, 0.0)
    P[:, tf_idx] = P_tt

    P[:, ~valid_gene] = 0.0
    P[~valid_gene[tf_idx], :] = 0.0
    return np.clip(C, -1.0, 1.0).astype(np.float32), np.clip(P, -1.0, 1.0).astype(np.float32)


def _rms_norm(M: np.ndarray) -> np.ndarray:
    rms = float(np.sqrt(np.mean(M.astype(np.float64) ** 2)))
    if rms < 1e-10:
        return M
    return (M / rms).astype(np.float32)


def _chunked_knn_diffuse(X: np.ndarray, k: int = 15, alpha: float = 0.55, seed: int = 0) -> np.ndarray:
    n, g = X.shape
    d = min(50, n - 2, g - 1)
    if d < 5 or n < 100:
        return X
    v = X.var(axis=0)
    top_g = np.argsort(-v)[: min(2500, g)]
    Z = TruncatedSVD(n_components=d, random_state=seed).fit_transform(X[:, top_g]).astype(np.float32)
    Z = np.ascontiguousarray(normalize(Z, norm="l2", axis=1))

    ke = min(k, n - 1)
    X_out = np.empty_like(X, dtype=np.float32)
    q_chunk, r_chunk = 1024, 8192

    for qs in range(0, n, q_chunk):
        qe = min(n, qs + q_chunk)
        qb = Z[qs:qe]
        row = np.arange(qe - qs)[:, None]
        best_s = None
        best_i = None
        for rs in range(0, n, r_chunk):
            re = min(n, rs + r_chunk)
            sim = qb @ Z[rs:re].T
            kb = min(ke + 1, re - rs)
            part = (
                np.argpartition(-sim, kb - 1, axis=1)[:, :kb]
                if kb < re - rs
                else np.broadcast_to(np.arange(re - rs)[None, :], sim.shape)
            )
            s_sub = sim[row, part]
            i_sub = (part + rs).astype(np.int32)
            if best_s is None:
                best_s, best_i = s_sub, i_sub
            else:
                cs = np.hstack([best_s, s_sub])
                ci = np.hstack([best_i, i_sub])
                p2 = np.argpartition(-cs, ke, axis=1)[:, : ke + 1]
                best_s, best_i = cs[row, p2], ci[row, p2]
        order = np.lexsort((best_i, -best_s))
        bs = best_s[row, order]
        bi = best_i[row, order]
        dist = np.clip(1.0 - bs, 0.0, 2.0)
        sig = np.maximum(dist[:, min(5, ke) : min(5, ke) + 1], 0.04)
        w = np.exp(-0.5 * (dist / sig) ** 2).astype(np.float32)
        w /= np.maximum(w.sum(axis=1, keepdims=True), 1e-8)

        m = qe - qs
        W_blk = sp.csr_matrix(
            (w.ravel(), (np.repeat(np.arange(m), ke + 1), bi.ravel())),
            shape=(m, n),
            dtype=np.float32,
        )
        X_out[qs:qe] = (1.0 - alpha) * X[qs:qe] + alpha * (W_blk @ X)

    return X_out


def _gaussian_copula_transform(X: np.ndarray) -> np.ndarray:
    n, g = X.shape
    out = np.empty((n, g), dtype=np.float32)
    denom = float(n + 0.25)
    for j in range(g):
        col = X[:, j]
        pos = col > 0.0
        n_pos = int(pos.sum())
        if n_pos == 0 or n_pos == n:
            if float(col.max() - col.min()) < 1e-12:
                out[:, j] = 0.0
                continue
            order = np.argsort(col, kind="mergesort")
            ranks = np.empty(n, dtype=np.float64)
            ranks[order] = np.arange(1, n + 1, dtype=np.float64)
            out[:, j] = ndtri(np.clip((ranks - 0.375) / denom, 1e-5, 1.0 - 1e-5)).astype(np.float32)
        else:
            n_zero = n - n_pos
            z_zero = float(ndtri(np.clip((0.5 * (n_zero + 1) - 0.375) / denom, 1e-5, 1.0 - 1e-5)))
            res = np.full(n, z_zero, dtype=np.float32)
            p_vals = col[pos]
            order = np.argsort(p_vals, kind="mergesort")
            p_ranks = np.empty(n_pos, dtype=np.float64)
            p_ranks[order] = np.arange(n_zero + 1, n + 1, dtype=np.float64)
            res[pos] = ndtri(np.clip((p_ranks - 0.375) / denom, 1e-5, 1.0 - 1e-5)).astype(np.float32)
            out[:, j] = res
    return out


def _signed_hybrid_clr(W: np.ndarray, beta_clr: float = 0.35, row_w: float = 0.45, col_w: float = 0.55) -> np.ndarray:
    mag = np.abs(W).astype(np.float64)
    sgn = np.sign(W).astype(np.float64)
    r_mu = mag.mean(axis=1, keepdims=True)
    r_sd = np.maximum(mag.std(axis=1, keepdims=True), 1e-6)
    z_r = np.maximum(0.0, (mag - r_mu) / r_sd)
    c_mu = mag.mean(axis=0, keepdims=True)
    c_sd = np.maximum(mag.std(axis=0, keepdims=True), 1e-6)
    z_c = np.maximum(0.0, (mag - c_mu) / c_sd)
    clr = np.sqrt(row_w * (z_r * z_r) + col_w * (z_c * z_c))
    score = sgn * mag * (1.0 + beta_clr * np.minimum(clr, 8.0))
    return score.astype(np.float32)


def _balanced_top_edges(
    S: np.ndarray,
    tf_names: np.ndarray,
    gene_names: np.ndarray,
    tf_idx: np.ndarray,
    max_n_links: int = 50000,
) -> pd.DataFrame:
    T, G = S.shape
    mag = np.abs(S).copy()
    mag[np.arange(T), tf_idx] = -1.0

    selected_mask = np.zeros((T, G), dtype=bool)
    budget_target = int(0.28 * max_n_links)
    budget_tf = int(0.14 * max_n_links)

    valid_targets = np.where(mag.max(axis=0) > 0.0)[0]
    if len(valid_targets) > 0:
        k_t = max(1, min(4, budget_target // len(valid_targets)))
        for g in valid_targets:
            col = mag[:, g]
            top_r = np.argpartition(-col, k_t - 1)[:k_t] if k_t < T else np.arange(T)
            top_r = top_r[col[top_r] > 0.0]
            selected_mask[top_r, g] = True

    valid_tfs = np.where(mag.max(axis=1) > 0.0)[0]
    if len(valid_tfs) > 0:
        k_s = max(5, min(12, budget_tf // len(valid_tfs)))
        for t in valid_tfs:
            row = mag[t]
            top_c = np.argpartition(-row, k_s - 1)[:k_s] if k_s < G else np.arange(G)
            top_c = top_c[row[top_c] > 0.0]
            selected_mask[t, top_c] = True

    n_cur = int(selected_mask.sum())
    if n_cur > max_n_links:
        rs, cs = np.where(selected_mask)
        vals = mag[rs, cs]
        order = np.lexsort((cs, rs, -vals))[:max_n_links]
        rs, cs = rs[order], cs[order]
    else:
        rem = max_n_links - n_cur
        if rem > 0:
            rem_mag = mag.copy()
            rem_mag[selected_mask] = -1.0
            flat = rem_mag.ravel()
            n_pos = int((flat > 0.0).sum())
            take = min(rem, n_pos)
            if take > 0:
                top_flat = np.argpartition(-flat, take - 1)[:take] if take < flat.size else np.arange(flat.size)
                add_r, add_c = np.unravel_index(top_flat, (T, G))
                selected_mask[add_r, add_c] = True
        rs, cs = np.where(selected_mask)
        vals = mag[rs, cs]
        order = np.lexsort((cs, rs, -vals))[:max_n_links]
        rs, cs = rs[order], cs[order]

    return pd.DataFrame(
        {
            "source": tf_names[rs],
            "target": gene_names[cs],
            "weight": S[rs, cs].astype(np.float64),
        }
    )


def infer_spectral_copula_grn(
    adata: ad.AnnData,
    tf_all: np.ndarray,
    req_layer: str | None = None,
    max_n_links: int = 50000,
    max_cells: int = 25000,
    seed: int = 0,
) -> pd.DataFrame:
    X = _extract_expression_matrix(adata, req_layer=req_layer, max_cells=max_cells, seed=seed)
    n_cells, n_genes = X.shape
    gene_names = np.asarray(adata.var_names.astype(str))
    tf_set = set(str(x) for x in tf_all)
    tf_idx = np.array([i for i, g in enumerate(gene_names) if g in tf_set], dtype=np.int64)
    tf_names = gene_names[tf_idx]

    if len(tf_idx) == 0:
        return pd.DataFrame(columns=["source", "target", "weight"])

    Z_raw, valid_raw = _zscore_cols(X, inplace=False)
    C_raw, P_raw = _tf_direct_and_partial(Z_raw, tf_idx, valid_raw, alpha_floor=0.28, alpha_mult=3.0)
    del Z_raw

    X_cop = _gaussian_copula_transform(X)
    Z_cop, valid_cop = _zscore_cols(X_cop, inplace=True)
    C_cop, P_cop = _tf_direct_and_partial(Z_cop, tf_idx, valid_cop, alpha_floor=0.28, alpha_mult=3.0)
    del X_cop, Z_cop

    sparsity = float(np.mean(X <= 0.0))
    if n_cells >= 400 and sparsity >= 0.25:
        X_diff = _chunked_knn_diffuse(X, k=15, alpha=0.55, seed=seed)
        del X
        Z_diff, valid_diff = _zscore_cols(X_diff, inplace=True)
        C_diff, P_diff = _tf_direct_and_partial(Z_diff, tf_idx, valid_diff, alpha_floor=0.30, alpha_mult=3.5)

        k_pc = min(8, n_cells // 50, n_genes - 2)
        if k_pc >= 2:
            if n_genes > 2500:
                g_e = np.einsum("ij,ij->j", Z_diff, Z_diff, dtype=np.float64)
                top_pc_g = np.argsort(-g_e)[:2500]
                U = TruncatedSVD(n_components=k_pc, random_state=seed).fit_transform(Z_diff[:, top_pc_g])
            else:
                U = TruncatedSVD(n_components=k_pc, random_state=seed).fit_transform(Z_diff)
            Q, _ = np.linalg.qr(U, mode="reduced")
            Q32 = Q.astype(np.float32)
            proj = Q32.T @ Z_diff
            Z_diff -= Q32 @ proj
            del proj
            Z_res, valid_res = _zscore_cols(Z_diff, inplace=True)
            _, P_res = _tf_direct_and_partial(Z_res, tf_idx, valid_res, alpha_floor=0.32, alpha_mult=3.5)
            del Z_res
        else:
            P_res = P_diff
        del X_diff, Z_diff

        C_multi = _rms_norm(0.35 * _rms_norm(C_raw) + 0.30 * _rms_norm(C_cop) + 0.35 * _rms_norm(C_diff))
        P_multi = _rms_norm(
            0.25 * _rms_norm(P_raw)
            + 0.20 * _rms_norm(P_cop)
            + 0.35 * _rms_norm(P_diff)
            + 0.20 * _rms_norm(P_res)
        )
        W_fused = 0.52 * C_multi + 0.48 * P_multi
    else:
        del X
        C_multi = _rms_norm(0.55 * _rms_norm(C_raw) + 0.45 * _rms_norm(C_cop))
        P_multi = _rms_norm(0.55 * _rms_norm(P_raw) + 0.45 * _rms_norm(P_cop))
        W_fused = 0.45 * C_multi + 0.55 * P_multi

    S_cal = _signed_hybrid_clr(W_fused, beta_clr=0.35, row_w=0.45, col_w=0.55)
    return _balanced_top_edges(S_cal, tf_names, gene_names, tf_idx, max_n_links=max_n_links)


print("Reading input RNA and TF list", flush=True)
adata = ad.read_h5ad(par["rna"])
tf_all = np.loadtxt(par["tf_all"], dtype=str)
if tf_all.ndim == 0:
    tf_all = np.array([str(tf_all)])

max_n_links = int(par.get("max_n_links") or 50000)
seed = int(par.get("seed") if par.get("seed") is not None else 32)
req_layer = par.get("layer")

print(f"Inferring SpectralCopula-GRN on shape={adata.shape}, max_n_links={max_n_links}", flush=True)
net = infer_spectral_copula_grn(
    adata,
    tf_all=tf_all,
    req_layer=req_layer,
    max_n_links=max_n_links,
    max_cells=25000,
    seed=seed,
)

# Clean final formatting strictly per geneRNBI prediction contract
net = net[net["source"] != net["target"]].copy()
net["weight"] = net["weight"].astype(str)

dataset_id = adata.uns.get("dataset_id", par.get("dataset_id", "unknown"))
method_id = meta["name"] if isinstance(meta, dict) and "name" in meta else "spectral_copula_grn"

output = ad.AnnData(
    X=None,
    uns={
        "method_id": str(method_id),
        "dataset_id": str(dataset_id),
        "prediction": net[["source", "target", "weight"]],
    },
)

out_dir = os.path.dirname(par["prediction"])
if out_dir:
    os.makedirs(out_dir, exist_ok=True)
output.write_h5ad(par["prediction"])
print(f"Saved {len(net)} edges ({net['source'].nunique()} TFs) to {par['prediction']}", flush=True)
