"""Prepare the sci-Plex 3 AnnData file for the web app (Scanpy / AnnData).

Usage:
    python preprocess.py path/to/sciplex3_pca_umap.h5ad

Input: one .h5ad file with
    obs                 cell annotations from GEO (cell_type, product_name, dose,
                        vehicle, replicate, time_point, pathway_level_1)
    layers['counts']    raw UMI counts (X is used if it holds raw counts)
    obsm['X_umap']      UMAP coordinates computed with Scanpy (optional)

Output (v1):
    data/data.js    window.SCIPLEX: per-condition averages for a set of genes, plus
                    UMAP position, metadata and gene expression for a sample of cells
    data/cells.js   window.CELLS: UMAP position, cell line, drug and dose of every
                    kept cell (no expression), drawn as the background of the UMAP
Both files use the same UMAP coordinates and the same drug numbering. The web app
never loads the full matrix.

The count matrix is read in chunks, so the whole file is never held in memory.
"""
import argparse
import base64
import json
import shutil
import zlib
import time
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from anndata.io import read_elem, sparse_dataset
from scipy import sparse

CELL_LINES = ["A549", "MCF7", "K562"]
DOSES = [10, 100, 1000, 10000]  # nM


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def choose_genes(change, n_cells, overall_mean, gene_names, n_genes, forced):
    """Pick expressed genes whose change vs vehicle is largest on average."""
    ok = n_cells >= 15
    if ok.sum() < 10:
        ok = n_cells >= 5
    with np.errstate(invalid="ignore"):
        score = np.nanmean(np.abs(change[ok]), axis=0)
    score[overall_mean < 1.0] = -1
    score[np.isnan(score)] = -1
    lookup = {}
    for i, nm in enumerate(gene_names):
        lookup.setdefault(nm.upper(), i)
    picked = []
    for nm in forced:
        i = lookup.get(nm.upper())
        if i is None:
            log(f"  requested gene not found: {nm}")
        elif i not in picked:
            picked.append(i)
    names = {gene_names[i] for i in picked}
    for i in np.argsort(-score):
        if len(picked) >= n_genes:
            break
        if score[i] <= 0 or gene_names[i] in names:
            continue
        picked.append(int(i))
        names.add(gene_names[i])
    picked = np.array(picked)
    # order from most up to most down so the dose x gene matrix is readable
    return picked[np.argsort(-np.nanmean(change[ok][:, picked], axis=0))]


def scanpy_umap(norm_counts, seed):
    """UMAP of the sampled cells, with the settings used for the full data."""
    s = ad.AnnData(norm_counts.copy())
    sc.pp.log1p(s)
    sc.pp.highly_variable_genes(s, n_top_genes=3000)
    sc.pp.pca(s, n_comps=50, random_state=seed)
    sc.pp.neighbors(s, n_neighbors=15, n_pcs=50, random_state=seed)
    sc.tl.umap(s, random_state=seed)
    return np.asarray(s.obsm["X_umap"], dtype=float)


MISSING = 65535


def q16(x):
    """level -> uint16 (x 1000); NaN -> MISSING."""
    out = np.where(np.isnan(x), MISSING, np.clip(np.round(np.nan_to_num(x) * 1000), 0, MISSING - 1))
    return out.astype("<u2")


def write_gene_files(folder, searchable, level, rep_level_all, single, gene_names):
    """v1: one small file per searchable gene, loaded by the page when the gene is selected.

    Each file calls window.SCIPLEX_GENE(index, base64) with zlib-compressed little-endian data:
      uint32 nCond, uint16 level[nCond], uint16 rep[2 * nCond] (condition-major, rep1 then rep2),
      uint32 nnz, uint32 cell[nnz] (rows of data.js cells, ascending), uint8 expr[nnz] (log2(1+x)*10).
    Conditions are cell line x (vehicle, drug x dose), in the order used for nCells.
    """
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    csc = single.tocsc()
    total = 0
    for k, g in enumerate(searchable):
        lo, hi = csc.indptr[g], csc.indptr[g + 1]
        cells = csc.indices[lo:hi]
        order = np.argsort(cells)
        expr = np.clip(np.round(np.log2(1 + csc.data[lo:hi][order]) * 10), 0, 255).astype("u1")
        nc = level.shape[0]
        blob = b"".join([
            np.uint32(nc).astype("<u4").tobytes(), q16(level[:, g]).tobytes(), q16(rep_level_all[:, g]).tobytes(),
            np.uint32(len(cells)).astype("<u4").tobytes(), cells[order].astype("<u4").tobytes(), expr.tobytes(),
        ])
        text = "SCIPLEX_GENE(%d,\"%s\");\n" % (k, base64.b64encode(zlib.compress(blob, 9)).decode())
        (folder / ("%05d.js" % k)).write_text(text, encoding="ascii")
        total += len(text)
        if k % 2000 == 1999:
            log(f"  {k + 1} / {len(searchable)} gene files")
    log(f"wrote {len(searchable)} gene files to {folder} ({total / 1e6:.0f} MB)")


def main():
    here = Path(__file__).resolve().parent
    default_out = (here.parent if here.name == "preprocessing" else here) / "data" / "data.js"
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("h5ad", help="AnnData file with the sci-Plex 3 screen")
    ap.add_argument("--out", default=str(default_out))
    ap.add_argument("--n-genes", type=int, default=60, help="number of genes shown in the app")
    ap.add_argument("--genes", default="", help="comma-separated gene names to always include")
    ap.add_argument("--cells-per-condition", type=int, default=25, help="single cells kept per drug/dose/cell line")
    ap.add_argument("--vehicle-cells", type=int, default=1500, help="vehicle cells kept per cell line")
    ap.add_argument("--min-cells", type=int, default=5, help="conditions with fewer cells are left empty")
    ap.add_argument("--chunk", type=int, default=20000, help="cells read at a time")
    ap.add_argument("--recompute-umap", action="store_true", help="ignore obsm['X_umap'] and run Scanpy UMAP on the sampled cells")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--gene-min-frac", type=float, default=0.01,
                    help="v1: genes detected in at least this fraction of kept cells get a searchable file in data/genes/")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    sc.settings.verbosity = 0

    # ---- annotations -------------------------------------------------------
    log(f"opening {Path(a.h5ad).name}")
    f = h5py.File(a.h5ad, "r")
    obs = read_elem(f["obs"])
    var = read_elem(f["var"])
    if "layers" in f and "counts" in f["layers"]:
        counts = sparse_dataset(f["layers/counts"])
    else:
        counts = sparse_dataset(f["X"])
        head = counts[:200].data
        if len(head) and not np.allclose(head, np.round(head)):
            raise SystemExit("no layers['counts'] and X is not raw counts")
    n_all = obs.shape[0]
    gene_id = (var["gene_id"] if "gene_id" in var else pd.Series(var.index, index=var.index)).astype(str).values
    sym_col = next((c for c in ("gene_symbol", "gene_short_name") if c in var), None)
    symbol = (var[sym_col].astype(str).values if sym_col else var.index.astype(str).values)
    human = np.array([g.startswith("ENSG") for g in gene_id])
    if not human.any():
        human[:] = True
    human_cols = np.flatnonzero(human)
    gene_names = symbol[human]
    G = len(human_cols)
    log(f"  {n_all} cells, {len(var)} genes ({G} human)")

    veh = obs["vehicle"].astype(str).str.upper().eq("TRUE").values
    name = obs["product_name"].astype(str).str.strip()
    keep = (obs["cell_type"].isin(CELL_LINES).values & (obs["time_point"].astype(float).values == 24)
            & obs["product_name"].notna().values & (veh | obs["dose"].isin(DOSES).values))
    log(f"  {int(keep.sum())} cells are 24 h, with a cell line and a treatment")

    # ---- conditions: cell line x drug x dose, plus one vehicle per cell line
    kept = np.flatnonzero(keep)
    o = obs.iloc[kept]
    v = veh[kept]
    nm = name.iloc[kept].values
    path = o["pathway_level_1"].astype(str).values
    dr = pd.DataFrame({"name": nm[~v], "pathway": path[~v]}).groupby("name")["pathway"].agg(lambda s: s.mode().iat[0])
    drugs = dr.reset_index().sort_values(["pathway", "name"]).reset_index(drop=True)
    D = len(drugs)
    cl_idx = o["cell_type"].astype(str).map({c: i for i, c in enumerate(CELL_LINES)}).values.astype(int)
    d_idx = np.where(v, -1, pd.Series(np.arange(D), index=drugs["name"]).reindex(nm).fillna(-1).values).astype(int)
    s_idx = np.where(v, -1, o["dose"].astype(float).map({float(d): i for i, d in enumerate(DOSES)}).fillna(-1).values).astype(int)
    rep = (o["replicate"].astype(str) == "rep2").values.astype(int)
    per_cl = D * 4 + 1
    C = 3 * per_cl
    cond = cl_idx * per_cl + np.where(d_idx < 0, 0, 1 + d_idx * 4 + s_idx)
    n_rep = np.bincount(cond * 2 + rep, minlength=2 * C)
    n_cells = n_rep[0::2] + n_rep[1::2]
    log(f"  {D} drugs, {int((n_cells > 0).sum())} of {C} conditions have cells")

    group_of = np.full(n_all, -1, dtype=np.int32)  # condition x replicate
    group_of[kept] = cond * 2 + rep
    rank = pd.Series(rng.random(len(kept))).groupby(cond).rank(method="first").values
    samp = rank <= np.where(d_idx < 0, a.vehicle_cells, a.cells_per_condition)
    is_samp = np.zeros(n_all, dtype=bool)
    is_samp[kept[samp]] = True
    log(f"  keeping {int(samp.sum())} single cells for the scatter plot")

    # ---- one pass over the counts, in chunks ------------------------------
    log("normalising and averaging")
    sums = np.zeros((2 * C, G), dtype=np.float32)
    det = np.zeros(G, dtype=np.int64)  # v1: kept cells in which each gene is detected
    parts = []
    for r0 in range(0, n_all, a.chunk):
        r1 = min(n_all, r0 + a.chunk)
        chunk = ad.AnnData(sparse.csr_matrix(counts[r0:r1], dtype=np.float32))
        sc.pp.normalize_total(chunk, target_sum=1e4)
        grp = group_of[r0:r1]
        rows = np.flatnonzero(grp >= 0)
        if len(rows):
            X = sparse.csr_matrix(chunk.X)[rows][:, human_cols]
            onehot = sparse.csr_matrix((np.ones(len(rows), dtype=np.float32), (grp[rows], np.arange(len(rows)))),
                                       shape=(2 * C, len(rows)))
            S = (onehot @ X).tocoo()
            sums[S.row, S.col] += S.data
            det += np.bincount(X.indices, minlength=G)
            sm = is_samp[r0:r1][rows]
            if sm.any():
                parts.append(X[sm])
        if (r0 // a.chunk) % 5 == 4 or r1 == n_all:
            log(f"  {r1} / {n_all} cells")
    single = sparse.vstack(parts).tocsr()  # normalised counts of the sampled cells, in file order

    # ---- expression level and change vs vehicle ---------------------------
    log("computing expression level and change vs vehicle")
    with np.errstate(invalid="ignore", divide="ignore"):
        level = np.log2(1 + (sums[0::2] + sums[1::2]) / n_cells[:, None])
    level[n_cells < a.min_cells] = np.nan
    change = np.empty_like(level)
    for ci in range(3):
        sl = slice(ci * per_cl, (ci + 1) * per_cl)
        change[sl] = level[sl] - level[ci * per_cl]
    overall = sums.sum(axis=0) / max(n_cells.sum(), 1)
    treated = np.ones(C, dtype=bool)
    treated[[0, per_cl, 2 * per_cl]] = False
    forced = [x.strip() for x in a.genes.split(",") if x.strip()]
    sel = choose_genes(np.where(treated[:, None], change, np.nan), np.where(treated, n_cells, 0),
                       overall, gene_names, a.n_genes, forced)
    log(f"  {len(sel)} genes selected")
    with np.errstate(invalid="ignore", divide="ignore"):
        rep_level = np.log2(1 + sums[:, sel] / n_rep[:, None])
    rep_level[n_rep < 3] = np.nan

    # v1: every gene detected in enough cells can be searched; the featured genes always can
    searchable = np.union1d(np.flatnonzero(det >= a.gene_min_frac * len(kept)), sel)
    log(f"  {len(searchable)} searchable genes (detected in >= {a.gene_min_frac:.0%} of kept cells)")
    with np.errstate(invalid="ignore", divide="ignore"):
        rep_level_all = np.log2(1 + sums / n_rep[:, None])
    rep_level_all[n_rep < 3] = np.nan

    # ---- single cells ------------------------------------------------------
    order = np.argsort(kept[samp], kind="stable")  # same order as the rows of `single`
    rows = kept[samp][order]
    if "obsm" in f and "X_umap" in f["obsm"] and not a.recompute_umap:
        xy = f["obsm/X_umap"][:].astype(float)[rows]
        layout = "UMAP computed with Scanpy on all cells"
    else:
        log("running Scanpy UMAP on the sampled cells")
        xy = scanpy_umap(single, a.seed)
        layout = "UMAP computed with Scanpy on the cells shown"
    xy = np.round(xy, 2)  # v1: raw UMAP units, shared with cells.js
    sub = single[:, sel].tocsr()
    expr = np.round(np.log2(1 + sub.data) * 10).astype(int)

    def tab(arr):
        """[cell line][drug][dose] -> values of the selected genes, or None."""
        out = []
        for ci in range(3):
            block = []
            for di in range(D):
                r = []
                for si in range(4):
                    x = arr[ci * per_cl + 1 + di * 4 + si, sel]
                    r.append(None if np.isnan(x).any() else np.round(x, 2).tolist())
                block.append(r)
            out.append(block)
        return out

    def rep_pair(c):
        return [None if np.isnan(rep_level[c * 2 + r]).any() else np.round(rep_level[c * 2 + r], 2).tolist()
                for r in (0, 1)]

    data = {
        "cellLines": CELL_LINES,
        "doses": DOSES,
        "drugs": [{"name": r.name, "pathway": r.pathway} for r in drugs.itertuples(index=False)],
        "genes": gene_names[sel].tolist(),
        "change": tab(change),
        "level": tab(level),
        "vehicleLevel": [np.round(level[ci * per_cl, sel], 2).tolist() for ci in range(3)],
        "nCells": [[[int(n_cells[ci * per_cl + 1 + di * 4 + si]) for si in range(4)] for di in range(D)] for ci in range(3)],
        "vehicleCells": [int(n_cells[ci * per_cl]) for ci in range(3)],
        "repLevel": [[[rep_pair(ci * per_cl + 1 + di * 4 + si) for si in range(4)] for di in range(D)] for ci in range(3)],
        "vehicleRepLevel": [rep_pair(ci * per_cl) for ci in range(3)],
        "cells": {
            "x": xy[:, 0].tolist(),
            "y": xy[:, 1].tolist(),
            "cl": cl_idx[samp][order].tolist(),
            "drug": d_idx[samp][order].tolist(),
            "dose": s_idx[samp][order].tolist(),
            "eptr": sub.indptr.tolist(), "egene": sub.indices.tolist(), "eval": expr.tolist(),
        },
        "allGenes": gene_names[searchable].tolist(),
        "featuredAll": [int(np.searchsorted(searchable, g)) for g in sel],
        "info": {
            "layout": layout,
            "cellsUsed": int(len(kept)),
            "cellsShown": int(len(rows)),
            "minCells": a.min_cells,
            "geneMinFrac": a.gene_min_frac,
        },
    }
    out = Path(a.out)
    write_gene_files(out.parent / "genes", searchable, level, rep_level_all, single, gene_names)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("window.SCIPLEX = " + json.dumps(data, separators=(",", ":"), allow_nan=False) + ";\n", encoding="utf-8")
    log(f"wrote {out} ({out.stat().st_size / 1e6:.1f} MB)")

    # ---- v1: every kept cell, for the UMAP background ----------------------
    if "obsm" in f and "X_umap" in f["obsm"]:
        all_xy = np.round(f["obsm/X_umap"][:].astype(float)[kept], 2)
        allc = {
            "x": all_xy[:, 0].tolist(), "y": all_xy[:, 1].tolist(),
            "cl": cl_idx.tolist(), "drug": d_idx.tolist(), "dose": s_idx.tolist(),
        }
        out2 = out.parent / "cells.js"
        out2.write_text("window.CELLS = " + json.dumps(allc, separators=(",", ":")) + ";\n", encoding="utf-8")
        log(f"wrote {out2} ({out2.stat().st_size / 1e6:.1f} MB, {len(kept)} cells)")
    else:
        log("no obsm['X_umap']: cells.js not written")


if __name__ == "__main__":
    main()
