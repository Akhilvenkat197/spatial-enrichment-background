"""Revision step 1: raw-count pseudobulk, one row per biological sample (x cell
type) (x within-sample group). Sums of RAW counts, so the output is valid input
for edgeR / limma-voom.

    python3 rev1_pseudobulk_counts.py 01|03|05|06|07b|08

Adapted from the project's own loaders; gene lists and control-feature
exclusions are identical to the primary pipeline. Needs numpy, pandas, scipy, h5py.
Writes analysis/results/revision_2026-12/counts_<id>.csv with columns
sample, group, batch, cell_type, n_cells, <genes...>.
"""
import sys, pathlib, tarfile, io, gzip, gc
import numpy as np, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[3]
OUT = ROOT / "analysis/results/revision_2026-12"

def cat(f, k):
    g = f["obs/" + k]
    if hasattr(g, "keys"):
        c = np.array([x.decode() if isinstance(x, bytes) else x for x in g["categories"][:]], dtype=object)
        return c[g["codes"][:]]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in g[:]], dtype=object)

def summed(X, genes, meta):
    """Sum rows of X within each unique combination of the meta columns."""
    key = meta.astype(str).agg("\x1f".join, axis=1)
    codes, uniq = pd.factorize(key, sort=True)
    S = np.zeros((len(uniq), X.shape[1]))
    for j in range(X.shape[1]):
        S[:, j] = np.bincount(codes, weights=np.asarray(X[:, j], dtype=float).ravel(), minlength=len(uniq))
    m = pd.DataFrame([u.split("\x1f") for u in uniq], columns=meta.columns)
    m["n_cells"] = np.bincount(codes, minlength=len(uniq))
    return pd.concat([m, pd.DataFrame(S.round().astype(int), columns=genes)], axis=1)

def d01():
    import h5py
    with h5py.File(ROOT / "01_Trem2R47H_MERFISH/MERFISH_Data.h5ad") as f:
        genes = [x.decode() if isinstance(x, bytes) else x for x in f["var/_index"][:]]
        meta = pd.DataFrame(dict(sample=cat(f, "gen_fine"), group=cat(f, "gen_coarse"),
                                 batch=cat(f, "coarse_batch"), cell_type=cat(f, "cluster_coarse")))
        ds = f["layers/RNA"]; parts = []
        for s in range(0, ds.shape[0], 60000):
            x = ds[s:s + 60000]
            assert np.allclose(x[:2000], np.round(x[:2000])), "layer is not raw counts"
            parts.append(summed(x, genes, meta.iloc[s:s + 60000].reset_index(drop=True)))
    k = ["sample", "group", "batch", "cell_type"]
    return pd.concat(parts).groupby(k, as_index=False).sum()

def d03():
    t = ROOT / "03_CosMx_AmyloidPlaqueNiche"
    p = pd.read_csv(t / "panel_list.csv"); tg = p.loc[p.category == "target", "gene_symbol"].tolist(); out = []
    with tarfile.open(t / "GSE263791_RAW.tar") as tf:
        rd = lambda n: pd.read_csv(io.BytesIO(tf.extractfile(n).read()), compression="gzip")
        for s in ("GSM8199188_ID61-ID62_S10", "GSM8199189_ID67-ID68_S18"):
            e, m, fp = rd(s + "_exprMat_file.csv.gz"), rd(s + "_metadata_file.csv.gz"), rd(s + "_fov_positions_file.csv.gz")
            fp.columns = [c.lower() for c in fp.columns]; print(s, "FOV positions\n", fp.to_string())
            d = e.merge(m[["fov", "cell_ID", "Mean.BetaAmyloid"]], on=["fov", "cell_ID"])
            hi, lo = d["Mean.BetaAmyloid"].quantile([.75, .25])
            d = d[(d["Mean.BetaAmyloid"] >= hi) | (d["Mean.BetaAmyloid"] <= lo)]
            g = [c for c in tg if c in d.columns]
            meta = pd.DataFrame(dict(sample=s, group=np.where(d["Mean.BetaAmyloid"] >= hi, "proximal", "distal"),
                                     batch=d.fov.astype(str).to_numpy(), cell_type="all"))
            out.append(summed(d[g].to_numpy(), g, meta))
    return pd.concat(out)

def d05():
    from scipy.io import mmread
    S = dict(WT1F="GSM8522749", WT2F="GSM8522750", WT3F="GSM8522751", TG2F="GSM8522752", TG3F="GSM8522753", TG4F="GSM8522754"); out = []; genes = keep = None
    with tarfile.open(ROOT / "05_Xenium_PVInterneuron_RetrosplenialCortex/GSE277463_RAW.tar") as tf:
        for k, g in S.items():
            pre = f"{g}_{k}"
            try:
                ft = pd.read_csv(io.BytesIO(tf.extractfile(pre + "_features.tsv.gz").read()), compression="gzip", sep="\t", header=None)
                keep = (ft[2] == "Gene Expression").to_numpy(); genes = ft.loc[keep, 1].tolist()
            except KeyError: pass   # WT3F ships without a feature file; same panel
            m = mmread(gzip.GzipFile(fileobj=io.BytesIO(tf.extractfile(pre + "_matrix.mtx.gz").read()))).tocsr()[keep]
            out.append(pd.concat([pd.DataFrame([dict(sample=k, group="WT" if k[0] == "W" else "5xFAD", batch="1", cell_type="all", n_cells=m.shape[1])]),
                                  pd.DataFrame([np.asarray(m.sum(1)).ravel().astype(int)], columns=genes)], axis=1))
    return pd.concat(out)

def d06():
    import h5py
    from scipy.sparse import csr_matrix
    with h5py.File(ROOT / "06_Xenium_APOE4vAPOE3/merged_xenium.h5ad") as f:
        v = f["var"]; ik = v.attrs.get("_index", "_index"); genes = [x.decode() if isinstance(x, bytes) else x for x in v[ik][:]]
        print("obs:", list(f["obs"].keys()))
        g = f["layers/counts"]; X = csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g.attrs["shape"])).tocsc()
        meta = pd.DataFrame(dict(sample=cat(f, "sample"), group=cat(f, "genotype"), batch="1", cell_type=cat(f, "superclust")))
    class V:                       # column access without densifying
        shape = X.shape
        def __getitem__(self, ij): return X[:, ij[1]].toarray()
    return summed(V(), genes, meta)

def d07b():
    MC = {"fov","volume","center_x","center_y","min_x","min_y","max_x","max_y","anisotropy","transcript_count","perimeter_area_ratio","solidity"}; out = []
    with tarfile.open(ROOT / "07b_MERFISH_PU1_LymphoidMicroglia/GSE275026_RAW.tar") as tf:
        for m in sorted(tf.getnames()):
            d = pd.read_csv(io.BytesIO(tf.extractfile(m).read()), compression="gzip", index_col=0)
            g = [c for c in d.columns if c not in MC and not c.startswith("Blank")]; n = m.split("_")
            out.append(pd.concat([pd.DataFrame([dict(sample=n[-1].split(".")[0], group=n[-2], batch=n[0][:6], cell_type="all", n_cells=len(d))]),
                                  pd.DataFrame([d[g].sum().astype(int).to_numpy()], columns=g)], axis=1)); del d; gc.collect()
    return pd.concat(out)

def d08():
    from scipy.spatial import cKDTree
    t = ROOT / "08_MERFISH_TcellMyelin"; meta = pd.read_csv(t / "GSE243120_MERFISH_5xFAD_metadata.txt.gz", sep="\t")
    hd = pd.read_csv(t / "GSE243120_MERFISH_5xFAD_expression.txt.gz", sep="\t", nrows=0).columns
    e = pd.read_csv(t / "GSE243120_MERFISH_5xFAD_expression.txt.gz", sep="\t", dtype={c: ("int64" if c == "cellID" else "int32") for c in hd})
    d = e.merge(meta, on="cellID"); del e; gc.collect(); genes = [c for c in hd if c != "cellID"]; d["group"] = None
    print(meta.groupby(["slide", "section"]).size())
    for s, g in d.groupby("section"):
        T = g.annotation == "Tcell"; o = g.index[~T]
        if T.sum() < 2: continue
        _, nn = cKDTree(g.loc[o, ["center_x", "center_y"]]).query(g.loc[T, ["center_x", "center_y"]], k=50)
        nb = o[np.unique(nn.ravel())]; d.loc[nb, "group"] = "neighbor"; d.loc[o.difference(nb), "group"] = "nonneighbor"
    d = d[d.group.notna()]; print(d.group.value_counts())
    return summed(d[genes].to_numpy(), genes, pd.DataFrame(dict(sample=d.section.to_numpy(), group=d.group.to_numpy(), batch=d.slide.to_numpy(), cell_type="all")))

if __name__ == "__main__":
    for i in sys.argv[1:]:
        r = globals()["d" + i](); OUT.mkdir(parents=True, exist_ok=True); r.to_csv(OUT / f"counts_{i}.csv", index=False)
        print(i, r.shape); print(r[["sample", "group", "batch", "cell_type", "n_cells"]].head(45).to_string())
