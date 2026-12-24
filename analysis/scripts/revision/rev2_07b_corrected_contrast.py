"""Revision step 2: dataset 07b with the genotypes recorded in GEO.

The primary pipeline compared files labelled FADPU with files labelled FADTV.
GEO's sample records (GSE275026, read 2026-12-18) show that the labels are not
genotypes: FADTV holds one control, one 5xFAD and one 5xFAD;PU.1-high mouse,
FADPU holds one control, two 5xFAD and two 5xFAD;PU.1-low mice. The contrast
used here is 5xFAD (3 mice) against control (2 mice). Subsampling (30,000 cells
per sample, seed 0, reset per sample), normalisation and the Wilcoxon test are
those of run_paper07b_selfcomputed.py.

    python3 rev2_07b_corrected_contrast.py <GSE275026_RAW.tar> <out.csv> [old]
"""
import sys, io, tarfile
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
GENO = {"FADTV_635": "Control", "FADPU_663": "Control", "FADTV_348": "5xFAD", "FADPU_538": "5xFAD",
        "FADPU_662": "5xFAD", "FADPU_521": "PU1low", "FADPU_668": "PU1low", "FADTV_411": "PU1high"}
META = {"fov","volume","center_x","center_y","min_x","min_y","max_x","max_y","anisotropy","transcript_count","perimeter_area_ratio","solidity"}
def load(tar, names):
    X, s = [], []
    with tarfile.open(tar) as tf:
        for m in sorted(tf.getnames()):
            k = m.split("metadata_")[1].split(".")[0]
            if k not in names: continue
            d = pd.read_csv(io.BytesIO(tf.extractfile(m).read()), compression="gzip", index_col=0)
            genes = [c for c in d.columns if c not in META and not c.startswith("Blank")]
            a = d[genes].values.astype(np.float32); rng = np.random.default_rng(0)
            if len(a) > 30000: a = a[rng.choice(len(a), 30000, replace=False)]
            X.append(a); s += [k] * len(a)
    return np.vstack(X), np.array(s), genes
def test(X, is1, genes):
    t = X.sum(1, dtype=np.float64); t[t == 0] = 1; t = t.astype(np.float32)
    X = np.log1p(X * (np.float32(np.median(t)) / t)[:, None])
    p = np.concatenate([mannwhitneyu(X[is1, i:i+20], X[~is1, i:i+20], axis=0, method="asymptotic").pvalue for i in range(0, X.shape[1], 20)])
    fc = np.log2(np.expm1(X[is1]).mean(0) + 1e-9) - np.log2(np.expm1(X[~is1]).mean(0) + 1e-9)
    return pd.DataFrame(dict(gene=genes, log2FC=fc, pvalue=p, padj=multipletests(p, method="fdr_bh")[1], n_group1=is1.sum(), n_group2=(~is1).sum()))
if __name__ == "__main__":
    old = len(sys.argv) > 3
    X, s, genes = load(sys.argv[1], set(GENO) if old else {k for k, v in GENO.items() if v in ("5xFAD", "Control")})
    is1 = np.array([k.startswith("FADPU") for k in s]) if old else np.array([GENO[k] == "5xFAD" for k in s])
    r = test(X, is1, genes); r.to_csv(sys.argv[2], index=False)
    print(len(r), "genes;", int((r.padj < .05).sum()), "with adjusted p < 0.05; cells", is1.sum(), (~is1).sum())
