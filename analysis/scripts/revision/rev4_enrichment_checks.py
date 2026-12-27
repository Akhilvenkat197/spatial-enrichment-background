"""Revision step 4: every enrichment number in the revised paper.

    python3 rev4_enrichment_checks.py <master_DE_table.csv> <folder with the .gmt files> <results folder>

The results folder must hold 07b_5xFAD_vs_control_cell_level_DE.csv (rev2) and
sample_level_DE_all.csv (rev3). Same test as de_pipeline/enrichment.py (one-sided
hypergeometric, pathways of 5-500 background genes, BH within list), vectorised so
that thousands of random draws are affordable; checked against scipy below.
Needs numpy, pandas, scipy.
"""
import sys, json, pathlib
import numpy as np, pandas as pd
from scipy.special import gammaln
from scipy.stats import hypergeom
MASTER, GMT, OUT = sys.argv[1], pathlib.Path(sys.argv[2]), pathlib.Path(sys.argv[3])
DRAWS, SWEEP, SEED = 200, 1000, 20261218
NUM = {}

class DB:
    def __init__(s, path):
        gm = {}
        for l in open(path):
            if l.startswith("#") or not l.strip(): continue
            f = l.rstrip("\n").split("\t"); g = {x.strip() for x in f[2:] if x.strip()}
            if g: gm[f[0]] = (f[1], g)
        s.ids = list(gm); s.names = [gm[t][0] for t in s.ids]; s.U = sorted(set().union(*(g for _, g in gm.values()))); s.ix = {g: i for i, g in enumerate(s.U)}
        s.M = np.zeros((len(s.ids), len(s.U)), np.float32)
        for i, t in enumerate(s.ids): s.M[i, [s.ix[g] for g in gm[t][1]]] = 1
        s.size = s.M.sum(1).astype(int); s.N = len(s.U)
    def vec(s, genes):
        v = np.zeros(len(s.U), bool); v[[s.ix[g] for g in set(genes) if g in s.ix]] = True; return v

def lc(a, b): return gammaln(a + 1) - gammaln(b + 1) - gammaln(a - b + 1)
def pvals(k, n, N, K):
    """P(X >= k); k is pathways x draws, n the pathway sizes in the background."""
    p = np.ones(k.shape)
    for m in np.unique(n):
        hi = min(m, K); i = np.arange(0, hi + 1); lo = max(0, K - (N - m)); pm = np.zeros(hi + 2)
        j = i[i >= lo]; pm[j] = np.exp(lc(m, j) + lc(N - m, K - j) - lc(N, K)); sf = np.minimum(np.cumsum(pm[::-1])[::-1], 1); r = n == m; p[r] = sf[k[r]]
    return p
def bh_cut(p):
    """Per draw: number significant at BH 0.05 and the p-value cut-off."""
    q = np.sort(p, 0); ok = q <= .05 * np.arange(1, len(q) + 1)[:, None] / len(q); c = np.where(ok.any(0), len(q) - np.argmax(ok[::-1], 0), 0)
    return c, np.where(c > 0, q[np.maximum(c - 1, 0), np.arange(q.shape[1])], -1.)
def score(db, Q, bg, keep=None, N=None):
    """Q genes(U) x draws, same size K each. Returns counts, cut-offs, p (tested pathways), index of tested pathways."""
    n = (db.M @ bg.astype(np.float32)).astype(int); ok = (n >= 5) & (n <= 500)
    if keep is not None: ok &= keep
    rows = np.flatnonzero(Q.any(1)); k = np.rint(db.M[np.ix_(ok, rows)] @ Q[rows].astype(np.float32)).astype(int)
    p = pvals(k, n[ok], int(bg.sum()) if N is None else N, int(Q[:, 0].sum())); c, t = bh_cut(p); return c, t, p, np.flatnonzero(ok)
def rand(rng, panel, K, R):
    pi = np.flatnonzero(panel); Q = np.zeros((len(panel), R), bool)
    for r in range(R): Q[rng.choice(pi, K, replace=False), r] = True
    return Q

d = pd.read_csv(MASTER, low_memory=False); d = d[(d.source == "self_computed") & d.paper_id.str[:2].isin(["01", "03", "05", "07", "08"])]
new = pd.read_csv(OUT / "07b_5xFAD_vs_control_cell_level_DE.csv")
lists = {}
for lid, g in d.groupby("list_id"):
    ds = g.paper_id.iloc[0].split("_")[0]
    lists["07b__5xFAD_vs_Control__all" if ds == "07b" else lid] = (ds, new if ds == "07b" else g)
assert len(lists) == 49
R, W = DB(GMT / "Reactome_Mus_musculus_GeneSymbol.gmt"), DB(GMT / "WikiPathways_Mus_musculus_GeneSymbol.gmt")
# engine check against scipy
r0 = np.random.default_rng(1); pan = R.vec(lists["07b__5xFAD_vs_Control__all"][1].gene); q = rand(r0, pan, 80, 1); full = np.ones(R.N, bool)
for bg in (pan, full):
    c, t, p, idx = score(R, q, bg); n = R.M[idx] @ bg.astype(np.float32); k = R.M[idx] @ q[:, 0].astype(np.float32)
    assert np.allclose(p[:, 0], hypergeom.sf(k - 1, bg.sum(), n, 80), rtol=1e-6, atol=1e-12)

rows, best = [], []
for nm, db in (("reactome", R), ("wikipathways", W)):
    rng = np.random.default_rng(SEED); full = np.ones(db.N, bool)
    for lid, (ds, g) in lists.items():
        P = db.vec(g.gene); de = db.vec(g.gene[g.padj < .05]); ju = db.vec(g.gene[g.padj >= .05]); n = (db.M @ P.astype(np.float32)).astype(int); both = (n >= 5) & (n <= 500) & (db.size >= 5) & (db.size <= 500)
        c = lambda q, bg, **k: int(score(db, q[:, None], bg, **k)[0][0])
        rec = dict(db=nm, list_id=lid, dataset=ds, panel=len(g), panel_annotated=int(P.sum()), n_DE=int((g.padj < .05).sum()), DE_annotated=int(de.sum()), n_nonDE=int((g.padj >= .05).sum()),
                   tested_panel=int(((n >= 5) & (n <= 500)).sum()), tested_default=int(((db.size >= 5) & (db.size <= 500)).sum()), tested_both=int(both.sum()),
                   panel_sig=c(de, P), default_sig=c(de, full), matched_panel=c(de, P, keep=both), matched_default=c(de, full, keep=both),
                   nonDE_panel=c(ju, P) if ju.sum() else 0, nonDE_default=c(ju, full) if ju.sum() else 0)
        for N in (15000, 20000, 25000): rec[f"default_N{N}"] = c(de, full, N=N)
        t = g[g.padj < .05].assign(a=g.log2FC.abs()).sort_values(["pvalue", "a"], ascending=[True, False]).head(40); q = db.vec(t.gene); rec["top40_panel"], rec["top40_default"] = c(q, P), c(q, full)
        Q = rand(rng, P, int(de.sum()), DRAWS); a, b = score(db, Q, P)[0], score(db, Q, full)[0]
        rec.update(rand_panel_mean=a.mean(), rand_panel_any=(a > 0).mean(), rand_default_mean=b.mean(), rand_default_any=(b > 0).mean(), default_exceeds_95pct_random=bool(rec["default_sig"] > np.quantile(b, .95)))
        am, bm = score(db, Q, P, keep=both)[0], score(db, Q, full, keep=both)[0]; rec.update(rand_matched_panel_any=(am > 0).mean(), rand_matched_default_mean=bm.mean(), rand_matched_default_any=(bm > 0).mean())
        if nm == "reactome":   # whole pathway planted, rest of the list random, at the list's real size
            K = int(de.sum()); tg = np.flatnonzero(both & (n >= 15) & (n <= K)); Q = np.zeros((db.N, DRAWS), bool); T = rng.choice(tg, DRAWS); pi = np.flatnonzero(P)
            for r in range(DRAWS):
                s = (db.M[T[r]] > 0) & P; Q[s, r] = True; Q[rng.choice(np.flatnonzero(P & ~s), K - s.sum(), replace=False), r] = True
            for lab, bg in (("panel", P), ("default", full)):
                _, cut, p, idx = score(db, Q, bg); rec["plant_" + lab] = (p[np.searchsorted(idx, T), np.arange(DRAWS)] <= cut).mean()
        rows.append(rec)
L = pd.DataFrame(rows); L.to_csv(OUT / "cell_level_lists.csv", index=False)

# random lists and planted pathways by list size, one panel per dataset
rng = np.random.default_rng(SEED + 1); sw = []; full = np.ones(R.N, bool)
for ds in ("01", "03", "05", "07b", "08"):
    P = R.vec(next(g for x, g in lists.values() if x == ds).gene); n = (R.M @ P.astype(np.float32)).astype(int); tg = np.flatnonzero((n >= 15) & (n <= 500) & (R.size <= 500)); pi = np.flatnonzero(P); A = len(pi)
    for K in (5, 10, 20, 40, 60, 80, 100, 120):
        Q = rand(rng, P, K, SWEEP); a, b = score(R, Q, P)[0], score(R, Q, full)[0]
        sw.append(dict(dataset=ds, annotated=A, kind="random", K=K, share=K / A, panel_any=(a > 0).mean(), default_any=(b > 0).mean(), panel_mean=a.mean(), default_mean=b.mean()))
    for f in (.2, .3, .4, .5, .6, .7, .8, .9):
        K = int(round(f * A)); ok = tg[n[tg] <= K]
        if not len(ok): continue
        T = rng.choice(ok, SWEEP); Q = np.zeros((R.N, SWEEP), bool)
        for r in range(SWEEP):
            s = (R.M[T[r]] > 0) & P; Q[s, r] = True; Q[rng.choice(np.flatnonzero(P & ~s), K - s.sum(), replace=False), r] = True
        o = {}
        for lab, bg in (("panel", P), ("default", full)):
            _, cut, p, idx = score(R, Q, bg); o[lab + "_any"] = (p[np.searchsorted(idx, T), np.arange(SWEEP)] <= cut).mean()
        sw.append(dict(dataset=ds, annotated=A, kind="planted", K=K, share=f, n_targets=len(ok), **o))
pd.DataFrame(sw).to_csv(OUT / "list_size_sweep.csv", index=False)

# sample-level lists
s = pd.read_csv(OUT / "sample_level_DE_all.csv", low_memory=False); s = s[s.dataset != 6]; s["dataset"] = s.dataset.astype(str).str.zfill(2).replace({"07b": "07b", "7b": "07b"}); rng = np.random.default_rng(SEED + 2); o = []
for (de_, lid), g in s.groupby(["design", "list_id"]):
    ds = lid.split("__")[0]
    if ds == "06": continue
    pg = next(x for k, x in lists.values() if k == ds).gene
    for col, meth in (("padj", "edgeR"), ("voom_padj", "voom")):
        sig = g.gene[g[col] < .05]; rec = dict(design=de_, method=meth, list_id=lid, dataset=ds, n1=g.n1.iloc[0], n2=g.n2.iloc[0], resid_df=g.resid_df.iloc[0], n_DE=len(sig), genes=";".join(g[g[col] < .05].sort_values(col).gene.head(60)))
        for nm, db in (("", R), ("wp_", W)):
            P = db.vec(pg); q = db.vec(sig); K = int(q.sum()); rec[nm + "annotated"] = K; fu = np.ones(db.N, bool)
            if len(sig) >= 3 and K:
                for lab, bg in (("panel", P), ("default", fu)):
                    c, t, p, idx = score(db, q[:, None], bg); rec[nm + lab + "_sig"] = int(c[0])
                    if c[0] and nm == "": best += [dict(design=de_, method=meth, list_id=lid, background=lab, pathway=db.names[i], id=db.ids[i], p=x) for i, x in zip(idx, p[:, 0]) if x <= t[0]]
                Q = rand(rng, P, K, SWEEP); a, b = score(db, Q, P)[0], score(db, Q, fu)[0]; rec.update({nm + "rand_panel_mean": a.mean(), nm + "default_exceeds_95pct_random": bool(rec[nm + "default_sig"] > np.quantile(b, .95)), nm + "rand_panel_any": (a > 0).mean(), nm + "rand_default_mean": b.mean(), nm + "rand_default_any": (b > 0).mean()})
        o.append(rec)
S = pd.DataFrame(o); S.to_csv(OUT / "sample_level_lists.csv", index=False); pd.DataFrame(best).to_csv(OUT / "sample_level_significant_pathways.csv", index=False)

for nm, l in L.groupby("db"):
    m = {}
    for c in ("panel_sig", "default_sig", "matched_panel", "matched_default", "nonDE_panel", "nonDE_default", "top40_panel", "top40_default"): m[c] = dict(mean=l[c].mean(), max=int(l[c].max()), any=int((l[c] > 0).sum()), by_dataset=l.groupby("dataset")[c].mean().mean())
    for c in ("rand_panel_mean", "rand_panel_any", "rand_default_mean", "rand_default_any", "rand_matched_panel_any", "rand_matched_default_mean", "rand_matched_default_any", "default_N15000", "default_N20000", "default_N25000", "tested_both"): m[c] = l[c].mean()
    m["lists_default_above_95pct_of_random"] = int(l.default_exceeds_95pct_random.sum()); m["default_gt_panel"] = int((l.default_sig > l.panel_sig).sum())
    if nm == "reactome": m["plant_panel"], m["plant_default"] = l.plant_panel.mean(), l.plant_default.mean()
    for c in ("n_DE", "n_nonDE", "DE_annotated", "tested_panel", "tested_both", "panel_annotated"): m[c + "_range"] = [int(l[c].min()), int(l[c].max())]
    NUM[nm] = m
json.dump(NUM, open(OUT / "numbers.json", "w"), indent=1); print(json.dumps(NUM, indent=1))
