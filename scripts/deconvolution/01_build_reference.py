"""
Deconvolution, step 1: major-cell-type snRNA-seq reference per region (Siletti 2023).

Input: the per-dissection h5ad files of 00_siletti_download.sh (X = raw UMI counts) and its
region_dissections.tsv (our region -> Siletti dissections).

Labels (BayesPrism: cell.type = major type, cell.state = finer state within it):
  * non-neuronal major types from the curated CELLxGENE `cell_type` label (NON_NEURONAL below):
    astrocyte, oligodendrocyte, OPC, microglia (incl. CNS macrophages and other immune cells),
    vascular (endothelial, pericyte, smooth muscle, VLMC, fibroblast), ependymal (incl. choroid
    plexus); their state = the cell_type label.
  * every other nucleus is a neuron, split per atlas cluster (`cluster_id`, global in the atlas)
    by the fraction of its nuclei detecting glutamatergic (SLC17A6/7/8) vs GABAergic (GAD1/2,
    SLC32A1) markers: excitatory / inhibitory if that fraction is the larger one and >= --min_frac,
    otherwise neuron_other (e.g. monoaminergic). Neuronal state = major type | supercluster.
    Assignments are checked against the supercluster names (cluster_classes.tsv).
  * states with < --min_per_state nuclei in a region are pooled into "<major>|other"; states still
    below it, and major types with < --min_per_type nuclei in the region, are dropped (the region's
    bulk is then deconvolved without that type).
Per region, nuclei are sampled to at most --max_per_state per state (seeded).

Outputs (--out/<region>/): counts.mtx.gz (nuclei x genes, integer UMIs), cells.tsv,
genes.tsv; plus --out/cluster_classes.tsv, --out/composition_full.tsv (all nuclei, region x major
type), --out/composition_sampled.tsv, --out/run_info.txt.

Usage (env scrna_env; ~60 GB RAM):
  python -I scripts/deconvolution/01_build_reference.py \
      --ref_dir /scratch/users/gsantamaria/test_large_files/gwas_clock/reference/siletti_2023 \
      --out /scratch/users/gsantamaria/test_large_files/gwas_clock/deconvolution/reference
"""
import argparse, gzip, os, sys, time
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import anndata as ad

p = argparse.ArgumentParser()
p.add_argument("--ref_dir", required=True)
p.add_argument("--out", required=True)
p.add_argument("--max_per_state", type=int, default=300)
p.add_argument("--min_per_state", type=int, default=20)
p.add_argument("--min_per_type", type=int, default=20)
p.add_argument("--min_frac", type=float, default=0.3)
p.add_argument("--seed", type=int, default=1)
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)
t0 = time.time()
def log(*m): print(f"[{time.strftime('%H:%M:%S')}]", *m, flush=True)

NON_NEURONAL = {
    "astrocyte": "astrocyte", "Bergmann glial cell": "astrocyte",
    "oligodendrocyte": "oligodendrocyte",
    "oligodendrocyte precursor cell": "OPC", "committed oligodendrocyte precursor": "OPC",
    "microglial cell": "microglia", "central nervous system macrophage": "microglia",
    "T cell": "microglia", "natural killer cell": "microglia", "B cell": "microglia",
    "monocyte": "microglia", "leukocyte": "microglia", "mast cell": "microglia",
    "endothelial cell": "vascular", "pericyte": "vascular", "smooth muscle cell": "vascular",
    "vascular associated smooth muscle cell": "vascular", "vascular leptomeningeal cell": "vascular",
    "fibroblast": "vascular", "capillary endothelial cell": "vascular",
    "ependymal cell": "ependymal", "choroid plexus epithelial cell": "ependymal",
}
GLUT = ["SLC17A6", "SLC17A7", "SLC17A8"]
GABA = ["GAD1", "GAD2", "SLC32A1"]

man = pd.read_csv(os.path.join(a.ref_dir, "manifest.tsv"), sep="\t")
rd = pd.read_csv(os.path.join(a.ref_dir, "region_dissections.tsv"), sep="\t")
h5 = lambda i: os.path.join(a.ref_dir, "h5ad", f"{i}.h5ad")

# ---- pass 1: labels and marker detection for every nucleus ---------------------------
obs_all, var0 = [], None
for k, i in enumerate(man.dataset_version_id):
    x = ad.read_h5ad(h5(i))
    if var0 is None:
        var0 = x.var[["feature_name", "feature_type", "Chromosome"]].copy()
    elif not x.var_names.equals(var0.index):
        # same 58,232 genes in every file, but not always in the same order: reorder
        if set(x.var_names) != set(var0.index):
            sys.exit(f"gene set differs in {i}")
        x = x[:, var0.index].copy()
    sym = x.var["feature_name"].astype(str).values
    X = x.X.tocsc() if sp.issparse(x.X) else sp.csc_matrix(x.X)
    det = lambda genes: (X[:, np.isin(sym, genes)].sum(axis=1).A1 > 0)
    o = x.obs[["donor_id", "dissection", "supercluster_term", "cluster_id", "cell_type", "total_UMIs"]].copy()
    o = o.astype({"donor_id": str, "dissection": str, "supercluster_term": str, "cell_type": str})
    o["cluster_id"] = o["cluster_id"].astype(str)
    o["glut"], o["gaba"] = det(GLUT), det(GABA)
    o["dataset"] = i
    o.index = o.index.astype(str)
    obs_all.append(o)
    log(f"pass 1 {k + 1}/{len(man)} {x.n_obs:,} nuclei: {o.dissection.iloc[0][:70]}")
    del x, X
obs = pd.concat(obs_all)
obs["cell_uid"] = obs["dataset"] + ":" + obs.index

# ---- major types ------------------------------------------------------------------------
obs["major"] = obs["cell_type"].map(NON_NEURONAL)
neu = obs["major"].isna()
cl = (obs[neu].groupby("cluster_id")
      .agg(n=("glut", "size"), glut_frac=("glut", "mean"), gaba_frac=("gaba", "mean"),
           supercluster=("supercluster_term", lambda s: s.value_counts().index[0]),
           cell_type=("cell_type", lambda s: s.value_counts().index[0])))
cl["neuron_class"] = np.where((cl.gaba_frac > cl.glut_frac) & (cl.gaba_frac >= a.min_frac), "inhibitory",
                     np.where((cl.glut_frac >= cl.gaba_frac) & (cl.glut_frac >= a.min_frac), "excitatory",
                              "neuron_other"))
cl.sort_values(["supercluster", "neuron_class"]).to_csv(os.path.join(a.out, "cluster_classes.tsv"), sep="\t")
obs.loc[neu, "major"] = obs.loc[neu, "cluster_id"].map(cl["neuron_class"])
obs["state"] = np.where(neu, obs["major"] + "|" + obs["supercluster_term"], obs["major"] + "|" + obs["cell_type"])
log("neuronal clusters:", cl.neuron_class.value_counts().to_dict())
log("cell_type labels treated as neuronal:", sorted(obs.loc[neu, "cell_type"].unique()))

# ---- per-region sampling ---------------------------------------------------------------
rng = np.random.default_rng(a.seed)
sel, comp_full, comp_samp = {}, [], []
for region, g in rd.groupby("region", sort=False):
    o = obs[obs.dataset.isin(g.dataset_version_id)].copy()
    n_state = o.state.value_counts()
    small = n_state.index[n_state < a.min_per_state]
    o.loc[o.state.isin(small), "state"] = o.loc[o.state.isin(small), "major"] + "|other"
    # drop states still too small after pooling, then major types too small in this region
    # (e.g. 1 ependymal nucleus in a cortical dissection; 6 excitatory nuclei in caudate)
    n_state = o.state.value_counts()
    o = o[o.state.isin(n_state.index[n_state >= a.min_per_state])]
    n_major = o.major.value_counts()
    dropped = n_major.index[n_major < a.min_per_type]
    if len(dropped):
        log(f"{region}: dropping major types with < {a.min_per_type} nuclei: {n_major[dropped].to_dict()}")
    o = o[~o.major.isin(dropped)]
    keep = []
    for st, gs in o.groupby("state"):
        keep.append(gs.index[rng.choice(len(gs), min(len(gs), a.max_per_state), replace=False)] if len(gs) else [])
    o = o.loc[np.concatenate(keep)] if keep else o.iloc[:0]
    sel[region] = o
    comp_full.append(obs[obs.dataset.isin(g.dataset_version_id)].major.value_counts().rename(region))
    comp_samp.append(o.major.value_counts().rename(region))
    log(f"{region}: {len(o):,} nuclei sampled, {o.state.nunique()} states, majors {o.major.value_counts().to_dict()}")
pd.concat(comp_full, axis=1).fillna(0).astype(int).T.to_csv(os.path.join(a.out, "composition_full.tsv"), sep="\t")
pd.concat(comp_samp, axis=1).fillna(0).astype(int).T.to_csv(os.path.join(a.out, "composition_sampled.tsv"), sep="\t")

# ---- pass 2: extract the sampled nuclei (each file read once) ----------------------------
parts = {r: [] for r in sel}
need = pd.concat([o.assign(region=r) for r, o in sel.items()])
for k, (i, gi) in enumerate(need.groupby("dataset")):
    x = ad.read_h5ad(h5(i))
    if not x.var_names.equals(var0.index):
        x = x[:, var0.index].copy()
    x.obs_names = x.obs_names.astype(str)
    for r, gr in gi.groupby("region"):
        rows = x.obs_names.get_indexer(gr.index)
        parts[r].append((gr.index, x.X[rows]))
    log(f"pass 2 {k + 1}/{need.dataset.nunique()}")
    del x

genes = var0.reset_index().rename(columns={"index": "ensembl_id"})
for r, o in sel.items():
    d = os.path.join(a.out, r)
    os.makedirs(d, exist_ok=True)
    idx = np.concatenate([p_[0] for p_ in parts[r]])
    M = sp.vstack([sp.csr_matrix(p_[1]) for p_ in parts[r]]).astype(np.int32)
    o = o.loc[idx]
    with gzip.open(os.path.join(d, "counts.mtx.gz"), "wb") as f:
        scipy.io.mmwrite(f, M, field="integer")
    o[["cell_uid", "dataset", "donor_id", "dissection", "supercluster_term", "cluster_id", "cell_type",
       "major", "state", "total_UMIs"]].to_csv(os.path.join(d, "cells.tsv"), sep="\t", index=False)
    genes.to_csv(os.path.join(d, "genes.tsv"), sep="\t", index=False)
    log(f"wrote {r}: {M.shape[0]:,} nuclei x {M.shape[1]:,} genes")

with open(os.path.join(a.out, "run_info.txt"), "w") as f:
    f.write(f"date: {time.ctime()}\nargs: {vars(a)}\nnuclei total: {len(obs):,}\n"
            f"anndata {__import__('importlib.metadata').metadata.version('anndata')}, numpy {np.__version__}, pandas {pd.__version__}\n"
            f"elapsed min: {(time.time() - t0) / 60:.1f}\n")
log("done")
