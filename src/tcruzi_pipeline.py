#!/usr/bin/env python3
"""
Phenotypic anti-T. cruzi bioactivity in ChEMBL 37 (IC50 + EC50): reproduces
  * Figure 1  (pIC50/pEC50 distribution per parasite stage, one value per compound and stage)
  * Supplementary Information: Tables S1-S5, Figure S1 (scaffold coverage) and Figure S2 (paired amastigote vs circulating trypomastigote)
from the raw ChEMBL web-interface export.

Single deterministic script: raw TSV -> tables (csv) + figures (png/pdf/tif) + key_numbers.csv (every number quoted in the text).

Usage
-----
python3 -I src/tcruzi_pipeline.py --input data/raw/<export>.tsv --outdir results \
        --download-date 2026-11-17 --chembl-version "ChEMBL 37" --original-filename "<export>.tsv"
"""
import argparse
import datetime as dt
import hashlib
import itertools
import platform
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy import stats

RDLogger.DisableLog("rdApp.*")

PIPELINE_VERSION = "2.0-manuscript"
SEED = 20261117
N_BOOT = 5000

# ----------------------------------------------------------------------------- categories
AM = "Amastigote (incl. trypomastigote in cells)"
CIRC = "Circulating trypomastigote"
EPI = "Epimastigote"
NR_CELL = "Not reported (cell-based)"
NR_NONE = "Not reported (no information)"
MIXED = "Mixed amastigote+trypomastigote (cell-based)"
CORE = [AM, CIRC, EPI]
ALLC = CORE + [NR_CELL, NR_NONE, MIXED]
PLOT5 = CORE + [NR_CELL, NR_NONE]
LEG = {AM: "Amastigote (incl. trypomastigote in cells)", CIRC: "Circulating trypomastigote", EPI: "Epimastigote",
       NR_CELL: "Not reported (cell-based)", NR_NONE: "Not reported (no information)"}
COL = {AM: "#2a78d6", CIRC: "#eb6834", EPI: "#1baf7a", NR_CELL: "#b3b2ac", NR_NONE: "#8a8985", MIXED: "#c3c2b7"}
XLAB = "pIC50 / pEC50  (9 − log10 [nM])   –  higher = more potent"

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42})
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#8a8985", "axes.labelcolor": "#52514e",
                     "xtick.color": "#52514e", "ytick.color": "#52514e"})


def save_pub(fig, stem, tif=True):
    """Publication versions: vector PDF (fonts embedded) and, optionally, 600 dpi RGB LZW TIFF. `stem` = path without extension."""
    if stem is None:
        return
    stem = Path(stem)
    fig.savefig(stem.with_suffix(".pdf"))
    if tif:
        fig.savefig(stem.with_suffix(".tif"), dpi=600, format="tiff", pil_kwargs={"compression": "tiff_lzw"})
        from PIL import Image  # journals usually require RGB (no alpha channel)
        im = Image.open(stem.with_suffix(".tif"))
        bg = Image.new("RGB", im.size, (255, 255, 255))
        bg.paste(im.convert("RGBA"), mask=im.convert("RGBA").split()[3])
        bg.save(stem.with_suffix(".tif"), dpi=(600, 600), compression="tiff_lzw")


def fu(x):
    """format µM"""
    return f"{x:.2f}" if x < 1 else f"{x:.1f}"


# ----------------------------------------------------------------------------- load / classify
REQUIRED = ["Molecule ChEMBL ID", "Molecule Name", "Smiles", "Molecular Weight", "Standard Type", "Standard Relation",
            "Standard Value", "Standard Units", "Data Validity Comment", "Assay ChEMBL ID", "Assay Description",
            "Assay Type", "BAO Label", "Assay Organism", "Assay Cell Type", "Target ChEMBL ID", "Target Type",
            "Document ChEMBL ID", "Source Name", "Document Year"]


def load(path):
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    miss = [c for c in REQUIRED if c not in df.columns]
    if miss:
        sys.exit(f"Missing columns in input: {miss}")
    return df


def classify(df):
    d = df["Assay Description"].str.lower()
    # normalise ChEMBL typos before matching
    d = (d.str.replace(r"tr[iy]pamastig|tr[iy]pamostig|trymastig|tripomastig", "trypomastig", regex=True)
          .str.replace("epimastogo", "epimastigo", regex=False))
    cytotox = d.str.contains("gsk_tcaks: pic50 h2c9 imaging", regex=False)
    invivo = d.str.contains(r"mg/kg|mouse model|intra-?peritoneally|treated day|in vivo|disease model", regex=True)
    exvivo = d.str.contains(r"swiss albino mouse(?: blood)?|mouse blood|derived from infected", regex=True) & ~invivo
    assay_class = np.select([cytotox, invivo],
                            ["Host-cell cytotoxicity (counter-screen)", "In vivo (mouse model)"],
                            default="Phenotypic in vitro/ex vivo, whole parasite")
    am = d.str.contains("amastig")
    tr = d.str.contains(r"trypomastig|bloodstream|blood stream|blood-stream|stream form|motile form", regex=True)
    ep = d.str.contains("epimastig")
    cell_type_set = ~df["Assay Cell Type"].isin(["None", ""])
    host = (d.str.contains(r"infected in|infected (?:human|mouse|rat|monkey)|intracellular|host cell|re-infection|"
                           r"infected [a-z0-9\-]+ cells|infected cells", regex=True) | cell_type_set) & ~exvivo
    gsk_img = d.str.contains("gsk_tcaks: pic50 trypanosoma cruzi imaging", regex=False)
    reinf = d.str.contains("re-infection of amastigotes", regex=False)
    stage = np.select([gsk_img, ep, am & ~tr, tr & ~am, am & tr & reinf, am & tr],
                      ["Ama", "Epi", "Ama", "Tri", "Ama", "Mixed"], default="NR")
    stage = pd.Series(stage, index=df.index)
    blood_inf = d.str.contains("swiss albino mouse blood", regex=False) & (stage == "NR")
    # Trypomastigote assays that ChEMBL describes as "infected in ..." but whose read-out is on FREE parasites:
    #  (a) the "host" is an animal (blood from infected Swiss/BALB/c mice) with no cell type mentioned;
    #  (b) short (<= 48 h) assays read by direct counting (Neubauer/haemocytometer/Pizzi-Brener/motility/lysis)
    #      with no intracellular read-out (reporter gene, DNA dyes, imaging, release, etc.).
    animal_host = (d.str.contains(r"infected in (?:swiss(?: webster)?|albino|balb/c(?: albino)?|c57bl/6|mouse|mice)\b", regex=True)
                   & ~d.str.contains(r"infected in .{0,40}?(?:cells?|macrophages?|cardiomyocytes?|cardiac)", regex=True))
    count_kw = d.str.contains(r"neubauer|hemocytomet|haemocytomet|pizzi|motility|(?<![a-z])lysis|viable parasite", regex=True)
    intra_kw = d.str.contains(r"galactosidase|cprg|beta-gal|dapi|hoechst|draq5|imaging|luciferase|giemsa|inverted microscop|"
                              r"intracellular|amastigote|reporter|rt-pcr|facs|immunofluorescence|release|gfp|fluorescen", regex=True)
    def _short(t):
        u = re.findall(r"(\d+(?:\.\d+)?)\s*(mins?|hrs?|hours?|days?)", t)
        return len(u) > 0 and all(x[1].startswith(("min", "h")) and float(x[0]) <= 48 for x in u)
    short_assay = d.apply(_short)
    free_read = animal_host | (count_kw & ~intra_kw & short_assay)
    reclass = (stage == "Tri") & host & free_read
    conds = [stage == "Epi",
             (stage == "Tri") & ~host,
             reclass,
             (stage == "NR") & blood_inf,
             stage == "Ama",
             (stage == "Tri") & host,
             (stage == "Mixed") & host,
             (stage == "NR") & host,
             stage == "Mixed"]
    cat = [EPI, CIRC, CIRC, CIRC, AM, AM, MIXED, NR_CELL, NR_NONE]
    sub = ["Epimastigote (axenic)", "Free/blood trypomastigote", "Free trypomastigote (read-out on free parasites; reclassified)",
           "Mouse-blood trypomastigote (inferred)",
           "Amastigote (explicit)", "Trypomastigote (inoculum) in cells", "Mixed in cells",
           "Stage not specified, host cell/infection", "Mixed without host cell"]
    category = pd.Series(np.select(conds, cat, default=NR_NONE), index=df.index)
    subcat = pd.Series(np.select(conds, sub, default="No stage / no host-cell information"), index=df.index)
    out = df.copy()
    out["assay_class"] = assay_class
    out["category"] = np.where(out["assay_class"].str.startswith("Phenotypic"), category, "Excluded")
    out["subcategory"] = subcat
    out["stage_from_description"] = stage
    out["host_cell_in_assay"] = host
    out["ex_vivo_flag"] = exvivo
    out["stage_inferred_flag"] = blood_inf
    out["reclassified_free_flag"] = reclass
    return out


def add_values(df):
    df["value"] = pd.to_numeric(df["Standard Value"], errors="coerce")
    df["mw"] = pd.to_numeric(df["Molecular Weight"], errors="coerce")
    u = df["Standard Units"]
    df["nM"] = np.where(u == "nM", df["value"], np.where(u == "ug.mL-1", df["value"] * 1e6 / df["mw"], np.nan))
    df.loc[~(df["nM"] > 0), "nM"] = np.nan
    df["relation"] = df["Standard Relation"].str.strip("'")
    df["relation_used"] = df["relation"].replace("", "=")  # blank relation with numeric value = exact value
    df["pAct"] = 9 - np.log10(df["nM"])
    df["outside_range_flag"] = df["Data Validity Comment"] != ""
    df["doc"] = df["Document ChEMBL ID"].where(df["Document ChEMBL ID"] != "", df["Source Name"])
    ph = df["assay_class"].str.startswith("Phenotypic")
    df["analysis"] = ph & df["nM"].notna() & (df["relation_used"] == "=")
    return df


# ----------------------------------------------------------------------------- scaffolds
def compute_scaffolds(df):
    smi = df[df["Smiles"] != ""].drop_duplicates("Molecule ChEMBL ID").set_index("Molecule ChEMBL ID")["Smiles"]
    lfc = rdMolStandardize.LargestFragmentChooser()
    rows, n_invalid = [], 0
    for mid in df["Molecule ChEMBL ID"].unique():
        s = smi.get(mid, "")
        mol = Chem.MolFromSmiles(s) if s else None
        if mol is None:
            n_invalid += 1
            rows.append((mid, "INVALID", "INVALID"))
            continue
        try:
            mol = lfc.choose(mol)
            sc = MurckoScaffold.GetScaffoldForMol(mol)
            if sc.GetNumAtoms() == 0:
                rows.append((mid, "ACYCLIC", "ACYCLIC"))
            else:
                rows.append((mid, Chem.MolToSmiles(sc), Chem.MolToSmiles(MurckoScaffold.MakeScaffoldGeneric(sc))))
        except Exception:
            n_invalid += 1
            rows.append((mid, "INVALID", "INVALID"))
    sd = pd.DataFrame(rows, columns=["Molecule ChEMBL ID", "scaffold", "generic_scaffold"])
    sd["cluster"] = np.where(sd["scaffold"].isin(["ACYCLIC", "INVALID"]), "single:" + sd["Molecule ChEMBL ID"], sd["scaffold"])
    return sd, n_invalid


# ----------------------------------------------------------------------------- statistics helpers
def summarize(nM):
    nM = np.asarray(nM, float)
    p = 9 - np.log10(nM)
    return {"n_units": len(nM), "median_uM": 10 ** (9 - np.median(p)) / 1e3,
            "IQR_low_uM": 10 ** (9 - np.percentile(p, 75)) / 1e3, "IQR_high_uM": 10 ** (9 - np.percentile(p, 25)) / 1e3,
            "median_pAct": np.median(p), "pct_lt_10uM": 100 * (nM < 1e4).mean(), "pct_lt_1uM": 100 * (nM < 1e3).mean(),
            "pct_ge_50uM": 100 * (nM >= 5e4).mean()}


def collapse(R, scaf):
    g = (R.groupby(["Molecule ChEMBL ID", "category"])
          .agg(pAct=("pAct", "median"), n_measurements=("pAct", "size"),
               n_IC50=("Standard Type", lambda s: int((s == "IC50").sum())),
               n_EC50=("Standard Type", lambda s: int((s == "EC50").sum())),
               n_assays=("Assay ChEMBL ID", "nunique"), n_documents=("doc", "nunique")).reset_index())
    g["nM"] = 10 ** (9 - g["pAct"])
    return g.merge(scaf, on="Molecule ChEMBL ID", how="left")


def cluster_bootstrap(gc, rng, B=N_BOOT):
    clusters, inv = np.unique(gc["cluster"].values, return_inverse=True)
    p = gc["pAct"].values
    order = np.argsort(p)
    ps, inv_s = p[order], inv[order]
    k = len(clusters)
    gt10, gt1 = ps > 5, ps > 6
    med, a10, a1 = np.empty(B), np.empty(B), np.empty(B)
    for b in range(B):
        cw = np.bincount(rng.integers(0, k, k), minlength=k)
        w = cw[inv_s]
        tot = w.sum()
        med[b] = 10 ** (9 - ps[np.searchsorted(np.cumsum(w), tot / 2.0)]) / 1e3
        a10[b] = 100 * w[gt10].sum() / tot
        a1[b] = 100 * w[gt1].sum() / tot
    q = lambda x: (np.percentile(x, 2.5), np.percentile(x, 97.5))
    return {"n_clusters": k, "median_uM_CI95": q(med), "pct_lt_10uM_CI95": q(a10), "pct_lt_1uM_CI95": q(a1)}


# ----------------------------------------------------------------------------- figures
def hist_facets(unit_fn, n_fn, thr, thr_lab, title, fname, unit_word, cats=PLOT5, pub_stem=None):
    fig, axs = plt.subplots(len(cats), 1, figsize=(8.8, 2.44 * len(cats)), sharex=True, squeeze=False)
    axs = axs[:, 0]
    bins = np.arange(2, 10.26, 0.25)
    for a, c in zip(axs, cats):
        nM = unit_fn(c)
        p = 9 - np.log10(nM)
        h, _ = np.histogram(p, bins=bins)
        bars = a.bar(bins[:-1], 100 * h / len(p), width=.23, align="edge", color=COL[c])
        for r, b in zip(bars, bins[:-1]):
            if b < thr:
                r.set_alpha(.35)
        a.axvline(thr, color="#0b0b0b", lw=1.6, ls="--")
        a.text(thr + .05, 1.01, thr_lab, transform=a.get_xaxis_transform(), fontsize=9.5, va="bottom")
        s = summarize(nM)
        a.text(.985, .95, n_fn(c, len(nM)) + f"\nmedian {fu(s['median_uM'])} µM (IQR {fu(s['IQR_low_uM'])}–{fu(s['IQR_high_uM'])})",
               transform=a.transAxes, ha="right", va="top", fontsize=9.3, color="#52514e")
        frac = 100 * (p > thr).mean()
        a.text(.985, .58, f"{frac:.0f}% of data < {thr_lab}", transform=a.transAxes, ha="right", va="top",
               fontsize=12.5, fontweight="bold", color="#0b0b0b")
        a.set_ylabel("% of data")
        a.set_title(LEG[c].replace("trypomastigote in cells", "trypo. in cells"), loc="left", fontsize=11, color="#0b0b0b")
    axs[-1].set_xlabel(XLAB + f"\n(dashed line: {thr_lab}; coloured bars = more potent than {thr_lab})")
    if title:
        fig.suptitle(title, x=.01, ha="left", fontsize=12.5, color="#0b0b0b")
        fig.tight_layout(rect=(0, 0, 1, .975))
    else:
        fig.tight_layout()
    fig.savefig(fname, dpi=200)
    save_pub(fig, pub_stem)
    plt.close(fig)




# ============================================================================= main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--download-date", default="unknown")
    ap.add_argument("--chembl-version", default="unconfirmed")
    ap.add_argument("--original-filename", default="")
    a = ap.parse_args()
    out = Path(a.outdir)
    T_, F_ = out / "tables", out / "figures"
    T_.mkdir(parents=True, exist_ok=True)
    F_.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    r3 = lambda t: t.apply(lambda s: s.round(3) if s.dtype == float else s)  # tables are stored rounded to 3 decimals

    sha = hashlib.sha256(Path(a.input).read_bytes()).hexdigest()
    df = load(a.input)
    n_raw, n_cols_raw = len(df), df.shape[1]
    df = add_values(classify(df))
    scaf, n_invalid = compute_scaffolds(df)
    df = df.merge(scaf, on="Molecule ChEMBL ID", how="left")
    ph = df["assay_class"].str.startswith("Phenotypic")
    A = df[df["analysis"] & df["category"].isin(ALLC)].copy()
    g = collapse(A, scaf)
    gc = g[g.category.isin(CORE)]
    core_rows = A[A.category.isin(CORE)]

    # ------------------------------------------------------------------ flow of records
    flow = pd.DataFrame([
        ("Raw ChEMBL export (IC50 + EC50, target T. cruzi)", n_raw, df["Molecule ChEMBL ID"].nunique()),
        ("Excluding host-cell cytotoxicity counter-screen and in vivo rows", int(ph.sum()), df.loc[ph, "Molecule ChEMBL ID"].nunique()),
        ("... with a numeric value", int((ph & df.nM.notna()).sum()), df.loc[ph & df.nM.notna(), "Molecule ChEMBL ID"].nunique()),
        ("... censored values (>, >=, <) excluded = analysis set", int(df.analysis.sum()), df.loc[df.analysis, "Molecule ChEMBL ID"].nunique()),
        ("... of which parasite stage inferred (amastigote, circulating trypomastigote, epimastigote) = Figure 1", len(core_rows),
         core_rows["Molecule ChEMBL ID"].nunique()),
    ], columns=["Step", "Rows", "Unique compounds"])
    flow.to_csv(T_ / "flow_of_records.csv", index=False)

    # ------------------------------------------------------------------ Figure 1: summary by stage (one value per compound and stage)
    f1 = []
    for c in CORE:
        U, R_ = gc[gc.category == c], A[A.category == c]
        s = summarize(U.nM)
        f1.append({"Stage": c, "Measurements": len(R_), "Compounds": len(U), "Assays": R_["Assay ChEMBL ID"].nunique(),
                   "Documents/sources": R_["doc"].nunique(), "Median (µM)": s["median_uM"], "IQR low (µM)": s["IQR_low_uM"],
                   "IQR high (µM)": s["IQR_high_uM"], "% < 10 µM": s["pct_lt_10uM"], "% < 1 µM": s["pct_lt_1uM"],
                   "% < 100 nM": 100 * (U.nM < 100).mean()})
    f1 = pd.DataFrame(f1)
    r3(f1).to_csv(T_ / "Figure1_summary_by_stage.csv", index=False)
    comp_out = gc[["Molecule ChEMBL ID", "category", "pAct", "nM", "n_measurements", "n_IC50", "n_EC50", "n_assays", "n_documents",
                   "scaffold", "generic_scaffold"]].merge(
        df.drop_duplicates("Molecule ChEMBL ID")[["Molecule ChEMBL ID", "Molecule Name", "Smiles"]], on="Molecule ChEMBL ID", how="left")
    comp_out.round(4).to_csv(T_ / "Figure1_source_data_compound_level.csv", index=False)

    # ------------------------------------------------------------------ scaffold analysis (Supplementary Tables S1-S4)
    ring = g[~g.scaffold.isin(["ACYCLIC", "INVALID"])]
    div = []
    for c in CORE:
        G, R_ = g[g.category == c], ring[ring.category == c]
        vc = R_["scaffold"].value_counts()
        n_c = len(R_)
        p = vc.values / vc.values.sum()
        div.append({"Category": c, "Compounds": len(G), "Acyclic/invalid compounds": int(len(G) - n_c), "Ring-containing compounds": n_c,
                    "Murcko scaffolds": len(vc), "Generic (CSK) scaffolds": R_["generic_scaffold"].nunique(),
                    "Scaffolds per compound": len(vc) / n_c, "Singleton scaffolds (% of scaffolds)": 100 * (vc == 1).mean(),
                    "Compounds in singleton scaffolds (%)": 100 * (vc == 1).sum() / n_c,
                    "Top-1 scaffold (% compounds)": 100 * vc.iloc[:1].sum() / n_c, "Top-5 (%)": 100 * vc.iloc[:5].sum() / n_c,
                    "Top-10 (%)": 100 * vc.iloc[:10].sum() / n_c, "Effective no. of scaffolds (1/sum p^2)": 1 / (p ** 2).sum(),
                    "Largest scaffold": vc.index[0]})
    div = pd.DataFrame(div)

    sets = {c: set(ring[ring.category == c].scaffold) for c in CORE}
    ov = []
    for x, y in itertools.combinations(CORE, 2):
        sh = sets[x] & sets[y]
        ov.append({"Category A": x, "Category B": y, "Scaffolds A": len(sets[x]), "Scaffolds B": len(sets[y]), "Shared": len(sh),
                   "Jaccard": len(sh) / len(sets[x] | sets[y]),
                   "% compounds of A in shared scaffolds": 100 * ring[(ring.category == x) & ring.scaffold.isin(sh)].shape[0] / max(1, (ring.category == x).sum()),
                   "% compounds of B in shared scaffolds": 100 * ring[(ring.category == y) & ring.scaffold.isin(sh)].shape[0] / max(1, (ring.category == y).sum())})
    ov = pd.DataFrame(ov)

    boot = []  # cluster bootstrap: scaffolds resampled; acyclic/invalid compounds are singleton clusters
    for c in CORE:
        G = g[g.category == c]
        s = summarize(G.nM)
        b = cluster_bootstrap(G, rng)
        boot.append({"Category": c, "Compounds": len(G), "Clusters (scaffolds)": b["n_clusters"],
                     "Median (µM)": s["median_uM"], "Median 95% CI low": b["median_uM_CI95"][0], "Median 95% CI high": b["median_uM_CI95"][1],
                     "% < 10 µM": s["pct_lt_10uM"], "% < 10 µM CI low": b["pct_lt_10uM_CI95"][0], "% < 10 µM CI high": b["pct_lt_10uM_CI95"][1],
                     "% < 1 µM": s["pct_lt_1uM"], "% < 1 µM CI low": b["pct_lt_1uM_CI95"][0], "% < 1 µM CI high": b["pct_lt_1uM_CI95"][1]})
    boot = pd.DataFrame(boot)

    shared = []
    for lab, keep in [("scaffolds present in all 3 stages", set.intersection(*sets.values())),
                      ("scaffolds present in >=2 stages", {s for s in set().union(*sets.values()) if sum(s in sets[c] for c in CORE) >= 2})]:
        for c in CORE:
            H = ring[(ring.category == c) & ring.scaffold.isin(keep)]
            if len(H):
                s = summarize(H.nM)
                sc_level = H.groupby("scaffold").pAct.median()
                shared.append({"Restriction": lab, "Category": c, "Shared scaffolds": len(keep), "Compounds": len(H),
                               "Scaffolds with data": H.scaffold.nunique(), "Median (µM) compound-level": s["median_uM"],
                               "IQR low": s["IQR_low_uM"], "IQR high": s["IQR_high_uM"], "% < 10 µM": s["pct_lt_10uM"],
                               "% < 1 µM": s["pct_lt_1uM"], "Median (µM) scaffold-level": 10 ** (9 - sc_level.median()) / 1e3})
    shared = pd.DataFrame(shared)

    # ------------------------------------------------------------------ compounds measured in two stages (Table S5, Figure S2)
    W = g.pivot(index="Molecule ChEMBL ID", columns="category", values="pAct")
    paired = []
    for x, y in itertools.combinations(CORE, 2):
        s = W[[x, y]].dropna()
        wil = stats.wilcoxon(s[x], s[y]) if len(s) > 10 else None
        paired.append({"Category A": x, "Category B": y, "Compounds in both": len(s), "Spearman rho": stats.spearmanr(s[x], s[y])[0],
                       "Median delta pAct (A-B)": (s[x] - s[y]).median(), "Wilcoxon p": (wil.pvalue if wil else np.nan)})
    paired = pd.DataFrame(paired)
    for name, t in [("Table_S1_scaffold_diversity", div), ("Table_S2_scaffold_overlap", ov), ("Table_S3_cluster_bootstrap", boot),
                    ("Table_S4_shared_scaffolds", shared), ("Table_S5_paired_compounds", paired)]:
        r3(t).to_csv(T_ / f"{name}.csv", index=False)

    # ------------------------------------------------------------------ Figure 1
    hist_facets(lambda c: gc.loc[gc.category == c, "nM"].values, lambda c, n: f"n = {n:,} compounds",
                6, "1 µM", None, F_ / "Figure1_pAct_distribution_by_stage.png", "compounds", CORE,
                pub_stem=F_ / "Figure1_pAct_distribution_by_stage")

    # ------------------------------------------------------------------ Figure S1: cumulative scaffold coverage
    fig, ax = plt.subplots(figsize=(8, 4.8))
    for c in CORE:
        vc = ring[ring.category == c]["scaffold"].value_counts().values
        ax.plot(np.arange(1, len(vc) + 1), 100 * np.cumsum(vc) / vc.sum(), color=COL[c], lw=2.2, label=f"{LEG[c]}  ({len(vc):,} scaffolds)")
    ax.set_xscale("log")
    ax.set_xlabel("Number of Murcko scaffolds (ranked by size)")
    ax.set_ylabel("Cumulative % of compounds")
    ax.yaxis.grid(True, color="#e6e5e0", lw=.8)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=9.5, loc="upper left")
    ax.set_title("Scaffold concentration per stage (ring-containing compounds)", loc="left", color="#0b0b0b")
    fig.tight_layout()
    fig.savefig(F_ / "FigureS1_scaffold_coverage.png", dpi=200)
    save_pub(fig, F_ / "FigureS1_scaffold_coverage", tif=False)
    plt.close(fig)

    # ------------------------------------------------------------------ Figure S2: paired amastigote vs circulating trypomastigote
    pr_ = W[[AM, CIRC]].dropna()
    names_ = df.drop_duplicates("Molecule ChEMBL ID").set_index("Molecule ChEMBL ID")["Molecule Name"].fillna("")
    d_ = pr_[AM] - pr_[CIRC]
    rho_ = stats.spearmanr(pr_[AM], pr_[CIRC])[0]
    src = pr_.rename(columns={AM: "pAct_amastigote", CIRC: "pAct_circulating_trypomastigote"}).assign(
        delta_pAct=d_, name=names_.reindex(pr_.index).values).reset_index()
    src.round(4).to_csv(T_ / "FigureS2_source_data.csv", index=False)
    fig, ax = plt.subplots(figsize=(6.4, 6.2))
    lim = (np.floor(min(pr_.min()) - .3), np.ceil(max(pr_.max()) + .3))
    xs = np.array(lim)
    ax.fill_between(xs, xs - 1, xs + 1, color="#e6e5e0", alpha=.55, lw=0, zorder=0)
    ax.plot(xs, xs, color="#52514e", lw=1.1, zorder=1)
    for v in (5, 6):
        ax.axvline(v, color="#c3c2b7", lw=.8, ls=":", zorder=1)
        ax.axhline(v, color="#c3c2b7", lw=.8, ls=":", zorder=1)
    hi_am, hi_ci = d_ > 0, d_ < 0
    ax.scatter(pr_.loc[hi_am, AM], pr_.loc[hi_am, CIRC], s=26, color=COL[AM], alpha=.75, edgecolor="white", lw=.4, zorder=3,
               label=f"more potent in amastigote (n = {hi_am.sum()})")
    ax.scatter(pr_.loc[hi_ci, AM], pr_.loc[hi_ci, CIRC], s=26, color=COL[CIRC], alpha=.75, edgecolor="white", lw=.4, zorder=3,
               label=f"more potent in circulating trypomastigote (n = {hi_ci.sum()})")
    if (d_ == 0).any():
        ax.scatter(pr_.loc[d_ == 0, AM], pr_.loc[d_ == 0, CIRC], s=26, color="#8a8985", edgecolor="white", lw=.4, zorder=3,
                   label=f"equal (n = {(d_ == 0).sum()})")
    for cid, mk_, col_ in (("benznidazole", "D", "#6a3d9a"), ("nifurtimox", "s", "#e6b800")):
        m_ = [i for i in pr_.index if names_.get(i, "").lower() == cid]
        if m_:
            ax.scatter(pr_.loc[m_, AM], pr_.loc[m_, CIRC], s=80, marker=mk_, color=col_, edgecolor="#0b0b0b", lw=1.0, zorder=5, label=cid)
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect("equal")
    ax.set_xlabel("Amastigote  pIC50 / pEC50  (9 − log10 [nM])")
    ax.set_ylabel("Circulating trypomastigote  pIC50 / pEC50  (9 − log10 [nM])")
    ax.text(.03, .97, f"n = {len(pr_)} compounds\nSpearman ρ = {rho_:.2f}\nmedian ΔpAct (A − T) = {d_.median():+.2f}\n"
            f"within ±1 log unit: {100 * (d_.abs() <= 1).mean():.0f}%", transform=ax.transAxes, va="top", fontsize=9.5, color="#0b0b0b")
    ax.legend(frameon=False, fontsize=8.8, loc="upper center", bbox_to_anchor=(.45, -.11))
    fig.tight_layout()
    fig.savefig(F_ / "FigureS2_paired_amastigote_vs_circulating.png", dpi=200)
    save_pub(fig, F_ / "FigureS2_paired_amastigote_vs_circulating")
    plt.close(fig)

    # ------------------------------------------------------------------ key numbers quoted in the text / supplement
    allv = gc.nM.values
    sall = summarize(allv)
    nst = gc.groupby("Molecule ChEMBL ID").category.nunique()
    rc = df[df.reclassified_free_flag & df.analysis & df.category.isin(CORE)]
    bz = A[(A["Molecule ChEMBL ID"] == "CHEMBL110") & (A.category == AM)].nM
    top1_am = A[A.category == AM].groupby("doc").size().sort_values(ascending=False)
    kn = [
        ("raw_rows", n_raw, "Rows in the raw ChEMBL export"),
        ("analysis_rows_all_categories", int(df.analysis.sum()), "Quantitative ('=') phenotypic rows, all stage categories"),
        ("stage_inferred_measurements", len(core_rows), "Measurements with inferred stage (amastigote, circulating, epimastigote)"),
        ("stage_inferred_unique_compounds", core_rows["Molecule ChEMBL ID"].nunique(), "Unique compounds with inferred stage"),
        ("compound_stage_values", len(gc), "Per-compound, per-stage values (Figure 1; Tables S1-S3)"),
        ("compounds_in_1_stage", int((nst == 1).sum()), "Compounds measured in one stage"),
        ("compounds_in_2_stages", int((nst == 2).sum()), "Compounds measured in two stages"),
        ("compounds_in_3_stages", int((nst == 3).sum()), "Compounds measured in three stages"),
        ("all_stages_median_uM", sall["median_uM"], "Median of the compound-stage values (µM; computed on pAct and back-transformed)"),
        ("all_stages_IQR_low_uM", sall["IQR_low_uM"], "IQR, 25th percentile of potency (µM)"),
        ("all_stages_IQR_high_uM", sall["IQR_high_uM"], "IQR, 75th percentile of potency (µM)"),
        ("all_stages_pct_lt_10uM", sall["pct_lt_10uM"], "% of compound-stage values < 10 µM"),
        ("all_stages_pct_lt_1uM", sall["pct_lt_1uM"], "% of compound-stage values < 1 µM"),
        ("all_stages_pct_lt_100nM", 100 * (allv < 100).mean(), "% of compound-stage values < 100 nM"),
        ("reclassified_assays", rc["Assay ChEMBL ID"].nunique(), "Assays 'infected in...' read on free parasites, reassigned to circulating trypomastigote"),
        ("reclassified_measurements", len(rc), "Measurements in those assays"),
        ("benznidazole_amastigote_n", len(bz), "Benznidazole measurements, amastigote category"),
        ("benznidazole_amastigote_P90_over_P10", np.percentile(bz, 90) / np.percentile(bz, 10), "Fold range between 10th and 90th percentile"),
        ("top_source_pct_of_amastigote_rows", 100 * top1_am.iloc[0] / (A.category == AM).sum(), f"Largest single source in amastigote rows: {top1_am.index[0]}"),
        ("figS2_n_compounds", len(pr_), "Compounds in Figure S2"),
        ("figS2_spearman_rho", rho_, "Spearman rho, amastigote vs circulating"),
        ("figS2_median_delta_pAct", d_.median(), "Median delta pAct (amastigote - circulating)"),
        ("figS2_pct_within_1_log", 100 * (d_.abs() <= 1).mean(), "% of compounds within ±1 log unit"),
        ("figS2_n_identical_values", int((d_ == 0).sum()), "Compounds with identical value in both stages"),
        ("invalid_or_unparsable_smiles", n_invalid, "Molecules with unparsable SMILES (treated as singleton clusters)"),
    ]
    kn = pd.DataFrame(kn, columns=["key", "value", "description"])
    kn["value"] = kn["value"].map(lambda v: round(float(v), 3))
    kn.to_csv(T_ / "key_numbers.csv", index=False)

    # ------------------------------------------------------------------ audit table of the stage assignment + provenance
    assays = (core_rows.groupby(["Assay ChEMBL ID", "Assay Description", "category", "subcategory", "Source Name", "Document ChEMBL ID"])
              .size().rename("quantitative rows used").reset_index())
    assays.to_csv(T_ / "assay_stage_assignment.csv", index=False)
    prov = pd.DataFrame([
        ("Input file", Path(a.input).name), ("Original file name (ChEMBL web interface)", a.original_filename), ("SHA-256 of input", sha),
        ("Download date", a.download_date), ("ChEMBL release", a.chembl_version), ("Rows / columns in input", f"{n_raw} / {n_cols_raw}"),
        ("Pipeline version", PIPELINE_VERSION), ("Run date (UTC)", dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M")),
        ("Random seed (bootstrap)", SEED), ("Bootstrap resamples", N_BOOT), ("Python", sys.version.split()[0]), ("OS", platform.platform()),
        ("pandas", pd.__version__), ("numpy", np.__version__), ("scipy", __import__("scipy").__version__),
        ("matplotlib", matplotlib.__version__), ("RDKit", __import__("rdkit").__version__)], columns=["Item", "Value"])
    prov.to_csv(out / "run_provenance.csv", index=False)

    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 60)
    print("SHA256", sha)
    print(flow.to_string(index=False)); print(f1.round(2).to_string(index=False)); print(kn.to_string(index=False))


if __name__ == "__main__":
    main()
