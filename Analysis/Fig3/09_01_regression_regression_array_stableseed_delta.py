import os
import sys
import hashlib
import random
import numpy as np
import pandas as pd

import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

random.seed(42)

# =========================
# CONFIG (EDIT THIS)
# =========================
INPUT_DIRECTORY = "/path/to/input_dir/"
META_PATH = os.path.join(INPUT_DIRECTORY, "meta.tsv")
PRE_CLR_PATH = os.path.join(INPUT_DIRECTORY, "pre_clr.tsv")
POST_CLR_PATH = os.path.join(INPUT_DIRECTORY, "post_clr.tsv")

# Optional for 2-part model (set to None to skip)
PRE_COUNTS_PATH = None
POST_COUNTS_PATH = None

OUTDIR = "/path/to/out_dir/"
os.makedirs(OUTDIR, exist_ok=True)

DRUGS = [
    'Gemcitabine', 'Oxaliplatin', 'Nab_Paclitaxel', 'Five_FU', 'Nivolumab', 'Irinotecan',
    'Bevacizumab', 'Cisplatin', 'S_1', 'Abemaciclib', 'Pembrolizumab', 'Carboplatin', 'Levofolinate',
    'Regorafenib', 'Fulvestrant', 'Capecitabine', 'Paclitaxel', 'Panitumumab', 'Cetuximab', 'Olaparib',
    'Trastuzumab', 'Goserelin'
]
CONFOUNDERS = [
    "Sex", "Age", "Normal_to_Diarrhea",
    "Cephem", "New_quinolone", "Penicillin", "Tetracycline", "Sulfamethoxazole_Trimethoprim"
]

CLUSTER_COL = None  # e.g., "Batch" etc, or None
ANCOVA_COV_TYPE = "HC3"       # "HC3" or "nonrobust"
FL_TSTAT_COV_TYPE = "nonrobust"

B = 500
SEED = 0
MIN_N = 20

# BHは「全タスク結合後」にやるので task内ではやらない
DO_BH_IN_TASK = False


# =========================
# PBS/Array helpers
# =========================
def get_task_info():
    """
    Return (task_id, n_tasks), both 1-based integers.
    Reads:
      TASK_ID, N_TASKS (recommended)
      or PBS_ARRAY_INDEX / PBS_ARRAYID
    """
    n_tasks = int(os.environ.get("N_TASKS", "1"))

    tid = os.environ.get("TASK_ID")
    if tid is not None:
        return int(tid), n_tasks

    tid = os.environ.get("PBS_ARRAY_INDEX") or os.environ.get("PBS_ARRAYID")
    if tid is not None:
        return int(tid), n_tasks

    return 1, 1


def stable_seed(base_seed: int, task_id: int, taxon: str) -> int:
    """
    Stable, order-independent seed derived from (base_seed, task_id, taxon).
    Returns 32-bit integer.
    """
    s = f"{base_seed}|{task_id}|{taxon}".encode("utf-8")
    h = hashlib.sha256(s).hexdigest()
    return int(h[:8], 16)


# =========================
# IO helpers
# =========================
def read_table(path: str) -> pd.DataFrame:
    if path is None:
        return None
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    ext = os.path.splitext(path)[1].lower()
    sep = "\t" if ext in [".tsv", ".txt"] else ","
    df = pd.read_csv(path, sep=sep).set_index("SUBJID_line")
    return df


def ensure_numeric_01(df: pd.DataFrame, cols) -> pd.DataFrame:
    for c in cols:
        if c not in df.columns:
            raise KeyError(f"Column '{c}' not found in meta.")
        if not pd.api.types.is_numeric_dtype(df[c]):
            s = df[c].astype(str).str.strip().str.lower()
            mapping = {"0": 0, "1": 1, "false": 0, "true": 1, "no": 0, "yes": 1}
            if s.isin(mapping.keys()).all():
                df[c] = s.map(mapping).astype(int)
            else:
                df[c] = pd.to_numeric(df[c], errors="raise")
    return df


# =========================
# Stats helpers
# =========================
def permute_resid_within_groups(e: np.ndarray, rng: np.random.Generator, groups=None) -> np.ndarray:
    e = np.asarray(e)
    if groups is None:
        return rng.permutation(e)

    g = np.asarray(groups)
    e_perm = e.copy()
    for grp in pd.unique(g):
        idx = np.where(g == grp)[0]
        if len(idx) <= 1:
            continue
        e_perm[idx] = rng.permutation(e[idx])
    return e_perm


def fit_ancova_for_taxon(meta: pd.DataFrame,
                         pre_clr: pd.DataFrame,
                         post_clr: pd.DataFrame,
                         taxon: str,
                         drugs,
                         confounders,
                         cov_type="HC3",
                         cluster_col=None):
    df = meta.copy()
    if taxon not in pre_clr.columns or taxon not in post_clr.columns:
        return None, None

    df = df.join(pre_clr[[taxon]].rename(columns={taxon: "pre_CLR"}))
    df = df.join(post_clr[[taxon]].rename(columns={taxon: "post_CLR"}))
    df = df.dropna(subset=["pre_CLR", "post_CLR"])

    # if len(df) < MIN_N:
    #     return None, df

    # rhs = ["pre_CLR"] + list(drugs) + list(confounders)
    # formula = "post_CLR ~ " + " + ".join(rhs)
    
    ## ΔCLR (Post - Pre)

    df["delta_CLR"] = df["post_CLR"] - df["pre_CLR"]

    if len(df) < MIN_N:
        return None, df

    rhs = list(drugs) + list(confounders)
    formula = "delta_CLR ~ " + " + ".join(rhs)

    if cov_type == "cluster":
        if cluster_col is None:
            raise ValueError("cov_type='cluster' requires cluster_col")
        m = smf.ols(formula, data=df).fit(
            cov_type="cluster",
            cov_kwds={"groups": df[cluster_col]}
        )
    else:
        m = smf.ols(formula, data=df).fit(cov_type=cov_type)

    return m, df


def freedman_lane_test(df: pd.DataFrame,
                       full_formula: str,
                       reduced_formula: str,
                       coef_name: str,
                       B: int,
                       seed: int,
                       groups=None,
                       tstat_cov_type="nonrobust"):
    rng = np.random.default_rng(seed)

    m0 = smf.ols(reduced_formula, data=df).fit()
    yhat0 = m0.fittedvalues.to_numpy()
    e = m0.resid.to_numpy()

    m_obs = smf.ols(full_formula, data=df).fit(cov_type=tstat_cov_type)
    if coef_name not in m_obs.params.index:
        return np.nan, np.nan

    t_obs = float(m_obs.tvalues[coef_name])
    t_obs_abs = abs(t_obs)

    # perm_full = full_formula.replace("post_CLR", "_y_perm_")
    ## delta CLR
    lhs = full_formula.split("~")[0].strip()
    perm_full = full_formula.replace(lhs, "_y_perm_", 1)

    t_perm_abs = np.empty(B, dtype=float)
    for b in range(B):
        e_perm = permute_resid_within_groups(e, rng, groups=groups)
        y_perm = yhat0 + e_perm

        dtmp = df.copy()
        dtmp["_y_perm_"] = y_perm
        m_b = smf.ols(perm_full, data=dtmp).fit(cov_type=tstat_cov_type)

        if coef_name not in m_b.params.index:
            t_perm_abs[b] = np.nan
        else:
            t_perm_abs[b] = abs(float(m_b.tvalues[coef_name]))

    t_perm_abs = t_perm_abs[np.isfinite(t_perm_abs)]
    if len(t_perm_abs) == 0:
        return np.nan, t_obs

    p = (np.sum(t_perm_abs >= t_obs_abs) + 1) / (len(t_perm_abs) + 1)
    return float(p), float(t_obs)


def bh_fdr_per_drug(p_fl_long: pd.DataFrame) -> pd.DataFrame:
    out = p_fl_long.copy()
    out["q_fl"] = np.nan
    for drug, sub in out.groupby("drug", sort=False):
        p = sub["p_fl"].to_numpy(dtype=float)
        mask = np.isfinite(p)
        if mask.sum() == 0:
            continue
        q = np.full_like(p, np.nan, dtype=float)
        q[mask] = multipletests(p[mask], method="fdr_bh")[1]
        out.loc[sub.index, "q_fl"] = q
    return out


# =========================
# Main
# =========================
def main():
    task_id, n_tasks = get_task_info()
    print(f"[INFO] task_id={task_id} / n_tasks={n_tasks}")

    meta = read_table(META_PATH)
    pre_clr = read_table(PRE_CLR_PATH)
    post_clr = read_table(POST_CLR_PATH)

    # Align by index
    common = meta.index.intersection(pre_clr.index).intersection(post_clr.index)
    meta = meta.loc[common].copy()
    pre_clr = pre_clr.loc[common].copy()
    post_clr = post_clr.loc[common].copy()

    # Validate columns
    needed = list(DRUGS) + list(CONFOUNDERS)
    if CLUSTER_COL is not None:
        needed += [CLUSTER_COL]
    for c in needed:
        if c not in meta.columns:
            raise KeyError(f"meta missing column: {c}")

    # Ensure drug columns numeric 0/1
    meta = ensure_numeric_01(meta, DRUGS)

    # Determine taxa in a stable order (pre_clr columns order)
    taxa_all = [c for c in pre_clr.columns if c in set(post_clr.columns)]
    print(f"[INFO] total_taxa={len(taxa_all)}")

    # 1 task = 1 taxon
    idx = task_id - 1  # 0-based
    if 0 <= idx < len(taxa_all):
        taxa = [taxa_all[idx]]
    else:
        taxa = []
    print(f"[INFO] taxa_in_this_task={len(taxa)}")

    long_rows = []

    if len(taxa) == 0:
        # still write an empty file to indicate task finished
        out_empty = os.path.join(OUTDIR, f"results_ancova_freedman_lane_long.task{task_id:03d}.tsv")
        pd.DataFrame(long_rows).to_csv(out_empty, sep="\t", index=False)
        print(f"[OK] Saved empty: {out_empty}")
        return

    taxon = taxa[0]

    m, df_t = fit_ancova_for_taxon(
        meta=meta, pre_clr=pre_clr, post_clr=post_clr,
        taxon=taxon, drugs=DRUGS, confounders=CONFOUNDERS,
        cov_type=ANCOVA_COV_TYPE if ANCOVA_COV_TYPE != "cluster" else "cluster",
        cluster_col=CLUSTER_COL
    )

    if df_t is None or len(df_t) < MIN_N or m is None:
        for d in DRUGS:
            long_rows.append({
                "taxon": taxon,
                "drug": d,
                "n": 0 if df_t is None else len(df_t),
                "coef_ancova": np.nan,
                "p_ancova": np.nan,
                "p_fl": np.nan,
                "t_fl_obs": np.nan
            })
    else:
        groups = df_t[CLUSTER_COL].to_numpy() if CLUSTER_COL is not None else None

        # taxon名由来の安定seed（順序非依存）
        seed_for_taxon = stable_seed(SEED, task_id, taxon)

        for d in DRUGS:
            coef = float(m.params[d]) if d in m.params.index else np.nan
            pval = float(m.pvalues[d]) if d in m.pvalues.index else np.nan

            # rhs_full = ["pre_CLR"] + list(DRUGS) + list(CONFOUNDERS)
            # rhs_red  = ["pre_CLR"] + [x for x in DRUGS if x != d] + list(CONFOUNDERS)
            # 書式が同じなら毎回同じ
            # full_f = "post_CLR ~ " + " + ".join(rhs_full)
            # red_f  = "post_CLR ~ " + " + ".join(rhs_red)

            ## delta CLR
            rhs_full = list(DRUGS) + list(CONFOUNDERS)
            rhs_red  = [x for x in DRUGS if x != d] + list(CONFOUNDERS)
            full_f = "delta_CLR ~ " + " + ".join(rhs_full)
            red_f  = "delta_CLR ~ " + " + ".join(rhs_red)

            p_fl, t_obs = freedman_lane_test(
                df=df_t,
                full_formula=full_f,
                reduced_formula=red_f,
                coef_name=d,
                B=B,
                seed=seed_for_taxon,
                groups=groups,
                tstat_cov_type=FL_TSTAT_COV_TYPE
            )

            long_rows.append({
                "taxon": taxon,
                "drug": d,
                "n": len(df_t),
                "coef_ancova": coef,
                "p_ancova": pval,
                "p_fl": p_fl,
                "t_fl_obs": t_obs
            })

    res_long = pd.DataFrame(long_rows)

    if DO_BH_IN_TASK:
        res_long = bh_fdr_per_drug(res_long)

    out1 = os.path.join(OUTDIR, f"results_ancova_freedman_lane_long.task{task_id:03d}.tsv")
    res_long.to_csv(out1, sep="\t", index=False)
    print(f"[OK] Saved: {out1}")


if __name__ == "__main__":
    if len(DRUGS) == 0:
        print("ERROR: Please set DRUGS in CONFIG.")
        sys.exit(1)
    if len(CONFOUNDERS) == 0:
        print("WARNING: CONFOUNDERS is empty. Running with pre_CLR + drugs only.")
    main()

