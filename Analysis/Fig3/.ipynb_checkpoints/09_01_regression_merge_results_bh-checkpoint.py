import os
import glob
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

OUTDIR = "/path/to/out_dir/"  # <- EDIT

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

def main():
    files = sorted(glob.glob(os.path.join(OUTDIR, "results_ancova_freedman_lane_long.task*.tsv")))
    if len(files) == 0:
        raise FileNotFoundError("No task files found in OUTDIR.")

    df_list = []
    for f in files:
        d = pd.read_csv(f, sep="\t")
        if len(d) == 0:
            continue
        df_list.append(d)

    if len(df_list) == 0:
        raise RuntimeError("All task files are empty.")

    df = pd.concat(df_list, ignore_index=True)

    # drugごとBH
    df = bh_fdr_per_drug(df)

    out = os.path.join(OUTDIR, "results_ancova_freedman_lane_long.ALL.tsv")
    df.to_csv(out, sep="\t", index=False)
    print(f"[OK] Saved: {out} (rows={len(df)})")

if __name__ == "__main__":
    main()

