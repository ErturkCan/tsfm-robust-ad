"""Extract filtration cycles from the UF field data (one CSV per run)."""
import glob, os, sys, numpy as np, pandas as pd
ROOT = sys.argv[1]; OUT = sys.argv[2]
TAGS = ["Time","Time Elapsed","FE/FT-100","FE/FT-101","FE/FT-102","FE/FT-103","FE/FT-104",
        "pH/pHT-100","ORP/ORPT-100","PT-100","PT-101","PT-102","PT-103","PT-104","PT-100x",
        "Tu/TuT-100","VFD-100-FB","TE/TT-100"]

def mu(T):  # water viscosity, Pa*s (Vogel eq.)
    return 2.414e-5 * 10 ** (247.8 / (T + 133.15))

rows = []
for split in ["training", "test"]:
    for f in sorted(glob.glob(os.path.join(ROOT, split, "*.csv"))):
        head = open(f, errors="ignore").readline().strip()
        if head.split(",")[:3] != TAGS[:3]:
            continue  # non-standard header, skip (few files)
        df = pd.read_csv(f, skiprows=[1], on_bad_lines="skip").apply(pd.to_numeric, errors="coerce").dropna()
        if list(df.columns) != TAGS:
            continue
        bw = (df["FE/FT-104"] > 15).to_numpy()
        filt = ((df["FE/FT-100"] > 10) & ~df["FE/FT-104"].gt(15)).to_numpy()
        seg = np.cumsum(np.r_[True, filt[1:] != filt[:-1]])
        segs = [(s, np.where(seg == s)[0]) for s in np.unique(seg[filt])]
        segs = [(s, idx) for s, idx in segs if len(idx) >= 300]  # >=5 min filtration
        for k, (s, idx) in enumerate(segs):
            steady = idx[90:]  # skip pump ramp-up
            d = df.iloc[steady]
            tmp = (d["PT-103"] - d["PT-102"]).to_numpy()
            J = d["FE/FT-100"].to_numpy(); T = d["TE/TT-100"].to_numpy()
            nxt = segs[k + 1][1][0] if k + 1 < len(segs) else len(df)
            vbw = df["FE/FT-104"].iloc[idx[-1] + 1:nxt].clip(lower=0)
            vbw = vbw[vbw > 15].sum()
            vf = df["FE/FT-100"].iloc[idx].clip(lower=0).sum()
            rows.append({"run": os.path.basename(f)[:-4], "split": split, "cycle": k,
                         "start_row": int(idx[0]), "dur_s": len(idx),
                         "tmp": tmp.mean(), "tmp_start": tmp[:30].mean(), "tmp_end": tmp[-30:].mean(),
                         "flux": J.mean(), "temp": T.mean(),
                         "rm": np.mean(tmp / (mu(T) * np.clip(J, 1e-3, None))),
                         "rec": (vf - vbw) / vf if vf > 0 else np.nan})
cyc = pd.DataFrame(rows)
cyc.to_csv(OUT, index=False)
per = cyc.groupby(["split", "run"]).size()
print("runs:", per.groupby(level=0).size().to_dict(), "cycles:", cyc.groupby("split").size().to_dict())
print("cycles per run:", per.describe().round(1).to_dict())
print("cycle duration (min):", (cyc.dur_s / 60).describe().round(1).to_dict())
print("tmp_end - tmp_start (psi):", (cyc.tmp_end - cyc.tmp_start).describe().round(2).to_dict())
