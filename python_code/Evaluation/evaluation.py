import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os

DIR = "WENO"
how = ["WENO-JS", "WENO-Z", "WENO-Zplus", "WENO-ZplusM", "WENO-M", "WENO-AO"]

DATA_DIR = f"/Users/hondashoki/Desktop/BVD/code/Result/Exact/CSV"
OUTPUT_DIR = f"/Users/hondashoki/Desktop/BVD/code/Result/evaluation"
os.makedirs(OUTPUT_DIR, exist_ok=True)

cases = ["Sod", "Lax", "123", "Shockdensity", "blastwave"]

metrics = []

for case in cases:
    if case in ["Sod", "Lax", "123"]:
        df_ref = pd.read_csv(f"{DATA_DIR}/{case}_exact.csv")
        df_ref = df_ref[["X", "rho_exact"]].rename(
            columns={"rho_exact": "rho_ref"}
        )

    elif case in ["Shockdensity", "blastwave"]:
        ref_csv = f"{DATA_DIR}/{case}_exact_WENOZ.csv"
        if os.path.exists(ref_csv):
            df_ref = pd.read_csv(ref_csv)
            df_ref = df_ref[["X", "Density(rho)"]].rename(
                columns={"Density(rho)": "rho_ref"}
            )
        else:
            print(f"Reference CSV not found: {ref_csv}  → skip {case}")
            continue

    # ==== 各スキーム ====
    for h in how:
        num_path = f"/Users/hondashoki/Desktop/BVD/code/Result/{DIR}/CSV/{case}_result_{h}.csv"
        if not os.path.exists(num_path):
            print(f"Num CSV not found: {num_path}  → skip")
            continue

        df_num = pd.read_csv(num_path)
        df_num = df_num[["X", "Density(rho)"]].rename(
            columns={"Density(rho)": "rho_num"}
        )

        if case in ["Sod", "Lax", "123"]:
            df_merged = pd.merge(df_num, df_ref, on="X", how="inner")
            rho_num = df_merged["rho_num"].to_numpy()
            rho_ref = df_merged["rho_ref"].to_numpy()
            N_points = len(df_merged)

            err = rho_num - rho_ref

        else:
            x_num = df_num["X"].to_numpy()
            rho_num = df_num["rho_num"].to_numpy()
            x_ref = df_ref["X"].to_numpy()
            rho_ref = df_ref["rho_ref"].to_numpy()

            rho_ref_on_num = np.interp(x_num, x_ref, rho_ref)
            err = rho_num - rho_ref_on_num
            N_points = len(rho_num)

        L1 = np.mean(np.abs(err))
        L2 = np.sqrt(np.mean(err**2))
        Linf = np.max(np.abs(err))

        metrics.append({
            "case": case,
            "scheme": h,
            "L1_rho": L1,
            "L2_rho": L2,
            "Linf_rho": Linf,
            "N_points": N_points
        })

df_metrics = pd.DataFrame(metrics)
METRIC_OUT = f"{OUTPUT_DIR}/rho_error_metrics.csv"
df_metrics.to_csv(METRIC_OUT, index=False)
print("Saved error metrics →", METRIC_OUT)
print(df_metrics)
