import pandas as pd
import matplotlib.pyplot as plt
import os

DIR = "WENO"
how = ["WENO-JS", "WENO-Z", "WENO-Zplus", "WENO-ZplusM", "WENO-M", "WENO-AO"]

marker_style = {
    "WENO-JS": "o",
    "WENO-Z": "^",
    "WENO-Zplus": "p",
    "WENO-ZplusM": "h",
    "WENO-M": "x",
    "WENO-AO": "X"
}

DATA_DIR = f"/Users/hondashoki/Desktop/BVD/code/Result/Exact/CSV"
OUTPUT_DIR = f"/Users/hondashoki/Desktop/BVD/code/Result/{DIR}/figure_rho"
os.makedirs(OUTPUT_DIR, exist_ok=True)

cases = ["Sod", "Lax", "123", "Shockdensity", "blastwave"]

for case in cases:
    plt.figure(figsize=(7, 4))

    # ===============================
    # 1. 数値解（Density）
    # ===============================
    for h in how:
        csv = f"/Users/hondashoki/Desktop/BVD/code/Result/{DIR}/CSV/{case}_result_{h}.csv"
        df = pd.read_csv(csv)

        x = df["X"]
        rho = df["Density(rho)"]
        mk = marker_style[h]

        plt.plot(
            x, rho,
            marker=mk, markersize=2,
            markerfacecolor='none',
            linestyle="none",
            label=h
        )

    # ===============================
    # 2. Exact
    # ===============================
    if case in ["Sod", "Lax", "123"]:
        # WENO_JS の csv に exact 列がある前提
        df_e = pd.read_csv(f"{DATA_DIR}/{case}_exact.csv")
        plt.plot(df_e["X"], df_e["rho_exact"],
                 'k-', linewidth=1.3, label="Exact")

    elif case in ["Shockdensity", "blastwave"]:
        ref_csv = f"{DATA_DIR}/{case}_exact_WENOZ.csv"
        if os.path.exists(ref_csv):
            df_ref = pd.read_csv(ref_csv)
            plt.plot(df_ref["X"], df_ref["Density(rho)"],
                     'k-', linewidth=1.3, label="Reference")
        else:
            print(f"Reference CSV not found: {ref_csv}")

    # ===============================
    # 3. 図の調整
    # ===============================
    plt.title(f"{case}: Density Comparison")
    plt.xlabel("x")
    plt.ylabel("Density ρ")
    plt.grid()
    plt.legend()

    save_path = f"{OUTPUT_DIR}/{case}_rho.jpg"
    plt.tight_layout()
    plt.savefig(save_path, dpi=200)
    plt.show()
    plt.close()

    print(f"Saved → {save_path}")
