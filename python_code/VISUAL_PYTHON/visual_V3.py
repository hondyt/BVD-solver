import pandas as pd
import matplotlib.pyplot as plt
import os

DIR = "WENO"
how = ["WENO_JS", "WENO_Z"]

marker_style = {
    "WENO_JS": "o",
    "WENO_Z": "^"
}

DATA_DIR = f"/Users/hondashoki/Desktop/BVD/code/Result/Exact/CSV"
OUTPUT_DIR = f"/Users/hondashoki/Desktop/BVD/code/Result/{DIR}/figure"
os.makedirs(OUTPUT_DIR, exist_ok=True)

cases = ["Sod", "Lax", "123", "Shockdensity", "blastwave"]

for case in cases:
    plt.figure(figsize=(7, 9))

    # ===============================
    # 1. 数値解（WENO_JS, WENO_Z）
    # ===============================
    for h in how:
        csv = f"/Users/hondashoki/Desktop/BVD/code/Result/{DIR}/CSV/{case}_result_{h}.csv"
        df = pd.read_csv(csv)

        x = df["X"]
        rho = df["Density(rho)"]
        u = df["Velocity(u)"]
        p = df["Pressure(P)"]

        mk = marker_style[h]

        # ===== Density =====
        plt.subplot(3, 1, 1)
        plt.plot(
            x, rho,
            marker=mk,
            markersize=3,
            markerfacecolor='none',
            markeredgewidth=0.7,
            linestyle="none",
            label=h
        )
        plt.ylabel("Density")
        plt.grid()

        # ===== Velocity =====
        plt.subplot(3, 1, 2)
        plt.plot(
            x, u,
            marker=mk,
            markersize=3,
            markerfacecolor='none',
            markeredgewidth=0.7,
            linestyle="none",
            label=h
        )
        plt.ylabel("Velocity")
        plt.grid()

        # ===== Pressure =====
        plt.subplot(3, 1, 3)
        plt.plot(
            x, p,
            marker=mk,
            markersize=3,
            markerfacecolor='none',
            markeredgewidth=0.7,
            linestyle="none",
            label=h
        )
        plt.ylabel("Pressure")
        plt.xlabel("x")
        plt.grid()

    # ===============================
    # 2. Exact solution（Sod, Lax, 123 のみ）
    # ===============================
    # if case in ["Sod", "Lax", "123"]:
    #     h = "WENO_JS"
    #     csv = f"/Users/hondashoki/Desktop/BVD/code/Result/{DIR}/CSV/{case}_result_{h}.csv"
    #     df = pd.read_csv(csv)

    #     x = df["X"]
    #     rho_e = df["rho_exact"]
    #     u_e = df["u_exact"]
    #     p_e = df["P_exact"]

    #     # ---- plot exact as line ----
    #     plt.subplot(3, 1, 1)
    #     plt.plot(x, rho_e, 'k-', linewidth=1.2, label="Exact")

    #     plt.subplot(3, 1, 2)
    #     plt.plot(x, u_e, 'k-', linewidth=1.2, label="Exact")

    #     plt.subplot(3, 1, 3)
    #     plt.plot(x, p_e, 'k-', linewidth=1.2, label="Exact")

    if case in ["Shockdensity", "blastwave"]:

        ref_csv = f"{DATA_DIR}/{case}_exact_WENOZ.csv"
        if os.path.exists(ref_csv):
            df_ref = pd.read_csv(ref_csv)

            x_ref = df_ref["X"]
            rho_ref = df_ref["Density(rho)"]
            u_ref = df_ref["Velocity(u)"]
            p_ref = df_ref["Pressure(P)"]

            # ---- plot reference solution (solid line) ----
            plt.subplot(3, 1, 1)
            plt.plot(x_ref, rho_ref, 'k-', linewidth=1.5, label="Reference")

            plt.subplot(3, 1, 2)
            plt.plot(x_ref, u_ref, 'k-', linewidth=1.5, label="Reference")

            plt.subplot(3, 1, 3)
            plt.plot(x_ref, p_ref, 'k-', linewidth=1.5, label="Reference")
        else:
            print(f"Reference CSV not found: {ref_csv}")

    # ===============================
    # 3. 最終処理
    # ===============================
    plt.suptitle(f"{case}: WENO_JS vs WENO_Z vs Exact")

    # legend を各 subplot に追加
    for i in range(1, 4):
        plt.subplot(3, 1, i)
        plt.legend()

    plt.tight_layout()
    save_path = f"{OUTPUT_DIR}/{case}_with_exact.jpg"
    plt.savefig(save_path)
    plt.show()
    plt.close()

    print(f"Saved → {save_path}")
