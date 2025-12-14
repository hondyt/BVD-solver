import os
import glob
import pandas as pd
import matplotlib.pyplot as plt

DATA_DIR = "/Users/hondashoki/Desktop/BVD/code/Result/Advection/CSV"
OUT_DIR = "/Users/hondashoki/Desktop/BVD/code/Result/Advection/figure"
os.makedirs(OUT_DIR, exist_ok=True)

CASES = ["Sine", "Square", "Gaussian"]


def parse_scheme_from_filename(path: str) -> str:
    base = os.path.basename(path)
    name = base.replace(".csv", "")
    return name.split("_result_")[-1]


for case in CASES:
    pattern = f"{case}_result_*.csv"
    files = sorted(glob.glob(os.path.join(DATA_DIR, pattern)))
    if not files:
        raise FileNotFoundError(
            f"No CSV found: {os.path.join(DATA_DIR, pattern)}")

    # --- まず1つ読んで Exact を取得（全ファイルで同じはず） ---
    df0 = pd.read_csv(files[0])
    x = df0["X"].values
    ex = df0["Exact"].values

    # =========================
    # 1) Exact → Numerical
    # =========================
    plt.figure(figsize=(8, 5))

    # Exact を最初に描画（下地）
    plt.plot(x, ex, linewidth=2, label="Exact")

    # 数値解を後から重ねる（線のみ、マーカー無し）
    for f in files:
        scheme = parse_scheme_from_filename(f)
        df = pd.read_csv(f)
        num = df["Scalar"].values
        plt.plot(x, num, linewidth=1, label=scheme)

    plt.xlabel("x")
    plt.ylabel("u")
    plt.grid(True)
    plt.legend()
    plt.title(f"Advection: {case} (Exact then WENO)")

    out1 = os.path.join(OUT_DIR, f"{case}_compare.png")
    plt.savefig(out1, dpi=200, bbox_inches="tight")
    plt.show()

    # =========================
    # 2) Error
    # =========================
    plt.figure(figsize=(8, 5))

    for f in files:
        scheme = parse_scheme_from_filename(f)
        df = pd.read_csv(f)
        err = df["Scalar"].values - df["Exact"].values
        plt.plot(x, err, linewidth=1, label=scheme)

    plt.xlabel("x")
    plt.ylabel("error (num - exact)")
    plt.grid(True)
    plt.legend()
    plt.title(f"Advection: {case} (Error)")

    out2 = os.path.join(OUT_DIR, f"{case}_error.png")
    plt.savefig(out2, dpi=200, bbox_inches="tight")
    plt.show()

    print("Saved figures:")
    print(out1)
    print(out2)
