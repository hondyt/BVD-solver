import sys
import pandas as pd
import matplotlib.pylab as plt

# how = "WENO_JS"
how = "WENOZ"
# how = "WENO_flux"
# how = "BVD"


OUTPUT_DIR = f"/Users/hondashoki/Desktop/BVD/code/Result/Exact/figure"

# csv_name = [f"Sod_result_{how}.csv", f"Lax_result_{how}.csv", f"123_result_{how}.csv",
#             f"Shockdensity_result_{how}.csv", f"blastwave_result_{how}.csv"]

csv_name = [f"Sod_exact_{how}.csv", f"Lax_exact_{how}.csv", f"123_exact_{how}.csv",
            f"Shockdensity_exact_{how}.csv", f"blastwave_exact_{how}.csv"]


for name in csv_name:

    FILE_NAME = f"/Users/hondashoki/Desktop/BVD/code/Result/Exact/CSV/{name}"
    df = pd.read_csv(FILE_NAME)

    x, rho, u, p = df["X"], df["Density(rho)"], df["Velocity(u)"], df["Pressure(P)"]

    plt.subplot(3, 1, 1)
    plt.plot(x, rho, 'r', label=f'{how}')
    plt.ylabel('Density')
    plt.grid()
    plt.legend()

    plt.subplot(3, 1, 2)
    plt.plot(x, u, 'b')
    plt.ylabel('Velocity ($u$)')
    plt.grid()

    plt.subplot(3, 1, 3)
    plt.plot(x, p, 'g')
    plt.ylabel('Pressure')
    plt.xlabel('x')
    plt.grid()

    title = f"{name}"
    plt.suptitle(f"{title}")
    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/{name}_{how}.jpg")
    plt.show()
