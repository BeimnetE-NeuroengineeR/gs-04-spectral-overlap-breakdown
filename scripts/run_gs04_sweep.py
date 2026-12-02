import shutil, subprocess
from pathlib import Path
import matplotlib.pyplot as plt, numpy as np, pandas as pd

RESULTS_DIR, FIGURES_DIR = Path("results"), Path("figures")
JULIA_SRC = Path("src/spectral_overlap_sweep.jl")

def main() -> None:
    RESULTS_DIR.mkdir(exist_ok=True); FIGURES_DIR.mkdir(exist_ok=True)
    out_csv = RESULTS_DIR / "spectral_overlap_grid.csv"
    assert shutil.which("julia") and JULIA_SRC.exists(), "Julia runtime and src/spectral_overlap_sweep.jl required."
    subprocess.run(["julia", str(JULIA_SRC), str(out_csv)], check=True)
    df = pd.read_csv(out_csv)

    ap = df[df["method"] == "Arousal_Preserving_Reg"].pivot(index="f_vasc_hz", columns="max_lag_sec", values="selectivity")
    lag = df[df["method"] == "Lag_Adjusted_GSR"].pivot(index="f_vasc_hz", columns="max_lag_sec", values="selectivity")
    gain = ap - lag

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 10})
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=300)

    im0 = axes[0].imshow(ap.values, origin="lower", aspect="auto", cmap="viridis")
    axes[0].set_title("A. Arousal-Preserving Selectivity (Arousal / Vasc)", fontweight="bold", loc="left")
    axes[0].set_xticks(range(len(ap.columns))); axes[0].set_xticklabels([f"{c:.1f}s" for c in ap.columns])
    axes[0].set_yticks(range(len(ap.index))); axes[0].set_yticklabels([f"{r:.3f} Hz" for r in ap.index])
    axes[0].set_xlabel("Max Parcel Transit Lag Spread"); axes[0].set_ylabel("Vascular Frequency (Arousal = 0.018 Hz)")
    for i in range(ap.shape[0]):
        for j in range(ap.shape[1]):
            axes[0].text(j, i, f"{ap.values[i, j]:.1f}", ha="center", va="center", color="white", fontsize=8, fontweight="bold")
    fig.colorbar(im0, ax=axes[0], shrink=0.85)

    vmax = float(np.max(np.abs(gain.values)))
    im1 = axes[1].imshow(gain.values, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    axes[1].set_title("B. Selectivity Advantage vs. Lag-Adjusted GSR", fontweight="bold", loc="left")
    axes[1].set_xticks(range(len(gain.columns))); axes[1].set_xticklabels([f"{c:.1f}s" for c in gain.columns])
    axes[1].set_yticks(range(len(gain.index))); axes[1].set_yticklabels([f"{r:.3f} Hz" for r in gain.index])
    axes[1].set_xlabel("Max Parcel Transit Lag Spread")
    for i in range(gain.shape[0]):
        for j in range(gain.shape[1]):
            axes[1].text(j, i, f"{gain.values[i, j]:+.1f}", ha="center", va="center", color="black", fontsize=8, fontweight="bold")
    fig.colorbar(im1, ax=axes[1], shrink=0.85)

    plt.tight_layout()
    fig.savefig(FIGURES_DIR / "gs04_breakdown_map.png", bbox_inches="tight")
    print("Completed gs-04 2D spectral-overlap and transit-lag sweep.")

if __name__ == "__main__":
    main()
