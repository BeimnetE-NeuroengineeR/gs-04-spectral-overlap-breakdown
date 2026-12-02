from pathlib import Path
import pandas as pd

def main():
    p = Path("results/spectral_overlap_grid.csv")
    assert p.exists(), "Run scripts/run_gs04_sweep.py first."
    df = pd.read_csv(p)
    ap = df[df["method"] == "Arousal_Preserving_Reg"].set_index(["f_vasc_hz", "max_lag_sec"])
    lag = df[df["method"] == "Lag_Adjusted_GSR"].set_index(["f_vasc_hz", "max_lag_sec"])
    # Separated regime: high frequency separation + clear transit lag spread
    sep_ap = ap.loc[(0.085, 2.0), "selectivity"]
    sep_lag = lag.loc[(0.085, 2.0), "selectivity"]
    assert sep_ap > sep_lag and sep_ap > 3.0, f"Expected clear gain in separated regime: {sep_ap} vs {sep_lag}"
    # Breakdown regime: heavy spectral overlap + zero lag spread
    ov_ap = ap.loc[(0.015, 0.0), "selectivity"]
    assert ov_ap < sep_ap * 0.4, f"Expected clear breakdown under spectral overlap: {ov_ap} vs {sep_ap}"
    print(f"ALL GS-04 VERIFICATION GATES PASSED (Separated selectivity={sep_ap:.2f}, Overlap breakdown={ov_ap:.2f}).")

if __name__ == "__main__":
    main()
