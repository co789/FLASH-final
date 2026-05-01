import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import sys
import os

# ── Load CSV ──────────────────────────────────────────────────────────────────
csv_path = sys.argv[1] if len(sys.argv) > 1 else "on-beam_electron/gaussLandauExp/beamline_fit_results.csv"

if not os.path.exists(csv_path):
    print(f"Error: cannot find {csv_path}")
    sys.exit(1)

df = pd.read_csv(csv_path)
print(f"Loaded {len(df)} rows from {csv_path}")

# ── Filter to match ROOT EDM-based acceptance (edm < 1e-3) ───────────────────
df["edm_numeric"] = pd.to_numeric(df["edm"], errors="coerce")

df_good = df[
    (df["fit_status"].astype(str) != "failed") &
    (df["fit_status"].astype(str) != "no_data") &
    (df["edm_numeric"] < 1e-3)
].copy()

df_fail = df[
    (df["fit_status"].astype(str) == "failed") |
    (df["fit_status"].astype(str) == "no_data") |
    (df["edm_numeric"] >= 1e-3)
].copy()

print(f"\nSuccessful fits: {len(df_good)}")
print(f"Failed fits:     {len(df_fail)}")

if df_good.empty:
    print("No successful fits to plot.")
    sys.exit(1)

# ── Sanity check: drop unphysical FWHM values ────────────────────────────────
df_good = df_good[df_good["gauss_fwhm_ns"] > 0].copy()

# ── Plot ──────────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(9, 6))

ax.plot(df_good["z_index"], df_good["gauss_fwhm_ns"],
        marker="o", markersize=6, linewidth=1.8,
        color="steelblue", label="Gaussian FWHM")

# Mark failed fits on x axis
if not df_fail.empty:
    ax.scatter(df_fail["z_index"],
               np.zeros(len(df_fail)),
               marker="x", color="red", s=80, zorder=5,
               label="Fit failed")

# ── Annotations ──────────────────────────────────────────────────────────────
ax.set_xlabel("Z index (voxel depth)", fontsize=13)
ax.set_ylabel("Gaussian FWHM (ns)", fontsize=13)
ax.set_title("Gaussian Peak FWHM vs Depth along Beam Axis", fontsize=14)

ax.xaxis.set_major_locator(ticker.MultipleLocator(2))
ax.xaxis.set_minor_locator(ticker.MultipleLocator(1))
ax.yaxis.set_minor_locator(ticker.AutoMinorLocator())

ax.grid(True, which="major", linestyle="--", alpha=0.4)
ax.grid(True, which="minor", linestyle=":", alpha=0.2)

ax.legend(fontsize=11)

# ── Print summary statistics ──────────────────────────────────────────────────
print("\nGaussian FWHM summary:")
print(f"  Min:    {df_good['gauss_fwhm_ns'].min():.5f} ns  (z={df_good.loc[df_good['gauss_fwhm_ns'].idxmin(), 'z_index']})")
print(f"  Max:    {df_good['gauss_fwhm_ns'].max():.5f} ns  (z={df_good.loc[df_good['gauss_fwhm_ns'].idxmax(), 'z_index']})")
print(f"  Mean:   {df_good['gauss_fwhm_ns'].mean():.5f} ns")
print(f"  Median: {df_good['gauss_fwhm_ns'].median():.5f} ns")

# ── Save ──────────────────────────────────────────────────────────────────────
outdir = os.path.dirname(csv_path)
outpath = os.path.join(outdir, "gauss_fwhm_vs_z.png")
plt.tight_layout()
plt.savefig(outpath, dpi=150)
print(f"\nSaved: {outpath}")
plt.show()