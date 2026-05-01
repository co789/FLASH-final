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

# ── Plot ──────────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(10, 6))

color_gauss  = "steelblue"
color_landau = "tomato"

# ── Both on same axis ─────────────────────────────────────────────────────────
ax.plot(df_good["z_index"], df_good["gauss_norm"],
         marker="o", markersize=6, linewidth=1.8,
         color=color_gauss, label="Gaussian norm")

ax.plot(df_good["z_index"], df_good["landau_norm"],
         marker="s", markersize=6, linewidth=1.8,
         linestyle="--", color=color_landau, label="Landau norm")

if not df_fail.empty:
    ax.scatter(df_fail["z_index"],
                np.zeros(len(df_fail)),
                marker="x", color="grey", s=80, zorder=5,
                label="Fit failed")

ax.set_xlabel("Z index (voxel depth)", fontsize=13)
ax.set_ylabel("Norm (arb. units)", fontsize=13)
ax.set_yscale("log")

# ── Shared x axis formatting ──────────────────────────────────────────────────
ax.xaxis.set_major_locator(ticker.MultipleLocator(2))
ax.xaxis.set_minor_locator(ticker.MultipleLocator(1))
ax.grid(True, which="major", linestyle="--", alpha=0.4)
ax.grid(True, which="minor", linestyle=":", alpha=0.2)

# ── Legend ────────────────────────────────────────────────────────────────────
ax.legend(fontsize=11, loc="upper right")

plt.title("Gaussian and Landau Norms vs Depth along Beam Axis", fontsize=14)

# ── Print summary statistics ──────────────────────────────────────────────────
print("\nGaussian norm summary:")
print(f"  Min:    {df_good['gauss_norm'].min():.4g}  (z={df_good.loc[df_good['gauss_norm'].idxmin(), 'z_index']})")
print(f"  Max:    {df_good['gauss_norm'].max():.4g}  (z={df_good.loc[df_good['gauss_norm'].idxmax(), 'z_index']})")
print(f"  Mean:   {df_good['gauss_norm'].mean():.4g}")

print("\nLandau norm summary:")
print(f"  Min:    {df_good['landau_norm'].min():.4g}  (z={df_good.loc[df_good['landau_norm'].idxmin(), 'z_index']})")
print(f"  Max:    {df_good['landau_norm'].max():.4g}  (z={df_good.loc[df_good['landau_norm'].idxmax(), 'z_index']})")
print(f"  Mean:   {df_good['landau_norm'].mean():.4g}")

# ── Save ──────────────────────────────────────────────────────────────────────
outdir = os.path.dirname(csv_path)
outpath = os.path.join(outdir, "gauss_landau_norms_vs_z.png")
plt.tight_layout()
plt.savefig(outpath, dpi=150)
print(f"\nSaved: {outpath}")
plt.show()