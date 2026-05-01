import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import sys
import os

# ── Load CSV ──────────────────────────────────────────────────────────────────
csv_path = sys.argv[1] if len(sys.argv) > 1 else "on-beam/gaussLandauExp/beamline_fit_results_p.csv"

if not os.path.exists(csv_path):
    print(f"Error: cannot find {csv_path}")
    sys.exit(1)

df = pd.read_csv(csv_path)
print(f"Loaded {len(df)} rows from {csv_path}")

# ── Filter to successful fits ─────────────────────────────────────────────────
df["edm_numeric"] = pd.to_numeric(df["edm"], errors="coerce")

df_good = df[
    (df["fit_status"].astype(str) != "failed") &
    (df["fit_status"].astype(str) != "no_data") &
    (df["edm_numeric"] < 1e-3)
].copy()

print(f"\nSuccessful fits: {len(df_good)}")

if df_good.empty:
    print("No successful fits to plot.")
    sys.exit(1)

# ── Calculate integrals ───────────────────────────────────────────────────────
# Gaussian integral = norm * sigma * sqrt(2*pi)
# Landau integral ≈ norm * width * 4.02 (approximate normalization factor)

sqrt_2pi = np.sqrt(2 * np.pi)  # ≈ 2.507
landau_factor = 4.02  # approximate integral factor for Landau

df_good["gauss_integral"] = df_good["gauss_norm"] * df_good["gauss_sigma_ns"] * sqrt_2pi
df_good["landau_integral"] = df_good["landau_norm"] * df_good["landau_width_ns"] * landau_factor

# Total (excluding expo for now - it's harder to integrate without fit range)
df_good["prompt_total"] = df_good["gauss_integral"] + df_good["landau_integral"]

# Fractional contributions
df_good["gauss_fraction"] = df_good["gauss_integral"] / df_good["prompt_total"]
df_good["landau_fraction"] = df_good["landau_integral"] / df_good["prompt_total"]

# ── Plot 1: Absolute integrals ────────────────────────────────────────────────
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 10))

color_gauss = "steelblue"
color_landau = "tomato"
color_total = "purple"

ax1.plot(df_good["z_index"], df_good["gauss_integral"],
         marker="o", markersize=6, linewidth=1.8,
         color=color_gauss, label="Gaussian integral")

ax1.plot(df_good["z_index"], df_good["landau_integral"],
         marker="s", markersize=6, linewidth=1.8,
         linestyle="--", color=color_landau, label="Landau integral")

ax1.plot(df_good["z_index"], df_good["prompt_total"],
         marker="^", markersize=5, linewidth=1.5,
         linestyle=":", color=color_total, alpha=0.7, label="Total (Gauss+Landau)")

ax1.set_xlabel("Z index (voxel depth)", fontsize=13)
ax1.set_ylabel("Integral (arb. units)", fontsize=13)
ax1.set_yscale("log")
ax1.xaxis.set_major_locator(ticker.MultipleLocator(2))
ax1.xaxis.set_minor_locator(ticker.MultipleLocator(1))
ax1.grid(True, which="major", linestyle="--", alpha=0.4)
ax1.grid(True, which="minor", linestyle=":", alpha=0.2)
ax1.legend(fontsize=11, loc="best")
ax1.set_title("Component Integrals vs Depth", fontsize=14)

# ── Plot 2: Fractional contributions ──────────────────────────────────────────
ax2.plot(df_good["z_index"], df_good["gauss_fraction"] * 100,
         marker="o", markersize=6, linewidth=1.8,
         color=color_gauss, label="Gaussian fraction")

ax2.plot(df_good["z_index"], df_good["landau_fraction"] * 100,
         marker="s", markersize=6, linewidth=1.8,
         linestyle="--", color=color_landau, label="Landau fraction")

ax2.axhline(50, color="grey", linestyle=":", alpha=0.5, label="50% line")

ax2.set_xlabel("Z index (voxel depth)", fontsize=13)
ax2.set_ylabel("Contribution (%)", fontsize=13)
ax2.set_ylim(0, 100)
ax2.xaxis.set_major_locator(ticker.MultipleLocator(2))
ax2.xaxis.set_minor_locator(ticker.MultipleLocator(1))
ax2.yaxis.set_major_locator(ticker.MultipleLocator(20))
ax2.yaxis.set_minor_locator(ticker.MultipleLocator(10))
ax2.grid(True, which="major", linestyle="--", alpha=0.4)
ax2.grid(True, which="minor", linestyle=":", alpha=0.2)
ax2.legend(fontsize=11, loc="best")
ax2.set_title("Fractional Contribution to Prompt Peak (Gauss vs Landau)", fontsize=14)

# ── Print summary ─────────────────────────────────────────────────────────────
print("\n=== Component Contribution Summary ===")
print(f"Average Gaussian fraction: {df_good['gauss_fraction'].mean()*100:.1f}%")
print(f"Average Landau fraction:   {df_good['landau_fraction'].mean()*100:.1f}%")

print("\nGaussian-dominated voxels (>50%):")
gauss_dom = df_good[df_good["gauss_fraction"] > 0.5]
print(f"  Count: {len(gauss_dom)} / {len(df_good)}")
if not gauss_dom.empty:
    print(f"  Z range: {gauss_dom['z_index'].min()} - {gauss_dom['z_index'].max()}")

print("\nLandau-dominated voxels (>50%):")
landau_dom = df_good[df_good["landau_fraction"] > 0.5]
print(f"  Count: {len(landau_dom)} / {len(df_good)}")
if not landau_dom.empty:
    print(f"  Z range: {landau_dom['z_index'].min()} - {landau_dom['z_index'].max()}")

# ── Save ──────────────────────────────────────────────────────────────────────
outdir = os.path.dirname(csv_path)
outpath = os.path.join(outdir, "component_integrals_vs_z.png")
plt.tight_layout()
plt.savefig(outpath, dpi=150)
print(f"\nSaved: {outpath}")
plt.show()
