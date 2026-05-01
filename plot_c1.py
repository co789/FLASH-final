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
fig, ax1 = plt.subplots(figsize=(10, 6))

color_c1     = "steelblue"
color_energy = "tomato"

# ── Left axis: c1 ────────────────────────────────────────────────────────────
ax1.plot(df_good["z_index"], df_good["expo_c1"],
         marker="o", markersize=6, linewidth=1.8,
         color=color_c1, label="Expo slope c1")

if not df_fail.empty:
    ax1.scatter(df_fail["z_index"],
                np.full(len(df_fail), df_good["expo_c1"].mean()),
                marker="x", color="grey", s=80, zorder=5,
                label="Fit failed")

ax1.set_xlabel("Z index (voxel depth)", fontsize=13)
ax1.set_ylabel("Exponential slope c1 (ns$^{-1}$)", fontsize=13, color=color_c1)
ax1.tick_params(axis="y", labelcolor=color_c1)
ax1.yaxis.set_minor_locator(ticker.AutoMinorLocator())

# ── Right axis: total energy from histogram area ──────────────────────────────
ax2 = ax1.twinx()
ax2.plot(df_good["z_index"], df_good["total_energy_mev"],
         marker="s", markersize=6, linewidth=1.8,
         linestyle="--", color=color_energy, label="Total energy (MeV)")

ax2.set_ylabel("Total deposited energy (MeV)", fontsize=13, color=color_energy)
ax2.tick_params(axis="y", labelcolor=color_energy)
ax2.yaxis.set_minor_locator(ticker.AutoMinorLocator())

# ── Shared x axis formatting ──────────────────────────────────────────────────
ax1.xaxis.set_major_locator(ticker.MultipleLocator(2))
ax1.xaxis.set_minor_locator(ticker.MultipleLocator(1))
ax1.grid(True, which="major", linestyle="--", alpha=0.4)
ax1.grid(True, which="minor", linestyle=":", alpha=0.2)

# ── Combined legend ───────────────────────────────────────────────────────────
lines1, labels1 = ax1.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax1.legend(lines1 + lines2, labels1 + labels2, fontsize=11, loc="upper right")

plt.title("Exponential Slope c1 and Total Energy vs Depth along Beam Axis", fontsize=13)

# ── Print summary ─────────────────────────────────────────────────────────────
print("\nExpo c1 summary:")
print(f"  Min:    {df_good['expo_c1'].min():.4f}  (z={df_good.loc[df_good['expo_c1'].idxmin(), 'z_index']})")
print(f"  Max:    {df_good['expo_c1'].max():.4f}  (z={df_good.loc[df_good['expo_c1'].idxmax(), 'z_index']})")
print(f"  Mean:   {df_good['expo_c1'].mean():.4f}")

print("\nTotal energy summary:")
print(f"  Min:    {df_good['total_energy_mev'].min():.4g} MeV  (z={df_good.loc[df_good['total_energy_mev'].idxmin(), 'z_index']})")
print(f"  Max:    {df_good['total_energy_mev'].max():.4g} MeV  (z={df_good.loc[df_good['total_energy_mev'].idxmax(), 'z_index']})")
print(f"  Mean:   {df_good['total_energy_mev'].mean():.4g} MeV")

# ── Save ──────────────────────────────────────────────────────────────────────
outdir = os.path.dirname(csv_path)
outpath = os.path.join(outdir, "expo_c1_and_energy_vs_z.png")
plt.tight_layout()
plt.savefig(outpath, dpi=150)
print(f"\nSaved: {outpath}")
plt.show()