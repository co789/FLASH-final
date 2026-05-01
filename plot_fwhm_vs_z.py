#!/usr/bin/env python3
"""Plot Gaussian FWHM vs Z with Edep overlay from beamline fit summary CSV."""

import pandas as pd
import matplotlib.pyplot as plt
import sys
import os

csv_file = sys.argv[1] if len(sys.argv) > 1 else "on-beam_proton/beamline_fit_summary.csv"

df = pd.read_csv(csv_file)

# Keep only voxels where the Gaussian fit succeeded and z <= 16
good = df[(df["gaus_status"] >= 0) & (df["z_cm"] <= 16)].copy()

fig, ax1 = plt.subplots(figsize=(10, 5))
# Add gold region (e.g., z=14 to z=15)
gold_patch = ax1.axvspan(14, 15, color='gold', alpha=0.3, label="Gold region")

# Left axis: FWHM (now firebrick)
color1 = "firebrick"
ax1.plot(good["z_cm"], good["gaus_fwhm"], "o-", color=color1, markersize=5, label="FWHM")
ax1.set_xlabel("Z position (cm)", fontsize=13)
ax1.set_ylabel("Gaussian FWHM (ns)", fontsize=13, color=color1)
ax1.tick_params(axis="y", labelcolor=color1)
ax1.set_xlim(-0.5, 16.5)
ax1.grid(True, alpha=0.3)

# Right axis: Edep (now royalblue)
ax2 = ax1.twinx()
color2 = "royalblue"
ax2.plot(good["z_cm"], good["edep_total"], "s--", color=color2, markersize=4, label="Energy Deposition")
ax2.set_ylabel("Energy Deposition (MeV)", fontsize=13, color=color2)
ax2.tick_params(axis="y", labelcolor=color2)
# Combined legend
lines1, labels1 = ax1.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
# Add gold region to legend if not present
if "Gold region" not in labels1:
	lines1 = [gold_patch] + lines1
	labels1 = ["Gold region"] + labels1
ax1.legend(lines1 + lines2, labels1 + labels2, loc="upper left", fontsize=11)

outname = os.path.join(os.path.dirname(csv_file), "fwhm_vs_z.png")
fig.tight_layout()
fig.savefig(outname, dpi=150)
print(f"Saved: {outname}")
plt.close()
