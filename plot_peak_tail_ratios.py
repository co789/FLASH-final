"""
plot_peak_tail_ratios.py
========================
Plots peak-to-tail ratios for:
  - 77 MeV Electron
  - 77 MeV Photon
  - 145 MeV Proton
  - 278 MeVu Carbon

Electrons / Photons:
    Central value = midpoint of Method A and Method B P/T ratios.
    Error bar     = half the spread between Method A and Method B.

Protons / Carbon:
    Central value = P/T at the nominal Gaussian window (PT_A column).
    Error bar     = spread from recomputing at (N-1)*sigma and (N+1)*sigma windows.
                    Lower error = |PT_central - PT_Nm1|
                    Upper error = |PT_Np1     - PT_central|
    These columns (PT_Nm1, PT_Np1) are written by peakTailRatio_voxel12194.C.

Usage:
    python plot_peak_tail_ratios.py [path/to/voxel12194_peak_tail.csv]
"""

import sys
import csv
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np

# ─────────────────────────────────────────────────────────────────────────────
# CONFIG
# ─────────────────────────────────────────────────────────────────────────────
CSV_PATH = "peak_tail_output/voxel12194_peak_tail.csv"

ELECTRON_LABEL = "77MeV Electron"
PHOTON_LABEL   = "77MeV Photon"
PROTON_LABEL   = "145MeV Proton"
CARBON_LABEL   = "278MeVu Carbon"

COLOURS = {
    ELECTRON_LABEL: "#2166ac",
    PHOTON_LABEL:   "#d6604d",
    PROTON_LABEL:   "#4dac26",
    CARBON_LABEL:   "#7b2d8b",
}
MARKERS = {
    ELECTRON_LABEL: "o",
    PHOTON_LABEL:   "s",
    PROTON_LABEL:   "^",
    CARBON_LABEL:   "D",
}
LABELS_DISPLAY = {
    ELECTRON_LABEL: "77 MeV Electron",
    PHOTON_LABEL:   "77 MeV Photon",
    PROTON_LABEL:   "145 MeV Proton",
    CARBON_LABEL:   "278 MeV/u Carbon",
}

# ─────────────────────────────────────────────────────────────────────────────
# READ CSV
# ─────────────────────────────────────────────────────────────────────────────
def read_csv(path):
    rows = {}
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows[row["label"].strip()] = row
    return rows

# ─────────────────────────────────────────────────────────────────────────────
# CENTRAL VALUE AND ERROR BAR CALCULATIONS
# ─────────────────────────────────────────────────────────────────────────────
def pt_midpoint_and_err(row):
    """
    Electrons / photons.
    Central = midpoint of PT_A and PT_B.
    Errors  = half the spread (symmetric).
    """
    pt_a = float(row["PT_A"])
    pt_b = float(row["PT_B"])
    if pt_a < 0 or pt_b < 0:
        raise ValueError(f"Sentinel P/T in row: {row['label']}")
    central = 0.5 * (pt_a + pt_b)
    half    = 0.5 * abs(pt_a - pt_b)
    return central, half, half

def pt_gauss_window_err(row):
    """
    Proton / carbon.
    Central = PT_A (nominal Gaussian window).
    Lower error = |PT_central - PT_Nm1|  (narrower window)
    Upper error = |PT_Np1 - PT_central|  (wider window)
    Uses PT_Nm1 and PT_Np1 columns written by the C++ script.
    """
    pt_c   = float(row["PT_A"])
    pt_nm1 = float(row["PT_Nm1"])
    pt_np1 = float(row["PT_Np1"])
    if pt_c < 0:
        raise ValueError(f"Sentinel P/T in row: {row['label']}")
    err_lo = abs(pt_c   - pt_nm1)
    err_hi = abs(pt_np1 - pt_c)
    return pt_c, err_lo, err_hi

# ─────────────────────────────────────────────────────────────────────────────
# MAIN
# ─────────────────────────────────────────────────────────────────────────────
def main():
    path = sys.argv[1] if len(sys.argv) > 1 else CSV_PATH
    rows = read_csv(path)

    targets = [ELECTRON_LABEL, PHOTON_LABEL, PROTON_LABEL, CARBON_LABEL]
    for t in targets:
        if t not in rows:
            print(f"WARNING: '{t}' not found in CSV. Skipping.")

    # Build plot data
    plot_data = []
    for label in targets:
        if label not in rows:
            continue
        row = rows[label]
        if label in (ELECTRON_LABEL, PHOTON_LABEL):
            central, err_lo, err_hi = pt_midpoint_and_err(row)
            unc_type = "½|PT_A − PT_B|"
        else:
            central, err_lo, err_hi = pt_gauss_window_err(row)
            unc_type = "±½σ window"
        plot_data.append({
            "label":    label,
            "central":  central,
            "err_lo":   err_lo,
            "err_hi":   err_hi,
            "unc_type": unc_type,
        })
        print(f"  {LABELS_DISPLAY[label]:25s}  P/T = {central:.3f}"
              f"  +{err_hi:.3f} / -{err_lo:.3f}  [{unc_type}]")

    if not plot_data:
        print("No data to plot.")
        return

    # ── Figure ────────────────────────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(7, 5))
    x_positions = np.arange(len(plot_data))

    # Bar chart with error bars
    heights = [d["central"] for d in plot_data]
    yerr = np.array([[d["err_lo"] for d in plot_data], [d["err_hi"] for d in plot_data]])
    bars = ax.bar(
        x_positions,
        heights,
        color=[COLOURS[d["label"]] for d in plot_data],
        edgecolor="black",
        width=0.6,
        zorder=3,
        label=[LABELS_DISPLAY[d["label"]] for d in plot_data],
    )
    ax.errorbar(
        x_positions,
        heights,
        yerr=yerr,
        fmt='none',
        ecolor='black',
        elinewidth=2,
        capsize=6,
        capthick=2,
        zorder=4,
    )

    # Dashed reference line at electron central value
    ax.axhline(plot_data[0]["central"], color=COLOURS[ELECTRON_LABEL],
               linewidth=0.8, linestyle="--", alpha=0.4, zorder=1)

    # Axes
    ax.set_xticks(x_positions)
    ax.set_xticklabels(
        [LABELS_DISPLAY[d["label"]] for d in plot_data],
        fontsize=11,
    )
    ax.set_ylabel("Peak / Tail ratio", fontsize=12)
    #ax.set_title(f"Voxel 12194 — Peak/Tail Ratios", fontsize=13, pad=10)
    ax.yaxis.set_minor_locator(ticker.AutoMinorLocator())
    ax.grid(axis="y", which="major", linestyle="--", alpha=0.4, zorder=0)
    ax.grid(axis="y", which="minor", linestyle=":",  alpha=0.2, zorder=0)
    ax.set_xlim(-0.5, len(plot_data) - 0.5)

    y_vals = [d["central"] for d in plot_data]
    y_errs = [max(d["err_lo"], d["err_hi"]) for d in plot_data]
    y_lo   = min(v - e for v, e in zip(y_vals, y_errs))
    y_hi   = max(v + e for v, e in zip(y_vals, y_errs))
    margin = (y_hi - y_lo) * 0.25
    ax.set_ylim(-1000, 80000)

    # Removed uncertainty type annotation below each point

    ax.legend(fontsize=10, framealpha=0.9, loc="best")
    fig.tight_layout()

    out_png = "peak_tail_output/voxel12194_peak_tail_plot.png"
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    print(f"\nSaved: {out_png}")
    plt.show()

if __name__ == "__main__":
    main()