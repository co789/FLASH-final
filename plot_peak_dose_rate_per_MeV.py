"""
plot_peak_dose_rate_per_MeV.py
==============================
Same as plot_peak_dose_rate.py but normalises the peak dose rate
by the beam energy (MeV), giving units of MeV / ns / MeV_beam = ns^{-1}.

Beam energies:
  77 MeV  Electron
  77 MeV  Photon
  145 MeV Proton
  278 MeV/u Carbon  → 278 * 12 = 3336 MeV total kinetic energy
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

# Beam energies in MeV (carbon: 278 MeV/u * 12 nucleons)
BEAM_ENERGY = {
    ELECTRON_LABEL: 77.0,
    PHOTON_LABEL:   77.0,
    PROTON_LABEL:   145.0,
    CARBON_LABEL:   278.0 * 12,   # = 3336 MeV
}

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
# RATE CALCULATIONS
# ─────────────────────────────────────────────────────────────────────────────
def rate(peak, width):
    """MeV / ns. Returns -1 if width is zero."""
    if width <= 0:
        return -1.0
    return float(peak) / float(width)

def rate_ep(row):
    """
    Electrons / photons.
    Method A: peak_A / width_nom
    Method B: peak_B / width_alt (whichever of Nm1/Np1 differs from width_nom)
    Central = midpoint; Error = half spread.
    """
    peak_a = float(row["peak_A"])
    peak_b = float(row["peak_B"])
    w_nom  = float(row["width_nom"])
    w_alt  = float(row["width_Nm1"]) if float(row["width_Nm1"]) != w_nom \
             else float(row["width_Np1"])

    rate_a = rate(peak_a, w_nom)
    rate_b = rate(peak_b, w_alt)

    central = 0.5 * (rate_a + rate_b)
    half    = 0.5 * abs(rate_a - rate_b)
    return central, half, half

def rate_gauss(row):
    """
    Proton / carbon.
    Central = peak_A / width_nom
    Lower   = |central - peak_Nm1/width_Nm1|
    Upper   = |peak_Np1/width_Np1 - central|
    """
    peak_nom = float(row["peak_A"])
    w_nom    = float(row["width_nom"])
    peak_nm1 = float(row["peak_Nm1"])
    w_nm1    = float(row["width_Nm1"])
    peak_np1 = float(row["peak_Np1"])
    w_np1    = float(row["width_Np1"])

    r_nom = rate(peak_nom, w_nom)
    r_nm1 = rate(peak_nm1, w_nm1)
    r_np1 = rate(peak_np1, w_np1)

    err_lo = abs(r_nom - r_nm1)
    err_hi = abs(r_np1 - r_nom)
    return r_nom, err_lo, err_hi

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

    plot_data = []
    for label in targets:
        if label not in rows:
            continue
        row = rows[label]

        if label in (ELECTRON_LABEL, PHOTON_LABEL):
            central, err_lo, err_hi = rate_ep(row)
            unc_type = "½|Rate_A − Rate_B|"
        else:
            central, err_lo, err_hi = rate_gauss(row)
            unc_type = "±½σ window"

        # ── Normalise by beam energy ──────────────────────────────────────────
        E_beam = BEAM_ENERGY[label]
        central /= E_beam
        err_lo  /= E_beam
        err_hi  /= E_beam

        plot_data.append({
            "label":    label,
            "central":  central,
            "err_lo":   err_lo,
            "err_hi":   err_hi,
            "unc_type": unc_type,
            "E_beam":   E_beam,
        })
        print(f"  {LABELS_DISPLAY[label]:25s}  "
              f"E_beam = {E_beam:6.0f} MeV  "
              f"Rate/E = {central:.3e} ns⁻¹"
              f"  +{err_hi:.3e} / -{err_lo:.3e}  [{unc_type}]")

    if not plot_data:
        print("No data to plot.")
        return

    # ── Figure ────────────────────────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(7, 5))
    x_positions = np.arange(len(plot_data))

    heights = [d["central"] for d in plot_data]
    yerr = np.array([
        [d["err_lo"] for d in plot_data],
        [d["err_hi"] for d in plot_data],
    ])

    ax.bar(
        x_positions,
        heights,
        color=[COLOURS[d["label"]] for d in plot_data],
        edgecolor="black",
        width=0.6,
        zorder=3,
    )
    ax.errorbar(
        x_positions,
        heights,
        yerr=yerr,
        fmt="none",
        ecolor="black",
        elinewidth=2,
        capsize=6,
        capthick=2,
        zorder=4,
    )

    ax.set_xticks(x_positions)
    ax.set_xticklabels(
        [LABELS_DISPLAY[d["label"]] for d in plot_data],
        fontsize=11,
    )
    ax.set_ylabel("Peak dose rate / beam energy (ns$^{-1}$)", fontsize=12)
    ax.yaxis.set_minor_locator(ticker.AutoMinorLocator())
    ax.grid(axis="y", which="major", linestyle="--", alpha=0.4, zorder=0)
    ax.grid(axis="y", which="minor", linestyle=":",  alpha=0.2, zorder=0)
    ax.set_xlim(-0.5, len(plot_data) - 0.5)
    ax.set_yscale("log")

    fig.tight_layout()

    out_png = "peak_tail_output/voxel12194_peak_dose_rate_per_MeV.png"
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    print(f"\nSaved: {out_png}")
    plt.show()

if __name__ == "__main__":
    main()