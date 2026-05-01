// fitBeamlineVoxels_carbon.C
// ================================================================================
// Fits Gauss + Landau AND a standalone Gaussian to all on-axis voxels for
// carbon ion data. The exponential used for other particle types is dropped;
// carbon's sharp Bragg peak is well described by a single Gaussian + Landau.
//
// Output CSV is compatible with peakTailRatio_voxel12194.C, which reads
// carbon data with use_gauss_peak=true and only needs fields [17]-[21].
// Fields [11]-[12] are written as 0,0 (formerly expo_c0/c1, unused).
//
// CSV column layout:
//   [0]  voxel_id
//   [1]  z_index
//   [2]  fit_status        (integer status from Minuit, or "failed"/"no_data")
//   [3]  edm               (< 1e-3 = good)
//   [4]  gauss_norm
//   [5]  gauss_mean_ns
//   [6]  gauss_sigma_ns
//   [7]  gauss_fwhm_ns
//   [8]  landau_norm
//   [9]  landau_mpv_ns
//   [10] landau_width_ns
//   [11] 0                 (unused — formerly expo_c0)
//   [12] 0                 (unused — formerly expo_c1)
//   [13] landau_gauss_ratio
//   [14] chi2_ndf
//   [15] neg2logL
//   [16] total_energy_mev
//   [17] sg_fit_status
//   [18] sg_edm
//   [19] sg_norm
//   [20] sg_mean_ns
//   [21] sg_sigma_ns
//
// Usage:
//   root -l -b -q 'fitBeamlineVoxels_carbon.C("build/278MeVu_carbon/batch_1_278MeVu_carbon.root")'
// ================================================================================

#include <TFile.h>
#include <TH2.h>
#include <TH1.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TString.h>
#include <TSystem.h>
#include <TMath.h>
#include <iostream>
#include <fstream>
#include <cmath>
#include <algorithm>

void fitBeamlineVoxels_carbon(const char* filename = "build/278MeVu_carbon/batch_1_278MeVu_carbon.root")
{
    gErrorIgnoreLevel = kWarning;
    gROOT->SetBatch(kTRUE);

    // ── Open file ─────────────────────────────────────────────────────────────
    TFile* f = TFile::Open(filename);
    if (!f || f->IsZombie()) { std::cerr << "Cannot open: " << filename << "\n"; return; }

    TH2* h2 = nullptr;
    f->GetObject("hVoxelID_vs_Time", h2);
    if (!h2) { std::cerr << "hVoxelID_vs_Time not found.\n"; f->Close(); return; }

    // ── Output CSV ────────────────────────────────────────────────────────────
    TString outdir = "on-beam_carbon/gaussLandauExp/";
    gSystem->mkdir(outdir, kTRUE);
    TString csvPath = outdir + "beamline_fit_summary_carbon.csv";

    std::ofstream csv(csvPath.Data());
    csv << "voxel_id,z_index,"
        << "fit_status,edm,"
        << "gauss_norm,gauss_mean_ns,gauss_sigma_ns,gauss_fwhm_ns,"
        << "landau_norm,landau_mpv_ns,landau_width_ns,"
        << "unused_c0,unused_c1,"
        << "landau_gauss_ratio,"
        << "chi2_ndf,neg2logL,"
        << "total_energy_mev,"
        << "sg_fit_status,sg_edm,"
        << "sg_norm,sg_mean_ns,sg_sigma_ns\n";

    // ── Beamline voxels: x=14, y=14, z=0..28 ─────────────────────────────────
    constexpr int    VOXEL_START  = 12180;
    constexpr int    VOXEL_END    = 12208;
    constexpr int    N_VOXELS     = VOXEL_END - VOXEL_START + 1;  // 29
    constexpr int    TAIL_BINS    = 700;

    // Fixed Gaussian sigma (timing resolution).
    constexpr Double_t FIXED_SIGMA = 0.011306;   // ns

    // ── Landau1 (prompt): tight, low, just right of the Gaussian peak ─────────
    constexpr Double_t L1_MPV_OFFSET  = 1.0;    // MPV seed = pk + N*FIXED_SIGMA
    constexpr Double_t L1_WIDTH_SEED  = FIXED_SIGMA;
    constexpr Double_t L1_WIDTH_MAX   = 0.05;   // ns — keep this Landau steep

    printf("Fitting %d beamline voxels (%d to %d) — carbon dual-Landau...\n\n",
           N_VOXELS, VOXEL_START, VOXEL_END);

    int n_success = 0, n_failed = 0;

    for (int voxelID = VOXEL_START; voxelID <= VOXEL_END; ++voxelID) {
        int z_index = voxelID - VOXEL_START;

        printf("─── Voxel %d  (z=%d) ────────────────────────────────────────\n",
               voxelID, z_index);

        // ── Project 1-D histogram ─────────────────────────────────────────────
        int ybin = h2->GetYaxis()->FindBin(voxelID);
        TH1D* h = (TH1D*)h2->ProjectionX(
            TString::Format("hpx_%d", voxelID), ybin, ybin, "e");

        if (!h || h->GetEntries() == 0) {
            printf("  No data, skipping.\n\n");
            csv << voxelID << "," << z_index
                << ",no_data,,,,,,,,,,,,,,,,,,,,\n";
            ++n_failed;
            continue;
        }

        Double_t total_energy = h->Integral();

        // ── Fit window: from peak bin to peak+TAIL_BINS ───────────────────────
        Int_t    imin    = h->GetMaximumBin();
        Int_t    imax    = std::min(h->GetNbinsX(), imin + TAIL_BINS);
        Double_t pk      = h->GetBinCenter(imin);
        Double_t hmax    = h->GetMaximum();
        Double_t fit_min = h->GetXaxis()->GetBinLowEdge(imin);
        Double_t fit_max = h->GetXaxis()->GetBinUpEdge(imax);

        printf("  Peak: bin=%d  t=%.5f ns  max=%.4g\n", imin, pk, hmax);
        printf("  Fit range: [%.5f, %.5f] ns\n", fit_min, fit_max);
        printf("  Total energy (area): %.4g MeV\n", total_energy);

        // ════════════════════════════════════════════════════════════════════
        // FIT 1: Gauss + Landau
        //
        // Parameter map:
        //   [0] G norm   [1] G mean (fixed)  [2] G sigma (floated)
        //   [3] L norm   [4] L MPV           [5] L width
        // ════════════════════════════════════════════════════════════════════
        TF1* fo1 = new TF1(TString::Format("fo1_%d", voxelID),
            "[0]*TMath::Gaus(x,[1],[2],1)"
            "+[3]*TMath::Landau(x,[4],[5],0)",
            fit_min, fit_max);

        // ── Gaussian ─────────────────────────────────────────────────────────
        // The peak bin (pk) is biased rightward by the Landau shoulder, so the
        // true Gaussian centre sits to the left. Float the mean in a window
        // around pk so it can find the real prompt-peak position.
        fo1->SetParameter(1, pk - 1.5 * FIXED_SIGMA);
        fo1->SetParLimits(1, pk - 5.0 * FIXED_SIGMA, pk);
        fo1->SetParameter(2, FIXED_SIGMA * 4.0);
        fo1->SetParLimits(2, FIXED_SIGMA * 3.0, FIXED_SIGMA * 10.0);
        fo1->SetParameter(0, hmax);
        fo1->SetParLimits(0, hmax * 0.5, 1e8);

        // ── Landau: prompt shoulder — low and steep ───────────────────────────
        Double_t l1_mpv_seed = pk + L1_MPV_OFFSET * FIXED_SIGMA;
        fo1->SetParameter(3, hmax / 200.0);
        fo1->SetParLimits(3, 0.0, hmax * 0.1);
        fo1->SetParameter(4, l1_mpv_seed);
        fo1->SetParLimits(4, pk - 5.0 * FIXED_SIGMA, pk + 10.0 * FIXED_SIGMA);
        fo1->SetParameter(5, L1_WIDTH_SEED);
        fo1->SetParLimits(5, 1e-5, L1_WIDTH_MAX);

        // ── Multi-pass LL fit with progressive fallbacks ─────────────────────
        h->GetXaxis()->SetRange(imin, imax);

        printf("  [GLL] Pass 1\n");
        TFitResultPtr r1 = h->Fit(fo1, "LLRSQ", "", fit_min, fit_max);
        printf("         status=%d  EDM=%.2e\n", r1->Status(), r1->Edm());

        printf("  [GLL] Pass 2\n");
        TFitResultPtr r2 = h->Fit(fo1, "LLRSQ", "", fit_min, fit_max);
        printf("         status=%d  EDM=%.2e\n", r2->Status(), r2->Edm());

        printf("  [GLL] Pass 3 (IMPROVE)\n");
        TFitResultPtr rGLL = h->Fit(fo1, "LLRSIQ", "", fit_min, fit_max);

        // ── Fallback: widen Landau width limit and re-seed if EDM exploded ─────
        if (rGLL->Edm() > 1e-3) {
            printf("  [FB] relaxing Landau width limit\n");
            fo1->SetParLimits(5, 1e-5, L1_WIDTH_MAX * 2.0);
            h->Fit(fo1, "LLRSQ",  "", fit_min, fit_max);
            h->Fit(fo1, "LLRSQ",  "", fit_min, fit_max);
            rGLL = h->Fit(fo1, "LLRSIQ", "", fit_min, fit_max);
            printf("         status=%d  EDM=%.2e\n", rGLL->Status(), rGLL->Edm());
        }

        h->GetXaxis()->SetRange(0, 0);

        bool gll_good = (rGLL->Edm() < 1e-3);
        printf("  [GL] Final: status=%d  EDM=%.2e\n"
               "        G: norm=%.4g  sigma=%.5f\n"
               "        L: norm=%.4g  MPV=%.5f  width=%.5f  %s\n",
               rGLL->Status(), rGLL->Edm(),
               fo1->GetParameter(0), fo1->GetParameter(2),
               fo1->GetParameter(3), fo1->GetParameter(4), fo1->GetParameter(5),
               gll_good ? "(accepted)" : "(FAILED)");

        // ════════════════════════════════════════════════════════════════════
        // FIT 2: Standalone Gaussian  (peak-only window, needed by reader)
        // ════════════════════════════════════════════════════════════════════
        Double_t sg_fit_min = pk - 5.0  * FIXED_SIGMA;
        Double_t sg_fit_max = pk + 10.0 * FIXED_SIGMA;
        sg_fit_min = std::max(sg_fit_min, h->GetXaxis()->GetXmin());
        sg_fit_max = std::min(sg_fit_max, h->GetXaxis()->GetXmax());

        TF1* fSG = new TF1(TString::Format("fSG_%d", voxelID),
                           "gaus", sg_fit_min, sg_fit_max);
        fSG->SetParameter(0, hmax);
        fSG->SetParameter(1, pk);
        fSG->SetParameter(2, FIXED_SIGMA);
        fSG->SetParLimits(0, 0.0,        hmax * 5.0);
        fSG->SetParLimits(1, sg_fit_min, sg_fit_max);
        fSG->SetParLimits(2, FIXED_SIGMA * 0.5, FIXED_SIGMA * 5.0);

        printf("  [SG]  Range: [%.5f, %.5f] ns\n", sg_fit_min, sg_fit_max);

        TFitResultPtr rSG1 = h->Fit(fSG, "LLRSQ", "", sg_fit_min, sg_fit_max);
        TFitResultPtr rSG  = h->Fit(fSG, "LLRSIQ","", sg_fit_min, sg_fit_max);

        bool sg_good = (rSG->Edm() < 1e-3);
        printf("  [SG]  status=%d  EDM=%.2e  mean=%.5f  sigma=%.5f  %s\n",
               rSG->Status(), rSG->Edm(),
               fSG->GetParameter(1), fSG->GetParameter(2),
               sg_good ? "(accepted)" : "(FAILED)");

        // ── Write CSV row ─────────────────────────────────────────────────────
        // Fields [11] and [12] are written as 0,0 (formerly expo_c0/c1).
        // Carbon uses use_gauss_peak=true so those fields are never read
        // for peak/tail — only the SG fields [17]-[21] matter.
        if (gll_good) {
            Double_t g_norm   = fo1->GetParameter(0);
            Double_t g_mean   = fo1->GetParameter(1);
            Double_t g_sigma  = fo1->GetParameter(2);
            Double_t g_fwhm   = 2.35482 * g_sigma;
            Double_t l_norm   = fo1->GetParameter(3);
            Double_t l_mpv    = fo1->GetParameter(4);
            Double_t l_width  = fo1->GetParameter(5);
            Double_t ratio    = (g_norm > 0) ? l_norm / g_norm : -1.0;
            Double_t chi2ndf  = fo1->GetChisquare() / std::max(1, (int)fo1->GetNDF());
            Double_t neg2logL = rGLL->MinFcnValue();

            csv << voxelID   << "," << z_index                             << ","
                << rGLL->Status() << "," << rGLL->Edm()                   << ","
                << g_norm    << "," << g_mean   << "," << g_sigma << "," << g_fwhm << ","
                << l_norm    << "," << l_mpv    << "," << l_width         << ","
                << "0,0"                                                   << ","
                << ratio     << "," << chi2ndf  << "," << neg2logL        << ","
                << total_energy                                            << ",";

            if (sg_good) {
                csv << rSG->Status()        << "," << rSG->Edm()          << ","
                    << fSG->GetParameter(0) << ","
                    << fSG->GetParameter(1) << ","
                    << fSG->GetParameter(2);
            } else {
                csv << "failed," << rSG->Edm() << ",-1,-1,-1";
            }
            csv << "\n";

            ++n_success;
        } else {
            csv << voxelID << "," << z_index
                << ",failed," << rGLL->Edm()
                << ",,,,,,,,,,,,,,,";
            if (sg_good) {
                csv << rSG->Status()        << "," << rSG->Edm()          << ","
                    << fSG->GetParameter(0) << ","
                    << fSG->GetParameter(1) << ","
                    << fSG->GetParameter(2);
            } else {
                csv << "failed," << rSG->Edm() << ",-1,-1,-1";
            }
            csv << ",-1\n";
            ++n_failed;
        }

        delete fo1;
        delete fSG;
        delete h;
    }

    csv.close();

    printf("\n════════════════════════════════════════════════════════\n");
    printf("Done: %d/%d fits succeeded.\n", n_success, N_VOXELS);
    printf("CSV saved: %s\n", csvPath.Data());

    f->Close();
}