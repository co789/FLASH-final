// ROOT macro to fit Gauss+Landau+Expo to all on-axis voxels (z=0..28, x=14, y=14)
// Voxel IDs: 12180 to 12208 (29 voxels along beam axis)
//
// Usage:
//   root -l -b -q 'fitBeamlineVoxels_10.C("file.root")'

#include <TFile.h>
#include <TH2.h>
#include <TH1.h>
#include <TF1.h>
#include <TString.h>
#include <TSystem.h>
#include <iostream>
#include <fstream>
#include <cmath>

void fitBeamlineVoxels_10(const char* filename = "build/out.root")
{
  gErrorIgnoreLevel = kWarning;

  // ── Open file ────────────────────────────────────────────────────────────────
  TFile* f = TFile::Open(filename);
  if (!f || f->IsZombie()) { std::cerr << "Cannot open: " << filename << "\n"; return; }

  TH2* h2 = (TH2*)f->Get("hVoxelID_vs_Time");
  if (!h2) { std::cerr << "hVoxelID_vs_Time not found.\n"; f->Close(); return; }

  // ── Output CSV ───────────────────────────────────────────────────────────────
  TString outdir = "on-beam_electron/gaussLandauExp/";
  gSystem->mkdir(outdir, kTRUE);
  TString csvPath = outdir + "beamline_fit_results_10.csv";

  std::ofstream csv(csvPath.Data());
  csv << "voxel_id,z_index,"
      << "fit_status,edm,"
      << "gauss_norm,gauss_mean_ns,gauss_sigma_ns,gauss_fwhm_ns,"
      << "landau_norm,landau_mpv_ns,landau_width_ns,"
      << "expo_c0,expo_c1,"
      << "landau_gauss_ratio,"
      << "chi2_ndf,neg2logL,"
      << "total_energy_mev\n";

  // ── Beamline voxels: x=14, y=14, z=0..28 ────────────────────────────────────
  constexpr int VOXEL_START = 12180;
  constexpr int VOXEL_END   = 12208;
  constexpr int N_VOXELS    = VOXEL_END - VOXEL_START + 1;  // 29

  constexpr Double_t FIXED_SIGMA = 0.011306;  // ns

  printf("Fitting %d beamline voxels (%d to %d)...\n\n", N_VOXELS, VOXEL_START, VOXEL_END);

  int n_success = 0, n_failed = 0;

  for (int voxelID = VOXEL_START; voxelID <= VOXEL_END; ++voxelID) {
    int z_index = voxelID - VOXEL_START;  // 0..28

    printf("─── Voxel %d  (z=%d) ───────────────────────────────────\n",
           voxelID, z_index);

    // ── Project 1D histogram ──────────────────────────────────────────────────
    TH1D* h = (TH1D*)h2->ProjectionX(
      TString::Format("hpx_%d", voxelID),
      voxelID + 1, voxelID + 1, "");

    if (!h || h->GetEntries() == 0) {
      printf("  No data, skipping.\n\n");
      csv << voxelID << "," << z_index
          << ",no_data,,,,,,,,,,,,,,\n";
      ++n_failed;
      continue;
    }

    // ── Total energy: sum of bin contents (each bin is already MeV) ────────────
    Double_t total_energy = h->Integral();

    // ── Fit window ────────────────────────────────────────────────────────────
    Int_t    imin    = h->GetMaximumBin();
    Int_t    imax    = std::min(h->GetNbinsX(), imin + 700);
    Double_t pk      = h->GetBinCenter(imin);
    Double_t hmax    = h->GetMaximum();
    Double_t fit_min = h->GetXaxis()->GetBinLowEdge(imin);
    Double_t fit_max = h->GetXaxis()->GetBinUpEdge(imax);

    // ── Robust exponential seed ───────────────────────────────────────────────
    Double_t c1_seed = -2.0, c0_seed = 1.0;
    {
      double tail_start = fit_min + 0.7 * (fit_max - fit_min);
      double tail_end   = fit_min + 0.95 * (fit_max - fit_min);
      double step       = (tail_end - tail_start) / 4.0;

      double ta = -1, tb = -1, va = -1, vb = -1;
      for (int s = 0; s <= 4; ++s) {
        double t = tail_start + s * step;
        double v = h->GetBinContent(h->FindBin(t));
        if (v > 0 && ta < 0) { ta = t; va = v; }
        if (v > 0 && ta > 0 && t > ta + 0.1) { tb = t; vb = v; }
      }
      if (ta > 0 && tb > 0 && va > 0 && vb > 0) {
        c1_seed = std::log(vb / va) / (tb - ta);
        c0_seed = std::log(va) - c1_seed * ta;
      } else {
        c1_seed = -1.0;
        c0_seed = std::log(hmax * 0.001) - c1_seed * fit_min;
      }
      c1_seed = std::max(-10.0, std::min(-0.1, c1_seed));
      c0_seed = std::max(-50.0, std::min(50.0,  c0_seed));
    }

    printf("  Peak: bin=%d  t=%.5f ns  max=%.4g\n", imin, pk, hmax);
    printf("  Fit range: [%.5f, %.5f] ns\n", fit_min, fit_max);
    printf("  Expo seed: c0=%.4g  c1=%.4g\n", c0_seed, c1_seed);
    printf("  Total energy (area): %.4g MeV\n", total_energy);

    // ── Build fit function ────────────────────────────────────────────────────
    TF1* fo1 = new TF1(TString::Format("fo1_%d", voxelID),
                       "gaus(0)+landau(3)+expo(6)",
                       fit_min, fit_max);

    fo1->FixParameter(1, pk);
    fo1->FixParameter(2, FIXED_SIGMA);
    fo1->SetParameter(0, hmax);
    fo1->SetParLimits(0, 0.0, hmax * 10.0);

    fo1->FixParameter(4, pk + 3.0 * FIXED_SIGMA);
    fo1->SetParameter(3, hmax / 100.0);
    fo1->SetParLimits(3, 0.0, hmax * 10.0);
    fo1->SetParameter(5, FIXED_SIGMA * 2.0);
    fo1->SetParLimits(5, 1e-5, 0.5);

    fo1->SetParameter(6, c0_seed);
    fo1->SetParLimits(6, -200.0, 200.0);
    fo1->SetParameter(7, c1_seed);
    fo1->SetParLimits(7, -20.0, -0.01);

    // ── Three-pass LL fit ─────────────────────────────────────────────────────
    h->GetXaxis()->SetRange(imin, imax);

    printf("  Pass 1: LL fit\n");
    TFitResultPtr r1 = h->Fit(fo1, "LLRSQ", "", fit_min, fit_max);
    printf("    status: %d  EDM: %.2e\n", r1->Status(), r1->Edm());

    printf("  Pass 2: LL fit\n");
    TFitResultPtr r2 = h->Fit(fo1, "LLRSQ", "", fit_min, fit_max);
    printf("    status: %d  EDM: %.2e\n", r2->Status(), r2->Edm());

    printf("  Pass 3: LL fit with IMPROVE\n");
    TFitResultPtr r = h->Fit(fo1, "LLRSIQ", "", fit_min, fit_max);

    // ── Fallback: tighter expo if EDM exploded ────────────────────────────────
    if (r->Edm() > 1e-3) {
      printf("  EDM too large, retrying with tighter expo constraints\n");
      fo1->SetParameter(6, -5.0);
      fo1->SetParLimits(6, -30.0, 30.0);
      fo1->SetParameter(7, -1.0);
      fo1->SetParLimits(7, -5.0, -0.01);

      h->Fit(fo1, "LLRSQ", "", fit_min, fit_max);
      h->Fit(fo1, "LLRSQ", "", fit_min, fit_max);
      r = h->Fit(fo1, "LLRSIQ", "", fit_min, fit_max);
      printf("  Fallback status: %d  EDM: %.2e\n", r->Status(), r->Edm());
    }

    h->GetXaxis()->SetRange(0, 0);

    Int_t    status = r->Status();
    Double_t edm    = r->Edm();
    bool     good   = (edm < 1e-3);

    printf("  Final status: %d  EDM: %.2e  %s\n\n",
           status, edm, good ? "(accepted)" : "(FAILED)");

    if (good) {
      Double_t g_norm   = fo1->GetParameter(0);
      Double_t g_mean   = fo1->GetParameter(1);
      Double_t g_sigma  = fo1->GetParameter(2);
      Double_t g_fwhm   = 2.35482 * g_sigma;
      Double_t l_norm   = fo1->GetParameter(3);
      Double_t l_mpv    = fo1->GetParameter(4);
      Double_t l_width  = fo1->GetParameter(5);
      Double_t e_c0     = fo1->GetParameter(6);
      Double_t e_c1     = fo1->GetParameter(7);
      Double_t ratio    = (g_norm > 0) ? l_norm / g_norm : -1.0;
      Double_t chi2ndf  = fo1->GetChisquare() / std::max(1, (int)fo1->GetNDF());
      Double_t neg2logL = r->MinFcnValue();

      printf("  Gauss:   norm=%.4g  mean=%.5f  sigma=%.5f  FWHM=%.5f\n",
             g_norm, g_mean, g_sigma, g_fwhm);
      printf("  Landau:  norm=%.4g  MPV=%.5f  width=%.5f\n",
             l_norm, l_mpv, l_width);
      printf("  Expo:    c0=%.4g  c1=%.4g\n", e_c0, e_c1);
      printf("  L/G ratio=%.4f  chi2/ndf=%.3f  -2logL=%.4f\n\n",
             ratio, chi2ndf, neg2logL);

      csv << voxelID << "," << z_index << ","
          << status << "," << edm << ","
          << g_norm << "," << g_mean << "," << g_sigma << "," << g_fwhm << ","
          << l_norm << "," << l_mpv << "," << l_width << ","
          << e_c0 << "," << e_c1 << ","
          << ratio << ","
          << chi2ndf << "," << neg2logL << ","
          << total_energy << "\n";

      ++n_success;
    } else {
      csv << voxelID << "," << z_index << ","
          << "failed," << edm
          << ",,,,,,,,,,,,,\n";
      ++n_failed;
    }

    delete fo1;
    delete h;
  }

  csv.close();

  printf("════════════════════════════════════════════════════════\n");
  printf("Done: %d/%d fits succeeded.\n", n_success, N_VOXELS);
  printf("CSV saved: %s\n", csvPath.Data());

  f->Close();
}