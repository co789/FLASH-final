// ROOT macro to fit Gauss+Landau+Expo to all on-axis voxels (z=0..28, x=14, y=14)
// Voxel IDs: 12180 to 12208 (29 voxels along beam axis)
//
// Usage:
//   root -l -b -q 'on-beam/gaussLandauExp/fitBeamlineVoxels_77.C("build/77MeV_gamma/10M_77MeV_gamma.root")'

#include <TFile.h>
#include <TH2.h>
#include <TH1.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TString.h>
#include <TSystem.h>
#include <iostream>
#include <fstream>
#include <cmath>

void fitBeamlineVoxels_77(const char* filename = "build/out.root")
{
  gErrorIgnoreLevel = kWarning;

  // ── Open file ────────────────────────────────────────────────────────────────
  TFile* f = TFile::Open(filename);
  if (!f || f->IsZombie()) { std::cerr << "Cannot open: " << filename << "\n"; return; }

  TH2* h2 = (TH2*)f->Get("hVoxelID_vs_Time");
  if (!h2) { std::cerr << "hVoxelID_vs_Time not found.\n"; f->Close(); return; }

  // ── Output CSV ───────────────────────────────────────────────────────────────
  TString outdir = "on-beam/gaussLandauExp/";
  gSystem->mkdir(outdir, kTRUE);
  TString csvPath = outdir + "beamline_fit_results_77.csv";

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

  constexpr Double_t FIXED_SIGMA  = 0.011306;  // ns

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

    // ── Robust exponential seed for c1 ───────────────────────────────────────
    // Tail sampling restricted to [fit_min+0.3, 4.7] ns to avoid the
    // spurious second peak near 4.8 ns corrupting the slope estimate.
    Double_t c1_seed = -2.0, c0_seed = 1.0;
    {
      double tail_start = fit_min + 0.3;
      double tail_end   = std::min(fit_max, 4.70);  // stay clear of second peak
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
    }

    // ── Expo parameters: fixed to known good values from anchor at 4.20 ns ────
    Double_t e_c0 = 10.28, e_c1 = -2.42;

    printf("  Peak: bin=%d  t=%.5f ns  max=%.4g\n", imin, pk, hmax);
    printf("  Fit range: [%.5f, %.5f] ns\n", fit_min, fit_max);
    printf("  Total energy (area): %.4g MeV\n", total_energy);

    // ── Build Gauss+Landau combo fit (no expo) ───────────────────────────────
    TF1* fo1 = new TF1(TString::Format("fo1_%d", voxelID),
                       "gaus(0)+landau(3)",
                       fit_min, fit_max);

    fo1->FixParameter(1, pk);
    fo1->FixParameter(2, FIXED_SIGMA);
    fo1->SetParameter(0, hmax);
    fo1->SetParLimits(0, 0.0, hmax * 10.0);

    fo1->FixParameter(4, pk + 3.0 * FIXED_SIGMA);
    fo1->SetParameter(3, hmax / 100.0);
    fo1->SetParLimits(3, 0.0, hmax * 10.0);
    fo1->SetParameter(5, FIXED_SIGMA * 2.0);
    fo1->SetParLimits(5, 1e-5, 0.05);

    // ── Fit ranges: clamp to 4.8 ns so expo is anchored by clean data only ───
    constexpr Double_t EXCL_LO = 4.8;

    bool use_split = (fit_max > EXCL_LO && fit_min < EXCL_LO);

    auto doFit = [&](const char* opts) -> TFitResultPtr {
      Double_t eff_max = use_split ? EXCL_LO : fit_max;
      fo1->SetRange(fit_min, eff_max);
      return h->Fit(fo1, opts, "", fit_min, eff_max);
    };

    // ── Three-pass LL fit (Gauss+Landau) ─────────────────────────────────────
    h->GetXaxis()->SetRange(imin, imax);

    if (use_split)
      printf("  Clamping fit to [%.5f, %.2f] ns\n", fit_min, EXCL_LO);

    printf("  Pass 1: LL fit\n");
    TFitResultPtr r1 = doFit("LLRSQ");
    printf("    status: %d  EDM: %.2e\n", r1->Status(), r1->Edm());

    printf("  Pass 2: LL fit\n");
    TFitResultPtr r2 = doFit("LLRSQ");
    printf("    status: %d  EDM: %.2e\n", r2->Status(), r2->Edm());

    printf("  Pass 3: LL fit with IMPROVE\n");
    TFitResultPtr r = doFit("LLRSIQ");

    // ── Fallback: if EDM exploded, retry ─────────────────────────────────────
    if (r->Edm() > 1e-3) {
      printf("  EDM too large, retrying\n");
      doFit("LLRSQ");
      doFit("LLRSQ");
      r = doFit("LLRSIQ");
      printf("  Fallback status: %d  EDM: %.2e\n", r->Status(), r->Edm());
    }

    h->GetXaxis()->SetRange(0, 0);

    // ── Separate expo fit over [fit_min, EXCL_LO] ────────────────────────────
    {
      Double_t eff_max = use_split ? EXCL_LO : fit_max;
      TF1* fExpoOnly = new TF1(TString::Format("fExpo_%d", voxelID),
                               "expo", fit_min, eff_max);
      fExpoOnly->FixParameter(0, e_c0);
      fExpoOnly->FixParameter(1, e_c1);
      h->Fit(fExpoOnly, "RSQN", "", fit_min, eff_max);
      printf("  Expo (fixed): c0=%.4g  c1=%.4g\n", e_c0, e_c1);
      delete fExpoOnly;
    }

    // ── Debug PNG for voxel 12194 ─────────────────────────────────────────────
    if (voxelID == 12194) {
      TCanvas* cdbg = new TCanvas("cdbg_12194", "Debug: Voxel 12194", 1200, 600);
      cdbg->SetLogy();
      h->GetXaxis()->SetRangeUser(fit_min, fit_max);
      h->SetLineColor(kBlack);
      h->Draw("HIST");
      fo1->SetLineColor(kRed);
      fo1->SetLineWidth(2);
      fo1->Draw("SAME");

      // Draw individual components
      TF1* fGauss = new TF1("fGauss_dbg", "gaus",   fit_min, fit_max);
      TF1* fLand  = new TF1("fLand_dbg",  "landau", fit_min, fit_max);
      TF1* fExpo  = new TF1("fExpo_dbg",  "expo",   fit_min, EXCL_LO);

      fGauss->SetParameters(fo1->GetParameter(0), fo1->GetParameter(1), fo1->GetParameter(2));
      fLand ->SetParameters(fo1->GetParameter(3), fo1->GetParameter(4), fo1->GetParameter(5));
      fExpo ->SetParameters(e_c0, e_c1);

      fGauss->SetLineColor(kBlue);     fGauss->SetLineStyle(2); fGauss->Draw("SAME");
      fLand ->SetLineColor(kGreen+2);  fLand ->SetLineStyle(2); fLand ->Draw("SAME");
      fExpo ->SetLineColor(kOrange+1); fExpo ->SetLineStyle(2); fExpo ->Draw("SAME");

      // Legend on the right
      TLegend* leg = new TLegend(0.65, 0.65, 0.88, 0.88);
      leg->SetBorderSize(0);
      leg->AddEntry(h,      "Data",              "l");
      leg->AddEntry(fo1,    "Gauss+Landau fit",  "l");
      leg->AddEntry(fGauss, "Gauss",             "l");
      leg->AddEntry(fLand,  "Landau",            "l");
      leg->AddEntry(fExpo,  "Expo (standalone)", "l");
      leg->Draw();

      cdbg->SaveAs((outdir + "debug_voxel_12194.png").Data());
      printf("  Debug PNG saved: %sdebug_voxel_12194.png\n\n", outdir.Data());

      delete fGauss; delete fLand; delete fExpo; delete leg; delete cdbg;
      h->GetXaxis()->SetRange(0, 0);
    }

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
      Double_t ratio    = (g_norm > 0) ? l_norm / g_norm : -1.0;
      Double_t chi2ndf  = fo1->GetChisquare() / std::max(1, (int)fo1->GetNDF());
      Double_t neg2logL = r->MinFcnValue();

      printf("  Gauss:   norm=%.4g  mean=%.5f  sigma=%.5f  FWHM=%.5f\n",
             g_norm, g_mean, g_sigma, g_fwhm);
      printf("  Landau:  norm=%.4g  MPV=%.5f  width=%.5f\n",
             l_norm, l_mpv, l_width);
      printf("  Expo (standalone): c0=%.4g  c1=%.4g\n", e_c0, e_c1);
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