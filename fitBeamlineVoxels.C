// ROOT macro to fit Gauss+Landau+Expo to all on-axis voxels (z=0..28, x=14, y=14)
// Voxel IDs: 12180 to 12208 (29 voxels along beam axis)
//
// Usage:
//   root -l -b -q 'on-beam_electron/gaussLandauExp/fitBeamlineVoxels.C("build/77MeV_electron/18_batch_1_77MeV_electron.root")'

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

void fitBeamlineVoxels(const char* filename = "build/out.root")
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
  TString csvPath = outdir + "beamline_fit_results.csv";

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

  constexpr int      TAIL_BINS = 700;
  constexpr Double_t SKIP_LO   = 4.80;  // ns — fit clamped here; second peak starts
  constexpr Double_t SKIP_HI   = 4.90;  // ns — end of second peak (for bin masking)

  printf("Fitting %d beamline voxels (%d to %d)...\n\n", N_VOXELS, VOXEL_START, VOXEL_END);

  int n_success = 0, n_failed = 0;

  for (int voxelID = VOXEL_START; voxelID <= VOXEL_END; ++voxelID) {
    int z_index = voxelID - VOXEL_START;  // 0..28

    printf("─── Voxel %d  (z=%d) ───────────────────────────────────\n",
           voxelID, z_index);

    // ── Project 1D histogram ──────────────────────────────────────────────────
    int ybin = h2->GetYaxis()->FindBin(voxelID);
    TH1D* h = (TH1D*)h2->ProjectionX(
      TString::Format("hpx_%d", voxelID),
      ybin, ybin, "");

    if (!h || h->GetEntries() == 0) {
      printf("  No data, skipping.\n\n");
      csv << voxelID << "," << z_index
          << ",no_data,,,,,,,,,,,,,,\n";
      ++n_failed;
      continue;
    }

    // ── Total energy (from original histogram, before any masking) ────────────
    Double_t total_energy = h->Integral();

    // ── Clone histogram and zero the second-peak region for fitting ───────────
    TH1D* hfit = (TH1D*)h->Clone(TString::Format("hfit_%d", voxelID));
    hfit->SetDirectory(0);
    {
      int bin_lo = hfit->GetXaxis()->FindBin(SKIP_LO);
      int bin_hi = hfit->GetXaxis()->FindBin(SKIP_HI);
      for (int ib = bin_lo; ib <= bin_hi; ++ib) {
        hfit->SetBinContent(ib, 0);
        hfit->SetBinError(ib, 0);
      }
      printf("  Masked bins %d-%d  (%.3f-%.3f ns) for second peak\n",
             bin_lo, bin_hi, SKIP_LO, SKIP_HI);
    }

    // ── Fit window — clamped to SKIP_LO so expo is anchored by clean data ─────
    Int_t    imin    = h->GetMaximumBin();
    Int_t    imax    = std::min(h->GetNbinsX(), imin + TAIL_BINS);
    Double_t pk      = h->GetBinCenter(imin);
    Double_t hmax    = h->GetMaximum();
    Double_t fit_min = h->GetXaxis()->GetBinLowEdge(imin);
    Double_t fit_max = h->GetXaxis()->GetBinUpEdge(imax);
    if (fit_max > SKIP_LO) fit_max = SKIP_LO;

    // ── Pre-fit expo to tail to get accurate c0/c1 seed ──────────────────────
    Double_t c1_seed = -6.0, c0_seed = 1.0;
    {
      double expo_start = fit_min + 0.3;
      double expo_end   = SKIP_LO - 0.10;  // pulled back to 4.70 for safety
      if (expo_end > expo_start + 0.05) {
        TF1* fExpoSeed = new TF1(TString::Format("fExpoSeed_%d", voxelID),
                                 "expo", expo_start, expo_end);
        fExpoSeed->SetParameter(0, 5.0);
        fExpoSeed->SetParameter(1, -4.0);
        TFitResultPtr rSeed = hfit->Fit(fExpoSeed, "RSQN", "", expo_start, expo_end);
        if (rSeed->Edm() < 1.0) {
          c0_seed = fExpoSeed->GetParameter(0);
          c1_seed = fExpoSeed->GetParameter(1);
          
          printf("  Expo pre-fit: c0=%.3g  c1=%.3g  EDM=%.2e\n",
                 c0_seed, c1_seed, rSeed->Edm());
        } else {
          printf("  Expo pre-fit failed (EDM=%.2e), using default seed c1=-4\n",
                 rSeed->Edm());
        }
        delete fExpoSeed;
      }
      c1_seed = std::max(-20.0, std::min(-0.5, c1_seed));
      c0_seed = std::max(-50.0, std::min(50.0, c0_seed));
    }

    // ── Anchor c0 so that exp(c0 + c1*4.7) matches the data value at 4.7 ns,
    // then fix BOTH c0 and c1 so the minimiser cannot collapse the expo.
    {
      double anchor_t = 4.7;
      double anchor_v = hfit->GetBinContent(hfit->FindBin(anchor_t));
      if (anchor_v > 0)
        c0_seed = std::log(anchor_v) - c1_seed * anchor_t;
      c0_seed = std::max(-50.0, std::min(50.0, c0_seed));
      printf("  Expo anchor at %.2f ns: data=%.4g  -> c0_fixed=%.4g  c1_fixed=%.4g\n",
             anchor_t, anchor_v, c0_seed, c1_seed);
    }

    printf("  Peak: bin=%d  t=%.5f ns  max=%.4g\n", imin, pk, hmax);
    printf("  Fit range: [%.5f, %.5f] ns\n", fit_min, fit_max);
    printf("  Total energy (area): %.4g MeV\n", total_energy);

    // ── Build Gauss+Landau combo fit (expo is separate) ───────────────────────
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

    // ── Three-pass fit: chi2 x2 to seed, then LL for final result ────────────
    hfit->GetXaxis()->SetRange(imin, imax);

    printf("  Pass 1: chi2 fit (Gauss+Landau)\n");
    TFitResultPtr r1 = hfit->Fit(fo1, "RSQN", "", fit_min, fit_max);
    printf("    status: %d  EDM: %.2e\n", r1->Status(), r1->Edm());
    printf("  Pass 2: chi2 fit (Gauss+Landau)\n");
    TFitResultPtr r2 = hfit->Fit(fo1, "RSQN", "", fit_min, fit_max);
    printf("    status: %d  EDM: %.2e\n", r2->Status(), r2->Edm());
    printf("  Pass 3: LL fit with IMPROVE (Gauss+Landau)\n");
    TFitResultPtr r = hfit->Fit(fo1, "LLRSIQ", "", fit_min, fit_max);

    // ── Fallback ──────────────────────────────────────────────────────────────
    if (r->Edm() > 1e-3) {
      printf("  EDM too large, retrying\n");
      hfit->Fit(fo1, "RSQN",  "", fit_min, fit_max);
      hfit->Fit(fo1, "RSQN",  "", fit_min, fit_max);
      r = hfit->Fit(fo1, "LLRSIQ", "", fit_min, fit_max);
      printf("  Fallback status: %d  EDM: %.2e\n", r->Status(), r->Edm());
    }

    hfit->GetXaxis()->SetRange(0, 0);

    // ── Separate expo: fixed c0 and c1 from anchor ───────────────────────────
    Double_t e_c0 = c0_seed, e_c1 = c1_seed;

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
      printf("  Expo (fixed): c0=%.4g  c1=%.4g\n", e_c0, e_c1);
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
    delete hfit;
    delete h;
  }

  csv.close();

  printf("════════════════════════════════════════════════════════\n");
  printf("Done: %d/%d fits succeeded.\n", n_success, N_VOXELS);
  printf("CSV saved: %s\n", csvPath.Data());

  // ── Debug plot for voxel 12194 ────────────────────────────────────────────────
  constexpr int targetVoxel = 12194;
  int targetZ = targetVoxel - VOXEL_START;
  printf("\n=== Debug plot for voxel %d (z=%d) ===\n", targetVoxel, targetZ);

  int ybin_t = h2->GetYaxis()->FindBin(targetVoxel);
  TH1D* h_target = (TH1D*)h2->ProjectionX(
    TString::Format("hpx_%d_debug", targetVoxel),
    ybin_t, ybin_t, "");

  if (!h_target || h_target->GetEntries() == 0) {
    printf("  No data for voxel %d.\n", targetVoxel);
  } else {
    Int_t    imin_t    = h_target->GetMaximumBin();
    Int_t    imax_t    = std::min(h_target->GetNbinsX(), imin_t + TAIL_BINS);
    Double_t pk_t      = h_target->GetBinCenter(imin_t);
    Double_t hmax_t    = h_target->GetMaximum();
    Double_t fit_min_t = h_target->GetXaxis()->GetBinLowEdge(imin_t);
    Double_t fit_max_t = h_target->GetXaxis()->GetBinUpEdge(imax_t);
    if (fit_max_t > SKIP_LO) fit_max_t = SKIP_LO;

    // ── Expo seed from two tail sample points ─────────────────────────────────
    Double_t c1_seed_t = -3.6, c0_seed_t = 1.0;
    {
      double tail_start = fit_min_t + 0.7 * (fit_max_t - fit_min_t);
      double tail_end   = fit_min_t + 0.95 * (fit_max_t - fit_min_t);
      double step       = (tail_end - tail_start) / 4.0;
      double ta = -1, tb = -1, va = -1, vb = -1;

      for (int s = 0; s <= 4; ++s) {
        double t = tail_start + s * step;
        double v = h_target->GetBinContent(h_target->FindBin(t));
        if (v > 0 && ta < 0)                    { ta = t; va = v; }
        if (v > 0 && ta > 0 && t > ta + 0.1)   { tb = t; vb = v; }
      }

      if (ta > 0 && tb > 0 && vb > 0) {
        c1_seed_t = std::log(vb / va) / (tb - ta);
        c0_seed_t = std::log(va) - c1_seed_t * ta;
        c1_seed_t = std::max(-20.0, std::min(-0.5, c1_seed_t));
        c0_seed_t = std::max(-50.0, std::min(50.0, c0_seed_t));
        printf("  Debug expo seed from tail points (ta=%.3f va=%.3g tb=%.3f vb=%.3g):"
               "  c0=%.3g  c1=%.3g\n", ta, va, tb, vb, c0_seed_t, c1_seed_t);
      } else {
        printf("  Debug expo seed: insufficient tail points, using defaults"
               "  c0=%.3g  c1=%.3g\n", c0_seed_t, c1_seed_t);
      }
    }

    // Anchor c0 at 4.7 ns and fix both expo parameters
    {
      double anchor_t = 4.7;
      double anchor_v = h_target->GetBinContent(h_target->FindBin(anchor_t));
      if (anchor_v > 0) {
        double c0_anchored = std::log(anchor_v) - c1_seed_t * anchor_t;
        c0_seed_t = std::max(-50.0, std::min(50.0, c0_anchored));
      }
      printf("  Debug expo anchor at %.2f ns: data=%.4g  -> c0_fixed=%.4g  c1_fixed=%.4g\n",
             4.7, h_target->GetBinContent(h_target->FindBin(4.7)), c0_seed_t, c1_seed_t);
    }

    // ── Gauss+Landau combo fit for debug ──────────────────────────────────────
    TF1* fo1_dbg = new TF1("fo1_12194_debug",
                           "gaus(0)+landau(3)",
                           fit_min_t, fit_max_t);

    fo1_dbg->FixParameter(1, pk_t);
    fo1_dbg->FixParameter(2, FIXED_SIGMA);
    fo1_dbg->SetParameter(0, hmax_t);
    fo1_dbg->SetParLimits(0, 0.0, hmax_t * 10.0);
    fo1_dbg->FixParameter(4, pk_t + 3.0 * FIXED_SIGMA);
    fo1_dbg->SetParameter(3, hmax_t / 100.0);
    fo1_dbg->SetParLimits(3, 0.0, hmax_t * 10.0);
    fo1_dbg->SetParameter(5, FIXED_SIGMA * 2.0);
    fo1_dbg->SetParLimits(5, 1e-5, 0.05);

    h_target->GetXaxis()->SetRange(imin_t, imax_t);
    h_target->Fit(fo1_dbg, "RSQN",  "", fit_min_t, fit_max_t);
    h_target->Fit(fo1_dbg, "RSQN",  "", fit_min_t, fit_max_t);
    TFitResultPtr r_dbg = h_target->Fit(fo1_dbg, "LLRSIQ", "", fit_min_t, fit_max_t);

    if (r_dbg->Edm() > 1e-3) {
      h_target->Fit(fo1_dbg, "RSQN",  "", fit_min_t, fit_max_t);
      h_target->Fit(fo1_dbg, "RSQN",  "", fit_min_t, fit_max_t);
      r_dbg = h_target->Fit(fo1_dbg, "LLRSIQ", "", fit_min_t, fit_max_t);
    }
    h_target->GetXaxis()->SetRange(0, 0);

    printf("  status=%d  EDM=%.2e\n", r_dbg->Status(), r_dbg->Edm());
    printf("  Gauss  norm=%.4g  mean=%.5f  sigma=%.5f\n",
           fo1_dbg->GetParameter(0), fo1_dbg->GetParameter(1), fo1_dbg->GetParameter(2));
    printf("  Landau norm=%.4g  MPV=%.5f   width=%.5f\n",
           fo1_dbg->GetParameter(3), fo1_dbg->GetParameter(4), fo1_dbg->GetParameter(5));
    printf("  Expo (fixed): c0=%.4g  c1=%.4g\n", c0_seed_t, c1_seed_t);
    printf("  chi2/ndf=%.3f\n",
           fo1_dbg->GetChisquare() / std::max(1, (int)fo1_dbg->GetNDF()));

    // ── Draw components individually ──────────────────────────────────────────
    TF1* fGauss = new TF1("fGauss_12194", "gaus",   fit_min_t, fit_max_t);
    TF1* fLand  = new TF1("fLand_12194",  "landau", fit_min_t, fit_max_t);
    TF1* fExpo  = new TF1("fExpo_12194",  "expo",   fit_min_t, 5.5);

    fGauss->SetParameters(fo1_dbg->GetParameter(0),
                          fo1_dbg->GetParameter(1),
                          fo1_dbg->GetParameter(2));
    fLand ->SetParameters(fo1_dbg->GetParameter(3),
                          fo1_dbg->GetParameter(4),
                          fo1_dbg->GetParameter(5));
    fExpo ->SetParameters(c0_seed_t, c1_seed_t);

    fGauss->SetLineColor(kBlue);     fGauss->SetLineStyle(2); fGauss->SetLineWidth(2);
    fLand ->SetLineColor(kGreen+2);  fLand ->SetLineStyle(2); fLand ->SetLineWidth(2);
    fExpo ->SetLineColor(kOrange+1); fExpo ->SetLineStyle(2); fExpo ->SetLineWidth(2);

    TCanvas* c12194 = new TCanvas("c12194", "Voxel 12194 Fit", 1200, 600);
    c12194->SetLogy();
    h_target->GetXaxis()->SetRangeUser(fit_min_t, 5.5);
    h_target->SetLineColor(kBlack); h_target->SetLineWidth(1); h_target->SetStats(0);
    h_target->Draw("HIST");

    fo1_dbg->SetLineColor(kRed); fo1_dbg->SetLineWidth(2); fo1_dbg->Draw("SAME");
    fGauss->Draw("SAME");
    fLand ->Draw("SAME");
    fExpo ->Draw("SAME");

    // Legend on the right
    TLegend* leg = new TLegend(0.65, 0.65, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->AddEntry(h_target, "Data",              "l");
    leg->AddEntry(fo1_dbg,  "Gauss+Landau fit",  "l");
    leg->AddEntry(fGauss,   "Gauss",             "l");
    leg->AddEntry(fLand,    "Landau",            "l");
    leg->AddEntry(fExpo,    "Expo (standalone)", "l");
    leg->Draw();

    TString outpng = outdir + "voxel_12194_fit.png";
    c12194->SaveAs(outpng);
    printf("  Saved: %s\n", outpng.Data());

    delete leg;
    delete fGauss; delete fLand; delete fExpo;
    delete c12194;
    delete fo1_dbg;
    delete h_target;
  }

  f->Close();
}