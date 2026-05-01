// ROOT macro to fit Gauss+Landau to all on-axis voxels (z=0..28, x=14, y=14)
// Voxel IDs: 12180 to 12208 (29 voxels along beam axis)
// Fit window: peak-5sigma to peak+0.4 ns
// Landau norm capped at 1e5
//
// Usage:
//   root -l -b -q 'fitBeamlineVoxels_p.C("file.root")'

#include <TFile.h>
#include <TH2.h>
#include <TH1.h>
#include <TF1.h>
#include <TString.h>
#include <TSystem.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TPaveText.h>
#include <TStyle.h>
#include <iostream>
#include <fstream>
#include <cmath>

void fitBeamlineVoxels_p(const char* filename = "build/out.root")
{
  gErrorIgnoreLevel = kWarning;

  // ── Style ─────────────────────────────────────────────────────────────────
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  gStyle->SetFrameLineWidth(1);
  gStyle->SetPadLeftMargin(0.12);
  gStyle->SetPadBottomMargin(0.12);
  gStyle->SetTitleOffset(1.3, "Y");

  // ── Open file ────────────────────────────────────────────────────────────────
  TFile* f = TFile::Open(filename);
  if (!f || f->IsZombie()) { std::cerr << "Cannot open: " << filename << "\n"; return; }

  TH2* h2 = (TH2*)f->Get("hVoxelID_vs_Time");
  if (!h2) { std::cerr << "hVoxelID_vs_Time not found.\n"; f->Close(); return; }

  // ── Output directories ───────────────────────────────────────────────────────
  TString outdir = "on-beam/gaussLandau/";
  TString pngdir = outdir + "plots/";
  gSystem->mkdir(outdir, kTRUE);
  gSystem->mkdir(pngdir, kTRUE);
  TString csvPath = outdir + "beamline_fit_results_p.csv";

  std::ofstream csv(csvPath.Data());
  csv << "voxel_id,z_index,"
      << "fit_status,edm,"
      << "gauss_norm,gauss_mean_ns,gauss_sigma_ns,gauss_fwhm_ns,"
      << "landau_norm,landau_mpv_ns,landau_width_ns,"
      << "landau_gauss_ratio,"
      << "chi2_ndf,neg2logL,"
      << "total_energy_mev\n";

  // ── Beamline voxels: x=14, y=14, z=0..28 ────────────────────────────────────
  constexpr int VOXEL_START = 12180;
  constexpr int VOXEL_END   = 12208;
  constexpr int N_VOXELS    = VOXEL_END - VOXEL_START + 1;  // 29

  constexpr Double_t FIXED_SIGMA   = 0.011306;  // ns
  constexpr Double_t FIT_WINDOW    = 0.4;        // ns after peak
  constexpr Double_t LEFT_NSIGMA   = 5.0;        // sigma left of peak for fit start
  constexpr Double_t LANDAU_MAXAMP = 1.0e5;      // hard cap on Landau norm

  printf("Fitting %d beamline voxels (%d to %d)...\n\n", N_VOXELS, VOXEL_START, VOXEL_END);

  TCanvas* c = new TCanvas("c_fit", "Voxel Fit", 1000, 600);

  int n_success = 0, n_failed = 0;

  for (int voxelID = VOXEL_START; voxelID <= VOXEL_END; ++voxelID) {
    int z_index = voxelID - VOXEL_START;  // 0..28

    printf("--- Voxel %d  (z=%d) ---\n", voxelID, z_index);

    // ── Project 1D histogram ──────────────────────────────────────────────────
    TH1D* h = (TH1D*)h2->ProjectionX(
      TString::Format("hpx_%d", voxelID),
      voxelID + 1, voxelID + 1, "");

    if (!h || h->GetEntries() == 0) {
      printf("  No data, skipping.\n\n");
      csv << voxelID << "," << z_index << ",no_data,,,,,,,,,,,\n";
      ++n_failed;
      continue;
    }

    // ── Total energy ──────────────────────────────────────────────────────────
    Double_t total_energy = h->Integral();

    // ── Fit window: peak-5sigma to peak+0.4 ns ───────────────────────────────
    Int_t    imin    = h->GetMaximumBin();
    Double_t pk      = h->GetBinCenter(imin);
    Double_t hmax    = h->GetMaximum();
    Double_t fit_min = std::max(h->GetXaxis()->GetXmin(),
                                pk - LEFT_NSIGMA * FIXED_SIGMA);
    Double_t fit_max = std::min(pk + FIT_WINDOW, h->GetXaxis()->GetXmax());

    printf("  Peak: bin=%d  t=%.5f ns  max=%.4g\n", imin, pk, hmax);
    printf("  Fit range: [%.5f, %.5f] ns\n", fit_min, fit_max);
    printf("  Total energy (area): %.4g MeV\n", total_energy);

    // ── Build fit function: gaus(0) + landau(3) ───────────────────────────────
    // [0] G norm    [1] G mean (fixed)   [2] G sigma (fixed)
    // [3] L norm    [4] L MPV            [5] L width
    TF1* fo1 = new TF1(TString::Format("fo1_%d", voxelID),
                       "gaus(0)+landau(3)",
                       fit_min, fit_max);

    // Gaussian: mean and sigma fixed
    fo1->FixParameter(1, pk);
    fo1->FixParameter(2, FIXED_SIGMA);
    fo1->SetParameter(0, hmax);
    fo1->SetParLimits(0, 0.0, hmax * 10.0);

    // Landau: MPV seeded a few sigma past peak, constrained right of peak
    // Norm hard-capped at 1e5 so it cannot blow up above the data
    Double_t l_mpv_seed   = pk + 5.0 * FIXED_SIGMA;
    Double_t l_width_seed = 10.0 * FIXED_SIGMA;
    fo1->SetParameter(3, std::min(hmax * 0.05, LANDAU_MAXAMP));
    fo1->SetParLimits(3, 0.0, LANDAU_MAXAMP);
    fo1->SetParameter(4, l_mpv_seed);
    fo1->SetParLimits(4, pk, fit_max);
    fo1->SetParameter(5, l_width_seed);
    fo1->SetParLimits(5, FIXED_SIGMA, 0.3);

    // ── Three-pass LL fit ─────────────────────────────────────────────────────
    printf("  Pass 1: LL fit\n");
    TFitResultPtr r1 = h->Fit(fo1, "LLRSQ", "", fit_min, fit_max);
    printf("    status: %d  EDM: %.2e\n", r1->Status(), r1->Edm());

    printf("  Pass 2: LL fit\n");
    TFitResultPtr r2 = h->Fit(fo1, "LLRSQ", "", fit_min, fit_max);
    printf("    status: %d  EDM: %.2e\n", r2->Status(), r2->Edm());

    printf("  Pass 3: LL fit with IMPROVE\n");
    TFitResultPtr r = h->Fit(fo1, "LLRSIQ", "", fit_min, fit_max);

    Int_t    status = r->Status();
    Double_t edm    = r->Edm();
    bool     good   = (edm < 1e-3);

    printf("  Final status: %d  EDM: %.2e  %s\n\n",
           status, edm, good ? "(accepted)" : "(FAILED)");

    // ── Extract parameters ────────────────────────────────────────────────────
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

    // ── Plot ──────────────────────────────────────────────────────────────────
    Double_t plot_min = h->GetXaxis()->GetXmin();
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
      if (h->GetBinContent(ib) > 0) {
        plot_min = h->GetXaxis()->GetBinLowEdge(ib);
        break;
      }
    }
    Int_t    imax_plot = std::min(h->GetNbinsX(), imin + 700);
    Double_t plot_max  = h->GetXaxis()->GetBinUpEdge(imax_plot);

    c->cd();
    c->Clear();
    c->SetLogy(1);

    h->SetLineColor(kBlack);
    h->SetLineWidth(1);
    h->SetTitle(TString::Format(
      "Voxel %d  (z=%d);Time [ns];Energy [MeV / bin]", voxelID, z_index));
    h->GetXaxis()->SetRangeUser(plot_min, plot_max);
    h->Draw("HIST");

    fo1->SetLineColor(kRed + 1);
    fo1->SetLineWidth(2);
    fo1->Draw("SAME");

    TF1* fGauss = new TF1(TString::Format("fG_%d", voxelID),
                          "gaus", fit_min, fit_max);
    fGauss->SetParameters(g_norm, g_mean, g_sigma);
    fGauss->SetLineColor(kAzure + 2);
    fGauss->SetLineWidth(2);
    fGauss->SetLineStyle(2);
    fGauss->Draw("SAME");

    TF1* fLandau = new TF1(TString::Format("fL_%d", voxelID),
                           "landau", fit_min, fit_max);
    fLandau->SetParameters(l_norm, l_mpv, l_width);
    fLandau->SetLineColor(kGreen + 2);
    fLandau->SetLineWidth(2);
    fLandau->SetLineStyle(2);
    fLandau->Draw("SAME");

    // Legend: bottom-right
    TLegend* leg = new TLegend(0.55, 0.16, 0.88, 0.38);
    leg->SetBorderSize(1);
    leg->SetFillStyle(1001);
    leg->SetFillColor(kWhite);
    leg->SetTextSize(0.030);
    leg->AddEntry(h,       "Data",      "L");
    leg->AddEntry(fo1,     "Total fit", "L");
    leg->AddEntry(fGauss,  "Gaussian",  "L");
    leg->AddEntry(fLandau, "Landau",    "L");
    leg->Draw();

    // Stats box: top-right
    TPaveText* pt = new TPaveText(0.55, 0.40, 0.92, 0.88, "NDC");
    pt->SetBorderSize(1);
    pt->SetFillColor(good ? kWhite : kRed - 9);
    pt->SetTextAlign(12);
    pt->SetTextSize(0.025);
    if (good) {
      pt->AddText(TString::Format("Status: %d   EDM: %.2e", status, edm));
      pt->AddText(TString::Format("G mean:  %.5f ns (fixed)", g_mean));
      pt->AddText(TString::Format("G #sigma: %.5f ns  FWHM: %.5f ns", g_sigma, g_fwhm));
      pt->AddText(TString::Format("L MPV:   %.5f ns", l_mpv));
      pt->AddText(TString::Format("L width: %.5f ns", l_width));
      pt->AddText(TString::Format("L/G ratio: %.4f", ratio));
      pt->AddText(TString::Format("#chi^{2}/NDF: %.3f   -2logL: %.1f", chi2ndf, neg2logL));
      pt->AddText(TString::Format("E_{total}: %.4g MeV", total_energy));
    } else {
      pt->AddText("FIT FAILED");
      pt->AddText(TString::Format("Status: %d   EDM: %.2e", status, edm));
      pt->AddText(TString::Format("E_{total}: %.4g MeV", total_energy));
    }
    pt->Draw();

    c->Update();

    TString pngPath = pngdir + TString::Format("voxel_%d_z%02d.png", voxelID, z_index);
    c->SaveAs(pngPath.Data());
    printf("  Saved: %s\n", pngPath.Data());

    // ── Write CSV ─────────────────────────────────────────────────────────────
    if (good) {
      printf("  Gauss:  norm=%.4g  mean=%.5f  sigma=%.5f  FWHM=%.5f\n",
             g_norm, g_mean, g_sigma, g_fwhm);
      printf("  Landau: norm=%.4g  MPV=%.5f  width=%.5f\n",
             l_norm, l_mpv, l_width);
      printf("  L/G=%.4f  chi2/ndf=%.3f  -2logL=%.4f\n\n",
             ratio, chi2ndf, neg2logL);

      csv << voxelID << "," << z_index << ","
          << status << "," << edm << ","
          << g_norm << "," << g_mean << "," << g_sigma << "," << g_fwhm << ","
          << l_norm << "," << l_mpv << "," << l_width << ","
          << ratio << ","
          << chi2ndf << "," << neg2logL << ","
          << total_energy << "\n";
      ++n_success;
    } else {
      csv << voxelID << "," << z_index << ","
          << "failed," << edm << ",,,,,,,,,,,\n";
      ++n_failed;
    }

    delete pt;
    delete leg;
    delete fLandau;
    delete fGauss;
    delete fo1;
    delete h;
  }

  csv.close();
  delete c;

  printf("========================================================\n");
  printf("Done: %d/%d fits succeeded.\n", n_success, N_VOXELS);
  printf("CSV saved: %s\n", csvPath.Data());
  printf("PNGs saved: %s\n", pngdir.Data());

  f->Close();
}