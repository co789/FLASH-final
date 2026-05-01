// ROOT macro: run Gauss+Landau+Expo and standalone Gaussian fits
// for all 29 beamline voxels (beam centre x=14, y=14, z=0..28).
//
// VoxelID = 14*841 + 14*29 + zi = 12180 + zi   (zi = 0..28)
//
// Usage:
//   root -l -b -q 'on-beam_carbon/fitAllBeamline.C("build/145MeV_carbon/batch_1_278MeVu_carbon.root")'

#include <TFile.h>
#include <TH2.h>
#include <TH1.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TLegend.h>
#include <TString.h>
#include <TSystem.h>
#include <iostream>
#include <fstream>
#include <cmath>

void fitAllBeamline(const char* filename = "build/out.root")
{
  gErrorIgnoreLevel = kWarning;
  gStyle->SetOptLogy(1);

  // ── Open file ────────────────────────────────────────────────────────────────
  TFile* f = TFile::Open(filename);
  if (!f || f->IsZombie()) { std::cerr << "Cannot open: " << filename << "\n"; return; }

  TH2* h2 = (TH2*)f->Get("hVoxelID_vs_Time");
  if (!h2) { std::cerr << "hVoxelID_vs_Time not found.\n"; f->Close(); return; }

  TString outdir = "on-beam_carbon";
  gSystem->mkdir(outdir, kTRUE);

  // ── Summary CSV ──────────────────────────────────────────────────────────────
  TString csvname = outdir + "/beamline_fit_summary_carbon.csv";
  std::ofstream csv(csvname.Data());
  csv << "voxelID,zi,z_cm,edep_total,"
      << "combo_status,combo_chi2ndf,combo_g_norm,combo_g_mean,combo_g_sigma,"
      << "combo_l_norm,combo_l_mpv,combo_l_width,combo_e_c0,combo_e_c1,"
      << "gaus_status,gaus_chi2ndf,gaus_norm,gaus_mean,gaus_sigma,gaus_fwhm"
      << "\n";

  const Double_t sigma_fixed = 0.011306;  // ns — fixed for combo fit
  const int base_id = 14 * 841 + 14 * 29; // 12180

  int nGood_combo = 0, nGood_gaus = 0, nEmpty = 0;

  for (int zi = 0; zi <= 28; ++zi) {
    int voxelID = base_id + zi;
    double z_cm = zi + 0.5;

    printf("\n════════════════════════════════════════════════════════════════\n");
    printf("  Voxel %d  (zi=%d, z=%.1f cm)\n", voxelID, zi, z_cm);
    printf("════════════════════════════════════════════════════════════════\n");

    // ── Project ──────────────────────────────────────────────────────────────
    TH1D* h = (TH1D*)h2->ProjectionX(
      TString::Format("hVoxelID_vs_Time_px_%d", voxelID),
      voxelID + 1, voxelID + 1, "");

    if (!h || h->GetEntries() == 0) {
      printf("  No data — skipping\n");
      csv << voxelID << "," << zi << "," << z_cm
          << ",0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1\n";
      nEmpty++;
      continue;
    }

    h->SetTitle(TString::Format("Voxel %d (z=%.1f cm);Time (ns);Energy (MeV)",
                                 voxelID, z_cm));

    // ── Total energy deposition (sum of all bin contents) ────────────────────
    Double_t edep_total = h->Integral();
    printf("  Edep total: %.4g MeV\n", edep_total);

    // ── Peak / range ─────────────────────────────────────────────────────────
    Int_t    imin    = h->GetMaximumBin();
    Int_t    imax    = std::min(h->GetNbinsX(), imin + 700);
    Double_t pk      = h->GetBinCenter(imin);
    Double_t hmax    = h->GetMaximum();
    Double_t fit_min = h->GetXaxis()->GetBinLowEdge(imin);
    Double_t fit_max = h->GetXaxis()->GetBinUpEdge(imax);

    // ── Exponential seed ─────────────────────────────────────────────────────
    Double_t c1_seed = -2.0, c0_seed = 1.0;
    {
      double tail_start = fit_min + 0.7 * (fit_max - fit_min);
      double tail_end   = fit_min + 0.95 * (fit_max - fit_min);
      double step       = (tail_end - tail_start) / 4.0;
      double ta = -1, tb = -1, va = -1, vb = -1;
      for (int s = 0; s <= 4; ++s) {
        double t = tail_start + s * step;
        double v = h->GetBinContent(h->FindBin(t));
        if (v > 0 && ta < 0)                 { ta = t; va = v; }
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

    printf("  Peak bin: %d  (t=%.5f ns)  hmax=%.1f\n", imin, pk, hmax);
    printf("  Combo range: [%.5f, %.5f] ns\n", fit_min, fit_max);

    // ═══════════════════════════════════════════════════════════════════════════
    // COMBO FIT — gaus(0) + landau(3) + expo(6)
    // ═══════════════════════════════════════════════════════════════════════════
    TF1* fo1 = new TF1(TString::Format("fo1_%d", voxelID),
                       "gaus(0)+landau(3)+expo(6)", fit_min, fit_max);

    auto seedParameters = [&](Double_t c0, Double_t c1,
                               Double_t c0_lo, Double_t c0_hi,
                               Double_t c1_lo, Double_t c1_hi) {
      fo1->FixParameter(1, pk);
      fo1->FixParameter(2, sigma_fixed);
      fo1->SetParameter(0, hmax);
      fo1->SetParLimits(0, 0.0, hmax * 10.0);
      fo1->FixParameter(4, pk + 3.0 * sigma_fixed);
      fo1->SetParameter(3, hmax / 100.0);
      fo1->SetParLimits(3, 0.0, hmax * 10.0);
      fo1->SetParameter(5, sigma_fixed * 2.0);
      fo1->SetParLimits(5, 1e-5, 0.5);
      fo1->SetParameter(6, c0);
      fo1->SetParLimits(6, c0_lo, c0_hi);
      fo1->SetParameter(7, c1);
      fo1->SetParLimits(7, c1_lo, c1_hi);
    };

    seedParameters(c0_seed, c1_seed, -200.0, 200.0, -20.0, -0.01);
    h->GetXaxis()->SetRange(imin, imax);

    TFitResultPtr r1 = h->Fit(fo1, "LLRSQ", "", fit_min, fit_max);
    TFitResultPtr r2 = h->Fit(fo1, "LLRSQ", "", fit_min, fit_max);
    TFitResultPtr r  = h->Fit(fo1, "LLRSIQ", "", fit_min, fit_max);

    if (r->Edm() > 1e-3) {
      seedParameters(-5.0, -1.0, -30.0, 30.0, -5.0, -0.01);
      h->Fit(fo1, "LLRSQ", "", fit_min, fit_max);
      h->Fit(fo1, "LLRSQ", "", fit_min, fit_max);
      r = h->Fit(fo1, "LLRSIQ", "", fit_min, fit_max);
    }

    h->GetXaxis()->SetRange(0, 0);
    bool goodC = (r->Edm() < 1e-3);

    Double_t combo_chi2ndf = -1;
    if (goodC) {
      combo_chi2ndf = fo1->GetChisquare() / std::max(1, (int)fo1->GetNDF());
      nGood_combo++;
      printf("  COMBO: chi2/ndf=%.3f  G_norm=%.4g  L_norm=%.4g  Expo c1=%.4g\n",
             combo_chi2ndf, fo1->GetParameter(0), fo1->GetParameter(3),
             fo1->GetParameter(7));
    } else {
      printf("  COMBO: FAILED (EDM=%.2e)\n", r->Edm());
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // GAUSSIAN FIT — single Gaussian describing the main peak
    // ═══════════════════════════════════════════════════════════════════════════
    Double_t sigma_data = sigma_fixed;
    {
      double sw = 0, swt = 0, swt2 = 0;
      for (int i = 1; i <= h->GetNbinsX(); ++i) {
        double v = h->GetBinContent(i);
        if (v > 0) {
          double t = h->GetBinCenter(i);
          sw += v; swt += v * t; swt2 += v * t * t;
        }
      }
      if (sw > 0) {
        double dm = swt / sw;
        double dr = std::sqrt(swt2 / sw - dm * dm);
        if (dr > 0.001) sigma_data = dr;
      }
    }

    Double_t data_mean_g = pk;
    {
      double sw2 = 0, swt2b = 0;
      for (int i = 1; i <= h->GetNbinsX(); ++i) {
        double v = h->GetBinContent(i);
        if (v > 0) { sw2 += v; swt2b += v * h->GetBinCenter(i); }
      }
      if (sw2 > 0) data_mean_g = swt2b / sw2;
    }

    Double_t gaus_fit_min = std::max(h->GetXaxis()->GetXmin(),
                                      data_mean_g - 3.0 * sigma_data);
    Double_t gaus_fit_max = std::min(h->GetXaxis()->GetXmax(),
                                      data_mean_g + 3.0 * sigma_data);

    TF1* fGaus = new TF1(TString::Format("fGaus_%d", voxelID),
                          "gaus", gaus_fit_min, gaus_fit_max);
    fGaus->SetParameter(0, hmax);
    fGaus->SetParLimits(0, 0.0, hmax * 10.0);
    fGaus->SetParameter(1, pk);
    fGaus->SetParLimits(1, gaus_fit_min, gaus_fit_max);
    fGaus->SetParameter(2, sigma_data);
    fGaus->SetParLimits(2, 1e-4, gaus_fit_max - gaus_fit_min);

    TFitResultPtr rG1 = h->Fit(fGaus, "LLRSQ", "", gaus_fit_min, gaus_fit_max);
    TFitResultPtr rG2 = h->Fit(fGaus, "LLRSQ", "", gaus_fit_min, gaus_fit_max);
    TFitResultPtr rG  = h->Fit(fGaus, "LLRSIQ", "", gaus_fit_min, gaus_fit_max);

    bool goodG = (rG->Edm() < 1e-3);
    Double_t gaus_chi2ndf = -1;
    if (goodG) {
      gaus_chi2ndf = fGaus->GetChisquare() / std::max(1, (int)fGaus->GetNDF());
      nGood_gaus++;
      printf("  GAUSS: chi2/ndf=%.3f  mean=%.5f  sigma=%.5f  FWHM=%.5f\n",
             gaus_chi2ndf, fGaus->GetParameter(1),
             fGaus->GetParameter(2), 2.35482 * fGaus->GetParameter(2));
    } else {
      printf("  GAUSS: FAILED (EDM=%.2e)\n", rG->Edm());
    }

    // ── CSV row ──────────────────────────────────────────────────────────────
    csv << voxelID << "," << zi << "," << z_cm << "," << edep_total << ",";
    if (goodC)
      csv << r->Status() << "," << combo_chi2ndf << ","
          << fo1->GetParameter(0) << "," << fo1->GetParameter(1) << ","
          << fo1->GetParameter(2) << "," << fo1->GetParameter(3) << ","
          << fo1->GetParameter(4) << "," << fo1->GetParameter(5) << ","
          << fo1->GetParameter(6) << "," << fo1->GetParameter(7) << ",";
    else
      csv << "-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,";
    if (goodG)
      csv << rG->Status() << "," << gaus_chi2ndf << ","
          << fGaus->GetParameter(0) << "," << fGaus->GetParameter(1) << ","
          << fGaus->GetParameter(2) << "," << 2.35482 * fGaus->GetParameter(2);
    else
      csv << "-1,-1,-1,-1,-1,-1";
    csv << "\n";

    // ── Draw ─────────────────────────────────────────────────────────────────
    TCanvas* c = new TCanvas(TString::Format("c_%d", voxelID),
      TString::Format("Voxel %d (z=%.1f cm)", voxelID, z_cm), 900, 600);
    c->SetLogy();

    h->SetLineColor(kBlue);
    h->SetLineWidth(2);
    h->SetStats(0);
    h->Draw("HIST");

    if (goodC) {
      fo1->SetLineColor(kRed);
      fo1->SetLineWidth(2);
      fo1->SetLineStyle(1);
      fo1->Draw("SAME");
    }
    if (goodG) {
      fGaus->SetLineColor(kGreen+2);
      fGaus->SetLineWidth(2);
      fGaus->SetLineStyle(2);
      fGaus->Draw("SAME");
    }

    TLegend* leg = new TLegend(0.48, 0.62, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.024);
    leg->AddEntry(h, TString::Format("Voxel %d  z=%.1f cm", voxelID, z_cm), "l");
    if (goodC)
      leg->AddEntry(fo1,
        TString::Format("G+L+Exp  #chi^{2}/ndf=%.2f", combo_chi2ndf), "l");
    else
      leg->AddEntry(fo1, "G+L+Exp (FAILED)", "l");
    if (goodG)
      leg->AddEntry(fGaus,
        TString::Format("Gaussian  #chi^{2}/ndf=%.2f", gaus_chi2ndf), "l");
    else
      leg->AddEntry(fGaus, "Gaussian (FAILED)", "l");
    leg->Draw();

    TString outname = outdir +
      TString::Format("/voxel_%d_z%02d_simple.png", voxelID, zi);
    c->SaveAs(outname);

    delete c;
    delete h;
    delete fo1;
    delete fGaus;
  }

  csv.close();

  printf("\n════════════════════════════════════════════════════════════════\n");
  printf("  SUMMARY\n");
  printf("════════════════════════════════════════════════════════════════\n");
  printf("  Total voxels: 29\n");
  printf("  Empty:        %d\n", nEmpty);
  printf("  Combo OK:     %d / %d\n", nGood_combo, 29 - nEmpty);
  printf("  Gauss OK:     %d / %d\n", nGood_gaus,  29 - nEmpty);
  printf("  CSV saved:    %s\n", csvname.Data());
  printf("  Plots saved:  %s/voxel_*_z*_simple.png\n", outdir.Data());
  printf("════════════════════════════════════════════════════════════════\n");

  f->Close();
}
