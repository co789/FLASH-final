// ROOT macro to fit:
//   RIGHT: narrow_gaus(0) + wide_gaus(3) + landau(6) + expo(9)
//   LEFT:  narrow_gaus(0) + wide_gaus(3) + inv-landau(6) + expo(9)
//
// Usage:
//   root -l -b -q 'fitVoxelGaussLandauExpo.C("file.root", 12194)'

#include <TFile.h>
#include <TH2.h>
#include <TH1.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TString.h>
#include <TSystem.h>
#include <iostream>
#include <cmath>

void fitVoxelGaussLandauExpo(const char* filename = "build/out.root", int voxelID = 12194)
{
  gErrorIgnoreLevel = kWarning;
  gStyle->SetOptLogy(1);

  // ── Open file ────────────────────────────────────────────────────────────────
  TFile* f = TFile::Open(filename);
  if (!f || f->IsZombie()) { std::cerr << "Cannot open: " << filename << "\n"; return; }

  TH2* h2 = (TH2*)f->Get("hVoxelID_vs_Time");
  if (!h2) { std::cerr << "hVoxelID_vs_Time not found.\n"; f->Close(); return; }

  // ── Project 1D histogram for this voxel ──────────────────────────────────────
  TH1D* h = (TH1D*)h2->ProjectionX(
    TString::Format("hVoxelID_vs_Time_px_%d", voxelID),
    voxelID + 1, voxelID + 1, "");

  if (!h || h->GetEntries() == 0) {
    std::cerr << "No data for voxel " << voxelID << "\n";
    f->Close();
    return;
  }

  h->SetTitle(TString::Format("Voxel %d;Time (ns);Energy (MeV)", voxelID));

  // ── Fit parameters ───────────────────────────────────────────────────────────
  Int_t    imin    = h->GetMaximumBin();
  Int_t    imax    = std::min(h->GetNbinsX(), imin + 700);
  Double_t pk      = h->GetBinCenter(imin);
  Double_t hmax    = h->GetMaximum();

  // ── Find plateau edges (where the sharp drop-off begins) ────────────────────
  Double_t plateau_thresh = hmax * 0.90;
  Int_t    plateau_left   = imin;
  for (int i = imin; i >= 1; --i) {
    if (h->GetBinContent(i) >= plateau_thresh)
      plateau_left = i;
    else
      break;
  }
  Int_t    plateau_right  = imin;
  for (int i = imin; i <= h->GetNbinsX(); ++i) {
    if (h->GetBinContent(i) >= plateau_thresh)
      plateau_right = i;
    else
      break;
  }
  printf("  Plateau bins:  %d to %d  (t = %.5f to %.5f ns, threshold %.0f%% of max)\n",
         plateau_left, plateau_right,
         h->GetBinCenter(plateau_left), h->GetBinCenter(plateau_right), 90.0);

  // ── Estimate Gaussian sigma ─────────────────────────────────────────────────
  // Use the RMS of bins above 10% of the peak as a robust width estimate
  Double_t thresh_10 = hmax * 0.10;
  Double_t sigma     = 0.1;  // fallback
  {
    double sum_w = 0, sum_wt = 0, sum_wt2 = 0;
    for (int i = 1; i <= h->GetNbinsX(); ++i) {
      double v = h->GetBinContent(i);
      if (v >= thresh_10) {
        double t = h->GetBinCenter(i);
        sum_w   += v;
        sum_wt  += v * t;
        sum_wt2 += v * t * t;
      }
    }
    if (sum_w > 0) {
      double mean = sum_wt / sum_w;
      sigma = std::sqrt(sum_wt2 / sum_w - mean * mean);
    }
  }
  // If plateau is wider than sigma estimate, use plateau half-width
  Double_t plateau_half_width = 0.5 * (h->GetBinCenter(plateau_right) - h->GetBinCenter(plateau_left));
  if (plateau_half_width > sigma)
    sigma = plateau_half_width;

  sigma = std::max(0.005, std::min(2.0, sigma));

  // Wide Gaussian sigma seed — much broader than narrow peak
  Double_t sigma_wide = sigma * 5.0;
  sigma_wide = std::max(0.05, std::min(5.0, sigma_wide));

  printf("  Sigma seed (narrow): %.5f ns  (plateau_hw=%.5f)\n", sigma, plateau_half_width);
  printf("  Sigma seed (wide):   %.5f ns\n", sigma_wide);

  // Right fit: includes entire peak + right tail
  Double_t fit_min = h->GetXaxis()->GetBinLowEdge(plateau_left);
  Double_t fit_max = h->GetXaxis()->GetBinUpEdge(imax);

  // ── Left fit range: first bin with data up to right edge of plateau ─────────
  Int_t    imin_L    = std::max(1, imin - 700);
  Double_t fit_min_L = h->GetXaxis()->GetBinLowEdge(imin_L);
  for (int i = 1; i < plateau_left; ++i) {
    if (h->GetBinContent(i) > 0) {
      fit_min_L = h->GetXaxis()->GetBinLowEdge(i);
      imin_L    = i;
      break;
    }
  }
  Double_t fit_max_L = h->GetXaxis()->GetBinUpEdge(plateau_right);

  // ── Robust exponential seed ──────────────────────────────────────────────────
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
    c0_seed = std::max(-50.0, std::min( 50.0, c0_seed));
  }

  // ── Expo seed for left side ───────────────────────────────────────────────────
  Double_t c1_seed_L = 2.0, c0_seed_L = 1.0;
  {
    double tail_start = fit_max_L - 0.7 * (fit_max_L - fit_min_L);
    double tail_end   = fit_max_L - 0.95 * (fit_max_L - fit_min_L);
    double step       = (tail_end - tail_start) / 4.0;
    double ta = -1, tb = -1, va = -1, vb = -1;
    for (int s = 0; s <= 4; ++s) {
      double t = tail_start + s * step;
      double v = h->GetBinContent(h->FindBin(t));
      if (v > 0 && ta < 0)                 { ta = t; va = v; }
      if (v > 0 && ta > 0 && t < ta - 0.1) { tb = t; vb = v; }
    }
    if (ta > 0 && tb > 0 && va > 0 && vb > 0) {
      c1_seed_L = std::log(vb / va) / (tb - ta);
      c0_seed_L = std::log(va) - c1_seed_L * ta;
    } else {
      c1_seed_L = 1.0;
      c0_seed_L = std::log(hmax * 0.001) - c1_seed_L * fit_max_L;
    }
    c1_seed_L = std::max(0.1, std::min(10.0,  c1_seed_L));
    c0_seed_L = std::max(-50.0, std::min(50.0, c0_seed_L));
  }

  printf("Voxel %d\n", voxelID);
  printf("  Peak bin:      %d  (t = %.5f ns)\n", imin, pk);
  printf("  Right range:   [%.5f, %.5f] ns  (bins %d to %d)\n",
         fit_min, fit_max, imin, imax);
  printf("  Left  range:   [%.5f, %.5f] ns  (bins %d to %d)\n",
         fit_min_L, fit_max_L, imin_L, imin);
  printf("  Expo seed R:   c0 = %.4g  c1 = %.4g\n",   c0_seed,   c1_seed);
  printf("  Expo seed L:   c0 = %.4g  c1 = %.4g\n\n", c0_seed_L, c1_seed_L);

  // Centre of the plateau — better than peak bin for flat-topped distributions
  Double_t pk_centre = 0.5 * (h->GetBinCenter(plateau_left) + h->GetBinCenter(plateau_right));

  // ══════════════════════════════════════════════════════════════════════════════
  // RIGHT FIT — narrow_gaus(0) + wide_gaus(3) + landau(6) + expo(9)
  // ══════════════════════════════════════════════════════════════════════════════
  TF1* foR = new TF1(TString::Format("foR_%d", voxelID),
                     "gaus(0)+gaus(3)+landau(6)+expo(9)",
                     fit_min, fit_max);

  auto seedRight = [&](Double_t c0,    Double_t c1,
                        Double_t c0_lo, Double_t c0_hi,
                        Double_t c1_lo, Double_t c1_hi) {
    // Narrow Gaussian — sharp peak component
    foR->SetParameter(0, hmax * 0.7);
    foR->SetParLimits(0, 0.0, hmax * 10.0);
    foR->SetParameter(1, pk_centre);
    foR->SetParLimits(1, pk_centre - 5.0 * sigma, pk_centre + 5.0 * sigma);
    foR->SetParameter(2, sigma);
    foR->SetParLimits(2, sigma * 0.1, sigma * 3.0);
    // Wide Gaussian — broad base component
    foR->SetParameter(3, hmax * 0.3);
    foR->SetParLimits(3, 0.0, hmax * 5.0);
    foR->SetParameter(4, pk_centre);
    foR->SetParLimits(4, pk_centre - 10.0 * sigma, pk_centre + 10.0 * sigma);
    foR->SetParameter(5, sigma_wide);
    foR->SetParLimits(5, sigma * 2.0, 10.0);
    // Landau — asymmetric tail
    foR->SetParameter(6, hmax / 10.0);
    foR->SetParLimits(6, 0.0, hmax * 2.0);
    foR->FixParameter(7, pk_centre);              // Landau MPV anchored at plateau centre
    foR->SetParameter(8, sigma * 3.0);
    foR->SetParLimits(8, sigma * 0.5, 5.0);
    // Exponential — far tail
    foR->SetParameter(9, c0);
    foR->SetParLimits(9, c0_lo, c0_hi);
    foR->SetParameter(10, c1);
    foR->SetParLimits(10, c1_lo, c1_hi);
  };

  seedRight(c0_seed, c1_seed, -200.0, 200.0, -20.0, -0.01);
  h->GetXaxis()->SetRange(imin, imax);

  printf("RIGHT Pass 1: LL fit\n");
  TFitResultPtr rR1 = h->Fit(foR, "LLRSQ", "", fit_min, fit_max);
  printf("  status: %d  EDM: %.2e\n", rR1->Status(), rR1->Edm());
  printf("RIGHT Pass 2: LL fit\n");
  TFitResultPtr rR2 = h->Fit(foR, "LLRSQ", "", fit_min, fit_max);
  printf("  status: %d  EDM: %.2e\n", rR2->Status(), rR2->Edm());
  printf("RIGHT Pass 3: LL fit with IMPROVE\n");
  TFitResultPtr rR = h->Fit(foR, "LLRSIQ", "", fit_min, fit_max);
  printf("  status: %d  EDM: %.2e\n", rR->Status(), rR->Edm());

  if (rR->Edm() > 1e-3) {
    printf("\nRIGHT EDM too large, retrying with tighter expo constraints\n");
    seedRight(-5.0, -1.0, -30.0, 30.0, -5.0, -0.01);
    printf("RIGHT Fallback pass 1\n");
    TFitResultPtr rf1 = h->Fit(foR, "LLRSQ", "", fit_min, fit_max);
    printf("  status: %d  EDM: %.2e\n", rf1->Status(), rf1->Edm());
    printf("RIGHT Fallback pass 2\n");
    TFitResultPtr rf2 = h->Fit(foR, "LLRSQ", "", fit_min, fit_max);
    printf("  status: %d  EDM: %.2e\n", rf2->Status(), rf2->Edm());
    printf("RIGHT Fallback pass 3 with IMPROVE\n");
    rR = h->Fit(foR, "LLRSIQ", "", fit_min, fit_max);
    printf("  status: %d  EDM: %.2e\n", rR->Status(), rR->Edm());
  }

  bool goodR = (rR->Edm() < 1e-3);
  printf("\nRIGHT final: status=%d  EDM=%.2e  %s\n\n",
         rR->Status(), rR->Edm(), goodR ? "(accepted)" : "(FAILED)");

  if (goodR) {
    Double_t ng_norm = foR->GetParameter(0);
    Double_t wg_norm = foR->GetParameter(3);
    Double_t l_norm  = foR->GetParameter(6);
    printf("Right fit results:\n");
    printf("  Narrow Gaus: norm=%.4g  mean=%.5f  sigma=%.5f  FWHM=%.5f\n",
           ng_norm, foR->GetParameter(1), foR->GetParameter(2),
           2.35482 * foR->GetParameter(2));
    printf("  Wide Gaus:   norm=%.4g  mean=%.5f  sigma=%.5f  FWHM=%.5f\n",
           wg_norm, foR->GetParameter(4), foR->GetParameter(5),
           2.35482 * foR->GetParameter(5));
    printf("  Landau:      norm=%.4g  MPV=%.5f (fixed)  width=%.5f\n",
           l_norm, foR->GetParameter(7), foR->GetParameter(8));
    printf("  Expo:        c0=%.4g  c1=%.4g\n",
           foR->GetParameter(9), foR->GetParameter(10));
    printf("  WG/NG ratio = %.4f\n", ng_norm > 0 ? wg_norm / ng_norm : -1.0);
    printf("  chi2/ndf    = %.3f\n",
           foR->GetChisquare() / std::max(1, (int)foR->GetNDF()));
    printf("  -2 log L    = %.4f\n\n", rR->MinFcnValue());
  }

  // ══════════════════════════════════════════════════════════════════════════════
  // LEFT FIT — narrow_gaus(0) + wide_gaus(3) + inv-landau(6) + expo(9)
  // ══════════════════════════════════════════════════════════════════════════════
  TF1* foL = new TF1(TString::Format("foL_%d", voxelID),
    [](Double_t* x, Double_t* p) -> Double_t {
      Double_t ng = p[0] * TMath::Gaus  ( x[0],          p[1], p[2], false);
      Double_t wg = p[3] * TMath::Gaus  ( x[0],          p[4], p[5], false);
      Double_t l  = p[6] * TMath::Landau(-(x[0] - p[7]), 0.0,  p[8], false);
      Double_t e  = TMath::Exp(p[9] + p[10] * x[0]);
      return ng + wg + l + e;
    },
    fit_min_L, fit_max_L, 11);

  foL->SetParName( 0, "NG_norm");
  foL->SetParName( 1, "NG_mean");
  foL->SetParName( 2, "NG_sigma");
  foL->SetParName( 3, "WG_norm");
  foL->SetParName( 4, "WG_mean");
  foL->SetParName( 5, "WG_sigma");
  foL->SetParName( 6, "LI_norm");
  foL->SetParName( 7, "LI_mpv");
  foL->SetParName( 8, "LI_width");
  foL->SetParName( 9, "Exp_c0");
  foL->SetParName(10, "Exp_c1");

  // Use right fit's converged params to seed the left fit
  Double_t rNG_norm  = goodR ? foR->GetParameter(0) : hmax * 0.7;
  Double_t rNG_mean  = goodR ? foR->GetParameter(1) : pk_centre;
  Double_t rNG_sigma = goodR ? foR->GetParameter(2) : sigma;
  Double_t rWG_norm  = goodR ? foR->GetParameter(3) : hmax * 0.3;
  Double_t rWG_mean  = goodR ? foR->GetParameter(4) : pk_centre;
  Double_t rWG_sigma = goodR ? foR->GetParameter(5) : sigma_wide;

  auto seedLeft = [&](Double_t c0,    Double_t c1,
                       Double_t c0_lo, Double_t c0_hi,
                       Double_t c1_lo, Double_t c1_hi) {
    // Narrow Gaussian — seeded from right fit
    foL->SetParameter(0, rNG_norm);
    foL->SetParLimits(0, 0.0, hmax * 10.0);
    foL->SetParameter(1, rNG_mean);
    foL->SetParLimits(1, rNG_mean - 3.0 * rNG_sigma, rNG_mean + 3.0 * rNG_sigma);
    foL->SetParameter(2, rNG_sigma);
    foL->SetParLimits(2, rNG_sigma * 0.3, rNG_sigma * 3.0);
    // Wide Gaussian — seeded from right fit
    foL->SetParameter(3, rWG_norm);
    foL->SetParLimits(3, 0.0, hmax * 5.0);
    foL->SetParameter(4, rWG_mean);
    foL->SetParLimits(4, rWG_mean - 5.0 * rWG_sigma, rWG_mean + 5.0 * rWG_sigma);
    foL->SetParameter(5, rWG_sigma);
    foL->SetParLimits(5, rWG_sigma * 0.3, rWG_sigma * 3.0);
    // Inv-Landau — asymmetric tail (left side)
    foL->SetParameter(6, hmax / 10.0);
    foL->SetParLimits(6, 0.0, hmax * 2.0);
    foL->FixParameter(7, rNG_mean);               // Inv-Landau MPV anchored at peak
    foL->SetParameter(8, sigma * 3.0);
    foL->SetParLimits(8, sigma * 0.5, 5.0);
    // Exponential
    foL->SetParameter(9, c0);
    foL->SetParLimits(9, c0_lo, c0_hi);
    foL->SetParameter(10, c1);
    foL->SetParLimits(10, c1_lo, c1_hi);
  };

  seedLeft(c0_seed_L, c1_seed_L, -200.0, 200.0, 0.01, 20.0);
  h->GetXaxis()->SetRange(imin_L, imin);

  printf("LEFT Pass 1: LL fit\n");
  TFitResultPtr rL1 = h->Fit(foL, "LLRSQ", "", fit_min_L, fit_max_L);
  printf("  status: %d  EDM: %.2e\n", rL1->Status(), rL1->Edm());
  printf("LEFT Pass 2: LL fit\n");
  TFitResultPtr rL2 = h->Fit(foL, "LLRSQ", "", fit_min_L, fit_max_L);
  printf("  status: %d  EDM: %.2e\n", rL2->Status(), rL2->Edm());
  printf("LEFT Pass 3: LL fit with IMPROVE\n");
  TFitResultPtr rL = h->Fit(foL, "LLRSIQ", "", fit_min_L, fit_max_L);
  printf("  status: %d  EDM: %.2e\n", rL->Status(), rL->Edm());

  if (rL->Edm() > 1e-3) {
    printf("\nLEFT EDM too large, retrying with tighter expo constraints\n");
    seedLeft(5.0, 1.0, -30.0, 30.0, 0.01, 5.0);
    printf("LEFT Fallback pass 1\n");
    TFitResultPtr lf1 = h->Fit(foL, "LLRSQ", "", fit_min_L, fit_max_L);
    printf("  status: %d  EDM: %.2e\n", lf1->Status(), lf1->Edm());
    printf("LEFT Fallback pass 2\n");
    TFitResultPtr lf2 = h->Fit(foL, "LLRSQ", "", fit_min_L, fit_max_L);
    printf("  status: %d  EDM: %.2e\n", lf2->Status(), lf2->Edm());
    printf("LEFT Fallback pass 3 with IMPROVE\n");
    rL = h->Fit(foL, "LLRSIQ", "", fit_min_L, fit_max_L);
    printf("  status: %d  EDM: %.2e\n", rL->Status(), rL->Edm());
  }

  h->GetXaxis()->SetRange(0, 0);

  bool goodL = (rL->Edm() < 1e-3);
  printf("\nLEFT final: status=%d  EDM=%.2e  %s\n\n",
         rL->Status(), rL->Edm(), goodL ? "(accepted)" : "(FAILED)");

  if (goodL) {
    Double_t ng_norm = foL->GetParameter(0);
    Double_t wg_norm = foL->GetParameter(3);
    Double_t l_norm  = foL->GetParameter(6);
    printf("Left fit results:\n");
    printf("  Narrow Gaus: norm=%.4g  mean=%.5f  sigma=%.5f  FWHM=%.5f\n",
           ng_norm, foL->GetParameter(1), foL->GetParameter(2),
           2.35482 * foL->GetParameter(2));
    printf("  Wide Gaus:   norm=%.4g  mean=%.5f  sigma=%.5f  FWHM=%.5f\n",
           wg_norm, foL->GetParameter(4), foL->GetParameter(5),
           2.35482 * foL->GetParameter(5));
    printf("  Inv Landau:  norm=%.4g  MPV=%.5f (fixed)  width=%.5f\n",
           l_norm, foL->GetParameter(7), foL->GetParameter(8));
    printf("  Expo:        c0=%.4g  c1=%.4g\n",
           foL->GetParameter(9), foL->GetParameter(10));
    printf("  WG/NG ratio = %.4f\n", ng_norm > 0 ? wg_norm / ng_norm : -1.0);
    printf("  chi2/ndf    = %.3f\n",
           foL->GetChisquare() / std::max(1, (int)foL->GetNDF()));
    printf("  -2 log L    = %.4f\n\n", rL->MinFcnValue());
  }

  // ── Draw ─────────────────────────────────────────────────────────────────────
  TCanvas* c = new TCanvas("c_fit",
    "NarrowG+WideG+Landau+Expo (R) | NarrowG+WideG+InvLandau+Expo (L)", 900, 600);
  c->SetLogy();

  h->SetLineColor(kBlue);
  h->SetLineWidth(2);
  h->SetStats(0);
  h->Draw("HIST");

  if (goodR) {
    foR->SetLineColor(kRed);
    foR->SetLineWidth(2);
    foR->SetLineStyle(1);
    foR->Draw("SAME");
  }
  if (goodL) {
    foL->SetLineColor(kOrange+1);
    foL->SetLineWidth(2);
    foL->SetLineStyle(1);
    foL->Draw("SAME");
  }

  // ── Narrow Gaussian drawn across full peak ────────────────────────────────
  if (goodR) {
    TF1* fNG = new TF1(TString::Format("fNG_%d", voxelID),
                       "gaus", fit_min_L, fit_max);
    fNG->SetParameter(0, foR->GetParameter(0));
    fNG->SetParameter(1, foR->GetParameter(1));
    fNG->SetParameter(2, foR->GetParameter(2));
    fNG->SetLineColor(kGreen+2);
    fNG->SetLineWidth(2);
    fNG->SetLineStyle(2);
    fNG->Draw("SAME");
  }

  // ── Wide Gaussian drawn across full peak ──────────────────────────────────
  if (goodR) {
    TF1* fWG = new TF1(TString::Format("fWG_%d", voxelID),
                       "gaus", fit_min_L, fit_max);
    fWG->SetParameter(0, foR->GetParameter(3));
    fWG->SetParameter(1, foR->GetParameter(4));
    fWG->SetParameter(2, foR->GetParameter(5));
    fWG->SetLineColor(kMagenta+1);
    fWG->SetLineWidth(2);
    fWG->SetLineStyle(2);
    fWG->Draw("SAME");
  }

  // ── Legend ───────────────────────────────────────────────────────────────────
  TLegend* leg = new TLegend(0.50, 0.55, 0.88, 0.88);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.024);
  leg->AddEntry(h, TString::Format("Voxel %d", voxelID), "l");
  if (goodR)
    leg->AddEntry(foR,
      TString::Format("Right: NG+WG+L+Exp  #chi^{2}/ndf=%.2f",
        foR->GetChisquare() / std::max(1,(int)foR->GetNDF())), "l");
  else
    leg->AddEntry(foR, "Right: NG+WG+L+Exp (FAILED)", "l");
  if (goodL)
    leg->AddEntry(foL,
      TString::Format("Left:  NG+WG+InvL+Exp  #chi^{2}/ndf=%.2f",
        foL->GetChisquare() / std::max(1,(int)foL->GetNDF())), "l");
  else
    leg->AddEntry(foL, "Left:  NG+WG+InvL+Exp (FAILED)", "l");
  if (goodR) {
    TF1* legNG = new TF1("legNG", "gaus", 0, 1);
    legNG->SetLineColor(kGreen+2);
    legNG->SetLineWidth(2);
    legNG->SetLineStyle(2);
    leg->AddEntry(legNG, "Narrow Gaussian", "l");
    TF1* legWG = new TF1("legWG", "gaus", 0, 1);
    legWG->SetLineColor(kMagenta+1);
    legWG->SetLineWidth(2);
    legWG->SetLineStyle(2);
    leg->AddEntry(legWG, "Wide Gaussian", "l");
  }
  leg->Draw();

  // ── Save ─────────────────────────────────────────────────────────────────────
  TString outdir = "on-beam_proton";
  gSystem->mkdir(outdir, kTRUE);
  TString outname = outdir +
    TString::Format("/voxel_%d_fit.png", voxelID);
  c->SaveAs(outname);
  printf("Saved: %s\n", outname.Data());

  f->Close();
}