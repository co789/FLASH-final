// ROOT macro to plot individual on-axis voxel time spectra (no fitting)
// Voxel IDs: 12180 to 12208 (z=0..28, x=14, y=14)
//
// Usage:
//   root -l -b -q 'plotbeamlinevoxels_1_p.C("file.root")'
//   root -l -b -q 'plotbeamlinevoxels_1_p.C("file.root", 12185)'        // single voxel
//   root -l -b -q 'plotbeamlinevoxels_1_p.C("file.root", 12180, 12208)' // range

#include <TFile.h>
#include <TH2.h>
#include <TH1.h>
#include <TCanvas.h>
#include <TString.h>
#include <TSystem.h>
#include <TStyle.h>
#include <TLatex.h>
#include <iostream>

void plotbeamlinevoxels_1_p(const char* filename  = "build/out.root",
                        int         voxelFirst = 12180,
                        int         voxelLast  = 12208)
{
  gErrorIgnoreLevel = kWarning;
  gStyle->SetOptStat("nemr");   // entries, mean, rms
  gStyle->SetOptTitle(1);
  gStyle->SetTitleFontSize(0.045);

  // ── Clamp range to legal beamline voxels ─────────────────────────────────
  constexpr int VOXEL_START = 12180;
  constexpr int VOXEL_END   = 12208;
  voxelFirst = std::max(voxelFirst, VOXEL_START);
  voxelLast  = std::min(voxelLast,  VOXEL_END);
  const int N = voxelLast - voxelFirst + 1;

  // ── Open file ─────────────────────────────────────────────────────────────
  TFile* f = TFile::Open(filename);
  if (!f || f->IsZombie()) { std::cerr << "Cannot open: " << filename << "\n"; return; }

  TH2* h2 = (TH2*)f->Get("hVoxelID_vs_Time");
  if (!h2) { std::cerr << "hVoxelID_vs_Time not found.\n"; f->Close(); return; }

  // ── Output directory ──────────────────────────────────────────────────────
  TString outdir = "on-beam/plots/";
  gSystem->mkdir(outdir, kTRUE);

  // ── Multi-page PDF bookend ────────────────────────────────────────────────
  TString pdfAll = outdir + "beamline_voxels_all.pdf";
  TCanvas* c = new TCanvas("c_voxel", "Voxel plot", 800, 550);
  c->Print(pdfAll + "[");  // open PDF

  printf("Plotting %d voxels (%d to %d)...\n\n", N, voxelFirst, voxelLast);

  for (int voxelID = voxelFirst; voxelID <= voxelLast; ++voxelID) {
    int z_index = voxelID - VOXEL_START;

    // ── Project 1D histogram ────────────────────────────────────────────────
    TH1D* h = h2->ProjectionX(
      TString::Format("hpx_%d", voxelID),
      voxelID + 1, voxelID + 1, "");

    if (!h || h->GetEntries() == 0) {
      printf("Voxel %d (z=%d): empty, skipping.\n", voxelID, z_index);
      delete h;
      continue;
    }

    // ── Cosmetics ───────────────────────────────────────────────────────────
    h->SetTitle(TString::Format(
      "Voxel %d  (z=%d, x=14, y=14);Time [ns];Counts", voxelID, z_index));
    h->SetLineColor(kBlue + 1);
    h->SetLineWidth(1);
    h->SetFillColorAlpha(kBlue - 9, 0.35);

    // ── Draw ─────────────────────────────────────────────────────────────────
    c->Clear();
    c->SetLogy(0);
    h->Draw("HIST");

    // label in top-left corner
    TLatex latex;
    latex.SetNDC();
    latex.SetTextSize(0.035);
    latex.SetTextColor(kGray + 2);
    latex.DrawLatex(0.13, 0.92,
      TString::Format("Entries: %.0f   Integral: %.4g",
                      h->GetEntries(), h->Integral()));

    // ── Save individual PNG ──────────────────────────────────────────────────
    TString pngPath = outdir + TString::Format("voxel_%d_z%d.png", voxelID, z_index);
    c->Print(pngPath);

    // ── Append to multi-page PDF ─────────────────────────────────────────────
    c->Print(pdfAll);

    printf("Voxel %d (z=%d): entries=%.0f  integral=%.4g  → %s\n",
           voxelID, z_index, h->GetEntries(), h->Integral(), pngPath.Data());

    delete h;
  }

  // ── Close multi-page PDF ──────────────────────────────────────────────────
  c->Print(pdfAll + "]");

  printf("\nDone. Individual PNGs + combined PDF saved to: %s\n", outdir.Data());

  delete c;
  f->Close();
}