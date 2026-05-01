// peakTailRatio_voxel12194.C
// ================================================================================
// Peak-to-tail ratio for voxel 12194 (z=14, beamline centre) across multiple
// particle types and energies.
//
// Peak/tail strategy:
//   Proton (use_gauss_peak=true):
//     Uses STANDALONE Gaussian (sg_mean, sg_sigma) for peak window.
//     Peak = [sg_mean - 5*sg_sigma,  sg_mean + 5*sg_sigma]
//     Tail = left shoulder + right histogram integral
//     X axis: first non-zero bin to 10 ns (fixed upper limit).
//     Only one debug PNG produced (no side-by-side comparison).
//
//   Carbon (use_gauss_peak=true):
//     Uses STANDALONE Gaussian (sg_mean, sg_sigma) for peak window.
//     Peak = [sg_mean - 5*sg_sigma,  sg_mean + 5*sg_sigma]
//     Tail = left shoulder + right histogram integral
//     X axis: data-driven.
//
//   Electrons / Photons:
//     Peak  = histogram integral up to x_onset
//     Tail  = Landau function integral from x_onset to practical infinity
//     Method A: Landau/expo crossover onset (fallback: 5-sigma)
//     Method B: Landau MPV + N*Landau_width as onset
//     Both methods computed; summary/debug PNGs use Method A.
//     Side-by-side comparison PNGs produced for each.
//
// Error estimation:
//   All histogram integrals: delta = sqrt(sum N_i)  [Poisson counting statistics]
//     This equals TH1::IntegralAndError with errors set to sqrt(N) per bin,
//     which ROOT does by default for unweighted histograms.
//   Landau tail integrals (electrons/photons): no error assigned.
//     The fit covariance matrix is not stored; err_tail = -1 in the CSV.
//   P/T error propagated analytically:
//     delta(P/T) = (P/T) * sqrt( (dP/P)^2 + (dT/T)^2 )
//     For e/gamma the tail has no error, so only the (dP/P)^2 term contributes.
//   Onset: geometric quantity derived from fit parameters, not an integral.
//     No error assigned here; window-systematic coverage is handled by the
//     N_lo/N_hi sigma variants in the gauss-window datasets.
//
// X axis: data-driven for all datasets except proton (upper limit fixed at 10 ns).
// ================================================================================

#include <TFile.h>
#include <TH2.h>
#include <TH1.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>
#include <TPaveText.h>
#include <TH1F.h>
#include <TString.h>
#include <TSystem.h>
#include <TMath.h>
#include <TGraphErrors.h>

#include <fstream>
#include <sstream>
#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <iomanip>

// ─────────────────────────────────────────────────────────────────────────────
// CONFIGURATION
// ─────────────────────────────────────────────────────────────────────────────
constexpr int    TARGET_VOXEL         = 12194;
constexpr int    VOXEL_START          = 12180;
constexpr int    TAIL_BINS            = 700;
constexpr double BIN_WIDTH_NS_DEFAULT = 0.003;
constexpr double LANDAU_NSIGMA        = 8.0;
constexpr double LANDAU_TAIL_XMAX     = 100.0;  // practical infinity for Landau integral
constexpr double GAUSS_PEAK_NSIGMA    = 5.0;    // used for both proton and carbon
constexpr double PROTON_XAXIS_MAX     = 10.0;   // fixed upper x limit for proton plots (ns)

const Color_t DATASET_COLOURS[5] = { kBlue+1, kAzure+7, kRed+1, kOrange+1, kGreen+2 };

// ─────────────────────────────────────────────────────────────────────────────
// DATA STRUCTURES
// ─────────────────────────────────────────────────────────────────────────────
struct VoxelFit {
    int    voxel_id = -1;
    int    z_index  = -1;
    bool   good     = false;
    double g_norm   = 0, g_mean  = 0, g_sigma = 0;
    double l_norm   = 0, l_mpv   = 0, l_width = 0;
    double e_c0     = 0, e_c1    = 0;
    bool   sg_good  = false;
    double sg_norm  = 0, sg_mean = 0, sg_sigma = 0;
};

struct Dataset {
    std::string rootFile;
    std::string csvFile;
    std::string label;
    Color_t     colour;
    VoxelFit    fit;
    TH1D*       hist              = nullptr;
    double      fit_min           = 0, fit_max = 0;
    double      bin_width         = BIN_WIDTH_NS_DEFAULT;

    // Method A: Landau/expo crossover (or gauss-window active values)
    double      x_onset_A         = 0;
    double      peak_A            = 0, tail_A = 0;
    // err_tail_A = -1 when tail is a Landau integral (no covariance available)
    double      err_peak_A        = 0, err_tail_A = -1;
    std::string method_A;

    // Method B: Landau MPV + N*width
    double      x_onset_B         = 0;
    double      peak_B            = 0, tail_B = 0;
    double      err_peak_B        = 0, err_tail_B = -1;
    std::string method_B;

    // Active values (Method A for main outputs)
    double      x_onset           = 0;
    double      x_peak_left       = 0;
    double      peak              = 0, tail = 0;
    // err_tail = -1 when tail is a Landau integral
    double      err_peak          = 0, err_tail = -1;
    double      err_pt            = 0;  // propagated P/T error
    std::string onset_method;

    bool        use_gauss_peak    = false;
    double      gauss_peak_nsigma = GAUSS_PEAK_NSIGMA;

    // Window variants for error estimation (gauss-window datasets only)
    double      gauss_nsigma_lo = -1;
    double      gauss_nsigma_hi = -1;
    double      peak_Nm1 = 0, tail_Nm1 = 0;
    double      peak_Np1 = 0, tail_Np1 = 0;
    double      width_nom = 0;
    double      width_Nm1 = 0;
    double      width_Np1 = 0;

    bool        active            = false;
    double      expo_draw_max     = -1;
    double      landau_nsigma     = 8.0;
    double      xaxis_max_override  = -1;
    double      compare_xaxis_max   = -1;
};

// ─────────────────────────────────────────────────────────────────────────────
// HELPERS
// ─────────────────────────────────────────────────────────────────────────────
static std::string trim(const std::string& s) {
    size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    size_t b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

static TString safeFilename(const std::string& label) {
    TString s = label.c_str();
    s.ReplaceAll(" ", "_");
    s.ReplaceAll("/", "_");
    return s;
}

static void histDataRange(TH1D* h, double& xlo, double& xhi,
                          double padFrac = 0.03, double xmax_override = -1)
{
    int first = h->FindFirstBinAbove(0);
    int last  = h->FindLastBinAbove(0);
    if (first < 1) first = 1;
    if (last  > h->GetNbinsX()) last = h->GetNbinsX();
    xlo = h->GetXaxis()->GetBinLowEdge(first);
    xhi = (xmax_override > 0) ? xmax_override
                               : h->GetXaxis()->GetBinUpEdge(last);
    double pad = (xhi - xlo) * padFrac;
    xlo -= pad;
    if (xmax_override <= 0) xhi += pad;
}

VoxelFit readVoxelFit(const std::string& path, int targetID)
{
    VoxelFit result;
    if (path.empty()) return result;
    std::ifstream fin(path);
    if (!fin.is_open()) { std::cerr << "  Cannot open CSV: " << path << "\n"; return result; }
    std::string line;
    bool header = true;
    while (std::getline(fin, line)) {
        if (header) { header = false; continue; }
        if (trim(line).empty()) continue;
        std::istringstream ss(line);
        std::string tok;
        std::vector<std::string> fields;
        while (std::getline(ss, tok, ',')) fields.push_back(trim(tok));
        if (fields.size() < 13) continue;
        int id = -1;
        try { id = std::stoi(fields[0]); } catch (...) { continue; }
        if (id != targetID) continue;
        try {
            result.voxel_id  = id;
            result.z_index   = std::stoi(fields[1]);
            std::string stat = fields[2];
            double edm = fields[3].empty() ? 1e9 : std::stod(fields[3]);
            result.good = (stat != "failed" && stat != "no_data" && edm < 1e-3);
            if (stat == "no_data") return result;
            if (result.good) {
                result.g_norm  = std::stod(fields[4]);
                result.g_mean  = std::stod(fields[5]);
                result.g_sigma = std::stod(fields[6]);
                result.l_norm  = std::stod(fields[8]);
                result.l_mpv   = std::stod(fields[9]);
                result.l_width = std::stod(fields[10]);
                result.e_c0    = std::stod(fields[11]);
                result.e_c1    = std::stod(fields[12]);
            }
            if (fields.size() >= 22 &&
                fields[17] != "failed" && fields[17] != "-1" && !fields[17].empty()) {
                double sg_edm = fields[18].empty() ? 1e9 : std::stod(fields[18]);
                if (sg_edm < 1e-3) {
                    result.sg_good  = true;
                    result.sg_norm  = std::stod(fields[19]);
                    result.sg_mean  = std::stod(fields[20]);
                    result.sg_sigma = std::stod(fields[21]);
                }
            }
        } catch (...) {
            std::cerr << "  [warn] parse error voxel " << targetID << " in " << path << "\n";
        }
        return result;
    }
    std::cerr << "  [warn] voxel " << targetID << " not found in " << path << "\n";
    return result;
}

TH1D* loadHist(const std::string& rootFile, const std::string& tag)
{
    if (rootFile.empty()) return nullptr;
    TFile* f = TFile::Open(rootFile.c_str());
    if (!f || f->IsZombie()) { std::cerr << "  Cannot open: " << rootFile << "\n"; return nullptr; }
    TH2D* h2d = nullptr; TH2F* h2f = nullptr;
    f->GetObject("hVoxelID_vs_Time", h2d);
    if (!h2d) f->GetObject("hVoxelID_vs_Time", h2f);
    TH2* h2 = h2d ? (TH2*)h2d : (TH2*)h2f;
    if (!h2) { std::cerr << "  hVoxelID_vs_Time not found\n"; f->Close(); return nullptr; }
    int ybin = h2->GetYaxis()->FindBin(TARGET_VOXEL);
    TH1D* h1 = (TH1D*)h2->ProjectionX(TString::Format("h1_%s", tag.c_str()), ybin, ybin, "e");
    if (!h1 || h1->GetEntries() == 0) {
        std::cerr << "  No data for voxel " << TARGET_VOXEL << " in " << rootFile << "\n";
        f->Close(); return nullptr;
    }
    h1->SetDirectory(0);
    f->Close();
    return h1;
}

// ─────────────────────────────────────────────────────────────────────────────
// HISTOGRAM INTEGRAL WITH SQRT(N) POISSON ERROR
//
// For an unweighted histogram ROOT sets BinError(i) = sqrt(N_i) by default,
// so summing errors in quadrature gives:
//   err = sqrt( sum_i BinError(i)^2 ) = sqrt( sum_i N_i ) = sqrt(integral)
//
// Using TH1::GetBinError rather than computing sqrt(content) directly is
// correct even for weighted fills, where ROOT stores the sum-of-weights-squared
// as the error.  For standard unweighted MC histograms the two are identical.
// ─────────────────────────────────────────────────────────────────────────────
double histIntegralWithError(TH1D* h, double x_lo, double x_hi,
                             double& err, bool excludeFirst = false)
{
    int bin_lo = std::max(h->GetXaxis()->FindBin(x_lo), 1);
    int bin_hi = std::min(h->GetXaxis()->FindBin(x_hi), h->GetNbinsX());
    if (excludeFirst) bin_lo = std::min(bin_lo + 1, bin_hi);
    if (bin_lo > bin_hi) { err = 0.0; return 0.0; }

    double sum   = 0.0;
    double sumsq = 0.0;
    for (int b = bin_lo; b <= bin_hi; ++b) {
        double e  = h->GetBinError(b);   // sqrt(N_i) for unweighted histograms
        sum   += h->GetBinContent(b);
        sumsq += e * e;
    }
    err = std::sqrt(sumsq);              // = sqrt(sum N_i)
    return sum;
}

// Convenience wrapper without error output
double histIntegral(TH1D* h, double x_lo, double x_hi, bool excludeFirst = false)
{
    double dummy = 0.0;
    return histIntegralWithError(h, x_lo, x_hi, dummy, excludeFirst);
}

// ─────────────────────────────────────────────────────────────────────────────
// PROPAGATED P/T ERROR
//   delta(P/T) = (P/T) * sqrt( (dP/P)^2 + (dT/T)^2 )
// Pass err_tail < 0 when no tail error is available (e/gamma Landau integral):
// only the peak term then contributes.
// Returns -1 if peak or tail is non-positive.
// ─────────────────────────────────────────────────────────────────────────────
double propagatePTError(double peak, double err_peak,
                        double tail, double err_tail)
{
    if (tail <= 0.0 || peak <= 0.0) return -1.0;
    double rel2 = (err_peak / peak) * (err_peak / peak);
    if (err_tail >= 0.0)
        rel2 += (err_tail / tail) * (err_tail / tail);
    return (peak / tail) * std::sqrt(rel2);
}

// ─────────────────────────────────────────────────────────────────────────────
// LANDAU TAIL INTEGRAL (electrons / photons only)
// No statistical error returned: covariance matrix not available.
// ─────────────────────────────────────────────────────────────────────────────
double landauTailIntegral(const VoxelFit& vf, double x_onset, double bin_width)
{
    TF1 fL("fL_tail_tmp", "[0]*TMath::Landau(x,[1],[2],0)", x_onset, LANDAU_TAIL_XMAX);
    fL.SetParameters(vf.l_norm, vf.l_mpv, vf.l_width);
    return fL.Integral(x_onset, LANDAU_TAIL_XMAX) / bin_width;
}

// ─────────────────────────────────────────────────────────────────────────────
// METHOD A: Landau/expo crossover
// ─────────────────────────────────────────────────────────────────────────────
std::pair<double,std::string> findExpoOnset(
    const VoxelFit& vf, double fit_min, double fit_max,
    double bin_width = BIN_WIDTH_NS_DEFAULT, int nsteps = 500000)
{
    double step = bin_width / 10.0;
    double landau_sig = (vf.g_norm > 0) ? vf.l_norm / vf.g_norm : 0.0;
    printf("    [A] l_norm/g_norm=%.4g  l_mpv=%.5f  l_width=%.5f\n",
           landau_sig, vf.l_mpv, vf.l_width);
    for (int i = 0; i <= nsteps; ++i) {
        double x     = vf.l_mpv + i * step;
        if (x > fit_max) break;
        double land  = vf.l_norm * TMath::Landau(x, vf.l_mpv, vf.l_width, kFALSE);
        double expon = std::exp(vf.e_c0 + vf.e_c1 * x);
        if (expon >= land) {
            printf("    [A] expo>=landau at x=%.5f ns\n", x);
            return {x, "Landau/expo crossover"};
        }
    }
    printf("    [A] crossover not found, using 5-sigma fallback\n");
    return {vf.g_mean + 5.0 * std::abs(vf.g_sigma), "fallback 5-sigma"};
}

// ─────────────────────────────────────────────────────────────────────────────
// METHOD B: Landau MPV + N*width
// ─────────────────────────────────────────────────────────────────────────────
std::pair<double,std::string> findLandauSigmaOnset(const VoxelFit& vf, double nsigma)
{
    double onset = vf.l_mpv + nsigma * std::abs(vf.l_width);
    printf("    [B] MPV=%.5f  width=%.5f  onset=%.5f ns  (MPV + %.0f*width)\n",
           vf.l_mpv, vf.l_width, onset, nsigma);
    return {onset, TString::Format("Landau MPV + %.0f#times width", nsigma).Data()};
}

// ─────────────────────────────────────────────────────────────────────────────
// drawDebugFitEPOnPad
// Core drawing logic shared by debug PNG and side-by-side comparison PNG.
// Displays Peak ± err_peak, Landau tail (no sigma), and P/T ± err_pt.
// err_tail_use < 0 → "no sigma" label for tail.
// ─────────────────────────────────────────────────────────────────────────────
void drawDebugFitEPOnPad(TPad* pMain, const Dataset& ds, const TString& sfx,
                         double x_onset_ov,
                         double peak_ov,   double tail_ov,
                         double err_peak_ov, double err_tail_ov,
                         double xaxis_max_ov = -1)
{
    const VoxelFit& vf = ds.fit;

    double x_onset_use  = (x_onset_ov  >= 0) ? x_onset_ov  : ds.x_onset;
    double peak_use     = (peak_ov     >= 0) ? peak_ov     : ds.peak;
    double tail_use     = (tail_ov     >= 0) ? tail_ov     : ds.tail;
    double err_peak_use = (err_peak_ov >= 0) ? err_peak_ov : ds.err_peak;
    // err_tail_ov is passed explicitly; caller supplies the correct per-method value
    double err_tail_use = err_tail_ov;

    pMain->cd();

    double x_lo, x_hi;
    double xaxis_eff = (xaxis_max_ov > 0) ? xaxis_max_ov : ds.xaxis_max_override;
    histDataRange(ds.hist, x_lo, x_hi, 0.03, xaxis_eff);

    double e_draw_max = (ds.expo_draw_max > 0) ? ds.expo_draw_max : ds.fit_max;

    TF1* fTot = nullptr;
    if (ds.expo_draw_max > 0) {
        fTot = new TF1("fTot"+sfx, "gaus(0)+landau(3)", x_lo, ds.fit_max);
        fTot->SetParameters(vf.g_norm,vf.g_mean,vf.g_sigma,vf.l_norm,vf.l_mpv,vf.l_width);
    } else {
        fTot = new TF1("fTot"+sfx, "gaus(0)+landau(3)+expo(6)", x_lo, ds.fit_max);
        fTot->SetParameters(vf.g_norm,vf.g_mean,vf.g_sigma,
                            vf.l_norm,vf.l_mpv,vf.l_width,vf.e_c0,vf.e_c1);
    }
    fTot->SetLineColor(kBlack); fTot->SetLineWidth(2);

    TF1* fG = new TF1("fG"+sfx, "gaus", x_lo, ds.fit_max);
    fG->SetParameters(vf.g_norm, vf.g_mean, vf.g_sigma);
    fG->SetLineColor(kGreen+2); fG->SetLineWidth(2);

    TF1* fL = new TF1("fL"+sfx, "[0]*TMath::Landau(x,[1],[2],0)", x_lo, ds.fit_max);
    fL->SetParameters(vf.l_norm, vf.l_mpv, vf.l_width);
    fL->SetLineColor(kMagenta+1); fL->SetLineWidth(2); fL->SetLineStyle(2);

    TF1* fE = new TF1("fE"+sfx, "expo", x_lo, e_draw_max);
    fE->SetParameters(vf.e_c0, vf.e_c1);
    fE->SetLineColor(kRed+1); fE->SetLineWidth(2); fE->SetLineStyle(2);

    TF1* fSG = nullptr;
    if (vf.sg_good) {
        fSG = new TF1("fSG"+sfx, "gaus", x_lo, ds.fit_max);
        fSG->SetParameters(vf.sg_norm, vf.sg_mean, vf.sg_sigma);
        fSG->SetLineColor(kCyan+1); fSG->SetLineWidth(3); fSG->SetLineStyle(1);
    }

    TH1D* hd = (TH1D*)ds.hist->Clone("hd"+sfx);
    hd->GetXaxis()->SetRangeUser(x_lo, x_hi);
    hd->SetLineColor(ds.colour); hd->SetFillColorAlpha(ds.colour, 0.18);
    hd->SetFillStyle(1001); hd->SetStats(0);
    hd->SetTitle(";Time (ns);Energy Deposited (MeV)");
    hd->GetXaxis()->SetTitleSize(0.05); hd->GetYaxis()->SetTitleSize(0.05);
    hd->GetYaxis()->SetTitleOffset(1.2); hd->GetXaxis()->SetTitleOffset(1.2);
    hd->GetXaxis()->SetLabelSize(0.05); hd->GetYaxis()->SetLabelSize(0.05);
    hd->Draw("HIST");

    double ymax     = hd->GetMaximum();
    double ymin_log = hd->GetMinimum(0.1);
    if (ymin_log <= 0) ymin_log = 0.1;

    // Peak shading
    TH1D* hPeak = (TH1D*)ds.hist->Clone("hPeak"+sfx);
    hPeak->GetXaxis()->SetRangeUser(x_lo, x_onset_use);
    hPeak->SetFillColorAlpha(kBlue, 0.18); hPeak->SetFillStyle(1001);
    hPeak->SetLineColorAlpha(kBlue, 0.0); hPeak->Draw("HIST SAME");

    // Tail shading (visual — actual tail is Landau integral to infinity)
    TH1D* hRTail = (TH1D*)ds.hist->Clone("hRTail"+sfx);
    hRTail->GetXaxis()->SetRangeUser(x_onset_use, x_hi);
    hRTail->SetFillColorAlpha(kRed, 0.18); hRTail->SetFillStyle(1001);
    hRTail->SetLineColorAlpha(kRed, 0.0); hRTail->Draw("HIST SAME");

    // Onset line
    TLine* vline = new TLine(x_onset_use, ymin_log*0.3, x_onset_use, ymax*5.0);
    vline->SetLineColor(kOrange+1); vline->SetLineWidth(2); vline->SetLineStyle(7);
    vline->Draw();
    TLatex* tex = new TLatex(x_onset_use + (x_hi-x_lo)*0.01, ymax*0.5,
        TString::Format("x_{onset}=%.4f", x_onset_use));
    tex->SetTextSize(0.045); tex->SetTextColor(kOrange+2); tex->Draw();

    // Info annotation with errors
    double ratio  = (tail_use > 0) ? peak_use / tail_use : -1.0;
    double err_pt = propagatePTError(peak_use, err_peak_use, tail_use, err_tail_use);

    TString peakStr  = TString::Format("Peak = %.3g #pm %.3g", peak_use, err_peak_use);
    TString tailStr  = (err_tail_use >= 0)
        ? TString::Format("Tail = %.3g #pm %.3g", tail_use, err_tail_use)
        : TString::Format("Tail = %.3g (Landau, no #sigma)", tail_use);
    TString ratioStr = (err_pt >= 0)
        ? TString::Format("P/T = %.1f #pm %.1f", ratio, err_pt)
        : TString::Format("P/T = %.1f", ratio);

    TLatex* info = new TLatex(0.02, 0.015,
        peakStr + "    " + tailStr + "    " + ratioStr);
    info->SetNDC(); info->SetTextSize(0.036); info->SetTextColor(kGray+2); info->Draw();

    fG->Draw("SAME"); fTot->Draw("SAME"); fL->Draw("SAME"); fE->Draw("SAME");
    if (fSG) fSG->Draw("SAME");

    hd->GetXaxis()->SetRangeUser(x_lo, x_hi);
    pMain->Update();

    TLegend* leg = new TLegend(0.76, 0.55, 0.99, 0.90);
    leg->SetBorderSize(0); leg->SetTextSize(0.038); leg->SetFillColorAlpha(0, 0.6);
    leg->SetFillStyle(1001);
    leg->AddEntry(fTot,   ds.expo_draw_max > 0 ? "Gaussian+Landau" : "Total fit", "l");
    leg->AddEntry(fG,     "Gaussian",           "l");
    if (fSG) leg->AddEntry(fSG, "Standalone G", "l");
    leg->AddEntry(fL,     "Landau",             "l");
    leg->AddEntry(fE,     "Expo",               "l");
    leg->AddEntry(vline,  "Onset",              "l");
    leg->AddEntry(hPeak,  "Peak region",        "f");
    leg->AddEntry(hRTail, "Tail (histo shade)", "f");
    leg->Draw();
}

void drawDebugFitEP(const Dataset& ds, const TString& outDir)
{
    TString safeLabel = safeFilename(ds.label);
    TString sfx       = "_dbg_" + safeLabel;

    TCanvas* c = new TCanvas(
        "cDebug_"+safeLabel,
        TString::Format("DEBUG Voxel %d %s", TARGET_VOXEL, ds.label.c_str()),
        1000, 600);

    TPad* pMain = new TPad("pMain_"+safeLabel, "", 0.0, 0.0, 1.0, 1.0);
    pMain->SetLeftMargin(0.14); pMain->SetRightMargin(0.04);
    pMain->SetBottomMargin(0.12); pMain->SetTopMargin(0.08);
    pMain->SetLogy(); pMain->Draw();

    drawDebugFitEPOnPad(pMain, ds, sfx,
                        ds.x_onset_A, ds.peak_A, ds.tail_A,
                        ds.err_peak_A, ds.err_tail_A);   // err_tail_A = -1

    TString pngOut = outDir + TString::Format("debug_fit_%s_voxel%d.png",
                                               safeLabel.Data(), TARGET_VOXEL);
    c->SaveAs(pngOut);
    printf("  [debug] %s\n", pngOut.Data());
    delete c;
}

// ─────────────────────────────────────────────────────────────────────────────
// DEBUG PNG — proton / carbon (standalone Gaussian window, histogram tail)
// Displays Peak ± err_peak, left tail ± sqrt(N), right tail ± sqrt(N),
// combined tail ± sqrt(N_lt + N_rt), and P/T ± propagated error.
// ─────────────────────────────────────────────────────────────────────────────
void drawDebugFitGauss(const Dataset& ds, const TString& outDir)
{
    const VoxelFit& vf = ds.fit;
    TString safeLabel  = safeFilename(ds.label);
    TString sfx        = "_dbg_" + safeLabel;

    TCanvas* c = new TCanvas(
        "cDebug_"+safeLabel,
        TString::Format("DEBUG Voxel %d %s", TARGET_VOXEL, ds.label.c_str()),
        1000, 600);

    TPad* pMain = new TPad("pMain_"+safeLabel, "", 0.0, 0.0, 1.0, 1.0);
    pMain->SetLeftMargin(0.14); pMain->SetRightMargin(0.04);
    pMain->SetBottomMargin(0.12); pMain->SetTopMargin(0.08);
    pMain->SetLogy(); pMain->Draw();
    pMain->cd();

    double x_lo, x_hi;
    histDataRange(ds.hist, x_lo, x_hi, 0.03, ds.xaxis_max_override);

    const bool isProton = (ds.label.find("Proton") != std::string::npos);

    double win_norm  = isProton ? vf.sg_norm  : vf.g_norm;
    double win_mean  = isProton ? vf.sg_mean  : vf.g_mean;
    double win_sigma = isProton ? vf.sg_sigma : vf.g_sigma;
    TF1* fWin = new TF1("fWin"+sfx, "gaus", x_lo, ds.fit_max);
    fWin->SetParameters(win_norm, win_mean, win_sigma);
    fWin->SetLineColor(kCyan+1); fWin->SetLineWidth(3); fWin->SetLineStyle(1);

    TF1* fRef = nullptr;
    if (isProton && ds.fit.good) {
        fRef = new TF1("fRef"+sfx, "gaus", x_lo, ds.fit_max);
        fRef->SetParameters(vf.g_norm, vf.g_mean, vf.g_sigma);
        fRef->SetLineColor(kGreen+2); fRef->SetLineWidth(2); fRef->SetLineStyle(2);
    } else if (!isProton && vf.sg_good) {
        fRef = new TF1("fRef"+sfx, "gaus", x_lo, ds.fit_max);
        fRef->SetParameters(vf.sg_norm, vf.sg_mean, vf.sg_sigma);
        fRef->SetLineColor(kGreen+2); fRef->SetLineWidth(2); fRef->SetLineStyle(2);
    }

    TF1* fTot = nullptr;
    TF1* fL   = nullptr;
    if (ds.fit.good) {
        fTot = new TF1("fTot"+sfx, "gaus(0)+landau(3)", x_lo, ds.fit_max);
        fTot->SetParameters(vf.g_norm,vf.g_mean,vf.g_sigma,vf.l_norm,vf.l_mpv,vf.l_width);
        fTot->SetLineColor(kBlack); fTot->SetLineWidth(2);

        fL = new TF1("fL"+sfx, "[0]*TMath::Landau(x,[1],[2],0)", x_lo, ds.fit_max);
        fL->SetParameters(vf.l_norm, vf.l_mpv, vf.l_width);
        fL->SetLineColor(kMagenta+1); fL->SetLineWidth(2); fL->SetLineStyle(2);
    }

    TH1D* hd = (TH1D*)ds.hist->Clone("hd_"+safeLabel);
    hd->GetXaxis()->SetRangeUser(x_lo, x_hi);
    hd->SetLineColor(ds.colour); hd->SetFillColorAlpha(ds.colour, 0.18);
    hd->SetFillStyle(1001); hd->SetStats(0);
    hd->SetTitle(";Time (ns);Energy Deposited (MeV)");
    hd->GetXaxis()->SetTitleSize(0.05); hd->GetYaxis()->SetTitleSize(0.05);
    hd->GetYaxis()->SetTitleOffset(1.2); hd->GetXaxis()->SetTitleOffset(1.2);
    hd->GetXaxis()->SetLabelSize(0.05); hd->GetYaxis()->SetLabelSize(0.05);
    hd->Draw("HIST");

    double ymax     = hd->GetMaximum();
    double ymin_log = hd->GetMinimum(0.1);
    if (ymin_log <= 0) ymin_log = 0.1;

    double half_win  = ds.x_onset - ds.x_peak_left;
    double shade_eps = 0.015 * half_win;

    TH1D* hLTail = (TH1D*)ds.hist->Clone("hLTail_"+safeLabel);
    hLTail->GetXaxis()->SetRangeUser(x_lo, ds.x_peak_left + shade_eps);
    hLTail->SetFillColorAlpha(kOrange+1, 0.25); hLTail->SetFillStyle(1001);
    hLTail->SetLineColorAlpha(kOrange+1, 0.0); hLTail->Draw("HIST SAME");

    TH1D* hPeak = (TH1D*)ds.hist->Clone("hPeak_"+safeLabel);
    hPeak->GetXaxis()->SetRangeUser(ds.x_peak_left + shade_eps,
                                    ds.x_onset     - shade_eps);
    hPeak->SetFillColorAlpha(kBlue, 0.18); hPeak->SetFillStyle(1001);
    hPeak->SetLineColorAlpha(kBlue, 0.0); hPeak->Draw("HIST SAME");

    TH1D* hRTail = (TH1D*)ds.hist->Clone("hRTail_"+safeLabel);
    hRTail->GetXaxis()->SetRangeUser(ds.x_onset + shade_eps, x_hi);
    hRTail->SetFillColorAlpha(kRed, 0.18); hRTail->SetFillStyle(1001);
    hRTail->SetLineColorAlpha(kRed, 0.0); hRTail->Draw("HIST SAME");

    TLine* vLeft = new TLine(ds.x_peak_left, ymin_log*0.3, ds.x_peak_left, ymax*5.0);
    vLeft->SetLineColor(kCyan+1); vLeft->SetLineWidth(2); vLeft->SetLineStyle(7);
    vLeft->Draw();
    TLatex* tleft = new TLatex(
        ds.x_peak_left - (x_hi-x_lo)*0.01, ymax*0.5,
        TString::Format("x_{left}=%.4f", ds.x_peak_left));
    tleft->SetTextSize(0.042); tleft->SetTextColor(kCyan+2);
    tleft->SetTextAlign(31); tleft->Draw();

    TLine* vRight = new TLine(ds.x_onset, ymin_log*0.3, ds.x_onset, ymax*5.0);
    vRight->SetLineColor(kOrange+1); vRight->SetLineWidth(2); vRight->SetLineStyle(7);
    vRight->Draw();
    TLatex* tright = new TLatex(
        ds.x_onset + (x_hi-x_lo)*0.01, ymax*0.5,
        TString::Format("x_{right}=%.4f", ds.x_onset));
    tright->SetTextSize(0.042); tright->SetTextColor(kOrange+2); tright->Draw();

    if (fTot) fTot->Draw("SAME");
    if (fL)   fL->Draw("SAME");
    if (fRef) fRef->Draw("SAME");
    fWin->Draw("SAME");

    hd->GetXaxis()->SetRangeUser(x_lo, x_hi);
    pMain->Update();

    // Re-compute left/right tail values with errors for display
    double err_lt = 0, err_rt = 0;
    double lt = histIntegralWithError(ds.hist, ds.fit_min, ds.x_peak_left, err_lt, false);
    double rt = histIntegralWithError(ds.hist, ds.x_onset, ds.fit_max,    err_rt, true);
    double ratio = (ds.tail > 0) ? ds.peak / ds.tail : -1.0;

    TLatex* info = new TLatex(0.02, 0.015,
        TString::Format(
            "Peak=%.3g#pm%.3g    L-tail=%.3g#pm%.3g    "
            "R-tail=%.3g#pm%.3g    P/T=%.1f#pm%.1f",
            ds.peak,  ds.err_peak,
            lt,       err_lt,
            rt,       err_rt,
            ratio,    ds.err_pt));
    info->SetNDC(); info->SetTextSize(0.033); info->SetTextColor(kGray+2); info->Draw();

    TLegend* leg = new TLegend(0.70, 0.52, 0.96, 0.90);
    leg->SetBorderSize(0); leg->SetTextSize(0.038); leg->SetFillColorAlpha(0, 0.6);
    leg->SetFillStyle(1001);
    if (fTot) leg->AddEntry(fTot, "Gaussian+Landau", "l");
    if (fL)   leg->AddEntry(fL,   "Landau",               "l");
    leg->AddEntry(fWin, isProton ? "Standalone Gauss (window)" : "Combo Gauss (window)", "l");
    if (fRef) leg->AddEntry(fRef, isProton ? "Gaussian" : "Standalone Gauss (ref)", "l");
    leg->AddEntry(vLeft, "Peak left",   "l");
    leg->AddEntry(vRight,"Peak right",  "l");
    leg->AddEntry(hPeak, "Peak region", "f");
    leg->AddEntry(hLTail,"Left tail",   "f");
    leg->AddEntry(hRTail,"Right tail",  "f");
    leg->Draw();

    TString pngOut = outDir + TString::Format("debug_fit_%s_voxel%d.png",
                                               safeLabel.Data(), TARGET_VOXEL);
    c->SaveAs(pngOut);
    printf("  [debug] %s\n", pngOut.Data());

    if (fTot) delete fTot;
    if (fL)   delete fL;
    if (fRef) delete fRef;
    delete fWin;
    delete c;
}

// ─────────────────────────────────────────────────────────────────────────────
// SIDE-BY-SIDE COMPARISON PNG (electrons / photons only)
// Each panel shows the per-method errors independently.
// ─────────────────────────────────────────────────────────────────────────────
void drawComparison(const Dataset& ds, const TString& outDir)
{
    TString safeLabel = safeFilename(ds.label);

    TCanvas* c = new TCanvas(
        "cComp_"+safeLabel,
        TString::Format("Method Comparison Voxel %d %s", TARGET_VOXEL, ds.label.c_str()),
        2000, 600);

    TPad* pA = new TPad("pA", "", 0.0, 0.0, 0.5, 1.0);
    TPad* pB = new TPad("pB", "", 0.5, 0.0, 1.0, 1.0);
    for (TPad* p : {pA, pB}) {
        p->SetLeftMargin(0.14); p->SetRightMargin(0.04);
        p->SetBottomMargin(0.12); p->SetTopMargin(0.08);
        p->SetLogy(); p->Draw();
    }

    // Left panel: Method A — uses Method A specific errors
    drawDebugFitEPOnPad(pA, ds, "_compA_"+safeLabel,
                        ds.x_onset_A, ds.peak_A, ds.tail_A,
                        ds.err_peak_A, ds.err_tail_A,   // err_tail_A = -1
                        ds.compare_xaxis_max);
    pA->cd();
    TLatex* titleA = new TLatex(0.5, 0.97, "Method A: Landau/expo crossover");
    titleA->SetNDC(); titleA->SetTextAlign(23); titleA->SetTextSize(0.045);
    titleA->SetTextColor(kGray+2); titleA->Draw();

    // Right panel: Method B — uses Method B specific errors
    drawDebugFitEPOnPad(pB, ds, "_compB_"+safeLabel,
                        ds.x_onset_B, ds.peak_B, ds.tail_B,
                        ds.err_peak_B, ds.err_tail_B,   // err_tail_B = -1
                        ds.compare_xaxis_max);
    pB->cd();
    TLatex* titleB = new TLatex(0.5, 0.97,
        TString::Format("Method B: Landau MPV + %.0f#times width", ds.landau_nsigma));
    titleB->SetNDC(); titleB->SetTextAlign(23); titleB->SetTextSize(0.045);
    titleB->SetTextColor(kGray+2); titleB->Draw();

    TString pngOut = outDir + TString::Format("compare_methods_%s_voxel%d.png",
                                               safeLabel.Data(), TARGET_VOXEL);
    c->SaveAs(pngOut);
    printf("  [compare] %s\n", pngOut.Data());
    delete c;
}

// ─────────────────────────────────────────────────────────────────────────────
// SUMMARY PLOT — bar chart with P/T error bars (electrons / photons only)
// Error bars show the propagated delta(P/T) = (P/T)*(dP/P).
// A note clarifies that the tail has no sqrt(N) error (Landau integral).
// ─────────────────────────────────────────────────────────────────────────────
void drawSummaryPlot(const std::vector<Dataset*>& active, const TString& outDir)
{
    std::vector<Dataset*> ep;
    for (auto* ds : active)
        if (!ds->use_gauss_peak) ep.push_back(ds);
    int n = (int)ep.size();
    if (n == 0) { printf("  [warn] no electron/photon datasets for summary\n"); return; }

    TCanvas* c = new TCanvas("cSummary",
        TString::Format("Voxel %d Peak/Tail", TARGET_VOXEL), 800, 650);
    c->SetLeftMargin(0.18); c->SetRightMargin(0.06);
    c->SetBottomMargin(0.22); c->SetTopMargin(0.14);
    c->cd();

    // Collect P/T values and errors
    std::vector<double> ratios(n), errors(n);
    double ymax_r = 0;
    for (int i = 0; i < n; ++i) {
        ratios[i] = (ep[i]->tail > 0) ? ep[i]->peak / ep[i]->tail : 0.0;
        errors[i] = (ep[i]->err_pt >= 0) ? ep[i]->err_pt : 0.0;
        double top = ratios[i] + errors[i];
        if (top > ymax_r) ymax_r = top;
    }

    // Frame histogram
    TH1F* hRatio = new TH1F("hRatio", ";;Peak/Tail (Landau integral)", n, 0, n);
    hRatio->SetStats(0);
    hRatio->GetYaxis()->SetTitleSize(0.055); hRatio->GetYaxis()->SetTitleOffset(1.4);
    hRatio->GetXaxis()->SetLabelSize(0.075); hRatio->GetXaxis()->SetLabelOffset(0.01);
    hRatio->SetBarWidth(0.6); hRatio->SetBarOffset(0.2);
    hRatio->SetMaximum(ymax_r * 1.40); hRatio->SetMinimum(0);
    for (int i = 0; i < n; ++i) {
        hRatio->GetXaxis()->SetBinLabel(i+1, ep[i]->label.c_str());
        hRatio->SetBinContent(i+1, ratios[i]);
    }
    hRatio->Draw("BAR2");

    // Coloured bars
    for (int i = 0; i < n; ++i) {
        TH1F* hB = new TH1F(TString::Format("hB%d", i), "", n, 0, n);
        hB->SetBinContent(i+1, ratios[i]); hB->SetBarWidth(0.6); hB->SetBarOffset(0.2);
        hB->SetFillColor(ep[i]->colour); hB->SetFillStyle(1001);
        hB->SetLineColor(kBlack); hB->SetLineWidth(1); hB->Draw("BAR2 SAME");
    }

    // TGraphErrors for error bars (centred in each bar)
    TGraphErrors* gr = new TGraphErrors(n);
    for (int i = 0; i < n; ++i) {
        gr->SetPoint(i, i + 0.5, ratios[i]);
        gr->SetPointError(i, 0.0, errors[i]);
    }
    gr->SetMarkerStyle(20); gr->SetMarkerSize(0.9);
    gr->SetMarkerColor(kBlack); gr->SetLineColor(kBlack); gr->SetLineWidth(2);
    gr->Draw("P SAME");

    // Value labels above bars
    for (int i = 0; i < n; ++i) {
        TString valStr = (ep[i]->err_pt >= 0)
            ? TString::Format("%.2f#pm%.2f", ratios[i], errors[i])
            : TString::Format("%.2f", ratios[i]);
        TLatex* v = new TLatex(i+0.5, ratios[i] + errors[i] + ymax_r*0.03, valStr);
        v->SetTextSize(0.040); v->SetTextAlign(21); v->SetTextColor(kBlack); v->Draw();
    }

    hRatio->Draw("AXIS SAME");

    // Footnote: explain what the errors are and what they are not
    TLatex* note = new TLatex(0.18, 0.94,
        "#splitline{Error bars: #delta(P/T) = (P/T) #times #delta_{peak}/peak  [sqrt(N) on peak only]}"
        "{Tail = Landau integral; fit covariance unavailable, no #sigma_{tail} assigned}");
    note->SetNDC(); note->SetTextSize(0.028); note->SetTextColor(kGray+2); note->Draw();

    TString pngOut = outDir + TString::Format("voxel%d_peak_tail_ratio.png", TARGET_VOXEL);
    c->SaveAs(pngOut);
    printf("PNG saved to: %s\n", pngOut.Data());
    delete c;
}

// ─────────────────────────────────────────────────────────────────────────────
// MAIN
// ─────────────────────────────────────────────────────────────────────────────
void peakTailRatio_voxel12194(
    const char* elec1Root  = "build/77MeV_electron/18_batch_1_77MeV_electron.root",
    const char* elec1CSV   = "on-beam_electron/gaussLandauExp/beamline_fit_results.csv",
    const char* elec1Label = "77MeV Electron",
    const char* elec2Root  = "build/10MeV_electron/final_100M_10MeV_electron.root",
    const char* elec2CSV   = "on-beam_electron/gaussLandauExp/beamline_fit_results_10.csv",
    const char* elec2Label = "10MeV Electron",
    const char* phot1Root  = "build/10MeV_gamma/final_100M_10MeV_gamma.root",
    const char* phot1CSV   = "on-beam/gaussLandauExp/beamline_fit_results.csv",
    const char* phot1Label = "10MeV Photon",
    const char* phot2Root  = "build/77MeV_gamma/10M_77MeV_gamma.root",
    const char* phot2CSV   = "on-beam/gaussLandauExp/beamline_fit_results_77.csv",
    const char* phot2Label = "77MeV Photon",
    const char* protonRoot  = "build/145MeV_proton/voxel12194_145MeV_proton.root",
    const char* protonCSV   = "on-beam_proton/gaussLandauExp/beamline_fit_results.csv",
    const char* protonLabel = "145MeV Proton",
    const char* carbonRoot  = "build/278MeVu_carbon/batch_1_278MeVu_carbon.root",
    const char* carbonCSV   = "on-beam_carbon/gaussLandauExp/beamline_fit_summary_carbon.csv",
    const char* carbonLabel = "278MeVu Carbon")
{
    gROOT->SetBatch(kTRUE);
    gErrorIgnoreLevel = kWarning;
    int z_index = TARGET_VOXEL - VOXEL_START;

    printf("════════════════════════════════════════════════════════════════════\n");
    printf("  Peak/Tail  Voxel %d (z=%d)\n", TARGET_VOXEL, z_index);
    printf("  Error model:\n");
    printf("    Histogram integrals : delta = sqrt(sum N_i)  [Poisson]\n");
    printf("    Combined tail (p/C) : delta = sqrt(delta_lt^2 + delta_rt^2)\n");
    printf("    Landau tail (e/g)   : no error (covariance not available)\n");
    printf("    P/T                 : delta(P/T) = (P/T)*sqrt((dP/P)^2+(dT/T)^2)\n");
    printf("                          For e/g: only (dP/P)^2 term contributes\n");
    printf("  Proton:  standalone Gaussian +/-%.0f*sg_sigma, histogram tail\n",
           GAUSS_PEAK_NSIGMA);
    printf("           x axis: first data bin to %.0f ns\n", PROTON_XAXIS_MAX);
    printf("  Carbon:  combo Gaussian +/-%.0f*g_sigma, histogram tail\n",
           GAUSS_PEAK_NSIGMA);
    printf("           x axis: data-driven\n");
    printf("  e / γ:   Peak  = histogram integral to x_onset\n");
    printf("           Tail  = Landau integral from x_onset to infinity\n");
    printf("           Method A = Landau/expo crossover\n");
    printf("           Method B = Landau MPV + N*width\n");
    printf("════════════════════════════════════════════════════════════════════\n\n");

    std::vector<Dataset> datasets = {
        { elec1Root,  elec1CSV,  elec1Label,  DATASET_COLOURS[0] },
        { elec2Root,  elec2CSV,  elec2Label,  DATASET_COLOURS[1] },
        { phot1Root,  phot1CSV,  phot1Label,  DATASET_COLOURS[2] },
        { phot2Root,  phot2CSV,  phot2Label,  DATASET_COLOURS[3] },
        { protonRoot, protonCSV, protonLabel, DATASET_COLOURS[4] },
        { carbonRoot, carbonCSV, carbonLabel, kMagenta+2         },
    };

    // indices: 0=77MeV e, 1=10MeV e, 2=10MeV γ, 3=77MeV γ, 4=proton, 5=carbon
    datasets[4].use_gauss_peak      = true;
    datasets[4].gauss_peak_nsigma   = 3.0;
    datasets[4].xaxis_max_override  = PROTON_XAXIS_MAX;

    datasets[5].use_gauss_peak      = true;
    datasets[5].gauss_peak_nsigma   = 5.0;

    datasets[4].gauss_nsigma_lo     = 2.5;
    datasets[4].gauss_nsigma_hi     = 3.5;
    datasets[5].gauss_nsigma_lo     = 4.5;
    datasets[5].gauss_nsigma_hi     = 5.5;

    datasets[0].expo_draw_max      = 6;
    datasets[3].expo_draw_max      = 6;
    datasets[0].compare_xaxis_max  = 7.0;
    datasets[3].compare_xaxis_max  = 7.0;
    datasets[0].landau_nsigma  = 40.0;
    datasets[1].landau_nsigma  = 10.0;
    datasets[2].landau_nsigma  = 20.0;
    datasets[3].landau_nsigma  = 6.0;

    // ── load and compute ──────────────────────────────────────────────────────
    for (auto& ds : datasets) {
        if (ds.rootFile.empty() || ds.csvFile.empty()) {
            printf("  %-20s  SKIPPED\n", ds.label.c_str()); continue;
        }
        printf("  Loading: %s\n", ds.label.c_str());
        ds.fit  = readVoxelFit(ds.csvFile, TARGET_VOXEL);
        ds.hist = loadHist(ds.rootFile, ds.label);

        if (!ds.hist) { printf("    [warn] histogram not loaded\n"); continue; }

        if (ds.label == protonLabel) {
            if (!ds.fit.sg_good) {
                printf("    [warn] standalone Gaussian not available — skipping\n");
                continue;
            }
        } else {
            if (!ds.fit.good) { printf("    [warn] no good combo fit\n"); continue; }
        }

        int firstBin  = ds.hist->FindFirstBinAbove(0);
        double firstT = ds.hist->GetXaxis()->GetBinLowEdge(firstBin);
        printf("    First data point: bin %d  t = %.5f ns\n", firstBin, firstT);

        ds.bin_width = ds.hist->GetXaxis()->GetBinWidth(1);
        int peak_bin = ds.hist->GetMaximumBin();
        int tail_end = std::min(ds.hist->GetNbinsX(), peak_bin + TAIL_BINS);
        ds.fit_max   = ds.hist->GetXaxis()->GetBinUpEdge(tail_end);
        ds.fit_min   = ds.hist->GetXaxis()->GetXmin();

        printf("    bin_width=%.4f ns  axis=[%.3f, %.3f] ns\n",
               ds.bin_width, ds.fit_min, ds.hist->GetXaxis()->GetXmax());

        // ── Gaussian window (proton / carbon) ─────────────────────────────────
        if (ds.use_gauss_peak) {
            bool isProton     = (ds.label == protonLabel);
            double peak_mean  = isProton ? ds.fit.sg_mean            : ds.fit.g_mean;
            double peak_sigma = isProton ? std::abs(ds.fit.sg_sigma)  : std::abs(ds.fit.g_sigma);
            double half       = ds.gauss_peak_nsigma * peak_sigma;

            ds.x_peak_left = peak_mean - half;
            ds.x_onset     = peak_mean + half;
            if (ds.x_peak_left < ds.fit_min) ds.x_peak_left = ds.fit_min;
            if (ds.x_onset     > ds.fit_max) ds.x_onset     = ds.fit_max;

            // Peak integral + sqrt(N) error
            ds.peak = histIntegralWithError(ds.hist, ds.x_peak_left, ds.x_onset,
                                            ds.err_peak, false);

            // Left and right tail integrals with independent sqrt(N) errors,
            // combined in quadrature: delta_tail = sqrt(delta_lt^2 + delta_rt^2)
            double err_lt = 0, err_rt = 0;
            double lt = histIntegralWithError(ds.hist, ds.fit_min,  ds.x_peak_left,
                                              err_lt, false);
            double rt = histIntegralWithError(ds.hist, ds.x_onset,  ds.fit_max,
                                              err_rt, true);
            ds.tail     = lt + rt;
            ds.err_tail = std::sqrt(err_lt*err_lt + err_rt*err_rt);

            // Propagated P/T error — both peak and tail errors available here
            ds.err_pt = propagatePTError(ds.peak, ds.err_peak, ds.tail, ds.err_tail);

            ds.onset_method = TString::Format(
                isProton ? "StandaloneG +/-%.0f*sg_sigma"
                         : "ComboG +/-%.0f*g_sigma",
                ds.gauss_peak_nsigma).Data();
            ds.x_onset_A  = ds.x_onset;
            ds.peak_A     = ds.peak;   ds.err_peak_A = ds.err_peak;
            ds.tail_A     = ds.tail;   ds.err_tail_A = ds.err_tail;
            ds.method_A   = ds.onset_method;

            printf("    source=%s  mean=%.5f  sigma=%.5f ns\n",
                   isProton ? "standalone_gauss" : "combo_gauss",
                   peak_mean, peak_sigma);
            printf("    gauss_peak_nsigma=%.1f\n", ds.gauss_peak_nsigma);
            printf("    peak window [%.5f, %.5f] ns\n", ds.x_peak_left, ds.x_onset);
            printf("    left  tail = %.0f  +/- %.1f  (sqrt(N))\n", lt,      err_lt);
            printf("    peak       = %.0f  +/- %.1f  (sqrt(N))\n", ds.peak, ds.err_peak);
            printf("    right tail = %.0f  +/- %.1f  (sqrt(N))\n", rt,      err_rt);
            printf("    total tail = %.0f  +/- %.1f  (quadrature)\n", ds.tail, ds.err_tail);
            printf("    P/T        = %.4f  +/- %.4f  (propagated)\n",
                   ds.tail > 0 ? ds.peak/ds.tail : -1.0, ds.err_pt);

            // N-1 / N+1 sigma window variants (window systematic, unchanged logic)
            auto gaussWindow = [&](double nsig) -> std::pair<double,double> {
                double lo = std::max(peak_mean - nsig*peak_sigma, ds.fit_min);
                double hi = std::min(peak_mean + nsig*peak_sigma, ds.fit_max);
                double dummy_e;
                double pk = histIntegralWithError(ds.hist, lo, hi, dummy_e, false);
                double tl = histIntegral(ds.hist, ds.fit_min, lo, false)
                          + histIntegral(ds.hist, hi, ds.fit_max, true);
                return {pk, tl};
            };
            double nsig_lo = (ds.gauss_nsigma_lo > 0) ? ds.gauss_nsigma_lo
                                                       : ds.gauss_peak_nsigma - 0.5;
            double nsig_hi = (ds.gauss_nsigma_hi > 0) ? ds.gauss_nsigma_hi
                                                       : ds.gauss_peak_nsigma + 0.5;
            auto [pk_nm1, tl_nm1] = gaussWindow(nsig_lo);
            auto [pk_np1, tl_np1] = gaussWindow(nsig_hi);
            ds.peak_Nm1  = pk_nm1; ds.tail_Nm1 = tl_nm1;
            ds.peak_Np1  = pk_np1; ds.tail_Np1 = tl_np1;
            ds.width_nom = ds.x_onset - ds.x_peak_left;
            ds.width_Nm1 = 2.0 * nsig_lo * peak_sigma;
            ds.width_Np1 = 2.0 * nsig_hi * peak_sigma;
            printf("    [N_lo=%.1f] peak=%.0f  tail=%.0f  P/T=%.4f\n",
                   nsig_lo, pk_nm1, tl_nm1,
                   tl_nm1 > 0 ? pk_nm1/tl_nm1 : -1.0);
            printf("    [N_hi=%.1f] peak=%.0f  tail=%.0f  P/T=%.4f\n",
                   nsig_hi, pk_np1, tl_np1,
                   tl_np1 > 0 ? pk_np1/tl_np1 : -1.0);

        // ── Landau/expo onset (electrons / photons) ───────────────────────────
        } else {
            double scan_max = (ds.expo_draw_max > 0) ? ds.expo_draw_max : ds.fit_max;

            // Method A
            auto [xA, mA] = findExpoOnset(ds.fit, ds.fit_min, scan_max, ds.bin_width);
            ds.x_onset_A  = xA;
            ds.method_A   = mA;
            // Peak: histogram integral with sqrt(N) error
            ds.peak_A     = histIntegralWithError(ds.hist, ds.fit_min, xA,
                                                  ds.err_peak_A, false);
            // Tail: Landau integral — no covariance available, err = -1
            ds.tail_A     = landauTailIntegral(ds.fit, xA, ds.bin_width);
            ds.err_tail_A = -1.0;
            double ptA    = ds.tail_A > 0 ? ds.peak_A / ds.tail_A : -1.0;
            double eptA   = propagatePTError(ds.peak_A, ds.err_peak_A,
                                             ds.tail_A, ds.err_tail_A);
            printf("    [A] x_onset=%.5f ns"
                   "  peak=%.0f+/-%.1f (sqrt(N))"
                   "  Landau tail=%.0f (no sigma)"
                   "  P/T=%.2f+/-%.2f\n",
                   xA, ds.peak_A, ds.err_peak_A, ds.tail_A, ptA, eptA);

            // Method B
            auto [xB, mB] = findLandauSigmaOnset(ds.fit, ds.landau_nsigma);
            xB            = std::max(ds.fit_min, std::min(xB, ds.fit_max));
            ds.x_onset_B  = xB;
            ds.method_B   = mB;
            ds.peak_B     = histIntegralWithError(ds.hist, ds.fit_min, xB,
                                                  ds.err_peak_B, false);
            ds.tail_B     = landauTailIntegral(ds.fit, xB, ds.bin_width);
            ds.err_tail_B = -1.0;
            double ptB    = ds.tail_B > 0 ? ds.peak_B / ds.tail_B : -1.0;
            double eptB   = propagatePTError(ds.peak_B, ds.err_peak_B,
                                             ds.tail_B, ds.err_tail_B);
            printf("    [B] x_onset=%.5f ns"
                   "  peak=%.0f+/-%.1f (sqrt(N))"
                   "  Landau tail=%.0f (no sigma)"
                   "  P/T=%.2f+/-%.2f\n",
                   xB, ds.peak_B, ds.err_peak_B, ds.tail_B, ptB, eptB);

            // Active values use Method A
            ds.x_onset      = ds.x_onset_A;
            ds.x_peak_left  = ds.fit_min;
            ds.peak         = ds.peak_A;
            ds.err_peak     = ds.err_peak_A;
            ds.tail         = ds.tail_A;
            ds.err_tail     = ds.err_tail_A;   // -1
            ds.err_pt       = propagatePTError(ds.peak, ds.err_peak,
                                               ds.tail, ds.err_tail);
            ds.onset_method = ds.method_A;
            ds.width_nom    = ds.x_onset_A - ds.fit_min;
            ds.width_Nm1    = std::min(ds.x_onset_A, ds.x_onset_B) - ds.fit_min;
            ds.width_Np1    = std::max(ds.x_onset_A, ds.x_onset_B) - ds.fit_min;
        }

        ds.active = true;
        double ratio = (ds.tail > 0) ? ds.peak / ds.tail : -1.0;
        printf("    Peak  = %.0f  +/- %.1f  (sqrt(N))\n", ds.peak, ds.err_peak);
        if (ds.err_tail >= 0)
            printf("    Tail  = %.0f  +/- %.1f  (sqrt(N), quadrature)\n",
                   ds.tail, ds.err_tail);
        else
            printf("    Tail  = %.0f  (Landau integral, no sigma)\n", ds.tail);
        printf("    P/T   = %.4f  +/- %.4f  (propagated)\n\n", ratio, ds.err_pt);
    }

    std::vector<Dataset*> active;
    for (auto& ds : datasets) if (ds.active) active.push_back(&ds);
    if (active.empty()) { std::cerr << "No active datasets.\n"; return; }

    TString outDir = "peak_tail_output/";
    gSystem->mkdir(outDir, kTRUE);

    // ── Print fit equations and error summary ─────────────────────────────────
    printf("\n════════════════════════════════════════════════════════════════════\n");
    printf("  Fit equations and error summary (voxel %d)\n", TARGET_VOXEL);
    printf("════════════════════════════════════════════════════════════════════\n");
    for (auto* ds : active) {
        const VoxelFit& vf = ds->fit;
        printf("\n  %s\n", ds->label.c_str());
        if (ds->use_gauss_peak) {
            bool isProton = (ds->label == protonLabel);
            if (isProton) {
                printf("    Standalone Gauss: norm=%.4g  mean=%.5f  sg_sigma=%.5f\n",
                       vf.sg_norm, vf.sg_mean, vf.sg_sigma);
            } else {
                printf("    Combo Gauss: norm=%.4g  mean=%.5f  g_sigma=%.5f\n",
                       vf.g_norm, vf.g_mean, vf.g_sigma);
                printf("    Landau: norm=%.4g  MPV=%.5f  width=%.5f\n",
                       vf.l_norm, vf.l_mpv, vf.l_width);
                if (vf.sg_good)
                    printf("    Standalone Gauss also available: mean=%.5f  sg_sigma=%.5f\n",
                           vf.sg_mean, vf.sg_sigma);
            }
            printf("    Peak window: [%.5f, %.5f] ns  (+/-%.1f*sigma)\n",
                   ds->x_peak_left, ds->x_onset, ds->gauss_peak_nsigma);
            printf("    Peak  = %.3g  +/- %.3g  (sqrt(N))\n",  ds->peak,  ds->err_peak);
            printf("    Tail  = %.3g  +/- %.3g  (sqrt(N) quadrature)\n",
                   ds->tail, ds->err_tail);
            printf("    P/T   = %.4f  +/- %.4f  (propagated)\n",
                   ds->tail > 0 ? ds->peak/ds->tail : -1.0, ds->err_pt);
        } else {
            if (ds->expo_draw_max > 0)
                printf("    f(t) = %.4g*Gaus(%.5f,%.5f) + %.4g*Landau(%.5f,%.5f)"
                       " + exp(%.4g+%.4g*t)  [expo drawn to %.1f ns]\n",
                       vf.g_norm,vf.g_mean,vf.g_sigma,
                       vf.l_norm,vf.l_mpv,vf.l_width,
                       vf.e_c0,vf.e_c1, ds->expo_draw_max);
            else
                printf("    f(t) = %.4g*Gaus(%.5f,%.5f) + %.4g*Landau(%.5f,%.5f)"
                       " + exp(%.4g+%.4g*t)\n",
                       vf.g_norm,vf.g_mean,vf.g_sigma,
                       vf.l_norm,vf.l_mpv,vf.l_width,
                       vf.e_c0,vf.e_c1);
            printf("    [A] onset=%.5f  peak=%.3g+/-%.3g  tail=%.3g (no sigma)"
                   "  P/T=%.4f+/-%.4f\n",
                   ds->x_onset_A, ds->peak_A, ds->err_peak_A, ds->tail_A,
                   ds->tail_A > 0 ? ds->peak_A/ds->tail_A : -1.0,
                   propagatePTError(ds->peak_A, ds->err_peak_A,
                                    ds->tail_A, ds->err_tail_A));
            printf("    [B] onset=%.5f  peak=%.3g+/-%.3g  tail=%.3g (no sigma)"
                   "  P/T=%.4f+/-%.4f\n",
                   ds->x_onset_B, ds->peak_B, ds->err_peak_B, ds->tail_B,
                   ds->tail_B > 0 ? ds->peak_B/ds->tail_B : -1.0,
                   propagatePTError(ds->peak_B, ds->err_peak_B,
                                    ds->tail_B, ds->err_tail_B));
        }
    }
    printf("\n════════════════════════════════════════════════════════════════════\n\n");

    // ── Plots ─────────────────────────────────────────────────────────────────
    printf("\nGenerating debug fit plots...\n");
    for (auto* ds : active) {
        if (ds->use_gauss_peak)
            drawDebugFitGauss(*ds, outDir);
        else
            drawDebugFitEP(*ds, outDir);
    }

    printf("\nGenerating side-by-side comparison plots (electrons/photons only)...\n");
    for (auto* ds : active)
        if (!ds->use_gauss_peak) drawComparison(*ds, outDir);

    printf("\nGenerating summary plot...\n");
    drawSummaryPlot(active, outDir);

    // ── CSV ───────────────────────────────────────────────────────────────────
    // err_tail = -1 means the tail is a Landau integral (no sqrt(N) error available).
    TString csvOut = outDir + TString::Format("voxel%d_peak_tail.csv", TARGET_VOXEL);
    std::ofstream csv(csvOut.Data());
    csv << "label,voxel_id,z_index,"
        << "x_onset_A_ns,peak_A,err_peak_A,tail_A,err_tail_A,PT_A,err_PT_A,"
        << "x_onset_B_ns,peak_B,err_peak_B,tail_B,err_tail_B,PT_B,err_PT_B,"
        << "peak_Nm1,tail_Nm1,PT_Nm1,peak_Np1,tail_Np1,PT_Np1,"
        << "width_nom,width_Nm1,width_Np1\n";
    for (auto* ds : active) {
        double ptA  = ds->tail_A > 0 ? ds->peak_A / ds->tail_A : -1.0;
        double eptA = propagatePTError(ds->peak_A, ds->err_peak_A,
                                       ds->tail_A, ds->err_tail_A);
        double ptB  = ds->tail_B > 0 ? ds->peak_B / ds->tail_B : -1.0;
        double eptB = propagatePTError(ds->peak_B, ds->err_peak_B,
                                       ds->tail_B, ds->err_tail_B);
        csv << ds->label << "," << TARGET_VOXEL << "," << z_index << ","
            << std::fixed << std::setprecision(6)
            << ds->x_onset_A  << ","
            << ds->peak_A     << "," << ds->err_peak_A << ","
            << ds->tail_A     << "," << ds->err_tail_A << ","  // -1 if Landau integral
            << ptA            << "," << eptA           << ","
            << ds->x_onset_B  << ","
            << ds->peak_B     << "," << ds->err_peak_B << ","
            << ds->tail_B     << "," << ds->err_tail_B << ","  // -1 if Landau integral
            << ptB            << "," << eptB           << ","
            << ds->peak_Nm1   << "," << ds->tail_Nm1   << ","
            << (ds->tail_Nm1 > 0 ? ds->peak_Nm1/ds->tail_Nm1 : -1.0) << ","
            << ds->peak_Np1   << "," << ds->tail_Np1   << ","
            << (ds->tail_Np1 > 0 ? ds->peak_Np1/ds->tail_Np1 : -1.0) << ","
            << ds->width_nom  << "," << ds->width_Nm1  << "," << ds->width_Np1 << "\n";
    }
    csv.close();
    printf("CSV saved to: %s\n", csvOut.Data());
    printf("════════════════════════════════════════════════════════════════════\n");
    printf("Done.  %d/%d datasets active.\n", (int)active.size(), (int)datasets.size());
}