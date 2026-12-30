#include <iostream>
#include <cmath>
#include <fstream>
#include <string>
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TFitResult.h"
#include "TFitResultPtr.h"
#include "TStyle.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TMath.h"
#include "Math/Minimizer.h"
#include "Math/Factory.h"
#include "Math/Functor.h"
#include "Math/QuantFuncMathCore.h"
#include <limits>
#include <memory>
#include "TLine.h"
#include "TLatex.h"
#include "../../src/style.h"

Double_t voigt(Double_t *x, Double_t *par)
{
    return (par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]));
}

TFile *OpenFile(const std::string &path);
template <typename T>
T *GetHisto(TFile *f, const std::string &name);

void fitTemplate2(const char *resultsFilePath = "paper6/results.root", const char *saveDir = "paper6", double ptCut = 9.0)
{
    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);

    TString inFilePath(resultsFilePath);
    TString savepath(saveDir);

    // Domain and exclusion window matching DoublePhiSpectra.C
    double fitLow = 2.42;
    double fitHigh = 2.90;
    double excLow = 2.63;
    double excHigh = 2.75;

    // Open output ROOT file from DoublePhiSpectra.C
    TFile *fInput = OpenFile(inFilePath.Data());
    if (!fInput)
        return;

    // Retrieve the templates and the native data histogram
    TH1D *h_N_SS = GetHisto<TH1D>(fInput, "twoPhi");
    TH1D *h_N_nonSS = GetHisto<TH1D>(fInput, "background");
    TH1D *h_Native = GetHisto<TH1D>(fInput, "native");

    if (!h_N_SS || !h_N_nonSS || !h_Native)
        return;

    // Clone native (1 MeV bins, 480 bins) and rebin by 8 -> 60 bins of 8 MeV
    TH1D *h_Data = (TH1D *)h_Native->Clone("h_Data");
    h_Data->Rebin(8);
    h_Data->GetXaxis()->SetRangeUser(fitLow, fitHigh);

    // =========================================================================
    // STEP 1: Fit Sideband Regions Exactly as in DoublePhiSpectra.C
    // =========================================================================

    auto buildSidebandGraph = [excLow, excHigh](TH1D *h) -> TGraphErrors *
    {
        auto side = new TGraphErrors;
        int nb = h->GetNbinsX();
        for (int i = 1; i <= nb; ++i)
        {
            if (h->GetBinContent(i) == 0 && h->GetBinError(i) == 0)
                continue;
            if (h->GetBinLowEdge(i) < excHigh - 1e-9 && h->GetBinLowEdge(i + 1) > excLow + 1e-9)
                continue;
            int k = side->GetN();
            side->SetPoint(k, h->GetBinCenter(i), h->GetBinContent(i));
            side->SetPointError(k, 0, h->GetBinError(i));
        }
        return side;
    };

    TGraphErrors *side_SS = buildSidebandGraph(h_N_SS);
    TGraphErrors *side_nonSS = buildSidebandGraph(h_N_nonSS);

    auto cheb3_DoublePhi = [](double *x, double *p) -> double
    {
        double t = (x[0] - 2.66) / 0.24;
        return p[0] + p[1] * t + p[2] * (2.0 * t * t - 1.0) + p[3] * (4.0 * t * t * t - 3.0 * t);
    };

    TF1 *f_SS_template = new TF1("f_SS_template", cheb3_DoublePhi, fitLow, fitHigh, 4);
    TF1 *f_nonSS_template = new TF1("f_nonSS_template", cheb3_DoublePhi, fitLow, fitHigh, 4);

    TFitResultPtr fit_SS(-1);
    if (side_SS->GetN() > 4)
        fit_SS = side_SS->Fit(f_SS_template, "ERMBSQN");
    f_SS_template->SetNpx(5000);

    TFitResultPtr fit_nonSS(-1);
    if (side_nonSS->GetN() > 4)
        fit_nonSS = side_nonSS->Fit(f_nonSS_template, "ERMBSQN");
    f_nonSS_template->SetNpx(5000);

    if (fit_SS.Get())
        std::cout << "Sideband SS status " << int(fit_SS) << " valid " << fit_SS->IsValid() << " covariance " << fit_SS->CovMatrixStatus() << std::endl;
    if (fit_nonSS.Get())
        std::cout << "Sideband non-SS status " << int(fit_nonSS) << " valid " << fit_nonSS->IsValid() << " covariance " << fit_nonSS->CovMatrixStatus() << std::endl;

    // Plot Step 1 Results using exact TGraph segments from DoublePhiSpectra.C
    TCanvas *cTemplates = new TCanvas("cTemplates", "Background Templates", 1280, 620);
    SetCanvasStyle(cTemplates, 0.15, 0.03, 0.05, 0.15);
    cTemplates->Divide(2, 1);

    auto makeSegment = [](TF1 *f, double x1, double x2, int nPts, Style_t lStyle, Width_t lWidth) -> TGraph *
    {
        auto gr = new TGraph(nPts);
        for (int k = 0; k < nPts; ++k)
        {
            double x = x1 + (x2 - x1) * k / (nPts - 1);
            gr->SetPoint(k, x, f->Eval(x));
        }
        gr->SetLineColor(kRed);
        gr->SetLineStyle(lStyle);
        gr->SetLineWidth(lWidth);
        gr->Draw("L SAME");
        return gr;
    };

    cTemplates->cd(1);
    gPad->SetLeftMargin(0.15);
    gPad->SetBottomMargin(0.15);
    gPad->SetRightMargin(0.05);
    gPad->SetTopMargin(0.10);

    h_N_SS->GetListOfFunctions()->Clear();
    h_N_SS->SetTitle("SS template (Chebyshev-3);M_{#phi#phi} (GeV/#it{c}^{2});selected N_{SS}");
    h_N_SS->SetMarkerStyle(24);
    h_N_SS->SetMarkerColor(kBlue + 1);
    h_N_SS->SetLineColor(kBlue + 1);
    SetHistoQA(h_N_SS);
    h_N_SS->SetTitle("SS template (Chebyshev-3)");
    h_N_SS->SetMaximum(h_N_SS->GetMaximum() * 1.5);
    h_N_SS->SetMinimum(h_N_SS->GetMinimum() * 0.7);
    h_N_SS->Draw("E1");

    auto gLeft_SS = makeSegment(f_SS_template, fitLow, excLow, 150, 1, 2);
    auto gRight_SS = makeSegment(f_SS_template, excHigh, fitHigh, 120, 1, 2);
    auto extrap_SS = makeSegment(f_SS_template, excLow, excHigh, 80, 3, 3);

    TLegend *leg = new TLegend(0.35, 0.75, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.033);
    leg->AddEntry(h_N_SS, "True #phi#phi (twoPhi)", "pe");
    leg->AddEntry(gLeft_SS, "Continuum: Chebyshev-3", "l");
    leg->AddEntry(extrap_SS, "Interpolation", "l");
    leg->Draw();

    cTemplates->cd(2);
    gPad->SetLeftMargin(0.15);
    gPad->SetBottomMargin(0.15);
    gPad->SetRightMargin(0.05);
    gPad->SetTopMargin(0.10);

    h_N_nonSS->GetListOfFunctions()->Clear();
    h_N_nonSS->SetTitle("Non-SS template (Chebyshev-3);M_{#phi#phi} (GeV/#it{c}^{2});selected N_{non-SS}");
    h_N_nonSS->SetMarkerStyle(25);
    h_N_nonSS->SetMarkerColor(kBlack);
    h_N_nonSS->SetLineColor(kBlack);
    SetHistoQA(h_N_nonSS);
    h_N_nonSS->SetTitle("Non-SS template (Chebyshev-3)");
    h_N_nonSS->Draw("E1");

    auto gLeft_nonSS = makeSegment(f_nonSS_template, fitLow, excLow, 150, 1, 2);
    auto gRight_nonSS = makeSegment(f_nonSS_template, excHigh, fitHigh, 120, 1, 2);
    auto extrap_nonSS = makeSegment(f_nonSS_template, excLow, excHigh, 80, 3, 3);

    TLegend *leg3 = new TLegend(0.45, 0.75, 0.88, 0.88);
    leg3->SetBorderSize(0);
    leg3->SetFillStyle(0);
    leg3->SetTextSize(0.033);
    leg3->AddEntry(h_N_nonSS, "#phi B + BB (background)", "pe");
    leg3->AddEntry(gLeft_nonSS, "Continuum: Chebyshev-3", "l");
    leg3->AddEntry(extrap_nonSS, "Interpolation", "l");
    leg3->Draw();

    // =========================================================================
    // STEP 2: Combine Templates to Fit Sidebands of Rebinned Native Data
    // =========================================================================

    auto total_bkg_sideband_func = [f_SS_template, f_nonSS_template, excLow, excHigh](double *x, double *p) -> double
    {
        double m = x[0];
        if (m > excLow && m < excHigh)
        {
            TF1::RejectPoint();
            return 0.0;
        }
        return p[0] * f_SS_template->Eval(m) + p[1] * f_nonSS_template->Eval(m);
    };

    auto total_bkg_full_func = [f_SS_template, f_nonSS_template](double *x, double *p) -> double
    {
        double m = x[0];
        return p[0] * f_SS_template->Eval(m) + p[1] * f_nonSS_template->Eval(m);
    };

    TF1 *f_TotalBkg_Sideband = new TF1("f_TotalBkg_Sideband", total_bkg_sideband_func, fitLow, fitHigh, 2);
    f_TotalBkg_Sideband->SetParameters(1.0, 1.0);
    f_TotalBkg_Sideband->SetParNames("scale_SS", "scale_nonSS");

    // Fit only on the sidebands (RejectPoint skips [2.63, 2.75])
    h_Data->Fit(f_TotalBkg_Sideband, "R0Q");

    TF1 *f_TotalBkg_Full = new TF1("f_TotalBkg_Full", total_bkg_full_func, fitLow, fitHigh, 2);
    f_TotalBkg_Full->SetParameters(f_TotalBkg_Sideband->GetParameters());
    f_TotalBkg_Full->SetLineColor(kRed);
    f_TotalBkg_Full->SetLineWidth(3);

    TF1 *f_SS_Component = new TF1("f_SS_Component", [f_SS_template](double *x, double *p)
                                  { return p[0] * f_SS_template->Eval(x[0]); }, fitLow, fitHigh, 1);
    f_SS_Component->SetParameter(0, f_TotalBkg_Sideband->GetParameter(0));
    f_SS_Component->SetLineColor(kBlue);
    f_SS_Component->SetLineStyle(3);

    TF1 *f_nonSS_Component = new TF1("f_nonSS_Component", [f_nonSS_template](double *x, double *p)
                                     { return p[0] * f_nonSS_template->Eval(x[0]); }, fitLow, fitHigh, 1);
    f_nonSS_Component->SetParameter(0, f_TotalBkg_Sideband->GetParameter(1));
    f_nonSS_Component->SetLineColor(kGreen + 2);
    f_nonSS_Component->SetLineStyle(7);

    // Plot Step 2 Results
    TCanvas *cBkgFit = new TCanvas("cBkgFit", "Total Background Fit", 720, 720);
    SetCanvasStyle(cBkgFit, 0.15, 0.03, 0.05, 0.15);
    h_Data->SetMarkerStyle(20);
    SetHistoQA(h_Data);
    h_Data->SetMinimum(0);
    h_Data->SetMaximum(h_Data->GetMaximum() * 1.5);
    h_Data->GetXaxis()->SetTitle("M_{#phi#phi} (GeV/#it{c}^{2})");
    h_Data->GetYaxis()->SetTitle(Form("Counts / (%.1f MeV/#it{c}^{2})", h_Data->GetBinWidth(1) * 1000));
    h_Data->GetXaxis()->SetNdivisions(505);
    h_Data->Draw("PE");

    f_TotalBkg_Full->Draw("SAME");
    f_SS_Component->SetLineWidth(3);
    f_SS_Component->Draw("SAME");
    f_nonSS_Component->SetLineWidth(3);
    f_nonSS_Component->Draw("SAME");

    TLegend *leg2 = new TLegend(0.55, 0.66, 0.88, 0.92);
    leg2->AddEntry((TObject *)0, Form("p_{T} > %.1f GeV/#it{c}", ptCut), "");
    leg2->AddEntry((TObject *)0, "#Delta#it{M}_{#phi} < 5 MeV/#it{c}^{2}", "");
    leg2->AddEntry(h_Data, "Data", "pe");
    leg2->AddEntry(f_TotalBkg_Full, "Total background", "l");
    leg2->AddEntry(f_SS_Component, "SS shape (twoPhi)", "l");
    leg2->AddEntry(f_nonSS_Component, "non-SS background", "l");
    leg2->SetBorderSize(0);
    leg2->SetFillStyle(0);
    leg2->Draw();
    // cBkgFit->SaveAs(Form("%s/BackgroundFit_pt%.1f.pdf", savepath.Data(), ptCut));

    // =========================================================================
    // STEP 3: Background Subtraction, Signal Extraction & PLR Significance
    // =========================================================================

    TH1D *h_Subtracted = (TH1D *)h_Data->Clone("h_Subtracted");
    h_Subtracted->SetTitle("Background-subtracted pair mass;#it{M}_{#phi#phi} (GeV/#it{c}^{2});Data - Background");

    for (int bin = 1; bin <= h_Data->GetNbinsX(); ++bin)
    {
        double binCenter = h_Data->GetBinCenter(bin);
        double dataVal = h_Data->GetBinContent(bin);
        double dataErr = h_Data->GetBinError(bin);

        double bkgVal = f_TotalBkg_Full->Eval(binCenter);

        h_Subtracted->SetBinContent(bin, dataVal - bkgVal);
        h_Subtracted->SetBinError(bin, dataErr);
    }

    TF1 *f_Signal = new TF1("f_Signal", voigt, fitLow, fitHigh, 4);
    f_Signal->SetParNames("N", "M", "#Sigma", "#Gamma");

    f_Signal->SetParameter(0, 1100.0);
    f_Signal->SetParameter(1, 2.6905);
    f_Signal->SetParLimits(1, 2.650, 2.730);

    f_Signal->FixParameter(2, 0.0127); // Resolution
    f_Signal->SetParameter(3, 0.019);
    f_Signal->SetParLimits(3, 0.008, 0.08); // width

    f_Signal->SetLineColor(kMagenta + 2);
    f_Signal->SetLineWidth(2);

    SetHistoQA(h_Subtracted);
    h_Subtracted->Fit(f_Signal, "RIEBMS0");

    double yield = f_Signal->GetParameter(0) / h_Subtracted->GetBinWidth(1);
    double yieldErr = f_Signal->GetParError(0) / h_Subtracted->GetBinWidth(1);
    double mass = f_Signal->GetParameter(1);
    double massErr = f_Signal->GetParError(1);
    double sigma = f_Signal->GetParameter(2);
    double width = f_Signal->GetParameter(3);
    double widthErr = f_Signal->GetParError(3);
    // double significance = yield / yieldErr;

    // -------------------------------------------------------------------------
    // Profile Likelihood Significance (Profiled scale_SS & scale_nonSS)
    // -------------------------------------------------------------------------
    const int bStart = h_Data->FindBin(fitLow + 1e-9);
    const int bEnd = h_Data->FindBin(fitHigh - 1e-9);
    const double fixedSigma = sigma;

    // Parameters: p[0]=N, p[1]=M, p[2]=Gamma, p[3]=scale_SS, p[4]=scale_nonSS
    auto poissonDeviance = [&](const double *p) -> double
    {
        const double N = p[0];
        const double M = p[1];
        const double Gamma = p[2];
        const double scaleSS = p[3];
        const double scaleNonSS = p[4];

        double dev = 0.0;
        for (int bin = bStart; bin <= bEnd; ++bin)
        {
            const double x = h_Data->GetBinCenter(bin);
            const double nObs = h_Data->GetBinContent(bin);
            const double bExp = scaleSS * f_SS_template->Eval(x) + scaleNonSS * f_nonSS_template->Eval(x);
            const double sExp = (N <= 0.0)       ? 0.0
                                : (Gamma <= 0.0) ? (N * TMath::Gaus(x - M, 0.0, fixedSigma, kTRUE))
                                                 : (N * TMath::Voigt(x - M, fixedSigma, Gamma));
            const double lambda = bExp + sExp;

            if (!(lambda > 0.0) || !std::isfinite(lambda))
                return 1e20;

            const double d = lambda - nObs;
            dev += (nObs > 0.0) ? 2.0 * (d - nObs * std::log1p(d / nObs)) : 2.0 * lambda;
        }
        return dev;
    };

    const double initScaleSS = std::max(0.0, f_TotalBkg_Sideband->GetParameter(0));
    const double initScaleNonSS = std::max(0.0, f_TotalBkg_Sideband->GetParameter(1));
    ROOT::Math::Functor objPLR(poissonDeviance, 5);

    // Null Hypothesis (H0): N = 0, profile scale_SS and scale_nonSS
    std::unique_ptr<ROOT::Math::Minimizer> minNull(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    minNull->SetFunction(objPLR);
    minNull->SetErrorDef(1.0);
    minNull->SetMaxFunctionCalls(10000);

    minNull->SetFixedVariable(0, "N", 0.0);
    minNull->SetFixedVariable(1, "M", mass);
    minNull->SetFixedVariable(2, "Gamma", width);
    minNull->SetLowerLimitedVariable(3, "scale_SS", initScaleSS, 0.01, 0.0);
    minNull->SetLowerLimitedVariable(4, "scale_nonSS", initScaleNonSS, 0.01, 0.0);

    bool nullOk = minNull->Minimize();
    double devNull = minNull->MinValue();
    double nullScaleSS = minNull->X()[3];
    double nullScaleNonSS = minNull->X()[4];

    // Signal + Background Hypothesis (H1): float N, M, Gamma, scale_SS, scale_nonSS
    std::unique_ptr<ROOT::Math::Minimizer> minSB(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    minSB->SetFunction(objPLR);
    minSB->SetErrorDef(1.0);
    minSB->SetMaxFunctionCalls(20000);

    minSB->SetLowerLimitedVariable(0, "N", std::max(0.0, f_Signal->GetParameter(0)), 10.0, 0.0);
    minSB->SetLimitedVariable(1, "M", f_Signal->GetParameter(1), 0.001, 2.650, 2.730);
    minSB->SetLimitedVariable(2, "Gamma", f_Signal->GetParameter(3), 0.001, 0.008, 0.080);
    minSB->SetLowerLimitedVariable(3, "scale_SS", nullScaleSS, 0.01, 0.0);
    minSB->SetLowerLimitedVariable(4, "scale_nonSS", nullScaleNonSS, 0.01, 0.0);

    bool sbOk = minSB->Minimize();
    minSB->Hesse();
    double devSB = minSB->MinValue();

    double deltaDev = std::max(0.0, devNull - devSB);
    double sigPLR = std::sqrt(deltaDev);
    double p0PLR = ROOT::Math::normal_cdf_c(sigPLR);

    // -------------------------------------------------------------------------
    // Plot Step 3 Results
    // -------------------------------------------------------------------------
    TCanvas *cSignal = new TCanvas("cSignal", "Signal Extraction", 720, 720);
    SetCanvasStyle(cSignal, 0.15, 0.05, 0.05, 0.13);

    SetHistoQA(h_Subtracted);
    h_Subtracted->SetMarkerStyle(20);
    h_Subtracted->SetMarkerSize(0.8);
    h_Subtracted->GetXaxis()->SetRangeUser(fitLow, fitHigh);
    h_Subtracted->GetYaxis()->SetRangeUser(-260, 590);
    h_Subtracted->GetXaxis()->SetNdivisions(505);
    h_Subtracted->Draw("PE");
    f_Signal->Draw("SAME");

    TF1 *f_Zero = new TF1("f_Zero", "0", fitLow, fitHigh);
    f_Zero->SetLineStyle(2);
    f_Zero->SetLineColor(kGray + 2);
    f_Zero->Draw("SAME");

    TLegend *legSig = new TLegend(0.12, 0.60, 0.45, 0.91);
    legSig->SetBorderSize(0);
    legSig->SetFillStyle(0);
    legSig->SetTextSize(0.03);
    legSig->AddEntry((TObject *)0, Form("#it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", ptCut), "");
    legSig->AddEntry((TObject *)0, Form("N = %.1f #pm %.1f", yield, yieldErr), "");
    legSig->AddEntry((TObject *)0, Form("M = %.4f #pm %.4f GeV/#it{c}^{2}", mass, massErr), "");
    legSig->AddEntry((TObject *)0, Form("#sigma = %.2f MeV/#it{c}^{2} (fixed)", sigma * 1000), "");
    legSig->AddEntry((TObject *)0, Form("#Gamma = %.1f #pm %.1f MeV/#it{c}^{2}", width * 1000, widthErr * 1000), "");
    // legSig->AddEntry((TObject *)0, Form("N/#sigma_{N} = %.2f#sigma", significance), "");
    legSig->AddEntry((TObject *)0, Form("p_{0}#minus value = %.2e", p0PLR), "");
    legSig->AddEntry((TObject *)0, Form("Significance (Z) = %.2f#sigma", sigPLR), "");
    legSig->Draw();

    TLegend *legSig2 = new TLegend(0.61, 0.78, 0.9, 0.9);
    legSig2->SetBorderSize(0);
    legSig2->SetFillStyle(0);
    legSig2->SetTextSize(0.03);
    legSig2->AddEntry(h_Subtracted, "Data - Background", "pe");
    legSig2->AddEntry(f_Signal, "Voigtian Fit", "l");
    legSig2->Draw();

    std::cout << "\n========== STEP 3 FIT RESULTS ==========" << std::endl;
    std::cout << "scale_SS (SB)     : " << f_TotalBkg_Sideband->GetParameter(0) << " +/- " << f_TotalBkg_Sideband->GetParError(0) << std::endl;
    std::cout << "scale_nonSS (SB)  : " << f_TotalBkg_Sideband->GetParameter(1) << " +/- " << f_TotalBkg_Sideband->GetParError(1) << std::endl;
    std::cout << "Yield (N_X)       : " << yield << " +/- " << yieldErr << std::endl;
    std::cout << "Mass (M_X)        : " << mass << " +/- " << massErr << " GeV/c^2" << std::endl;
    std::cout << "Width (Gamma_X)   : " << width << " +/- " << widthErr << " GeV/c^2" << std::endl;
    std::cout << "Sigma (Sigma_X)   : " << sigma << " GeV/c^2" << std::endl;
    // std::cout << "N / sigma_N       : " << significance << std::endl;
    std::cout << "\n========== PLR RESULTS (PROFILED SCALES) ==========" << std::endl;
    std::cout << "H0 status         : " << (nullOk ? "OK" : "FAILED")
              << " | scale_SS = " << nullScaleSS << ", scale_nonSS = " << nullScaleNonSS << std::endl;
    std::cout << "H1 status         : " << (sbOk ? "OK" : "FAILED")
              << " | scale_SS = " << minSB->X()[3] << " +/- " << minSB->Errors()[3]
              << ", scale_nonSS = " << minSB->X()[4] << " +/- " << minSB->Errors()[4] << std::endl;
    std::cout << "H1 Signal Yield   : " << minSB->X()[0] / h_Data->GetBinWidth(1)
              << " +/- " << minSB->Errors()[0] / h_Data->GetBinWidth(1) << std::endl;
    std::cout << "H1 Mass / Gamma   : " << minSB->X()[1] << " / " << minSB->X()[2] << " GeV/c^2" << std::endl;
    std::cout << "Deviance (H0)     : " << devNull << std::endl;
    std::cout << "Deviance (S+B)    : " << devSB << std::endl;
    std::cout << "Delta(-2lnL)      : " << deltaDev << std::endl;
    std::cout << "PLR Sig. (Z)      : " << sigPLR << " sigma" << std::endl;
    std::cout << "Local p0          : " << p0PLR << std::endl;
    std::cout << "===================================================" << std::endl;

    // cSignal->SaveAs("../../../output/doublePhi/LocalTests/TetraquarkFit/New/AfterBkgSubtraction/fitTemplate_ptVoigt.pdf");

    // =========================================================================
    // Intrinsic-width likelihood scan and 90% CL upper limit
    // (one-sided asymptotic, matching doublePhiOpti5Voigt_UL.cxx)
    // =========================================================================
    const double Q90 = 1.642374415149816; // [Phi^{-1}(0.90)]^2, one-sided asymptotic
    const double GMAX = 0.100;            // 100 MeV/c^2 in GeV/c^2
    const double GSTEP = 0.001;           // 1 MeV/c^2 step

    const double bestN = minSB->X()[0];
    const double bestM = minSB->X()[1];
    const double bestGamma = minSB->X()[2];
    const double bestScaleSS = minSB->X()[3];
    const double bestScaleNonSS = minSB->X()[4];
    const std::vector<double> bestPars = {bestN, bestM, bestGamma, bestScaleSS, bestScaleNonSS};

    struct WidthScanPoint
    {
        double gamma;     // GeV/c^2
        double delta2nll; // -2 Delta ln L
        bool ok;
        std::vector<double> pars;
    };

    // Build width grid: 0 to GMAX in steps of GSTEP, plus the best-fit width
    std::vector<double> widthGrid;
    for (int i = 0; i <= static_cast<int>(std::round(GMAX / GSTEP)); ++i)
        widthGrid.push_back(i * GSTEP);
    widthGrid.push_back(bestGamma);
    std::sort(widthGrid.begin(), widthGrid.end());
    widthGrid.erase(std::unique(widthGrid.begin(), widthGrid.end(),
                                [](double a, double b)
                                { return std::abs(a - b) < 1e-7; }),
                    widthGrid.end());

    auto runWidthScan = [&](bool fixedMass) -> std::vector<WidthScanPoint>
    {
        std::vector<WidthScanPoint> points;
        std::vector<double> prevPars = bestPars;
        bool hasPrev = false;

        std::cout << "Running " << (fixedMass ? "fixed-mass" : "profile")
                  << " width scan (" << widthGrid.size() << " points)..." << std::endl;

        for (size_t idx = 0; idx < widthGrid.size(); ++idx)
        {
            double g = widthGrid[idx];

            auto fitWithSeed = [&](const std::vector<double> &seed,
                                   double &outVal,
                                   std::vector<double> &outPars) -> bool
            {
                std::unique_ptr<ROOT::Math::Minimizer> minScan(
                    ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
                minScan->SetFunction(objPLR);
                minScan->SetErrorDef(1.0); // deviance is already -2 ln L
                minScan->SetMaxFunctionCalls(20000);

                minScan->SetLowerLimitedVariable(0, "N", std::max(0.0, seed[0]), 10.0, 0.0);
                if (fixedMass)
                    minScan->SetFixedVariable(1, "M", bestM);
                else
                    minScan->SetLimitedVariable(1, "M", seed[1], 0.001, 2.650, 2.750);
                minScan->SetFixedVariable(2, "Gamma", g);
                minScan->SetLowerLimitedVariable(3, "scale_SS", std::max(0.0, seed[3]), 0.01, 0.0);
                minScan->SetLowerLimitedVariable(4, "scale_nonSS", std::max(0.0, seed[4]), 0.01, 0.0);

                bool ok = minScan->Minimize() && std::isfinite(minScan->MinValue());
                if (ok)
                {
                    outVal = minScan->MinValue();
                    outPars = {minScan->X()[0], minScan->X()[1], minScan->X()[2],
                               minScan->X()[3], minScan->X()[4]};
                }
                return ok;
            };

            double minVal = 1e30;
            std::vector<double> savedPars(5, 0.0);
            const std::vector<double> &primarySeed = hasPrev ? prevPars : bestPars;

            bool ok = fitWithSeed(primarySeed, minVal, savedPars);
            if (!ok && hasPrev)
                ok = fitWithSeed(bestPars, minVal, savedPars);

            if (ok)
            {
                prevPars = savedPars;
                hasPrev = true;
            }

            // poissonDeviance is already -2 ln L (no factor of 2 needed here)
            double d2nll = ok ? (minVal - devSB)
                              : std::numeric_limits<double>::quiet_NaN();
            points.push_back({g, d2nll, ok, savedPars});

            if (idx % 10 == 0 || idx == widthGrid.size() - 1)
                std::cout << "  [" << idx + 1 << "/" << widthGrid.size()
                          << "] Gamma = " << g * 1000.0
                          << " MeV, d2nll = " << d2nll
                          << ", ok = " << ok << std::endl;
        }
        return points;
    };

    auto isScanValid = [](const std::vector<WidthScanPoint> &pts) -> bool
    {
        for (const auto &pt : pts)
        {
            if (!pt.ok || pt.delta2nll < -0.005)
                return false;
        }
        return true;
    };

    // Uppermost crossing of -2 Delta ln L = Q90 to the right of bestGamma
    auto computeUpperLimit = [&](const std::vector<WidthScanPoint> &pts) -> double
    {
        if (!isScanValid(pts) || pts.empty() || pts.back().delta2nll <= Q90)
            return std::numeric_limits<double>::quiet_NaN();

        double limit = std::numeric_limits<double>::quiet_NaN();
        for (size_t i = 1; i < pts.size(); ++i)
        {
            const auto &a = pts[i - 1];
            const auto &b = pts[i];
            if (b.gamma <= bestGamma)
                continue;
            if (a.delta2nll <= Q90 && b.delta2nll > Q90)
            {
                limit = a.gamma + (b.gamma - a.gamma) *
                                      (Q90 - a.delta2nll) / (b.delta2nll - a.delta2nll);
            }
        }
        return limit;
    };

    std::vector<WidthScanPoint> scanProf = runWidthScan(false); // mass profiled
    std::vector<WidthScanPoint> scanFixed = runWidthScan(true); // mass fixed at bestM

    bool profValid = isScanValid(scanProf);
    bool fixedValid = isScanValid(scanFixed);
    double ulProf = computeUpperLimit(scanProf);   // GeV/c^2
    double ulFixed = computeUpperLimit(scanFixed); // GeV/c^2

    std::cout << "\n==========================================" << std::endl;
    std::cout << "   WIDTH UPPER LIMIT (90% CL, one-sided)" << std::endl;
    std::cout << "==========================================" << std::endl;
    std::cout << "Profile scan valid        = " << profValid << std::endl;
    std::cout << "Fixed-mass valid          = " << fixedValid << std::endl;
    std::cout << "90% CL UL (mass profiled) = " << ulProf * 1000.0 << " MeV/c^2" << std::endl;
    std::cout << "90% CL UL (mass fixed)    = " << ulFixed * 1000.0 << " MeV/c^2" << std::endl;
    std::cout << "==========================================" << std::endl;

    // Save graphs & CSV
    TGraph *gWidthProf = new TGraph();
    TGraph *gWidthFixed = new TGraph();
    std::ofstream csvProf(Form("%s/gammaProfile.csv", savepath.Data()));
    csvProf << "gamma_GeV,sigma_fixed_GeV,delta2nll_massProfiled,ok_massProfiled,delta2nll_massFixed,ok_massFixed\n";

    for (size_t i = 0; i < widthGrid.size(); ++i)
    {
        if (scanProf[i].ok && scanProf[i].delta2nll >= -0.005)
            gWidthProf->SetPoint(gWidthProf->GetN(), scanProf[i].gamma * 1000.0, std::max(0.0, scanProf[i].delta2nll));
        if (scanFixed[i].ok && scanFixed[i].delta2nll >= -0.005)
            gWidthFixed->SetPoint(gWidthFixed->GetN(), scanFixed[i].gamma * 1000.0, std::max(0.0, scanFixed[i].delta2nll));

        csvProf << widthGrid[i] << "," << fixedSigma << ","
                << scanProf[i].delta2nll << "," << scanProf[i].ok << ","
                << scanFixed[i].delta2nll << "," << scanFixed[i].ok << "\n";
    }
    csvProf.close();

    // Plot matching doublePhiOpti5Voigt_UL.cxx style
    TCanvas *cWidthScan = new TCanvas("cWidthScan", "Width Likelihood Scan", 720, 720);
    SetCanvasStyle(cWidthScan, 0.15, 0.04, 0.06, 0.15);

    TH1F *hFrameSingle = cWidthScan->DrawFrame(0.0, 0.0, GMAX * 1000.0, 10.0);
    hFrameSingle->SetTitle(";Intrinsic width #Gamma (MeV/#it{c}^{2});-2#Delta ln #it{L}");
    hFrameSingle->GetXaxis()->SetTitleSize(0.045);
    hFrameSingle->GetYaxis()->SetTitleSize(0.045);
    hFrameSingle->GetYaxis()->SetTitleOffset(1.4);

    gWidthFixed->SetLineColor(kBlack);
    gWidthFixed->SetLineWidth(2);
    gWidthFixed->Draw("L SAME");

    gWidthProf->SetLineColor(kBlue + 1);
    gWidthProf->SetLineWidth(2);
    gWidthProf->SetLineStyle(2);
    gWidthProf->Draw("L SAME");

    TLine *lineQ90 = new TLine(0.0, Q90, GMAX * 1000.0, Q90);
    lineQ90->SetLineColor(kRed + 1);
    lineQ90->SetLineStyle(2);
    lineQ90->SetLineWidth(2);
    lineQ90->Draw();

    if (std::isfinite(ulFixed))
    {
        TLine *lineULFixed = new TLine(ulFixed * 1000.0, 0.0, ulFixed * 1000.0, Q90);
        lineULFixed->SetLineColor(kBlack);
        lineULFixed->SetLineStyle(3);
        lineULFixed->SetLineWidth(2);
        lineULFixed->Draw();
    }
    if (std::isfinite(ulProf))
    {
        TLine *lineULProf = new TLine(ulProf * 1000.0, 0.0, ulProf * 1000.0, Q90);
        lineULProf->SetLineColor(kBlue + 1);
        lineULProf->SetLineStyle(3);
        lineULProf->SetLineWidth(2);
        lineULProf->Draw();
    }

    TLegend *legWidth = new TLegend(0.18, 0.78, 0.70, 0.90);
    legWidth->SetBorderSize(0);
    legWidth->SetFillStyle(0);
    legWidth->SetTextFont(42);
    legWidth->SetTextSize(0.03);
    legWidth->AddEntry(gWidthFixed, Form("Mass fixed at %.1f MeV/#it{c}^{2}", bestM * 1000.0), "l");
    legWidth->AddEntry(gWidthProf, "Mass profiled (2.65 - 2.75 GeV/#it{c}^{2})", "l");
    legWidth->AddEntry(lineQ90, "90% CL (one-sided, asymptotic)", "l");
    legWidth->Draw();

    TLatex *latW = new TLatex();
    latW->SetNDC();
    latW->SetTextFont(42);
    latW->SetTextSize(0.03);
    if (std::isfinite(ulFixed))
        latW->DrawLatex(0.20, 0.73, Form("#Gamma < %.1f MeV/#it{c}^{2} (90%% CL, fixed mass)", ulFixed * 1000.0));
    if (std::isfinite(ulProf))
        latW->DrawLatex(0.20, 0.68, Form("#Gamma < %.1f MeV/#it{c}^{2} (90%% CL, mass profiled)", ulProf * 1000.0));

    cWidthScan->Update();
    // cWidthScan->SaveAs("../../../output/doublePhi/LocalTests/TetraquarkFit/New/AfterBkgSubtraction/UL.pdf");

    // // =========================================================================
    // // STEP 3: Background Subtraction, Signal Extraction & PLR (4-Panel Voigtian)
    // // =========================================================================

    // TH1D *h_Subtracted = (TH1D *)h_Data->Clone("h_Subtracted");
    // h_Subtracted->SetTitle("Background-subtracted pair mass;M_{#phi#phi} (GeV/#it{c}^{2});data - background");

    // for (int bin = 1; bin <= h_Data->GetNbinsX(); ++bin)
    // {
    //     double binCenter = h_Data->GetBinCenter(bin);
    //     double dataVal = h_Data->GetBinContent(bin);
    //     double dataErr = h_Data->GetBinError(bin);

    //     double bkgVal = f_TotalBkg_Full->Eval(binCenter);

    //     h_Subtracted->SetBinContent(bin, dataVal - bkgVal);
    //     h_Subtracted->SetBinError(bin, dataErr);
    // }

    // // 4 Fit ranges:
    // // Panel 1 (top-left):     2.42 - 2.90 GeV/c^2
    // // Panel 2 (top-right):    2.42 - 2.82 GeV/c^2
    // // Panel 3 (bottom-left):  2.50 - 2.90 GeV/c^2
    // // Panel 4 (bottom-right): 2.50 - 2.82 GeV/c^2
    // const int nRanges = 4;
    // double rangeLow[nRanges] = {2.42, 2.42, 2.50, 2.50};
    // double rangeHigh[nRanges] = {2.90, 2.82, 2.90, 2.82};

    // const double initScaleSS = std::max(0.0, f_TotalBkg_Sideband->GetParameter(0));
    // const double initScaleNonSS = std::max(0.0, f_TotalBkg_Sideband->GetParameter(1));

    // TCanvas *cSignal = new TCanvas("cSignal", "Signal Extraction (4 Fit Ranges)", 1280, 1100);
    // cSignal->Divide(2, 2);

    // std::vector<TF1 *> f_Signals(nRanges, nullptr);

    // std::cout << "\n========== STEP 3 FIT RESULTS (4 RANGES) ==========" << std::endl;
    // std::cout << "scale_SS (SB)  : " << f_TotalBkg_Sideband->GetParameter(0) << " +/- " << f_TotalBkg_Sideband->GetParError(0) << std::endl;
    // std::cout << "scale_nonSS(SB): " << f_TotalBkg_Sideband->GetParameter(1) << " +/- " << f_TotalBkg_Sideband->GetParError(1) << std::endl;

    // for (int i = 0; i < nRanges; ++i)
    // {
    //     cSignal->cd(i + 1);
    //     gPad->SetLeftMargin(0.15);
    //     gPad->SetRightMargin(0.05);
    //     gPad->SetTopMargin(0.11); // Slightly larger top margin for the title banner
    //     gPad->SetBottomMargin(0.13);

    //     TH1D *h_Sub_Panel = (TH1D *)h_Subtracted->Clone(Form("h_Sub_Panel_%d", i));
    //     SetHistoQA(h_Sub_Panel);

    //     // Highlight the fit range prominently at the top of each panel
    //     h_Sub_Panel->SetTitle(Form("Fit Range: %.2f #minus %.2f GeV/#it{c}^{2};#it{M}_{#phi#phi} (GeV/#it{c}^{2});Data - Background",
    //                                rangeLow[i], rangeHigh[i]));
    //     gStyle->SetTitleFontSize(0.048);
    //     gStyle->SetTitleColor(kBlue + 2, "t");

    //     h_Sub_Panel->SetMarkerStyle(20);
    //     h_Sub_Panel->SetMarkerSize(0.8);
    //     h_Sub_Panel->GetXaxis()->SetRangeUser(fitLow, fitHigh);
    //     h_Sub_Panel->GetYaxis()->SetRangeUser(-260, 590);
    //     h_Sub_Panel->GetXaxis()->SetNdivisions(505);
    //     h_Sub_Panel->SetLineWidth(1);
    //     h_Sub_Panel->Draw("PE");

    //     TF1 *f_Fit = new TF1(Form("f_Signal_%d", i), voigt, rangeLow[i], rangeHigh[i], 4);
    //     f_Fit->SetParNames("N", "M", "#Sigma", "#Gamma");

    //     f_Fit->SetParameter(0, 1500.0);
    //     f_Fit->SetParameter(1, 2.6905);
    //     f_Fit->SetParLimits(1, 2.650, 2.730);

    //     f_Fit->FixParameter(2, 0.0127); // Resolution
    //     f_Fit->SetParameter(3, 0.015);
    //     f_Fit->SetParLimits(3, 0.008, 0.08); // Width

    //     f_Fit->SetLineColor(kMagenta + 2);
    //     f_Fit->SetLineWidth(2);

    //     h_Sub_Panel->Fit(f_Fit, "RIEBMS0");
    //     f_Fit->Draw("SAME");
    //     f_Signals[i] = f_Fit;

    //     // Zero baseline
    //     TF1 *f_Zero = new TF1(Form("f_Zero_%d", i), "0", fitLow, fitHigh);
    //     f_Zero->SetLineStyle(2);
    //     f_Zero->SetLineColor(kGray + 2);
    //     f_Zero->Draw("SAME");

    //     // Vertical dashed lines marking the fit boundaries
    //     TLine *lineLow = new TLine(rangeLow[i], -260, rangeLow[i], 590);
    //     lineLow->SetLineColor(kBlue + 1);
    //     lineLow->SetLineStyle(7);
    //     lineLow->SetLineWidth(1);
    //     // lineLow->Draw("SAME");

    //     TLine *lineHigh = new TLine(rangeHigh[i], -260, rangeHigh[i], 590);
    //     lineHigh->SetLineColor(kBlue + 1);
    //     lineHigh->SetLineStyle(7);
    //     lineHigh->SetLineWidth(1);
    //     // lineHigh->Draw("SAME");

    //     double yield = f_Fit->GetParameter(0) / h_Sub_Panel->GetBinWidth(1);
    //     double yieldErr = f_Fit->GetParError(0) / h_Sub_Panel->GetBinWidth(1);
    //     double mass = f_Fit->GetParameter(1);
    //     double massErr = f_Fit->GetParError(1);
    //     double sigma = f_Fit->GetParameter(2);
    //     double width = f_Fit->GetParameter(3);
    //     double widthErr = f_Fit->GetParError(3);
    //     double significance = yield / yieldErr;

    //     // ---------------------------------------------------------------------
    //     // Profile Likelihood Significance for this panel's fit range
    //     // ---------------------------------------------------------------------
    //     const int bStart = h_Data->FindBin(rangeLow[i] + 1e-9);
    //     const int bEnd = h_Data->FindBin(rangeHigh[i] - 1e-9);
    //     const double fixedSigma = sigma;

    //     // Parameters: p[0]=N, p[1]=M, p[2]=Gamma, p[3]=scale_SS, p[4]=scale_nonSS
    //     auto poissonDeviance = [&](const double *p) -> double
    //     {
    //         const double N = p[0];
    //         const double M = p[1];
    //         const double Gamma = p[2];
    //         const double scaleSS = p[3];
    //         const double scaleNonSS = p[4];

    //         double dev = 0.0;
    //         for (int bin = bStart; bin <= bEnd; ++bin)
    //         {
    //             const double x = h_Data->GetBinCenter(bin);
    //             const double nObs = h_Data->GetBinContent(bin);
    //             const double bExp = scaleSS * f_SS_template->Eval(x) + scaleNonSS * f_nonSS_template->Eval(x);
    //             const double sExp = (N > 0.0) ? (N * TMath::Voigt(x - M, fixedSigma, Gamma)) : 0.0;
    //             const double lambda = bExp + sExp;

    //             if (!(lambda > 0.0) || !std::isfinite(lambda))
    //                 return 1e20;

    //             const double d = lambda - nObs;
    //             dev += (nObs > 0.0) ? 2.0 * (d - nObs * std::log1p(d / nObs)) : 2.0 * lambda;
    //         }
    //         return dev;
    //     };

    //     ROOT::Math::Functor objPLR(poissonDeviance, 5);

    //     // Null Hypothesis (H0): N = 0, profile scale_SS and scale_nonSS
    //     std::unique_ptr<ROOT::Math::Minimizer> minNull(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    //     minNull->SetFunction(objPLR);
    //     minNull->SetErrorDef(1.0);
    //     minNull->SetMaxFunctionCalls(10000);

    //     minNull->SetFixedVariable(0, "N", 0.0);
    //     minNull->SetFixedVariable(1, "M", mass);
    //     minNull->SetFixedVariable(2, "Gamma", width);
    //     minNull->SetLowerLimitedVariable(3, "scale_SS", initScaleSS, 0.01, 0.0);
    //     minNull->SetLowerLimitedVariable(4, "scale_nonSS", initScaleNonSS, 0.01, 0.0);

    //     bool nullOk = minNull->Minimize();
    //     double devNull = minNull->MinValue();
    //     double nullScaleSS = minNull->X()[3];
    //     double nullScaleNonSS = minNull->X()[4];

    //     // Signal + Background Hypothesis (H1): float N, M, Gamma, scale_SS, scale_nonSS
    //     std::unique_ptr<ROOT::Math::Minimizer> minSB(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    //     minSB->SetFunction(objPLR);
    //     minSB->SetErrorDef(1.0);
    //     minSB->SetMaxFunctionCalls(20000);

    //     minSB->SetLowerLimitedVariable(0, "N", std::max(0.0, f_Fit->GetParameter(0)), 10.0, 0.0);
    //     minSB->SetLimitedVariable(1, "M", f_Fit->GetParameter(1), 0.001, 2.650, 2.730);
    //     minSB->SetLimitedVariable(2, "Gamma", f_Fit->GetParameter(3), 0.001, 0.008, 0.080);
    //     minSB->SetLowerLimitedVariable(3, "scale_SS", nullScaleSS, 0.01, 0.0);
    //     minSB->SetLowerLimitedVariable(4, "scale_nonSS", nullScaleNonSS, 0.01, 0.0);

    //     bool sbOk = minSB->Minimize();
    //     minSB->Hesse();
    //     double devSB = minSB->MinValue();

    //     double deltaDev = std::max(0.0, devNull - devSB);
    //     double sigPLR = std::sqrt(deltaDev);
    //     double p0PLR = ROOT::Math::normal_cdf_c(sigPLR);

    //     // ---------------------------------------------------------------------
    //     // Legend & Console Printout
    //     // ---------------------------------------------------------------------
    //     TLegend *legSig = new TLegend(0.17, 0.55, 0.55, 0.87);
    //     legSig->SetBorderSize(0);
    //     legSig->SetFillStyle(0);
    //     legSig->SetTextSize(0.030);
    //     legSig->AddEntry((TObject *)0, Form("#it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", ptCut), "");
    //     legSig->AddEntry((TObject *)0, Form("N = %.1f #pm %.1f", yield, yieldErr), "");
    //     legSig->AddEntry((TObject *)0, Form("M = %.4f #pm %.4f GeV/#it{c}^{2}", mass, massErr), "");
    //     legSig->AddEntry((TObject *)0, Form("#sigma = %.2f MeV/#it{c}^{2} (fixed)", sigma * 1000), "");
    //     legSig->AddEntry((TObject *)0, Form("#Gamma = %.1f #pm %.1f MeV/#it{c}^{2}", width * 1000, widthErr * 1000), "");
    //     // legSig->AddEntry((TObject *)0, Form("N/#sigma_{N} = %.2f#sigma", significance), "");
    //     legSig->AddEntry((TObject *)0, Form("p_{0}#minus value = %.2e", p0PLR), "");
    //     legSig->AddEntry((TObject *)0, Form("Significance (Z) = %.2f#sigma", sigPLR), "");
    //     legSig->Draw();

    //     TLegend *legSig2 = new TLegend(0.60, 0.74, 0.92, 0.87);
    //     legSig2->SetBorderSize(0);
    //     legSig2->SetFillStyle(0);
    //     legSig2->SetTextSize(0.034);
    //     legSig2->AddEntry(h_Sub_Panel, "Data - Background", "pe");
    //     legSig2->AddEntry(f_Fit, "Voigtian Fit", "l");
    //     legSig2->AddEntry(lineLow, "Fit Boundary", "l");
    //     legSig2->Draw();

    //     std::cout << "\n--- Fit Range [" << rangeLow[i] << " - " << rangeHigh[i] << " GeV/c^2] ---" << std::endl;
    //     std::cout << "Yield (N_X)       : " << yield << " +/- " << yieldErr << std::endl;
    //     std::cout << "Mass (M_X)        : " << mass << " +/- " << massErr << " GeV/c^2" << std::endl;
    //     std::cout << "Width (Gamma_X)   : " << width << " +/- " << widthErr << " GeV/c^2" << std::endl;
    //     std::cout << "Sigma (Sigma_X)   : " << sigma << " GeV/c^2" << std::endl;
    //     std::cout << "N / sigma_N       : " << significance << std::endl;
    //     std::cout << "PLR H0 status     : " << (nullOk ? "OK" : "FAILED")
    //               << " | scale_SS = " << nullScaleSS << ", scale_nonSS = " << nullScaleNonSS << std::endl;
    //     std::cout << "PLR H1 status     : " << (sbOk ? "OK" : "FAILED")
    //               << " | scale_SS = " << minSB->X()[3] << " +/- " << minSB->Errors()[3]
    //               << ", scale_nonSS = " << minSB->X()[4] << " +/- " << minSB->Errors()[4] << std::endl;
    //     std::cout << "PLR H1 Yield      : " << minSB->X()[0] / h_Data->GetBinWidth(1)
    //               << " +/- " << minSB->Errors()[0] / h_Data->GetBinWidth(1) << std::endl;
    //     std::cout << "PLR H1 M / Gamma  : " << minSB->X()[1] << " / " << minSB->X()[2] << " GeV/c^2" << std::endl;
    //     std::cout << "Deviance H0 / S+B : " << devNull << " / " << devSB << " (Delta = " << deltaDev << ")" << std::endl;
    //     std::cout << "PLR Sig. (Z)      : " << sigPLR << " sigma (p0 = " << p0PLR << ")" << std::endl;
    // }

    // // Keep nominal fit (2.42 - 2.90 GeV/c^2) available for Step 4 yield ratios
    // TF1 *f_Signal = f_Signals[0];
    // cSignal->SaveAs("../../../output/doublePhi/LocalTests/TetraquarkFit/New/AfterBkgSubtraction/fitTemplate_ptVoigt_4panel.pdf");
}

TFile *OpenFile(const std::string &path)
{
    TFile *f = new TFile(path.c_str(), "read");
    if (!f || f->IsZombie())
    {
        std::cout << "Error: File not found: " << path << std::endl;
        return nullptr;
    }
    return f;
}

template <typename T>
T *GetHisto(TFile *f, const std::string &name)
{
    T *histo = dynamic_cast<T *>(f->Get(name.c_str()));
    if (!histo)
    {
        std::cout << "Error: histo " << name
                  << " not found in file " << f->GetName() << std::endl;
        return nullptr;
    }
    return histo;
}