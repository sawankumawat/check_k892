#include <iostream>
#include <vector>
#include <string>
#include "TFile.h"
#include "TH1D.h"
#include "THnSparse.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TMath.h"
#include "Fit/Fitter.h"
#include "Fit/BinData.h"
#include "Fit/Chi2FCN.h"
#include "Math/WrappedMultiTF1.h"
#include "../src/style.h"

using namespace std;

// Function declarations
TFile *OpenFile(const string &path);
template <typename T>
T *GetHisto(TFile *f, const std::string &name);

Double_t expPol3(Double_t *x, Double_t *par)
{
    return (pow(x[0], par[0])) * TMath::Exp(
                                     par[1] * x[0] +
                                     par[2] * x[0] * x[0] +
                                     par[3] * x[0] * x[0] * x[0]);
}

Double_t voigt(Double_t *x, Double_t *par)
{
    return (par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]));
}

Double_t VoigtExpol(Double_t *x, Double_t *par)
{
    double vgt = voigt(x, par);
    double poly3 = expPol3(x, &par[4]);
    return (vgt + poly3);
}

// Initial mass seed and fixed detector resolution (GeV/c^2)
const double INIT_MASS = 2.70;
const double FIXED_RES = 0.0127; // 12.7 MeV/c^2

// Combined Multi-Histogram Global Objective Structure (Shared Mass & Shared Width, Fixed Resolution)
struct GlobalChi2
{
    GlobalChi2(ROOT::Fit::Chi2FCN<ROOT::Math::IMultiGenFunction> &f1,
               ROOT::Fit::Chi2FCN<ROOT::Math::IMultiGenFunction> &f2,
               ROOT::Fit::Chi2FCN<ROOT::Math::IMultiGenFunction> &f3,
               double res)
        : fChi2_1(&f1), fChi2_2(&f2), fChi2_3(&f3), fRes(res) {}

    // Global parameters mapping (17 total parameters):
    // [0]: Shared Mass
    // [1]: Shared Width
    // [2..6]   Period 1: Yield_1, p0_1, p1_1, p2_1, p3_1
    // [7..11]  Period 2: Yield_2, p0_2, p1_2, p2_2, p3_2
    // [12..16] Period 3: Yield_3, p0_3, p1_3, p2_3, p3_3
    double operator()(const double *par) const
    {
        // VoigtExpol signature: [Yield, Mass, Resolution, Width, p0, p1, p2, p3]
        double p1[8] = {par[2], par[0], fRes, par[1], par[3], par[4], par[5], par[6]};
        double p2[8] = {par[7], par[0], fRes, par[1], par[8], par[9], par[10], par[11]};
        double p3[8] = {par[12], par[0], fRes, par[1], par[13], par[14], par[15], par[16]};

        return (*fChi2_1)(p1) + (*fChi2_2)(p2) + (*fChi2_3)(p3);
    }

    ROOT::Fit::Chi2FCN<ROOT::Math::IMultiGenFunction> *fChi2_1;
    ROOT::Fit::Chi2FCN<ROOT::Math::IMultiGenFunction> *fChi2_2;
    ROOT::Fit::Chi2FCN<ROOT::Math::IMultiGenFunction> *fChi2_3;
    double fRes;
};

void doublePhiSimultaneousFit_voigt()
{
    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);

    vector<string> periods = {"26afai", "26ac", "26adaeag"};
    vector<string> periodLabels = {"LHC26(af+ai)", "LHC26ac", "LHC26(ad+ae+ag)"};
    int nPeriods = periods.size();

    int rebinFactor = 12;
    const double minPhiPhipT = 9.0;
    const double maxPhiPhipT = 100.0;
    const double FIT_MIN = 2.42;
    const double FIT_MAX = 2.90;

    vector<TH1D *> hInvMassVec(nPeriods);
    vector<TH1D *> hBkgVec(nPeriods);
    vector<TF1 *> fitBkgVec(nPeriods);
    vector<TF1 *> fitIndivSBVec(nPeriods);

    // Arrays to store background parameters and individual fit results per period
    double bkgPars[3][4];
    double indivYields[3];
    double indivWidths[3];

    cout << "\n=======================================================" << endl;
    cout << " STAGE 1 & STAGE 2: INDIVIDUAL PERIOD PRE-FITS (VOIGT)" << endl;
    cout << " Fixed Resolution = " << FIXED_RES * 1000 << " MeV/c^2" << endl;
    cout << "=======================================================" << endl;

    for (int i = 0; i < nPeriods; ++i)
    {
        // string filePath = Form("../../../OutputDoublePhi/AnalysisResults_LHC%s.root", periods[i].c_str());
        string filePath = Form("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/PeriodWise/AnalysisResults_LHC%s.root", periods[i].c_str());
        TFile *fInput = OpenFile(filePath);
        if (!fInput)
            return;

        THnSparseF *hUnlike = GetHisto<THnSparseF>(fInput, "doublephimeson/SEMassDoublePhi");
        if (!hUnlike)
            return;

        // Same axis selections as doublePhiOpti5Voigt.cxx
        int lowpT = hUnlike->GetAxis(1)->FindBin(minPhiPhipT + 0.001);
        int highpT = hUnlike->GetAxis(1)->FindBin(maxPhiPhipT - 0.001);
        int lowDeltaM = hUnlike->GetAxis(6)->FindBin(0.0 + 0.00001);
        int highDeltaM = hUnlike->GetAxis(6)->FindBin(0.005 - 0.00001);

        hUnlike->GetAxis(1)->SetRange(lowpT, highpT);
        hUnlike->GetAxis(6)->SetRange(lowDeltaM, highDeltaM);

        TAxis *massAxis = hUnlike->GetAxis(0);
        int lowMassBin = massAxis->FindBin(FIT_MIN + 1e-7);
        int highMassBin = massAxis->FindBin(FIT_MAX - 1e-7);
        massAxis->SetRange(lowMassBin, highMassBin);

        TH1D *hInvMass = hUnlike->Projection(0, "E");
        hInvMass->SetName(Form("hInvMass_%s", periods[i].c_str()));
        hInvMass->Rebin(rebinFactor);
        hInvMass->GetXaxis()->SetRangeUser(FIT_MIN, FIT_MAX);
        hInvMassVec[i] = hInvMass;

        // -----------------------------------------------------------------
        // Stage 1: Fit Background-Only with Signal Region [2.65, 2.75] Excluded
        // -----------------------------------------------------------------
        TH1D *hBkg = (TH1D *)hInvMass->Clone(Form("hBkg_%s", periods[i].c_str()));
        hBkg->Reset();

        for (int b = 1; b <= hInvMass->GetNbinsX(); b++)
        {
            double x = hInvMass->GetBinCenter(b);
            if (x >= 2.65 && x <= 2.75)
                continue; // Exclude signal region
            hBkg->SetBinContent(b, hInvMass->GetBinContent(b));
            hBkg->SetBinError(b, hInvMass->GetBinError(b));
        }
        hBkgVec[i] = hBkg;

        TF1 *fitBkg = new TF1(Form("fitBkg_%s", periods[i].c_str()), expPol3, FIT_MIN, FIT_MAX, 4);
        fitBkg->SetParNames("p0", "p1", "p2", "p3");
        fitBkg->SetParameters(1.0, 1.0, 1.0, 1.0);

        TFitResultPtr resBkg = hBkg->Fit(fitBkg, "REBMSQ0");
        fitBkgVec[i] = fitBkg;

        for (int p = 0; p < 4; ++p)
        {
            bkgPars[i][p] = fitBkg->GetParameter(p);
        }

        cout << Form("\n--- Stage 1: Bkg-Only Fit (LHC%s) ---", periods[i].c_str()) << endl;
        cout << "Fit Status       : " << resBkg->Status() << " (" << (resBkg->IsValid() ? "Valid" : "Failed") << ")" << endl;
        cout << "Cov Matrix Status: " << resBkg->CovMatrixStatus() << endl;
        cout << Form("Chi2/NDF         : %.2f / %d = %.3f", fitBkg->GetChisquare(), fitBkg->GetNDF(), fitBkg->GetChisquare() / fitBkg->GetNDF()) << endl;

        // -----------------------------------------------------------------
        // Stage 2: Fit S+B Individually per Period (Voigt + expPol3)
        // Fixed Mass = INIT_MASS, Fixed Resolution = 12.7 MeV, Width in [8, 80] MeV
        // -----------------------------------------------------------------
        TF1 *fitIndivSB = new TF1(Form("fitIndivSB_%s", periods[i].c_str()), VoigtExpol, FIT_MIN, FIT_MAX, 8);
        fitIndivSB->SetParNames("SignalYield", "Mass", "Resolution", "Width", "p0", "p1", "p2", "p3");

        fitIndivSB->SetParameter(0, 100.0);
        // fitIndivSB->SetParLimits(0, 0.0, 1.0e4);
        fitIndivSB->FixParameter(1, INIT_MASS);
        fitIndivSB->FixParameter(2, FIXED_RES);
        fitIndivSB->SetParameter(3, 0.012);
        // fitIndivSB->SetParLimits(3, 0.008, 0.060);

        for (int p = 0; p < 4; ++p)
        {
            fitIndivSB->FixParameter(4 + p, bkgPars[i][p]);
        }

        TFitResultPtr resIndivSB = hInvMass->Fit(fitIndivSB, "RLSQ0S");
        fitIndivSBVec[i] = fitIndivSB;

        indivYields[i] = fitIndivSB->GetParameter(0);
        indivWidths[i] = fitIndivSB->GetParameter(3);

        cout << Form("--- Stage 2: Individual S+B Fit (LHC%s) ---", periods[i].c_str()) << endl;
        cout << "Fit Status       : " << resIndivSB->Status() << " (" << (resIndivSB->IsValid() ? "Valid" : "Failed") << ")" << endl;
        cout << "Cov Matrix Status: " << resIndivSB->CovMatrixStatus() << endl;
        cout << Form("Chi2/NDF         : %.2f / %d = %.3f", fitIndivSB->GetChisquare(), fitIndivSB->GetNDF(), fitIndivSB->GetChisquare() / fitIndivSB->GetNDF()) << endl;
        cout << Form("Results          : Yield = %.2f +/- %.2f | Width = %.1f +/- %.1f MeV/c2",
                     indivYields[i], fitIndivSB->GetParError(0),
                     indivWidths[i] * 1000.0, fitIndivSB->GetParError(3) * 1000.0)
             << endl;
    }

    // -----------------------------------------------------------------
    // Stage 3: Simultaneous Global Fit Across All Periods
    // SHARED MASS & SHARED WIDTH [8, 80] MeV, Fixed Resolution = 12.7 MeV
    // -----------------------------------------------------------------
    cout << "\n=======================================================" << endl;
    cout << " STAGE 3: SIMULTANEOUS GLOBAL FIT (VOIGT, SHARED M & G)" << endl;
    cout << "=======================================================" << endl;

    vector<TF1 *> fitSimulVec(nPeriods);
    for (int i = 0; i < nPeriods; ++i)
    {
        fitSimulVec[i] = new TF1(Form("fitSimul_%s", periods[i].c_str()), VoigtExpol, FIT_MIN, FIT_MAX, 8);
    }

    ROOT::Fit::DataOptions opt;
    ROOT::Fit::DataRange range;
    range.SetRange(FIT_MIN, FIT_MAX);

    ROOT::Fit::BinData data1(opt, range);
    ROOT::Fit::BinData data2(opt, range);
    ROOT::Fit::BinData data3(opt, range);

    ROOT::Fit::FillData(data1, hInvMassVec[0]);
    ROOT::Fit::FillData(data2, hInvMassVec[1]);
    ROOT::Fit::FillData(data3, hInvMassVec[2]);

    ROOT::Math::WrappedMultiTF1 fitFunction1(*fitSimulVec[0], 1);
    ROOT::Math::WrappedMultiTF1 fitFunction2(*fitSimulVec[1], 1);
    ROOT::Math::WrappedMultiTF1 fitFunction3(*fitSimulVec[2], 1);

    ROOT::Fit::Chi2FCN<ROOT::Math::IMultiGenFunction> chi2_1(data1, fitFunction1);
    ROOT::Fit::Chi2FCN<ROOT::Math::IMultiGenFunction> chi2_2(data2, fitFunction2);
    ROOT::Fit::Chi2FCN<ROOT::Math::IMultiGenFunction> chi2_3(data3, fitFunction3);

    GlobalChi2 globalChi2(chi2_1, chi2_2, chi2_3, FIXED_RES);

    ROOT::Fit::Fitter fitter;
    // 17 total parameters (2 shared + 3 * 5 per-period)
    fitter.Config().SetParamsSettings(17, std::vector<double>(17, 0.0).data());

    // Parameter [0]: Shared floating Mass across all periods
    fitter.Config().ParSettings(0).SetName("SharedMass");
    fitter.Config().ParSettings(0).SetValue(INIT_MASS);
    fitter.Config().ParSettings(0).SetLimits(2.65, 2.75);

    // Parameter [1]: Shared floating Width across all periods (8 - 80 MeV)
    fitter.Config().ParSettings(1).SetName("SharedWidth");
    fitter.Config().ParSettings(1).SetValue(0.012);
    fitter.Config().ParSettings(1).SetLimits(0.008, 0.080);

    // Seed per-period parameters using Stage 1 & Stage 2 results
    for (int i = 0; i < 3; ++i)
    {
        int baseIndex = 2 + i * 5;

        // Yield initialized from Stage 2
        fitter.Config().ParSettings(baseIndex + 0).SetName(Form("Yield_%s", periods[i].c_str()));
        fitter.Config().ParSettings(baseIndex + 0).SetValue(indivYields[i]);
        fitter.Config().ParSettings(baseIndex + 0).SetLimits(0.0, 1.0e4);

        // Background shape initialized from Stage 1
        for (int p = 1; p <= 4; ++p)
        {
            fitter.Config().ParSettings(baseIndex + p).SetName(Form("bkg_p%d_%s", p - 1, periods[i].c_str()));
            fitter.Config().ParSettings(baseIndex + p).SetValue(bkgPars[i][p - 1]);
        }
    }

    int totalNPoints = data1.Size() + data2.Size() + data3.Size();
    fitter.FitFCN(17, globalChi2, 0, totalNPoints, true);
    ROOT::Fit::FitResult result = fitter.Result();

    double sharedMass = result.Value(0);
    double sharedMassErr = result.Error(0);
    double sharedWidth = result.Value(1);
    double sharedWidthErr = result.Error(1);
    double globalChi2Val = result.Chi2();
    int globalNDF = result.Ndf();

    cout << "\n--- Stage 3: Simultaneous Global Fit Summary ---" << endl;
    cout << "Fit Status       : " << result.Status() << " (" << (result.IsValid() ? "Valid" : "Failed") << ")" << endl;
    cout << "Cov Matrix Status: " << result.CovMatrixStatus() << endl;
    cout << Form("Global Chi2/NDF  : %.2f / %d = %.3f", globalChi2Val, globalNDF, globalChi2Val / globalNDF) << endl;
    cout << Form("Shared Mass      : %.4f +/- %.4f GeV/c2", sharedMass, sharedMassErr) << endl;
    cout << Form("Shared Width     : %.1f +/- %.1f MeV/c2", sharedWidth * 1000.0, sharedWidthErr * 1000.0) << endl;
    cout << Form("Fixed Resolution : %.1f MeV/c2", FIXED_RES * 1000.0) << endl;

    for (int i = 0; i < nPeriods; ++i)
    {
        int baseIndex = 2 + i * 5;
        double binWidth = hInvMassVec[i]->GetBinWidth(1);
        cout << Form("  -> Nsig (LHC%s): %.1f +/- %.1f",
                     periods[i].c_str(),
                     result.Value(baseIndex) / binWidth,
                     result.Error(baseIndex) / binWidth)
             << endl;
    }
    cout << "=======================================================\n"
         << endl;

    // Plotting per-period spectra with simultaneous fit results
    TCanvas *cMulti = new TCanvas("cMulti", "Period-wise Mass Spectra (Voigt)", 1350, 450);
    cMulti->Divide(3, 1);

    for (int i = 0; i < nPeriods; ++i)
    {
        cMulti->cd(i + 1);
        gPad->SetLeftMargin(0.14);
        gPad->SetRightMargin(0.02);
        gPad->SetTopMargin(0.06);
        gPad->SetBottomMargin(0.14);

        int baseIndex = 2 + i * 5;
        double simulYield = result.Value(baseIndex + 0);

        fitSimulVec[i]->SetParameters(simulYield, sharedMass, FIXED_RES, sharedWidth,
                                      result.Value(baseIndex + 1),
                                      result.Value(baseIndex + 2),
                                      result.Value(baseIndex + 3),
                                      result.Value(baseIndex + 4));

        fitSimulVec[i]->SetLineColor(kRed + 1);
        fitSimulVec[i]->SetLineWidth(2);
        SetHistoQA(hInvMassVec[i]);
        hInvMassVec[i]->SetMarkerSize(0.5);
        hInvMassVec[i]->SetLineWidth(1);
        hInvMassVec[i]->GetYaxis()->SetTitle(Form("Counts / %.1f MeV/#it{c}^{2}", hInvMassVec[i]->GetBinWidth(1) * 1000.0));
        hInvMassVec[i]->GetXaxis()->SetTitle("#it{M}_{#phi#phi} (GeV/#it{c}^{2})");
        hInvMassVec[i]->GetXaxis()->SetNdivisions(505);
        hInvMassVec[i]->Draw("PE");
        fitSimulVec[i]->Draw("SAME");

        TF1 *fitBkgDraw = new TF1(Form("fitBkgDraw_%s", periods[i].c_str()), expPol3, FIT_MIN, FIT_MAX, 4);
        fitBkgDraw->SetParameters(result.Value(baseIndex + 1), result.Value(baseIndex + 2),
                                  result.Value(baseIndex + 3), result.Value(baseIndex + 4));
        fitBkgDraw->SetLineColor(kBlue);
        fitBkgDraw->SetLineStyle(2);
        fitBkgDraw->Draw("SAME");

        TF1 *fitSigDraw = new TF1(Form("fitSigDraw_%s", periods[i].c_str()), voigt, FIT_MIN, FIT_MAX, 4);
        fitSigDraw->SetParameters(simulYield, sharedMass, FIXED_RES, sharedWidth);
        fitSigDraw->SetLineColor(kRed);
        fitSigDraw->SetLineStyle(2);
        fitSigDraw->Draw("SAME");

        TLatex latex;
        latex.SetNDC();
        latex.SetTextSize(0.04);
        latex.DrawLatex(0.30, 0.89, Form("Period: %s", periodLabels[i].c_str()));
        latex.SetTextSize(0.033);
        latex.SetTextFont(42);
        latex.DrawLatex(0.30, 0.83, Form("Res. = %.1f MeV/#it{c}^{2} (fixed)", FIXED_RES * 1000.0));
        if (i == 0)
        {
            latex.DrawLatex(0.30, 0.77, Form("Shared M = %.4f #pm %.4f GeV/#it{c}^{2}", sharedMass, sharedMassErr));
            latex.DrawLatex(0.30, 0.72, Form("Shared #Gamma = %.1f #pm %.1f MeV/#it{c}^{2}", sharedWidth * 1000.0, sharedWidthErr * 1000.0));
            latex.DrawLatex(0.30, 0.67, Form("#chi^{2}/NDF = %.2f / %d = %.3f", globalChi2Val, globalNDF, globalChi2Val / globalNDF));
        }
    }

    // cMulti->SaveAs("../../output/doublePhi/LocalTests/TetraquarkFit/New/LHC26_PeriodStability_Voigt.pdf");
}

TFile *OpenFile(const string &path)
{
    TFile *f = new TFile(path.c_str(), "read");
    if (f->IsZombie())
    {
        cout << "Error: File not found: " << path << endl;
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
        std::cout << "Error: histo " << name << " not found in file " << f->GetName() << std::endl;
        return nullptr;
    }
    return histo;
}