#include <iostream>
#include <vector>
#include <utility>
#include "Fit/Fitter.h"
#include "Fit/BinData.h"
#include "Fit/LogLikelihoodFCN.h"
#include "Math/WrappedMultiTF1.h"
#include "HFitInterface.h"
#include "../src/style.h"
#include "GlobalSignificance.cxx"

TFile *OpenFile(const string &path);
template <typename T>
T *GetHisto(TFile *f, const std::string &name);

Double_t expPol3(Double_t *x, Double_t *par)
{
    return (pow(x[0], par[0])) * TMath::Exp(par[1] * x[0] + par[2] * x[0] * x[0] + par[3] * x[0] * x[0] * x[0]);
}

Double_t voigt(Double_t *x, Double_t *par)
{
    if (par[3] <= 0.0)
        return par[0] * TMath::Gaus(x[0] - par[1], 0.0, par[2], kTRUE);
    return (par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]));
}

Double_t VoigtExpol(Double_t *x, Double_t *par)
{
    double vgt = voigt(x, par);
    double poly3 = expPol3(x, &par[4]);
    return (vgt + poly3);
}

// Global parameter layout (20 parameters total):
//   par[0] = Common Mass
//   par[1] = Common Width
//   For bin i in {0, 1, 2}, offset = 2 + i * 6:
//     par[offset + 0] = SignalYield_i
//     par[offset + 1] = Resolution_i  (fixed)
//     par[offset + 2] = p0_i
//     par[offset + 3] = p1_i
//     par[offset + 4] = p2_i
//     par[offset + 5] = p3_i
struct GlobalLogLikelihood
{
    std::vector<ROOT::Fit::PoissonLLFunction *> llFuncs;

    GlobalLogLikelihood(std::vector<ROOT::Fit::PoissonLLFunction *> &funcs)
        : llFuncs(funcs) {}

    double operator()(const double *par) const
    {
        double totalLL = 0.0;
        for (size_t i = 0; i < llFuncs.size(); ++i)
        {
            const size_t off = 2 + i * 6;
            double localPar[8] = {
                par[off + 0], // SignalYield_i
                par[0],       // Common Mass
                par[off + 1], // Resolution_i (fixed)
                par[1],       // Common Width
                par[off + 2], // p0_i
                par[off + 3], // p1_i
                par[off + 4], // p2_i
                par[off + 5]  // p3_i
            };
            totalLL += (*llFuncs[i])(localPar);
        }
        return totalLL;
    }
};

void doublePhiOpti5Voigt_simulatenousFitPt()
{
    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);

    int rebinFactor = 8;
    const double FIT_MIN = 2.42;
    const double FIT_MAX = 2.90;

    // 3 pT intervals (8.0 - 9.0 GeV/c removed)
    std::vector<std::pair<double, double>> ptRanges = {
        {9.0, 10.0},
        {10.0, 12.0},
        {12.0, 100.0}};
    const size_t nBins = ptRanges.size();

    TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults_opti5_PID2003_coarseBins.root");
    if (!fInput)
        return;

    THnSparseF *hUnlikeBase = GetHisto<THnSparseF>(fInput, "doublephimeson/SEMassDoublePhi");
    if (!hUnlikeBase)
        return;

    TFile *fileRes = OpenFile("massresol_LHC26pp_apass1_cent0-100_pythia8_seed42_graphs.root");
    if (!fileRes)
        return;
    TGraphAsymmErrors *gResVspT = (TGraphAsymmErrors *)fileRes->Get("graph_res_pre_PhiPhi");

    std::vector<TH1D *> hInvMassVec(nBins, nullptr);
    std::vector<double> resolutions(nBins, 0.0127);
    std::vector<TF1 *> fInitVec(nBins, nullptr);

    // ---------------------------------------------------------
    // 1. Prepare histograms, resolutions, and initial estimates
    // ---------------------------------------------------------
    for (size_t ip = 0; ip < nBins; ++ip)
    {
        double minPhiPhipT = ptRanges[ip].first;
        double maxPhiPhipT = ptRanges[ip].second;

        THnSparseF *hUnlike = (THnSparseF *)hUnlikeBase->Clone(Form("hUnlike_%zu", ip));
        THnSparseF *hUnlikeClone2 = (THnSparseF *)hUnlikeBase->Clone(Form("hUnlikeClone2_%zu", ip));

        int lowpT = hUnlike->GetAxis(1)->FindBin(minPhiPhipT + 0.001);
        int highpT = hUnlike->GetAxis(1)->FindBin(maxPhiPhipT - 0.001);
        int lowDeltaM = hUnlike->GetAxis(6)->FindBin(0.0 + 0.00001);
        int highDeltaM = hUnlike->GetAxis(6)->FindBin(0.005 - 0.00001);

        hUnlike->GetAxis(1)->SetRange(lowpT, highpT);
        hUnlike->GetAxis(6)->SetRange(lowDeltaM, highDeltaM);

        TAxis *massAxis = hUnlike->GetAxis(0);
        int lowMassBin = massAxis->FindBin(FIT_MIN + 0.000001);
        int highMassBin = massAxis->FindBin(FIT_MAX - 0.000001);
        massAxis->SetRange(lowMassBin, highMassBin);

        TH1D *hInvMass = hUnlike->Projection(0, "E");
        hInvMass->SetName(Form("hInvMass_%zu", ip));
        hInvMass->SetDirectory(0);
        SetHistoQA(hInvMass);
        hInvMass->Rebin(rebinFactor);
        hInvMass->GetXaxis()->SetRangeUser(FIT_MIN, FIT_MAX);
        hInvMass->GetXaxis()->SetTitle("#it{M}_{#phi#phi} (GeV/#it{c}^{2})");
        hInvMass->GetYaxis()->SetTitle(Form("Counts/%.1f MeV/#it{c}^{2}", hInvMass->GetBinWidth(1) * 1000));
        hInvMass->GetXaxis()->SetNdivisions(505);
        hInvMass->GetYaxis()->SetTitleOffset(1.45);
        hInvMass->SetLineWidth(1);
        hInvMass->SetTitle("");
        hInvMassVec[ip] = hInvMass;

        // Sideband background fit for initial parameters
        TH1D *hBkg = (TH1D *)hInvMass->Clone(Form("hBkg_%zu", ip));
        hBkg->Reset();
        for (int i = 1; i <= hInvMass->GetNbinsX(); ++i)
        {
            double x = hInvMass->GetBinCenter(i);
            if (x >= 2.65 && x <= 2.75)
                continue;
            hBkg->SetBinContent(i, hInvMass->GetBinContent(i));
            hBkg->SetBinError(i, hInvMass->GetBinError(i));
        }

        TF1 *fitBkg = new TF1(Form("fitBkg_%zu", ip), expPol3, FIT_MIN, FIT_MAX, 4);
        fitBkg->SetParameters(1.0, 1.0, 1.0, 1.0);
        hBkg->Fit(fitBkg, "REBMQ0");

        // Weighted detector resolution
        int lowDeltaMBkg = hUnlikeClone2->GetAxis(6)->FindBin(0.005 + 0.00001);
        int highDeltaMBkg = hUnlikeClone2->GetAxis(6)->FindBin(100 - 0.00001);
        hUnlikeClone2->GetAxis(6)->SetRange(lowDeltaMBkg, highDeltaMBkg);
        TAxis *ptAxis = hUnlikeClone2->GetAxis(1);

        double weightedResolution = 0.0;
        double totalWeight = 0.0;
        for (int i = 0; i < gResVspT->GetN(); ++i)
        {
            double pT = 0., res = 0.;
            gResVspT->GetPoint(i, pT, res);
            int ptBin = ptAxis->FindBin(pT);
            double lowpt = ptAxis->GetBinLowEdge(ptBin);
            double highpt = ptAxis->GetBinUpEdge(ptBin);

            if (highpt <= minPhiPhipT || lowpt >= maxPhiPhipT)
                continue;

            hUnlikeClone2->GetAxis(1)->SetRange(ptBin, ptBin);
            TH1D *hRawPhiPhi = hUnlikeClone2->Projection(0, "E");
            double weight = hRawPhiPhi->GetEntries();
            weightedResolution += res * weight;
            totalWeight += weight;
            delete hRawPhiPhi;
        }

        resolutions[ip] = (totalWeight > 0) ? weightedResolution / totalWeight : 0.0127;
        cout << "\n[" << minPhiPhipT << " - " << maxPhiPhipT
             << " GeV/c] Weighted resolution = " << resolutions[ip] << " GeV/c^2" << endl;

        // Initial single-bin combined fit to seed the simultaneous fit
        TF1 *fInit = new TF1(Form("fInit_%zu", ip), VoigtExpol, FIT_MIN, FIT_MAX, 8);
        fInit->SetParameters(100.0, 2.70, resolutions[ip], 0.012,
                             fitBkg->GetParameter(0), fitBkg->GetParameter(1),
                             fitBkg->GetParameter(2), fitBkg->GetParameter(3));
        fInit->FixParameter(2, resolutions[ip]);
        fInit->SetParLimits(0, 0.0, 1.0e4);
        fInit->SetParLimits(1, 2.65, 2.75);
        fInit->SetParLimits(3, 0.002, 0.08);
        hInvMass->Fit(fInit, "REBMSQ0");
        fInitVec[ip] = fInit;

        delete hBkg;
        delete fitBkg;
        delete hUnlike;
        delete hUnlikeClone2;
    }

    // ---------------------------------------------------------
    // 2. Simultaneous fit setup (2 + 3 * 6 = 20 parameters)
    // ---------------------------------------------------------
    ROOT::Fit::DataOptions opt;
    opt.fIntegral = true;
    ROOT::Fit::DataRange range(FIT_MIN, FIT_MAX);

    std::vector<ROOT::Fit::BinData> dataVec(nBins);
    std::vector<TF1 *> fModelVec(nBins, nullptr);
    std::vector<ROOT::Math::WrappedMultiTF1 *> wfVec(nBins, nullptr);
    std::vector<ROOT::Fit::PoissonLLFunction *> llVec(nBins, nullptr);

    for (size_t ip = 0; ip < nBins; ++ip)
    {
        dataVec[ip] = ROOT::Fit::BinData(opt, range);
        ROOT::Fit::FillData(dataVec[ip], hInvMassVec[ip]);

        fModelVec[ip] = new TF1(Form("fModel_%zu", ip), VoigtExpol, FIT_MIN, FIT_MAX, 8);
        wfVec[ip] = new ROOT::Math::WrappedMultiTF1(*fModelVec[ip], 1);
        llVec[ip] = new ROOT::Fit::PoissonLLFunction(dataVec[ip], *wfVec[ip]);
    }

    GlobalLogLikelihood globalLL(llVec);

    const int NPAR = 2 + static_cast<int>(nBins) * 6;
    double initPars[20];
    double avgMass = 0.0;
    double avgWidth = 0.0;
    for (size_t ip = 0; ip < nBins; ++ip)
    {
        avgMass += fInitVec[ip]->GetParameter(1);
        avgWidth += fInitVec[ip]->GetParameter(3);
    }
    initPars[0] = avgMass / nBins;
    initPars[1] = avgWidth / nBins;

    for (size_t ip = 0; ip < nBins; ++ip)
    {
        size_t off = 2 + ip * 6;
        initPars[off + 0] = fInitVec[ip]->GetParameter(0); // SignalYield
        initPars[off + 1] = resolutions[ip];               // Resolution (fixed)
        initPars[off + 2] = fInitVec[ip]->GetParameter(4); // p0
        initPars[off + 3] = fInitVec[ip]->GetParameter(5); // p1
        initPars[off + 4] = fInitVec[ip]->GetParameter(6); // p2
        initPars[off + 5] = fInitVec[ip]->GetParameter(7); // p3
    }

    ROOT::Fit::Fitter fitter;
    fitter.Config().SetParamsSettings(NPAR, initPars);

    fitter.Config().ParSettings(0).SetName("Mass");
    fitter.Config().ParSettings(0).SetLimits(2.65, 2.75);
    fitter.Config().ParSettings(1).SetName("Width");
    fitter.Config().ParSettings(1).SetLimits(0.002, 0.06);

    for (size_t ip = 0; ip < nBins; ++ip)
    {
        size_t off = 2 + ip * 6;
        fitter.Config().ParSettings(off + 0).SetName(Form("SignalYield_%zu", ip));
        fitter.Config().ParSettings(off + 0).SetLimits(0.0, 1.0e4);
        fitter.Config().ParSettings(off + 1).SetName(Form("Resolution_%zu", ip));
        fitter.Config().ParSettings(off + 1).Fix();
        fitter.Config().ParSettings(off + 2).SetName(Form("p0_%zu", ip));
        fitter.Config().ParSettings(off + 3).SetName(Form("p1_%zu", ip));
        fitter.Config().ParSettings(off + 4).SetName(Form("p2_%zu", ip));
        fitter.Config().ParSettings(off + 5).SetName(Form("p3_%zu", ip));
    }

    fitter.Config().MinimizerOptions().SetPrintLevel(0);
    fitter.Config().SetMinimizer("Minuit2", "Migrad");
    bool fitOk = fitter.FitFCN(NPAR, globalLL, nullptr, 0, false);

    const ROOT::Fit::FitResult &result = fitter.Result();
    if (!fitOk)
        cout << "WARNING: Simultaneous fit did not fully converge (status = " << result.Status() << ")" << endl;

    double commonMass = result.Parameter(0);
    double commonMassErr = result.ParError(0);
    double commonWidth = result.Parameter(1);
    double commonWidthErr = result.ParError(1);

    // ---------------------------------------------------------
    // 3. Evaluate final functions and global chi2 / NDF
    // ---------------------------------------------------------
    double totalChi2 = 0.0;
    int totalDataBins = 0;

    for (size_t ip = 0; ip < nBins; ++ip)
    {
        size_t off = 2 + ip * 6;
        fModelVec[ip]->SetParameters(
            result.Parameter(off + 0),
            commonMass,
            result.Parameter(off + 1),
            commonWidth,
            result.Parameter(off + 2),
            result.Parameter(off + 3),
            result.Parameter(off + 4),
            result.Parameter(off + 5));

        totalChi2 += hInvMassVec[ip]->Chisquare(fModelVec[ip], "R");

        int bMin = hInvMassVec[ip]->FindBin(FIT_MIN + 1e-6);
        int bMax = hInvMassVec[ip]->FindBin(FIT_MAX - 1e-6);
        totalDataBins += (bMax - bMin + 1);
    }

    int nFreeParams = result.NFreeParameters();
    int totalNDF = totalDataBins - nFreeParams;

    cout << "\n================ SIMULTANEOUS FIT RESULT ================" << endl;
    cout << "Common Mass  = " << commonMass << " +/- " << commonMassErr << " GeV/c^2" << endl;
    cout << "Common Width = " << commonWidth * 1000 << " +/- " << commonWidthErr * 1000 << " MeV/c^2" << endl;
    cout << "Global chi2 / NDF = " << totalChi2 << " / " << totalNDF
         << " (" << (totalNDF > 0 ? totalChi2 / totalNDF : 0.0) << ")" << endl;

    // ---------------------------------------------------------
    // 4. 3x1 Panel Plot
    // ---------------------------------------------------------
    TCanvas *cAll = new TCanvas("cAll", "3-Panel Simultaneous Fit", 1800, 600);
    cAll->Divide(3, 1, 0.005, 0.005);

    for (size_t ip = 0; ip < nBins; ++ip)
    {
        double minPhiPhipT = ptRanges[ip].first;
        double maxPhiPhipT = ptRanges[ip].second;
        size_t off = 2 + ip * 6;

        double signalYield = result.Parameter(off + 0);
        double signalYieldErr = result.ParError(off + 0);
        double binWidth = hInvMassVec[ip]->GetBinWidth(1);
        double nSigCounts = signalYield / binWidth;
        double nSigCountsErr = signalYieldErr / binWidth;

        cout << "[" << minPhiPhipT << " - " << maxPhiPhipT << " GeV/c] "
             << "Nsig = " << nSigCounts << " +/- " << nSigCountsErr
             << " | Res = " << resolutions[ip] * 1000 << " MeV/c^2 (fixed)" << endl;

        cAll->cd(ip + 1);
        gPad->SetLeftMargin(0.15);
        gPad->SetRightMargin(0.04);
        gPad->SetTopMargin(0.11);
        gPad->SetBottomMargin(0.14);

        TH1D *hInvMass = hInvMassVec[ip];
        double yMin = hInvMass->GetMinimum();
        double yMax = hInvMass->GetMaximum();
        double ySpan = yMax - yMin;
        hInvMass->GetYaxis()->SetRangeUser(yMin - 0.42 * ySpan, yMax + 0.45 * ySpan);
        hInvMass->Draw("pe");

        fModelVec[ip]->SetLineColor(kRed + 1);
        fModelVec[ip]->SetLineWidth(2);
        fModelVec[ip]->Draw("same");

        TF1 *fitBkgFinal = new TF1(Form("fitBkgFinal_%zu", ip), expPol3, FIT_MIN, FIT_MAX, 4);
        fitBkgFinal->SetParameters(result.Parameter(off + 2), result.Parameter(off + 3),
                                   result.Parameter(off + 4), result.Parameter(off + 5));
        fitBkgFinal->SetLineColor(kBlue);
        fitBkgFinal->SetLineStyle(2);
        fitBkgFinal->SetLineWidth(2);
        fitBkgFinal->Draw("same");

        TF1 *fitSignal = new TF1(Form("fitSignal_%zu", ip), voigt, FIT_MIN, FIT_MAX, 4);
        fitSignal->SetParameters(signalYield, commonMass, resolutions[ip], commonWidth);
        fitSignal->SetLineColor(kRed);
        fitSignal->SetLineStyle(2);
        fitSignal->SetLineWidth(2);
        fitSignal->Draw("same");

        // pT range banner
        TPaveText *ptBanner = new TPaveText(0.24, 0.905, 0.86, 0.975, "NDC");
        ptBanner->SetFillColor(kYellow - 9);
        ptBanner->SetLineColor(kOrange + 2);
        ptBanner->SetLineWidth(1);
        ptBanner->SetTextFont(62);
        ptBanner->SetTextSize(0.042);
        ptBanner->SetTextAlign(22);
        if (minPhiPhipT < 11)
            ptBanner->AddText(Form("%.1f < #it{p}_{T}^{#phi#phi} < %.1f GeV/#it{c}", minPhiPhipT, maxPhiPhipT));
        else
            ptBanner->AddText(Form("#it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", minPhiPhipT));
        ptBanner->Draw();

        // Legend
        TLegend *legend = new TLegend(0.54, 0.67, 0.93, 0.87);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextFont(42);
        legend->SetTextSize(0.032);
        legend->AddEntry((TObject *)0, "#Delta#it{M}_{#phi} < 0.005 GeV/#it{c}^{2}", "");
        legend->AddEntry(fModelVec[ip], "Voigt + expol3", "l");
        legend->AddEntry(fitBkgFinal, "expol3 (bkg)", "l");
        legend->AddEntry(fitSignal, "Voigt", "l");
        legend->Draw();

        // Annotations
        TLatex *latex = new TLatex();
        latex->SetNDC();
        latex->SetTextFont(42);
        latex->SetTextSize(0.033);
        latex->DrawLatex(0.18, 0.84, "LHC26_pass1_skimmed");
        latex->DrawLatex(0.18, 0.79, Form("Fit: [%.2f, %.2f] GeV/#it{c}^{2}", FIT_MIN, FIT_MAX));

        latex->SetTextSize(0.031);
        if (ip == 0)
        {
            latex->DrawLatex(0.18, 0.36, Form("Global #chi^{2}/NDF = %.2f / %d", totalChi2, totalNDF));
            latex->DrawLatex(0.18, 0.31, Form("M (common) = %.4f #pm %.4f GeV/#it{c}^{2}", commonMass, commonMassErr));
            latex->DrawLatex(0.18, 0.26, Form("#Gamma (common) = %.1f #pm %.1f MeV/#it{c}^{2}", commonWidth * 1000, commonWidthErr * 1000));
        }
        latex->DrawLatex(0.18, 0.21, Form("Res. = %.1f MeV/#it{c}^{2} (fixed)", resolutions[ip] * 1000));
    }

    cAll->Update();
    cAll->SaveAs("../../output/doublePhi/LocalTests/TetraquarkFit/New/pTVariation/Fit_expol_3panel_simul_pT_deltaM5.pdf");
}

//==============End of the main code==================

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
        std::cout << "Error: histo " << name
                  << " not found in file " << f->GetName() << std::endl;
        return nullptr;
    }
    return histo;
}