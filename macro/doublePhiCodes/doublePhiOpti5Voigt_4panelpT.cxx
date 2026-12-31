#include <iostream>
#include <vector>
#include <utility>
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

void doublePhiOpti5Voigt_4panelpT()
{
    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);

    TString savepath = "/home/sawan/Storage/check_k892/output/doublePhi/LocalTests/TetraquarkFit";
    int rebinFactor = 8;
    double FIT_MIN = 2.42;
    double FIT_MAX = 2.90;

    // std::vector<std::pair<double, double>> ptRanges = {
    //     {8.0, 9.0},
    //     {9.0, 10.0},
    //     {10.0, 12.0},
    //     {12.0, 100.0}};

    std::vector<std::pair<double, double>> ptRanges = {
        {9.0, 10.0},
        {10.0, 12.0},
        {12.0, 100.0}};

    // TFile *fInput = OpenFile("../../../OutputDoublePhi/New/processopti5/AnalysisResults_opti5_PID2003_coarseBins.root");
    TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults_opti5_PID2003_coarseBins.root");
    if (!fInput)
        return;

    THnSparseF *hUnlikeBase = GetHisto<THnSparseF>(fInput, "doublephimeson/SEMassDoublePhi");
    if (!hUnlikeBase)
        return;

    // Resolution file (open once)
    TFile *fileRes = OpenFile("massresol_LHC26pp_apass1_cent0-100_pythia8_seed42_graphs.root");
    if (!fileRes)
        return;
    TGraphAsymmErrors *gResVspT = (TGraphAsymmErrors *)fileRes->Get("graph_res_pre_PhiPhi");

    // 4-panel canvas
    TCanvas *cAll = new TCanvas("cAll", "4-Panel pT Variation", 1400, 1200);
    cAll->Divide(2, 2, 0.01, 0.01);

    TGraphErrors *gMasses = new TGraphErrors();

    for (size_t ip = 0; ip < ptRanges.size(); ++ip)
    {
        if (ip == 2)
        {
            FIT_MIN = 2.40;
            FIT_MAX = 2.94;
            rebinFactor = 12;
        }
        double minPhiPhipT = ptRanges[ip].first;
        double maxPhiPhipT = ptRanges[ip].second;

        // Fresh clones per pT bin so axis ranges never leak between iterations
        THnSparseF *hUnlike = (THnSparseF *)hUnlikeBase->Clone(Form("hUnlike_%zu", ip));
        THnSparseF *hUnlikeClone2 = (THnSparseF *)hUnlikeBase->Clone(Form("hUnlikeClone2_%zu", ip));

        int lowpT = hUnlike->GetAxis(1)->FindBin(minPhiPhipT + 0.001);
        int highpT = hUnlike->GetAxis(1)->FindBin(maxPhiPhipT - 0.001);

        int lowDeltaM = hUnlike->GetAxis(6)->FindBin(0.0 + 0.00001);
        // int highDeltaM = (ip == 0) ?  hUnlike->GetAxis(6)->FindBin(0.004 - 0.00001) : hUnlike->GetAxis(6)->FindBin(0.005 - 0.00001);
        int highDeltaM = hUnlike->GetAxis(6)->FindBin(0.005 - 0.00001);

        hUnlike->GetAxis(1)->SetRange(lowpT, highpT);
        hUnlike->GetAxis(6)->SetRange(lowDeltaM, highDeltaM);

         TAxis *massAxis = hUnlike->GetAxis(0);
    int lowMassBin = massAxis->FindBin(FIT_MIN + 0.000001);
    int highMassBin = massAxis->FindBin(FIT_MAX - 0.000001);
    massAxis->SetRange(lowMassBin, highMassBin);

        TH1D *hInvMass = hUnlike->Projection(0, "E");
        hInvMass->SetName(Form("hInvMass_%zu", ip));
        SetHistoQA(hInvMass);
        hInvMass->Rebin(rebinFactor);
        hInvMass->GetXaxis()->SetRangeUser(FIT_MIN, FIT_MAX);
        hInvMass->GetXaxis()->SetTitle("#it{M}_{#phi#phi} (GeV/#it{c}^{2})");
        hInvMass->GetYaxis()->SetTitle(Form("Counts/%.1f MeV/#it{c}^{2}", hInvMass->GetBinWidth(1) * 1000));
        hInvMass->GetXaxis()->SetNdivisions(505);
        hInvMass->GetYaxis()->SetTitleOffset(1.45);
        hInvMass->SetLineWidth(1);
        hInvMass->SetTitle("");

        // Sideband histogram for initial background parameters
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
        fitBkg->SetParNames("p0", "p1", "p2", "p3");
        fitBkg->SetParameters(1.0, 1.0, 1.0, 1.0);
        hBkg->Fit(fitBkg, "REBMQ0");

        // Weighted detector resolution for this pT bin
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

        double resolution = (totalWeight > 0) ? weightedResolution / totalWeight : 0.0127;
        cout << "\n[" << minPhiPhipT << " - " << maxPhiPhipT
             << " GeV/c] Weighted resolution = " << resolution << " GeV/c^2" << endl;

        // Initial combined fit
        TF1 *fInitialCombinedFit = new TF1(Form("fInitialCombinedFit_%zu", ip), VoigtExpol, FIT_MIN, FIT_MAX, 8);
        fInitialCombinedFit->SetParNames("SignalYield", "Mass", "Resolution", "Width", "p0", "p1", "p2", "p3");
        fInitialCombinedFit->SetParameter(0, 100.0);
        fInitialCombinedFit->SetParameter(1, 2.70);
        fInitialCombinedFit->FixParameter(2, resolution);
        fInitialCombinedFit->SetParameter(3, 0.012);
        fInitialCombinedFit->SetParameter(4, fitBkg->GetParameter(0));
        fInitialCombinedFit->SetParameter(5, fitBkg->GetParameter(1));
        fInitialCombinedFit->SetParameter(6, fitBkg->GetParameter(2));
        fInitialCombinedFit->SetParameter(7, fitBkg->GetParameter(3));
        fInitialCombinedFit->SetParLimits(0, 0.0, 1.0e4);
        fInitialCombinedFit->SetParLimits(1, 2.65, 2.75);
        fInitialCombinedFit->SetParLimits(3, 0.008, 0.8);
        hInvMass->Fit(fInitialCombinedFit, "REBMSQ0");

        // Likelihood fit (S + B)
        TF1 *fitFunc = new TF1(Form("fitFunc_%zu", ip), VoigtExpol, FIT_MIN, FIT_MAX, 8);
        fitFunc->SetParNames("SignalYield", "Mass", "Resolution", "Width", "p0", "p1", "p2", "p3");
        fitFunc->SetParameter(0, fInitialCombinedFit->GetParameter(0));
        fitFunc->SetParameter(1, fInitialCombinedFit->GetParameter(1));
        fitFunc->FixParameter(2, resolution);
        fitFunc->SetParameter(3, fInitialCombinedFit->GetParameter(3)); // fixed from 15.0 GeV
        fitFunc->SetParameter(4, fInitialCombinedFit->GetParameter(4));
        fitFunc->SetParameter(5, fInitialCombinedFit->GetParameter(5));
        fitFunc->SetParameter(6, fInitialCombinedFit->GetParameter(6));
        fitFunc->SetParameter(7, fInitialCombinedFit->GetParameter(7));
        fitFunc->SetParLimits(0, 0.0, 1.0e4);
        fitFunc->SetParLimits(1, 2.65, 2.75);
        fitFunc->SetParLimits(3, 0.002, 0.04);

        TFitResultPtr fitResultSB = hInvMass->Fit(fitFunc, "LIRMSQ0");
        if (fitResultSB.Get() == nullptr)
        {
            cout << "ERROR: S+B fit failed for pT " << minPhiPhipT << "-" << maxPhiPhipT << endl;
            continue;
        }

        double signalYield = fitFunc->GetParameter(0);
        double signalYieldErr = fitFunc->GetParError(0);
        double massFit = fitFunc->GetParameter(1);
        double massErr = fitFunc->GetParError(1);
        double widthFit = fitFunc->GetParameter(3);
        double widthErr = fitFunc->GetParError(3);
        double binWidth = hInvMass->GetBinWidth(1);
        double nSigCounts = signalYield / binWidth;
        double nSigCountsErr = signalYieldErr / binWidth;
        double logL_SB = fitResultSB->MinFcnValue();

        // Background-only likelihood fit
        TF1 *fitBOnly = new TF1(Form("fitBOnly_%zu", ip), expPol3, FIT_MIN, FIT_MAX, 4);
        fitBOnly->SetParNames("p0", "p1", "p2", "p3");
        fitBOnly->SetParameters(fInitialCombinedFit->GetParameter(4), fInitialCombinedFit->GetParameter(5),
                                fInitialCombinedFit->GetParameter(6), fInitialCombinedFit->GetParameter(7));
        TFitResultPtr fitResultB = hInvMass->Fit(fitBOnly, "RILMES0Q");
        if (fitResultB.Get() == nullptr)
        {
            cout << "ERROR: B-only fit failed for pT " << minPhiPhipT << "-" << maxPhiPhipT << endl;
            continue;
        }

        double logL_B = fitResultB->MinFcnValue();
        double q0 = std::max(0.0, 2.0 * (logL_B - logL_SB));
        double significance = TMath::Sqrt(q0);
        double pValue = 0.5 * TMath::Erfc(significance / TMath::Sqrt(2.0));

        cout << "M = " << massFit << " +/- " << massErr
             << " | Gamma = " << widthFit * 1000 << " +/- " << widthErr * 1000 << " MeV"
             << " | Nsig = " << nSigCounts << " +/- " << nSigCountsErr
             << " | Z = " << significance << " sigma | p0 = " << pValue << endl;

        // Draw on the corresponding pad
        cAll->cd(ip + 1);
        gPad->SetLeftMargin(0.15);
        gPad->SetRightMargin(0.04);
        gPad->SetTopMargin(0.11);
        gPad->SetBottomMargin(0.14);

        // Dynamic Y range with headroom for top legend/banner
        double yMin = hInvMass->GetMinimum();
        double yMax = hInvMass->GetMaximum();
        double ySpan = yMax - yMin;
        hInvMass->GetYaxis()->SetRangeUser(yMin - 0.42 * ySpan, yMax + 0.45 * ySpan);
        hInvMass->Draw("pe");

        fitFunc->SetLineColor(kRed + 1);
        fitFunc->SetLineWidth(2);
        fitFunc->Draw("same");

        TF1 *fitBkgFinal = new TF1(Form("fitBkgFinal_%zu", ip), expPol3, FIT_MIN, FIT_MAX, 4);
        fitBkgFinal->SetParameters(fitFunc->GetParameter(4), fitFunc->GetParameter(5), fitFunc->GetParameter(6), fitFunc->GetParameter(7));
        fitBkgFinal->SetLineColor(kBlue);
        fitBkgFinal->SetLineStyle(2);
        fitBkgFinal->SetLineWidth(2);
        fitBkgFinal->Draw("same");

        TF1 *fitSignal = new TF1(Form("fitSignal_%zu", ip), voigt, FIT_MIN, FIT_MAX, 4);
        fitSignal->SetParameters(fitFunc->GetParameter(0), fitFunc->GetParameter(1), fitFunc->GetParameter(2), fitFunc->GetParameter(3));
        fitSignal->SetLineColor(kRed);
        fitSignal->SetLineStyle(2);
        fitSignal->SetLineWidth(2);
        fitSignal->Draw("same");

        // Highlighted pT range banner centered at the top of the panel
        TPaveText *ptBanner = new TPaveText(0.26, 0.905, 0.84, 0.975, "NDC");
        ptBanner->SetFillColor(kYellow - 9);
        ptBanner->SetLineColor(kOrange + 2);
        ptBanner->SetLineWidth(1);
        ptBanner->SetTextFont(62);
        ptBanner->SetTextSize(0.042);
        ptBanner->SetTextAlign(22);
        if (minPhiPhipT < 11)
            ptBanner->AddText(Form("%.1f > #it{p}_{T}^{#phi#phi} < %.1f GeV/#it{c}", minPhiPhipT, maxPhiPhipT));
        else
            ptBanner->AddText(Form("#it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", minPhiPhipT));
        ptBanner->Draw();

        // Legend
        TLegend *legend = new TLegend(0.55, 0.67, 0.93, 0.87);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextFont(42);
        legend->SetTextSize(0.032);
        (ip == 0) ? legend->AddEntry((TObject *)0, "#Delta#it{M}_{#phi} < 0.004 GeV/#it{c}^{2}", "") : legend->AddEntry((TObject *)0, "#Delta#it{M}_{#phi} < 0.005 GeV/#it{c}^{2}", "");
        legend->AddEntry(fitFunc, "Voigt + expol3", "l");
        legend->AddEntry(fitBkgFinal, "expol3 (bkg)", "l");
        legend->AddEntry(fitSignal, "Voigt", "l");
        legend->Draw();

        // Fit parameters & text
        TLatex *latex = new TLatex();
        latex->SetNDC();
        latex->SetTextFont(42);
        latex->SetTextSize(0.033);
        latex->DrawLatex(0.18, 0.84, "LHC26_pass1_skimmed");
        latex->DrawLatex(0.18, 0.79, Form("Fit: [%.2f, %.2f] GeV/#it{c}^{2}", FIT_MIN, FIT_MAX));

        latex->SetTextSize(0.032);
        latex->DrawLatex(0.18, 0.36, Form("M = %.4f #pm %.4f GeV/#it{c}^{2}", massFit, massErr));
        latex->DrawLatex(0.18, 0.315, Form("#Gamma = %.1f #pm %.1f MeV/#it{c}^{2}", widthFit * 1000, widthErr * 1000));
        latex->DrawLatex(0.18, 0.27, Form("Res. = %.1f MeV/#it{c}^{2} (fixed)", resolution * 1000));
        // latex->DrawLatex(0.18, 0.225, Form("N_{sig} = %.1f #pm %.1f", nSigCounts, nSigCountsErr));
        latex->DrawLatex(0.18, 0.225, Form("#chi^{2}/NDF = %.2f / %d", fitFunc->GetChisquare(), fitFunc->GetNDF()));
        // latex->DrawLatex(0.18, 0.135, Form("Z = %.2f #sigma (p_{0} = %.2e)", significance, pValue));

        gMasses->SetPoint(ip, (minPhiPhipT + maxPhiPhipT) / 2.0, massFit);
        gMasses->SetPointError(ip, (maxPhiPhipT - minPhiPhipT) / 2.0, massErr);

        delete hUnlike;
        delete hUnlikeClone2;
    }

    TF1 *pol1 = new TF1("pol0", "pol0", 8.0, 100.0);
    gMasses->Fit(pol1, "R");

    TCanvas *cMasses = new TCanvas("cMasses", "Mass vs pT", 800, 600);
    gMasses->SetMarkerStyle(20);
    gMasses->SetMarkerSize(1.2);
    gMasses->SetTitle("Mass vs pT");
    gMasses->GetXaxis()->SetTitle("#it{p}_{T}^{#phi#phi} (GeV/#it{c})");
    gMasses->GetYaxis()->SetTitle("Mass (GeV/#it{c}^{2})");
    gMasses->Draw("AP");
    pol1->SetLineColor(kRed);
    pol1->SetLineWidth(2);
    pol1->Draw("same");

    cAll->Update();
    // cAll->SaveAs("../../output/doublePhi/LocalTests/TetraquarkFit/New/pTVariation/Fit_expol_4panel_pT_deltaM5.pdf");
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