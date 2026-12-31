#include <iostream>
#include <TRandom.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLine.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>
#include "../src/style.h"

TFile *OpenFile(const string &path);
template <typename T>
T *GetHisto(TFile *f, const std::string &name);

Double_t expPol3(Double_t *x, Double_t *par)
{
    return (pow(x[0], par[0])) * TMath::Exp(par[1] * x[0] + par[2] * x[0] * x[0] + par[3] * x[0] * x[0] * x[0]);
}

// Double_t voigt(Double_t *x, Double_t *par)
// {
//     return (par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]));
// }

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

void doublePhiOpti5Voigt_ULwithToys()
{
    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);
    TString savepath = "../../output/doublePhi/LocalTests/TetraquarkFit/New/UpperLimit";
    int rebinFactor = 8;
    float minPhiPhipT = 9.0;
    float maxPhiPhipT = 100.0; // 100.0
    const double FIT_MIN = 2.42;
    const double FIT_MAX = 2.90;

    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);
    ////======Pair=========
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/Pair/processopti5/AnalysisResults.root");

    ////=====New===========
    TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults_opti5_PID2003_coarseBins.root");
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults_opti5_PID2003.root");
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults23_opti5.root");
    // TFile *fInput = OpenFile("../../../OutputDoublePhi/New/processopti5/AnalysisResults_opti5_PID2003_coarseBins.root");
    // TFile *fInput = OpenFile("../../../OutputDoublePhi/New/processopti5/AnalysisResults26_opti5_noTrigger.root"); // no trigger

    THnSparseF *hUnlike = GetHisto<THnSparseF>(fInput, "doublephimeson/SEMassDoublePhi");
    THnSparseF *hUnlikeClone = (THnSparseF *)hUnlike->Clone("hUnlikeClone");
    THnSparseF *hUnlikeClone2 = (THnSparseF *)hUnlike->Clone("hUnlikeClone2");

    // TH1D *hPt = hUnlike->Projection(1, "E");
    // TH1D *hPhiPtAsymmetry = hUnlike->Projection(2, "E");
    // TH1D *hRapidity = hUnlike->Projection(3, "E");
    // TH1D *hPhi1Mass = hUnlike->Projection(4, "E");
    // TH1D *hPhi2Mass = hUnlike->Projection(5, "E");
    // TH1D *hDeltaM = hUnlike->Projection(6, "E");
    // TH1D *hnKaonTOF = hUnlike->Projection(7, "E");
    // TH1D *hCombinedPID4Kaon = hUnlike->Projection(8, "E");

    int lowpT = hUnlike->GetAxis(1)->FindBin(minPhiPhipT + 0.001);
    int highpT = hUnlike->GetAxis(1)->FindBin(maxPhiPhipT - 0.001);

    int lowPhiPtAsymmetry = hUnlike->GetAxis(2)->FindBin(0.0 + 0.0001);
    int highPhiPtAsymmetry = hUnlike->GetAxis(2)->FindBin(1.0 - 0.0001);

    int lowRapidity = hUnlike->GetAxis(3)->FindBin(-0.8 + 0.0001);
    int highRapidity = hUnlike->GetAxis(3)->FindBin(0.8 - 0.0001);

    int lowPhi1Mass = hUnlike->GetAxis(4)->FindBin(1.00 + 0.0001);
    int highPhi1Mass = hUnlike->GetAxis(4)->FindBin(1.04 - 0.0001);

    int lowPhi2Mass = hUnlike->GetAxis(5)->FindBin(1.00 + 0.0001);
    int highPhi2Mass = hUnlike->GetAxis(5)->FindBin(1.04 - 0.0001);

    int lowDeltaM = hUnlike->GetAxis(6)->FindBin(0.0 + 0.00001);
    int highDeltaM = hUnlike->GetAxis(6)->FindBin(0.005 - 0.00001);

    int lownKaonTOF = hUnlike->GetAxis(7)->FindBin(0.0 + 0.0001);
    int highnKaonTOF = hUnlike->GetAxis(7)->FindBin(4.0 - 0.0001);

    int lowCombinedPID4Kaon = hUnlike->GetAxis(8)->FindBin(0.0 + 0.0001);
    int highCombinedPID4Kaon = hUnlike->GetAxis(8)->FindBin(4.0 - 0.0001);

    hUnlike->GetAxis(1)->SetRange(lowpT, highpT);
    // hUnlike->GetAxis(2)->SetRange(lowPhiPtAsymmetry, highPhiPtAsymmetry);
    // hUnlike->GetAxis(3)->SetRange(lowRapidity, highRapidity);
    // hUnlike->GetAxis(4)->SetRange(lowPhi1Mass, highPhi1Mass);
    // hUnlike->GetAxis(5)->SetRange(lowPhi2Mass, highPhi2Mass);
    hUnlike->GetAxis(6)->SetRange(lowDeltaM, highDeltaM);
    // hUnlike->GetAxis(7)->SetRange(lownKaonTOF, highnKaonTOF);
    // hUnlike->GetAxis(8)->SetRange(lowCombinedPID4Kaon, highCombinedPID4Kaon);

     TAxis *massAxis = hUnlike->GetAxis(0);
    int lowMassBin = massAxis->FindBin(FIT_MIN + 0.000001);
    int highMassBin = massAxis->FindBin(FIT_MAX - 0.000001);
    massAxis->SetRange(lowMassBin, highMassBin);

    TH1D *hInvMass = hUnlike->Projection(0, "E");
    SetHistoQA(hInvMass);
    hInvMass->Rebin(rebinFactor);
    hInvMass->GetXaxis()->SetRangeUser(FIT_MIN, FIT_MAX);
    hInvMass->GetXaxis()->SetTitle("#it{M}_{#phi#phi} (GeV/#it{c}^{2})");
    hInvMass->GetYaxis()->SetTitle(Form("Counts/%.1f MeV/#it{c}^{2}", hInvMass->GetBinWidth(1) * 1000));
    hInvMass->GetXaxis()->SetNdivisions(505);

    int lowDeltaMBkg = hUnlikeClone->GetAxis(6)->FindBin(0.005 + 0.00001);
    int highDeltaMBkg = hUnlikeClone->GetAxis(6)->FindBin(100 - 0.00001);
    hUnlikeClone->GetAxis(6)->SetRange(lowDeltaMBkg, highDeltaMBkg);

    TH1D *hInvMassBkg = hUnlikeClone->Projection(0, "E");
    SetHistoQA(hInvMassBkg);
    hInvMassBkg->Rebin(rebinFactor);
    hInvMassBkg->GetXaxis()->SetRangeUser(FIT_MIN, FIT_MAX);

    TH1D *hBkg = (TH1D *)hInvMass->Clone("hBkg");
    hBkg->Reset();

    for (int i = 1; i <= hInvMass->GetNbinsX(); i++)
    {
        double x = hInvMass->GetBinCenter(i);

        // Exclude signal region
        if (x >= 2.65 && x <= 2.75)
            continue;

        hBkg->SetBinContent(i, hInvMass->GetBinContent(i));
        hBkg->SetBinError(i, hInvMass->GetBinError(i));
    }

    TCanvas *cBkg = new TCanvas("cBkg", "Background", 720, 720);
    SetCanvasStyle(cBkg, 0.15, 0.03, 0.05, 0.15);
    hBkg->Draw("pe");

    TF1 *fitBkg = new TF1("fitBkg", expPol3, FIT_MIN, FIT_MAX, 4);
    fitBkg->SetParNames("p0", "p1", "p2", "p3");
    fitBkg->SetParameters(1.0, 1.0, 1.0, 1.0);
    hBkg->Fit(fitBkg, "REBM");

    TCanvas *cInvMass = new TCanvas("cInvMass", "Invariant Mass", 720, 720);
    SetCanvasStyle(cInvMass, 0.15, 0.03, 0.05, 0.15);
    hInvMass->GetYaxis()->SetRangeUser(1.9e3, 4.7e3); // pT>9
    // hInvMass->GetYaxis()->SetRangeUser(1.1e3, 2.9e3); // pT>10
    // hInvMass->GetYaxis()->SetRangeUser(5.9e3, 13.5e3); // 6 < pT < 7
    // hInvMass->GetYaxis()->SetRangeUser(2.8e3, 6.3e3); // 7 < pT < 8
    hInvMass->Draw("pe");

    TLatex *latex = new TLatex();
    latex->SetNDC();
    latex->SetTextFont(22);
    latex->SetTextSize(0.03);
    // latex->DrawLatex(0.50, 0.88, "#Delta#it{M}_{#phi} < 0.005 GeV/#it{c}^{2}");
    // latex->DrawLatex(0.50, 0.80, Form("#it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", minPhiPhipT));
    // cInvMass->SaveAs(savepath + "/New/InvariantMassWithoutFit.png");

    //// File to obtain the phi-phi peak resolution
    TFile *fileRes = OpenFile("massresol_LHC26pp_apass1_cent0-100_pythia8_seed42_graphs.root");

    TGraphAsymmErrors *gResVspT = (TGraphAsymmErrors *)fileRes->Get("graph_res_pre_PhiPhi");
    TAxis *ptAxis = hUnlikeClone2->GetAxis(1);

    // Multiplicity selection
    hUnlikeClone2->GetAxis(6)->SetRange(lowDeltaMBkg, highDeltaMBkg);

    double weightedResolution = 0.0;
    double totalWeight = 0.0;

    for (int i = 0; i < gResVspT->GetN(); i++)
    {
        double pT = 0., res = 0.;
        gResVspT->GetPoint(i, pT, res);

        // Find corresponding pT bin
        int ptBin = ptAxis->FindBin(pT);

        double lowpt = ptAxis->GetBinLowEdge(ptBin);
        double highpt = ptAxis->GetBinUpEdge(ptBin);

        // Select only pT > 9 GeV/c
        // if (highpt <= minPhiPhipT || lowpt >= maxPhiPhipT)
        if (highpt <= minPhiPhipT)
            continue;

        // Set pT range
        hUnlikeClone2->GetAxis(1)->SetRange(ptBin, ptBin);

        // Project invariant mass
        TH1D *hRawPhiPhi = hUnlikeClone2->Projection(0, "E");

        // Raw counts
        double weight = hRawPhiPhi->GetEntries();

        weightedResolution += res * weight;
        totalWeight += weight;

        cout << "Graph point: " << i << ", pT value " << pT << ", " << " histogram pT range: [" << lowpt << ", " << highpt << "] Resolution: " << res << " Raw counts: " << weight << endl;

        delete hRawPhiPhi;
    }

    double resolution = (totalWeight > 0)
                            ? weightedResolution / totalWeight
                            : 0.0;

    cout << "Weighted resolution for pT > 9 GeV/c: "
         << resolution << " GeV/c^2" << endl;

    // TCanvas *cpTresolution = new TCanvas("cpTresolution", "pT Resolution", 720, 720);
    // SetCanvasStyle(cpTresolution, 0.16, 0.03, 0.05, 0.15);
    // gResVspT->SetTitle(0);
    // gResVspT->SetMarkerStyle(20);
    // gResVspT->SetMarkerSize(1.0);
    // gResVspT->SetLineWidth(2);
    // gResVspT->GetXaxis()->CenterTitle(true);
    // gResVspT->GetXaxis()->SetLabelOffset(0.015);
    // gResVspT->GetXaxis()->SetLabelFont(42);
    // gResVspT->GetXaxis()->SetTitleFont(42);
    // gResVspT->GetXaxis()->SetLabelSize(0.045);
    // gResVspT->GetXaxis()->SetTitleSize(0.05);
    // gResVspT->GetXaxis()->SetTickLength(0.04);
    // gResVspT->GetXaxis()->SetTitleOffset(1.4);
    // gResVspT->GetYaxis()->SetTitleOffset(1.5);
    // gResVspT->GetYaxis()->CenterTitle(true);
    // gResVspT->GetYaxis()->SetLabelOffset(0.015);
    // gResVspT->GetYaxis()->SetLabelFont(42);
    // gResVspT->GetYaxis()->SetLabelSize(0.045);
    // gResVspT->GetYaxis()->SetTickLength(0.04);
    // gResVspT->GetYaxis()->SetTitleSize(0.05);
    // gResVspT->GetYaxis()->SetTitleFont(42);
    // gResVspT->GetYaxis()->SetMaxDigits(3);
    // gResVspT->SetTitle(0);
    // gResVspT->GetXaxis()->SetTitle("#it{p}_{T}^{#phi#phi} (GeV/#it{c})");
    // gResVspT->GetYaxis()->SetTitle("#sigma_{#it{M}_{#phi#phi}} (GeV/#it{c}^{2})");
    // gResVspT->Draw("AP");
    // cpTresolution->SaveAs("../../output/doublePhi/LocalTests/TetraquarkFit/New/pTResolution.pdf");

    // double resolution = 0.0127; // Obtained from the above commented code for pT>9 GeV/c
    // // double resolution = 0.0133; // for pT>10 GeV/c

    // // Normalize the background from deltaM>0.005
    int lowNormBin = hInvMassBkg->GetXaxis()->FindBin(2.85 + 0.00001);
    int highNormBin = hInvMassBkg->GetXaxis()->FindBin(2.90 - 0.00001);
    double SigCounts = hInvMass->Integral(lowNormBin, highNormBin);
    double BkgCounts = hInvMassBkg->Integral(lowNormBin, highNormBin);
    double scaleFactor = SigCounts / BkgCounts;
    hInvMassBkg->Scale(scaleFactor);
    hInvMassBkg->SetLineColor(kRed);
    hInvMassBkg->SetMarkerColor(kRed);
    // hInvMassBkg->Draw("HISTe same");

    // TLegend *legTemp = new TLegend(0.35, 0.75, 0.9, 0.92);
    // legTemp->SetBorderSize(0);
    // legTemp->SetFillStyle(0);
    // legTemp->SetTextFont(42);
    // legTemp->SetTextSize(0.03);
    // legTemp->AddEntry(hInvMass, "#Delta#it{M}_{#phi} < 0.005", "pe");
    // legTemp->AddEntry(hInvMassBkg, "#Delta#it{M}_{#phi} #geq 0.005", "l");
    // legTemp->AddEntry((TObject *)0, "Normalized in 2.85 < #it{M}_{#phi#phi} < 2.90 GeV/#it{c}^{2}", "");
    // legTemp->Draw();
    // cInvMass->SaveAs(savepath + "/InvariantMassWithoutFit.png");

    TF1 *fInitialCombinedFit = new TF1("fInitialCombinedFit", VoigtExpol, FIT_MIN, FIT_MAX, 8);
    fInitialCombinedFit->SetParNames("SignalYield", "Mass", "Resolution", "Width", "p0", "p1", "p2", "p3");
    fInitialCombinedFit->SetParameter(0, 100.0);      // Signal yield
    fInitialCombinedFit->SetParameter(1, 2.70);       // Mass
    fInitialCombinedFit->FixParameter(2, resolution); // Gaussian Width (Detector Resolution)
    fInitialCombinedFit->SetParameter(3, 0.015);      // Lorentzian Width (Resonance Width)

    fInitialCombinedFit->SetParameter(4, fitBkg->GetParameter(0));
    fInitialCombinedFit->SetParameter(5, fitBkg->GetParameter(1));
    fInitialCombinedFit->SetParameter(6, fitBkg->GetParameter(2));
    fInitialCombinedFit->SetParameter(7, fitBkg->GetParameter(3));

    fInitialCombinedFit->SetParLimits(0, 0.0, 1.0e4);
    fInitialCombinedFit->SetParLimits(1, 2.65, 2.75);
    fInitialCombinedFit->SetParLimits(3, 0.008, 0.08);
    fInitialCombinedFit->SetLineStyle(2);
    fInitialCombinedFit->SetLineColor(kMagenta);
    hInvMass->Fit(fInitialCombinedFit, "REBMS");

    //============================================================
    // Likelihood fit (S + B)
    //============================================================

    TF1 *fitFunc = new TF1("fitFunc", VoigtExpol, FIT_MIN, FIT_MAX, 8);
    fitFunc->SetParNames("SignalYield", "Mass", "Resolution", "Width", "p0", "p1", "p2", "p3");

    fitFunc->SetParameter(0, fInitialCombinedFit->GetParameter(0)); // Signal yield
    fitFunc->SetParameter(1, fInitialCombinedFit->GetParameter(1)); // Mass
    fitFunc->FixParameter(2, resolution);                           // Gaussian Width (detector Resolution)
    fitFunc->SetParameter(3, 0.015);                                // Lorentzian Width (Resonance Width)

    fitFunc->SetParameter(4, fInitialCombinedFit->GetParameter(4));
    fitFunc->SetParameter(5, fInitialCombinedFit->GetParameter(5));
    fitFunc->SetParameter(6, fInitialCombinedFit->GetParameter(6));
    fitFunc->SetParameter(7, fInitialCombinedFit->GetParameter(7));

    fitFunc->SetParLimits(0, 0.0, 1.0e4);
    fitFunc->SetParLimits(1, 2.65, 2.75);
    fitFunc->SetParLimits(3, 0.008, 0.08);

    // ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(20000);
    TFitResultPtr fitResultSB = hInvMass->Fit(fitFunc, "LIRMS");

    if (fitResultSB.Get() == nullptr)
    {
        cout << "ERROR: S+B likelihood fit failed!" << endl;
        return;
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

    cout << endl;
    cout << "==========================================" << endl;
    cout << "       S + B LIKELIHOOD FIT" << endl;
    cout << "==========================================" << endl;

    cout << "Mass  = " << massFit << " +/- " << massErr << " GeV/c2" << endl;
    cout << "Width = " << widthFit << " +/- " << widthErr << " GeV/c2" << endl;
    cout << "Signal yield S = " << nSigCounts << " +/- " << nSigCountsErr << endl;

    double logL_SB = fitResultSB->MinFcnValue();

    //============================================================
    //      Background-only likelihood fit
    //============================================================
    TF1 *fitBOnly = new TF1("fitBOnly", expPol3, FIT_MIN, FIT_MAX, 4);
    fitBOnly->SetParNames("p0", "p1", "p2", "p3");
    fitBOnly->SetParameters(fInitialCombinedFit->GetParameter(4), fInitialCombinedFit->GetParameter(5), fInitialCombinedFit->GetParameter(6), fInitialCombinedFit->GetParameter(7));
    TFitResultPtr fitResultB = hInvMass->Fit(fitBOnly, "RILMES0");

    if (fitResultB.Get() == nullptr)
    {
        cout << "ERROR: Background-only likelihood fit failed!" << endl;
        return;
    }
    double logL_B = fitResultB->MinFcnValue();

    //============================================================
    // Likelihood-ratio test statistic and significance
    //============================================================
    double q0 = 2.0 * (logL_B - logL_SB);

    if (q0 < 0)
        q0 = 0.0;

    double significance = TMath::Sqrt(q0);

    //============================================================
    // p-value
    //
    // For a one-sided discovery test:
    // p0 = 0.5 * erfc(Z/sqrt(2))
    //
    // The factor 0.5 accounts for the physical boundary
    // S >= 0 in the asymptotic Cowan et al. treatment.
    //============================================================

    double pValue = 0.5 * TMath::Erfc(significance / TMath::Sqrt(2.0));

    cout << endl;
    cout << "==========================================" << endl;
    cout << "       LIKELIHOOD-RATIO RESULTS" << endl;
    cout << "==========================================" << endl;

    cout << "S+B MinFcnValue = " << logL_SB << endl;
    cout << "B-only MinFcnValue = " << logL_B << endl;
    cout << "q0 = " << q0 << endl;
    cout << "Signal yield S = " << nSigCounts << " +/- " << nSigCountsErr << endl;
    cout << "Significance Z = " << significance << " sigma" << endl;
    cout << "p0 = " << pValue << endl;
    cout << "==========================================" << endl;

    //============================================================
    // Draw S+B fit
    //============================================================

    // S+B total fit
    fitFunc->SetLineColor(kRed + 1);
    fitFunc->SetLineWidth(2);
    fitFunc->Draw("same");

    // Background from S+B fit (for drawing)
    TF1 *fitBkgFinal = new TF1("fitBkgFinal", expPol3, FIT_MIN, FIT_MAX, 4);
    fitBkgFinal->SetParameters(fitFunc->GetParameter(4), fitFunc->GetParameter(5), fitFunc->GetParameter(6), fitFunc->GetParameter(7));
    fitBkgFinal->SetLineColor(kBlue);
    fitBkgFinal->SetLineStyle(2);
    fitBkgFinal->Draw("same");

    // Signal component (for drawing)
    TF1 *fitSignal = new TF1("fitSignal", voigt, FIT_MIN, FIT_MAX, 4);
    fitSignal->SetParameters(fitFunc->GetParameter(0), fitFunc->GetParameter(1), fitFunc->GetParameter(2), fitFunc->GetParameter(3));
    fitSignal->SetLineColor(kRed);
    fitSignal->SetLineStyle(2);
    fitSignal->Draw("same");
    cout << "Signal in +-3sigma is " << fitSignal->Integral(massFit - 10 * widthFit, massFit + 10 * widthFit) << endl;
    cout << "bkg p0 " << fitBkgFinal->GetParameter(0) << " p1 " << fitBkgFinal->GetParameter(1) << " p2 " << fitBkgFinal->GetParameter(2) << " p3 " << fitBkgFinal->GetParameter(3) << endl;

    TLegend *legend = new TLegend(0.51, 0.67, 0.9, 0.88);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.03);
    legend->AddEntry((TObject *)0, Form("%.1f < #it{p}_{T}^{#phi#phi} < %.1f GeV/#it{c}", minPhiPhipT, maxPhiPhipT), "");
    legend->AddEntry((TObject *)0, "#Delta M > 0.005", "");
    // legend->AddEntry(hInvMass, Form("#Delta M < 0.005, #it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", minPhiPhipT), "pe");
    // legend->AddEntry((TObject *)0, Form("Fit range: [%.2f, %.2f] GeV/#it{c}^{2}", FIT_MIN, FIT_MAX), "");
    legend->AddEntry(fitFunc, "Voigt + expol3", "l");
    legend->AddEntry(fitBkgFinal, "expol3 (bkg)", "l");
    legend->AddEntry(fitSignal, "Voigt", "l");
    legend->Draw();

    latex->DrawLatex(0.2, 0.43, Form("M = %.4f #pm %.4f GeV/c^{2}", massFit, massErr));
    latex->DrawLatex(0.2, 0.39, Form("#Gamma = %.1f #pm %.1f MeV/c^{2}", widthFit * 1000, widthErr * 1000));
    latex->DrawLatex(0.2, 0.35, Form("Resolution = %.1f MeV/c^{2} (fixed)", resolution * 1000));
    latex->DrawLatex(0.2, 0.31, Form("N_{sig} = %.1f #pm %.1f", nSigCounts, nSigCountsErr));
    latex->DrawLatex(0.2, 0.27, Form("#Chi^{2}/NDF = %.2f / %d", fitFunc->GetChisquare(), fitFunc->GetNDF()));
    latex->DrawLatex(0.2, 0.23, Form("p-value = %.3e", pValue));
    latex->DrawLatex(0.2, 0.19, Form("Significance (Z) = %.2f #sigma", significance));
    latex->DrawLatex(0.22, 0.85, "LHC26_pass1_skimmed");
    // cInvMass->SaveAs(savepath + "/InvariantMassWithFit.png");
    latex->SetTextFont(22);
    latex->SetTextSize(0.035);
    latex->DrawLatex(0.55, 0.90, Form("Fit range: [%.2f, %.2f] GeV/#it{c}^{2}", FIT_MIN, FIT_MAX));

    // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/Fit_expol_%.2f-%.2f.pdf", FIT_MIN, FIT_MAX));
    // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/pTVariation/Fit_expol_%.1f-%.1f.pdf", minPhiPhipT, maxPhiPhipT));

    //    //============================================================
    //     // Upper limit on the width
    //     //============================================================

    //============================================================
    // Intrinsic-width likelihood scan and 90% CL upper limit
    // (same VoigtExpol model and LIRMS likelihood fit as above)
    //============================================================
    const double Q90 = 1.642374415149816; // [Phi^{-1}(0.90)]^2, one-sided asymptotic
    const double GMAX = 0.100;            // 100 MeV/c^2 in GeV/c^2
    const double GSTEP = 0.001;           // 1 MeV/c^2 step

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
    widthGrid.push_back(widthFit);
    std::sort(widthGrid.begin(), widthGrid.end());
    widthGrid.erase(std::unique(widthGrid.begin(), widthGrid.end(),
                                [](double a, double b)
                                { return std::abs(a - b) < 1e-7; }),
                    widthGrid.end());

    auto runWidthScan = [&](bool fixedMass) -> std::vector<WidthScanPoint>
    {
        std::vector<WidthScanPoint> points;
        std::vector<double> prevPars(8);
        for (int p = 0; p < 8; ++p)
            prevPars[p] = fitFunc->GetParameter(p);
        bool hasPrev = false;

        TF1 *fScan = new TF1(fixedMass ? "fScanFixedM" : "fScanProfM",
                             VoigtExpol, FIT_MIN, FIT_MAX, 8);
        fScan->SetParNames("SignalYield", "Mass", "Resolution", "Width",
                           "p0", "p1", "p2", "p3");

        cout << "Running " << (fixedMass ? "fixed-mass" : "profile")
             << " width scan (" << widthGrid.size() << " points)..." << endl;

        for (size_t idx = 0; idx < widthGrid.size(); ++idx)
        {
            double g = widthGrid[idx];
            auto fitWithSeed = [&](const std::vector<double> &seed) -> TFitResultPtr
            {
                for (int p = 0; p < 8; ++p)
                    fScan->SetParameter(p, seed[p]);

                fScan->SetParLimits(0, 0.0, 1.0e4);
                fScan->FixParameter(2, resolution);
                fScan->FixParameter(3, g);

                if (fixedMass)
                    fScan->FixParameter(1, massFit);
                else
                    fScan->SetParLimits(1, 2.65, 2.75);

                // Dropped "M" (IMPROVE) so each scan point finishes quickly
                return hInvMass->Fit(fScan, "LIRSQ0");
            };

            // Warm-start from previous point if available, else from best fit
            std::vector<double> primarySeed(8);
            if (hasPrev)
            {
                primarySeed = prevPars;
            }
            else
            {
                for (int p = 0; p < 8; ++p)
                    primarySeed[p] = fitFunc->GetParameter(p);
            }

            TFitResultPtr r = fitWithSeed(primarySeed);
            bool ok = r.Get() && r->IsValid();

            // Retry with best-fit seed ONLY if warm-start failed
            if (!ok && hasPrev)
            {
                std::vector<double> bestSeed(8);
                for (int p = 0; p < 8; ++p)
                    bestSeed[p] = fitFunc->GetParameter(p);
                r = fitWithSeed(bestSeed);
                ok = r.Get() && r->IsValid();
            }

            double minVal = ok ? r->MinFcnValue() : 1e30;
            std::vector<double> savedPars(8);
            if (ok)
            {
                for (int p = 0; p < 8; ++p)
                    savedPars[p] = fScan->GetParameter(p);
                prevPars = savedPars;
                hasPrev = true;
            }

            double d2nll = ok ? 2.0 * (minVal - logL_SB)
                              : std::numeric_limits<double>::quiet_NaN();
            points.push_back({g, d2nll, ok, savedPars});

            if (idx % 10 == 0 || idx == widthGrid.size() - 1)
                cout << "  [" << idx + 1 << "/" << widthGrid.size()
                     << "] Gamma = " << g * 1000.0
                     << " MeV, d2nll = " << d2nll
                     << ", ok = " << ok << endl;
        }

        delete fScan;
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

    // Uppermost crossing of -2 Delta ln L = Q90 to the right of best-fit width
    auto computeUpperLimit = [&](const std::vector<WidthScanPoint> &pts) -> double
    {
        if (!isScanValid(pts) || pts.empty() || pts.back().delta2nll <= Q90)
            return std::numeric_limits<double>::quiet_NaN();

        double limit = std::numeric_limits<double>::quiet_NaN();
        for (size_t i = 1; i < pts.size(); ++i)
        {
            const auto &a = pts[i - 1];
            const auto &b = pts[i];
            if (b.gamma <= widthFit)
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
    std::vector<WidthScanPoint> scanFixed = runWidthScan(true); // mass fixed at massFit

    bool profValid = isScanValid(scanProf);
    bool fixedValid = isScanValid(scanFixed);
    double ulProf = computeUpperLimit(scanProf);   // GeV/c^2
    double ulFixed = computeUpperLimit(scanFixed); // GeV/c^2

    cout << endl;
    cout << "==========================================" << endl;
    cout << "   WIDTH UPPER LIMIT (90% CL, one-sided)" << endl;
    cout << "==========================================" << endl;
    cout << "Profile scan valid   = " << profValid << endl;
    cout << "Fixed-mass valid     = " << fixedValid << endl;
    cout << "90% CL UL (mass profiled) = " << ulProf * 1000.0 << " MeV/c^2" << endl;
    cout << "90% CL UL (mass fixed)    = " << ulFixed * 1000.0 << " MeV/c^2" << endl;
    cout << "==========================================" << endl;

    //============================================================
    // TOY MC VALIDATION OF THE WIDTH UPPER LIMIT
    //
    // 1. Generate toy data with known injected widths.
    // 2. Fit each toy with the nominal Voigt + expol3 model.
    // 3. Calculate the 90% CL upper limit using the existing
    //    likelihood scan functions.
    // 4. Calculate empirical coverage.
    //============================================================

    const bool RUN_TOY_MC = true;

    if (RUN_TOY_MC)
    {
        // Number of toys for each injected width.
        // Start with 30-50; increase to 200-500 for final validation.
        const int nToys = 50;

        // Injected intrinsic widths in GeV/c^2.
        // All are within the allowed range of the original fit.
        const std::vector<double> injectedWidths = {
            0.010, 0.020, 0.030, 0.040, 0.050};

        gRandom->SetSeed(12345);

        // Save original histogram and fit results.
        TH1D *hOriginal = hInvMass;

        double originalMass = massFit;
        double originalWidth = widthFit;
        double originalLogL = logL_SB;

        double originalPars[8];
        for (int i = 0; i < 8; i++)
            originalPars[i] = fitFunc->GetParameter(i);

        // Save nominal fitted parameters for toy generation.
        double nominalPars[8];
        for (int i = 0; i < 8; i++)
            nominalPars[i] = originalPars[i];

        // Generator model.
        TF1 *toyGenerator = new TF1(
            "toyGenerator",
            VoigtExpol,
            FIT_MIN,
            FIT_MAX,
            8);

        // Results for the coverage graph.
        TGraphErrors *gCoverage = new TGraphErrors();
        gCoverage->SetName("gCoverage");

        // Store upper-limit distributions.
        std::vector<TH1D *> hULDistributions;

        // Summary output.
        cout << endl;
        cout << "============================================" << endl;
        cout << "       TOY MC WIDTH COVERAGE TEST" << endl;
        cout << "============================================" << endl;

        for (size_t iw = 0; iw < injectedWidths.size(); iw++)
        {
            const double trueWidth = injectedWidths[iw];

            // Histogram containing the upper limits.
            TH1D *hUL = new TH1D(
                Form("hUL_%zu", iw),
                Form("Injected width = %.1f MeV;Upper limit #Gamma_{UL} (MeV/#it{c}^{2});Toys",
                     trueWidth * 1000.0),
                50, 0.0, 100.0);

            int nSuccessful = 0;
            int nCovered = 0;
            int nFailed = 0;

            cout << endl;
            cout << "Injected width = "
                 << trueWidth * 1000.0
                 << " MeV/c^2" << endl;

            // Configure generator using nominal fitted parameters.
            for (int p = 0; p < 8; p++)
                toyGenerator->SetParameter(p, nominalPars[p]);

            toyGenerator->SetParameter(3, trueWidth);

            for (int itoy = 0; itoy < nToys; itoy++)
            {
                // Create an empty toy histogram.
                TH1D *hToy = (TH1D *)hOriginal->Clone(
                    Form("hToy_%zu_%d", iw, itoy));

                hToy->Reset("ICES");

                // Generate Poisson-fluctuated bin contents.
                //
                // The current fit uses option "I", which compares
                // the bin-averaged function with the histogram.
                // Therefore, expected bin content is integral/bin width.

                for (int ib = 1; ib <= hToy->GetNbinsX(); ib++)
                {
                    double xLow = hToy->GetXaxis()->GetBinLowEdge(ib);
                    double xHigh = hToy->GetXaxis()->GetBinUpEdge(ib);
                    double binWidth = xHigh - xLow;
                    double xCenter = hToy->GetBinCenter(ib);

                    if (xCenter < FIT_MIN || xCenter > FIT_MAX)
                        continue;

                    double expected = toyGenerator->Integral(xLow, xHigh) / binWidth;

                    if (!std::isfinite(expected) || expected < 0.0)
                        expected = 0.0;

                    double generated = gRandom->PoissonD(expected);

                    hToy->SetBinContent(ib, generated);
                    hToy->SetBinError(ib, std::sqrt(generated));
                }

                // Replace the data histogram temporarily.
                hInvMass = hToy;

                // Initialize the fit with nominal parameters.
                for (int p = 0; p < 8; p++)
                    fitFunc->SetParameter(p, nominalPars[p]);

                fitFunc->FixParameter(2, resolution);
                fitFunc->SetParLimits(0, 0.0, 1.0e4);
                fitFunc->SetParLimits(1, 2.65, 2.75);
                fitFunc->SetParLimits(3, 0.008, 0.08);

                // Fit toy with the same likelihood procedure.
                TFitResultPtr toyFit = hToy->Fit(
                    fitFunc,
                    "LIRSQ0");

                if (!toyFit.Get() || !toyFit->IsValid())
                {
                    nFailed++;
                    delete hToy;
                    continue;
                }

                // Update best-fit quantities for this toy.
                massFit = fitFunc->GetParameter(1);
                widthFit = fitFunc->GetParameter(3);
                logL_SB = toyFit->MinFcnValue();

                // Perform the same two width scans.
                std::vector<WidthScanPoint> toyScanProf =
                    runWidthScan(false);

                std::vector<WidthScanPoint> toyScanFixed =
                    runWidthScan(true);

                double toyULProf =
                    computeUpperLimit(toyScanProf);

                double toyULFixed =
                    computeUpperLimit(toyScanFixed);

                // We use the mass-profiled result for the
                // primary coverage calculation.
                if (std::isfinite(toyULProf))
                {
                    nSuccessful++;

                    double ulMeV = toyULProf * 1000.0;

                    hUL->Fill(ulMeV);

                    // Coverage condition:
                    // UL must be greater than or equal to
                    // the true injected intrinsic width.
                    if (toyULProf >= trueWidth)
                        nCovered++;
                }
                else
                {
                    nFailed++;
                }

                if ((itoy + 1) % 10 == 0)
                {
                    cout << "  Toy " << itoy + 1
                         << "/" << nToys
                         << ", fitted width = "
                         << widthFit * 1000.0
                         << " MeV, UL = "
                         << (std::isfinite(toyULProf)
                                 ? toyULProf * 1000.0
                                 : -1.0)
                         << " MeV" << endl;
                }

                // Release toy histogram.
                delete hToy;
            }

            double coverage = (double)nCovered / nToys;

            double coverageError = std::sqrt(
                coverage * (1.0 - coverage) / nToys);

            double failureFraction = (double)nFailed / nToys;

            int graphPoint = gCoverage->GetN();

            gCoverage->SetPoint(
                graphPoint,
                trueWidth * 1000.0,
                coverage);

            gCoverage->SetPointError(
                graphPoint,
                0.0,
                coverageError);

            hULDistributions.push_back(hUL);

            cout << "--------------------------------------------" << endl;
            cout << "Injected width = "
                 << trueWidth * 1000.0 << " MeV" << endl;
            cout << "Successful ULs = " << nSuccessful << endl;
            cout << "Failed toys = " << nFailed << endl;
            cout << "Covered toys = " << nCovered << endl;
            cout << "Coverage = "
                 << coverage * 100.0 << " +/- "
                 << coverageError * 100.0 << " %" << endl;
            cout << "--------------------------------------------" << endl;
        }

        //============================================================
        // Plot 1: Empirical coverage vs injected width
        //============================================================

        TCanvas *cCoverage = new TCanvas(
            "cCoverage",
            "Toy MC Coverage",
            800, 700);

        SetCanvasStyle(cCoverage, 0.15, 0.04, 0.06, 0.15);

        TH1F *hCoverageFrame = cCoverage->DrawFrame(
            0.0, 0.0, 60.0, 1.2);

        hCoverageFrame->SetTitle(
            ";Injected intrinsic width #Gamma_{true} (MeV/#it{c}^{2});"
            "Empirical coverage");

        hCoverageFrame->GetXaxis()->SetTitleSize(0.045);
        hCoverageFrame->GetYaxis()->SetTitleSize(0.045);
        hCoverageFrame->GetYaxis()->SetTitleOffset(1.4);

        gCoverage->SetMarkerStyle(20);
        gCoverage->SetMarkerSize(1.3);
        gCoverage->SetLineWidth(2);
        gCoverage->Draw("P SAME");

        // Expected nominal coverage.
        TLine *lineCoverage90 = new TLine(
            0.0, 0.90, 60.0, 0.90);

        lineCoverage90->SetLineColor(kRed + 1);
        lineCoverage90->SetLineStyle(2);
        lineCoverage90->SetLineWidth(2);
        lineCoverage90->Draw();

        TLegend *legCoverage = new TLegend(
            0.55, 0.76, 0.89, 0.89);

        legCoverage->SetBorderSize(0);
        legCoverage->SetFillStyle(0);
        legCoverage->SetTextFont(42);
        legCoverage->SetTextSize(0.035);

        legCoverage->AddEntry(
            gCoverage,
            "Toy MC coverage",
            "pe");

        legCoverage->AddEntry(
            lineCoverage90,
            "Expected coverage = 90%",
            "l");

        legCoverage->Draw();

        cCoverage->SaveAs(
            savepath + "/ToyMC_Coverage.png");

        cCoverage->SaveAs(
            savepath + "/ToyMC_Coverage.pdf");

        //============================================================
        // Plot 2: Distribution of upper limits
        //============================================================

        TCanvas *cULDist = new TCanvas(
            "cULDist",
            "Upper Limit Distributions",
            1000, 750);

        SetCanvasStyle(cULDist, 0.13, 0.04, 0.06, 0.15);

        int nWidths = hULDistributions.size();

        TLegend *legULDist = new TLegend(
            0.58, 0.65, 0.89, 0.89);

        legULDist->SetBorderSize(0);
        legULDist->SetFillStyle(0);
        legULDist->SetTextFont(42);
        legULDist->SetTextSize(0.032);

        int colors[] = {
            kBlack, kRed + 1, kBlue + 1,
            kGreen + 2, kMagenta + 1};

        for (int i = 0; i < nWidths; i++)
        {
            TH1D *h = hULDistributions[i];

            h->SetLineColor(colors[i % 5]);
            h->SetLineWidth(2);

            if (i == 0)
            {
                h->Draw("HIST");
                h->GetYaxis()->SetTitle("Number of toys");
            }
            else
            {
                h->Draw("HIST SAME");
            }

            legULDist->AddEntry(
                h,
                Form("#Gamma_{true} = %.0f MeV",
                     injectedWidths[i] * 1000.0),
                "l");
        }

        legULDist->Draw();

        cULDist->SaveAs(
            savepath + "/ToyMC_UpperLimitDistributions.png");

        cULDist->SaveAs(
            savepath + "/ToyMC_UpperLimitDistributions.pdf");

        //============================================================
        // Restore original data and fit results
        //============================================================

        hInvMass = hOriginal;

        massFit = originalMass;
        widthFit = originalWidth;
        logL_SB = originalLogL;

        for (int p = 0; p < 8; p++)
            fitFunc->SetParameter(p, originalPars[p]);

        fitFunc->FixParameter(2, resolution);

        delete toyGenerator;

        cout << endl;
        cout << "Toy MC validation completed." << endl;
        cout << "Plots saved in: " << savepath << endl;
    }

    //============================================================
    // Draw width likelihood scan
    //============================================================
    TGraph *gWidthProf = new TGraph();
    TGraph *gWidthFixed = new TGraph();
    for (const auto &pt : scanProf)
    {
        if (pt.ok && pt.delta2nll >= -0.005)
            gWidthProf->SetPoint(gWidthProf->GetN(), pt.gamma * 1000.0, std::max(0.0, pt.delta2nll));
    }
    for (const auto &pt : scanFixed)
    {
        if (pt.ok && pt.delta2nll >= -0.005)
            gWidthFixed->SetPoint(gWidthFixed->GetN(), pt.gamma * 1000.0, std::max(0.0, pt.delta2nll));
    }

    //============================================================
    // 1. Single plot: -2 Delta ln L vs intrinsic width
    //============================================================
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

    TLine *lineULFixed = nullptr;
    if (std::isfinite(ulFixed))
    {
        lineULFixed = new TLine(ulFixed * 1000.0, 0.0, ulFixed * 1000.0, Q90);
        lineULFixed->SetLineColor(kBlack);
        lineULFixed->SetLineStyle(3);
        lineULFixed->SetLineWidth(2);
        lineULFixed->Draw();
    }

    TLine *lineULProf = nullptr;
    if (std::isfinite(ulProf))
    {
        lineULProf = new TLine(ulProf * 1000.0, 0.0, ulProf * 1000.0, Q90);
        lineULProf->SetLineColor(kBlue + 1);
        lineULProf->SetLineStyle(3);
        lineULProf->SetLineWidth(2);
        lineULProf->Draw();
    }

    TLegend *legWidth = new TLegend(0.18, 0.68, 0.90, 0.88);
    legWidth->SetBorderSize(0);
    legWidth->SetFillStyle(0);
    legWidth->SetTextFont(42);
    legWidth->SetTextSize(0.032);
    legWidth->AddEntry(gWidthFixed, Form("Mass fixed at %.1f MeV/#it{c}^{2}", massFit * 1000.0), "l");
    legWidth->AddEntry(gWidthProf, "Mass profiled (2.65 - 2.75 GeV/#it{c}^{2})", "l");
    legWidth->AddEntry(lineQ90, "90% CL (one-sided, asymptotic)", "l");
    legWidth->Draw();

    if (std::isfinite(ulFixed))
        latex->DrawLatex(0.18, 0.60, Form("#Gamma < %.1f MeV/#it{c}^{2} (90%% CL, fixed mass)", ulFixed * 1000.0));
    if (std::isfinite(ulProf))
        latex->DrawLatex(0.18, 0.55, Form("#Gamma < %.1f MeV/#it{c}^{2} (90%% CL, mass profiled)", ulProf * 1000.0));

    cWidthScan->Update();
    // cWidthScan->SaveAs(savepath + Form("/WidthScan_%.2f-%.2f.pdf", FIT_MIN, FIT_MAX));

    //============================================================
    // 2. Double-panel plot: Inv. mass fit (left) + Width scan (right)
    //============================================================
    TCanvas *cDouble = new TCanvas("cDouble", "Invariant Mass Fit and Width Scan", 1440, 720);
    cDouble->Divide(2, 1, 0.001, 0.001);

    // --- Left panel: Invariant mass fit ---
    TPad *padL = (TPad *)cDouble->cd(1);
    padL->SetLeftMargin(0.15);
    padL->SetRightMargin(0.03);
    padL->SetTopMargin(0.06);
    padL->SetBottomMargin(0.15);
    padL->SetTicks(1, 1);

    hInvMass->Draw("pe");
    fitFunc->Draw("same");
    fitBkgFinal->Draw("same");
    fitSignal->Draw("same");

    TLegend *legLeft = new TLegend(0.48, 0.66, 0.92, 0.89);
    legLeft->SetBorderSize(0);
    legLeft->SetFillStyle(0);
    legLeft->SetTextFont(42);
    legLeft->SetTextSize(0.032);
    legLeft->AddEntry((TObject *)0, Form("#it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", minPhiPhipT), "");
    legLeft->AddEntry((TObject *)0, Form("Fit range: [%.2f, %.2f] GeV/#it{c}^{2}", FIT_MIN, FIT_MAX), "");
    legLeft->AddEntry(fitFunc, "Voigt + expol3", "l");
    legLeft->AddEntry(fitBkgFinal, "expol3 (bkg)", "l");
    legLeft->AddEntry(fitSignal, "Voigt (sig)", "l");
    legLeft->Draw();

    TLatex *latL = new TLatex();
    latL->SetNDC();
    latL->SetTextFont(42);
    latL->SetTextSize(0.032);
    latL->DrawLatex(0.20, 0.43, Form("M = %.4f #pm %.4f GeV/#it{c}^{2}", massFit, massErr));
    latL->DrawLatex(0.20, 0.38, Form("#Gamma = %.1f #pm %.1f MeV/#it{c}^{2}", widthFit * 1000.0, widthErr * 1000.0));
    latL->DrawLatex(0.20, 0.33, Form("#sigma = %.1f MeV/#it{c}^{2} (fixed)", resolution * 1000.0));
    latL->DrawLatex(0.20, 0.28, Form("N_{sig} = %.1f #pm %.1f", nSigCounts, nSigCountsErr));
    latL->DrawLatex(0.20, 0.23, Form("Significance (Z) = %.2f #sigma", significance));
    latL->DrawLatex(0.20, 0.18, Form("p-value = %.3e", pValue));

    // --- Right panel: -2 Delta ln L vs intrinsic width ---
    TPad *padR = (TPad *)cDouble->cd(2);
    padR->SetLeftMargin(0.15);
    padR->SetRightMargin(0.04);
    padR->SetTopMargin(0.06);
    padR->SetBottomMargin(0.15);
    padR->SetTicks(1, 1);

    TH1F *hFrameRight = padR->DrawFrame(0.0, 0.0, GMAX * 1000.0, 10.0);
    hFrameRight->SetTitle(";Intrinsic width #Gamma (MeV/#it{c}^{2});-2#Delta ln #it{L}");
    hFrameRight->GetXaxis()->SetTitleSize(0.045);
    hFrameRight->GetYaxis()->SetTitleSize(0.045);
    hFrameRight->GetYaxis()->SetTitleOffset(1.4);

    gWidthFixed->Draw("L SAME");
    gWidthProf->Draw("L SAME");
    lineQ90->Draw();
    if (lineULFixed)
        lineULFixed->Draw();
    if (lineULProf)
        lineULProf->Draw();
    legWidth->Draw();

    TLatex *latR = new TLatex();
    latR->SetNDC();
    latR->SetTextFont(42);
    latR->SetTextSize(0.032);
    if (std::isfinite(ulFixed))
        latR->DrawLatex(0.18, 0.60, Form("#Gamma < %.1f MeV/#it{c}^{2} (90%% CL, fixed mass)", ulFixed * 1000.0));
    if (std::isfinite(ulProf))
        latR->DrawLatex(0.18, 0.55, Form("#Gamma < %.1f MeV/#it{c}^{2} (90%% CL, mass profiled)", ulProf * 1000.0));

    cDouble->Update();
    // cDouble->SaveAs(savepath + Form("/InvMassAndWidthScan_%.2f-%.2f.pdf", FIT_MIN, FIT_MAX));

    //============================================================
    // Signal-yield likelihood profile (3 cases)
    //   Case 0: Mass fixed, width fixed   (at massFit, widthFit)
    //   Case 1: Mass fixed, width free    (mass fixed at massFit)
    //   Case 2: Both mass and width free  (profiled)
    //============================================================
    const double nHat = nSigCounts;
    const double nErr = nSigCountsErr;
    const double nMax = std::max({2.5 * nHat, nHat + 4.0 * (std::isfinite(nErr) ? nErr : 0.0), 1000.0});
    const int nYieldSteps = 50; // increase to 100 for a finer curve if fast enough

    // Build N_sig grid: [0, nMax], plus nHat and nHat +/- nErr
    std::vector<double> yieldGrid;
    for (int i = 0; i <= nYieldSteps; ++i)
        yieldGrid.push_back(nMax * i / static_cast<double>(nYieldSteps));
    yieldGrid.push_back(nHat);
    if (std::isfinite(nErr) && nErr > 0.0)
    {
        for (double n : {nHat - nErr, nHat + nErr})
            if (n > 0.0 && n < nMax)
                yieldGrid.push_back(n);
    }
    std::sort(yieldGrid.begin(), yieldGrid.end());
    yieldGrid.erase(std::unique(yieldGrid.begin(), yieldGrid.end(),
                                [](double a, double b)
                                { return std::abs(a - b) < 1e-5; }),
                    yieldGrid.end());

    struct YieldScanPoint
    {
        double nSig;      // counts (signalYield / binWidth)
        double delta2nll; // -2 Delta ln L
        bool ok;
    };

    // mode = 0: M & Gamma fixed; 1: M fixed, Gamma free; 2: M & Gamma free
    auto runYieldScan = [&](int mode) -> std::vector<YieldScanPoint>
    {
        std::vector<YieldScanPoint> points;
        std::vector<double> prevPars(8);
        for (int p = 0; p < 8; ++p)
            prevPars[p] = fitFunc->GetParameter(p);
        bool hasPrev = false;

        TString label = (mode == 0)   ? "M&W fixed"
                        : (mode == 1) ? "M fixed, W free"
                                      : "M&W free";
        cout << "Running yield profile (" << label << ", "
             << yieldGrid.size() << " points)..." << endl;

        TF1 *fYScan = new TF1(Form("fYScan_%d", mode), VoigtExpol, FIT_MIN, FIT_MAX, 8);
        fYScan->SetParNames("SignalYield", "Mass", "Resolution", "Width",
                            "p0", "p1", "p2", "p3");

        for (size_t idx = 0; idx < yieldGrid.size(); ++idx)
        {
            double n = yieldGrid[idx];

            // At N_sig = 0, mass and width are unidentifiable -> use B-only fit
            if (n == 0.0)
            {
                double d2nll0 = 2.0 * (logL_B - logL_SB);
                points.push_back({0.0, std::max(0.0, d2nll0), true});
                continue;
            }

            double fixedYieldPar = n * binWidth;

            auto fitWithSeed = [&](const std::vector<double> &seed) -> TFitResultPtr
            {
                for (int p = 0; p < 8; ++p)
                    fYScan->SetParameter(p, seed[p]);

                fYScan->FixParameter(0, fixedYieldPar);
                fYScan->FixParameter(2, resolution);

                if (mode == 0) // Mass & width fixed
                {
                    fYScan->FixParameter(1, massFit);
                    fYScan->FixParameter(3, widthFit);
                }
                else if (mode == 1) // Mass fixed, width free
                {
                    fYScan->FixParameter(1, massFit);
                    fYScan->SetParLimits(3, 0.0, 0.100);
                }
                else // Both mass & width free
                {
                    fYScan->SetParLimits(1, 2.65, 2.75);
                    fYScan->SetParLimits(3, 0.0, 0.100);
                }

                return hInvMass->Fit(fYScan, "LIRSQ0");
            };

            std::vector<double> primarySeed(8);
            if (hasPrev)
            {
                primarySeed = prevPars;
            }
            else
            {
                for (int p = 0; p < 8; ++p)
                    primarySeed[p] = fitFunc->GetParameter(p);
            }

            TFitResultPtr r = fitWithSeed(primarySeed);
            bool ok = r.Get() && r->IsValid();

            // Retry with best-fit seed only if warm-start failed
            if (!ok && hasPrev)
            {
                std::vector<double> bestSeed(8);
                for (int p = 0; p < 8; ++p)
                    bestSeed[p] = fitFunc->GetParameter(p);
                r = fitWithSeed(bestSeed);
                ok = r.Get() && r->IsValid();
            }

            double d2nll = std::numeric_limits<double>::quiet_NaN();
            if (ok)
            {
                d2nll = 2.0 * (r->MinFcnValue() - logL_SB);
                for (int p = 0; p < 8; ++p)
                    prevPars[p] = fYScan->GetParameter(p);
                hasPrev = true;
            }
            points.push_back({n, d2nll, ok});

            if (idx % 10 == 0 || idx == yieldGrid.size() - 1)
                cout << "  [" << idx + 1 << "/" << yieldGrid.size()
                     << "] N_sig = " << n
                     << ", d2nll = " << d2nll
                     << ", ok = " << ok << endl;
        }

        delete fYScan;
        return points;
    };

    std::vector<YieldScanPoint> yFixedBoth = runYieldScan(0); // M fixed, W fixed
    std::vector<YieldScanPoint> yFixedM = runYieldScan(1);    // M fixed, W free
    std::vector<YieldScanPoint> yFreeBoth = runYieldScan(2);  // M free,  W free

    auto makeYieldGraph = [](const std::vector<YieldScanPoint> &pts) -> TGraph *
    {
        TGraph *g = new TGraph();
        for (const auto &pt : pts)
        {
            if (pt.ok && pt.delta2nll >= -0.005)
                g->SetPoint(g->GetN(), pt.nSig, std::max(0.0, pt.delta2nll));
        }
        return g;
    };

    TGraph *gYFixedBoth = makeYieldGraph(yFixedBoth);
    TGraph *gYFixedM = makeYieldGraph(yFixedM);
    TGraph *gYFreeBoth = makeYieldGraph(yFreeBoth);

    double q0Yield = std::max(0.0, 2.0 * (logL_B - logL_SB));
    double wald = (std::isfinite(nErr) && nErr > 0.0) ? (nHat / nErr) : 0.0;

    cout << endl;
    cout << "==========================================" << endl;
    cout << "      SIGNAL-YIELD PROFILE DIAGNOSTIC" << endl;
    cout << "==========================================" << endl;
    cout << "Nhat = " << nHat << " +/- " << nErr << ", Nhat/err = " << wald << endl;
    cout << "q0 (at N=0) = " << q0Yield << ", sqrt(q0) = " << TMath::Sqrt(q0Yield) << endl;
    cout << "==========================================" << endl;

    //============================================================
    // Plot: Signal-yield likelihood profile (-2 Delta ln L vs N_sig)
    //============================================================
    TCanvas *cYieldProf = new TCanvas("cYieldProf", "Signal Yield Likelihood Profile", 720, 720);
    SetCanvasStyle(cYieldProf, 0.15, 0.04, 0.06, 0.15);

    double yMaxProf = std::max(10.0, 1.25 * q0Yield);
    TH1F *hFrameY = cYieldProf->DrawFrame(0.0, 0.0, nMax, yMaxProf);
    hFrameY->SetTitle(";Signal yield #it{N}_{sig};-2#Delta ln #it{L}");
    hFrameY->GetXaxis()->SetTitleSize(0.045);
    hFrameY->GetYaxis()->SetTitleSize(0.045);
    hFrameY->GetYaxis()->SetTitleOffset(1.4);

    // Draw order: strictest (fixed) on top-most dashed to free (solid black)
    gYFreeBoth->SetLineColor(kBlack);
    gYFreeBoth->SetLineWidth(3);
    gYFreeBoth->Draw("L SAME");

    gYFixedM->SetLineColor(kRed + 1);
    gYFixedM->SetLineWidth(2);
    gYFixedM->SetLineStyle(2);
    gYFixedM->Draw("L SAME");

    gYFixedBoth->SetLineColor(kBlue + 1);
    gYFixedBoth->SetLineWidth(2);
    gYFixedBoth->SetLineStyle(3);
    gYFixedBoth->Draw("L SAME");

    TLine *lineOne = new TLine(0.0, 1.0, nMax, 1.0);
    lineOne->SetLineStyle(3);
    lineOne->SetLineColor(kGray + 2);
    // lineOne->Draw();

    TGraph *gZeroPt = new TGraph();
    gZeroPt->SetPoint(0, 0.0, q0Yield);
    gZeroPt->SetMarkerStyle(20);
    gZeroPt->SetMarkerColor(kRed + 1);
    gZeroPt->SetMarkerSize(1.2);
    gZeroPt->Draw("P SAME");

    TLegend *legY = new TLegend(0.23, 0.72, 0.60, 0.91);
    legY->SetBorderSize(0);
    legY->SetFillStyle(0);
    legY->SetTextFont(42);
    legY->SetTextSize(0.03);
    legY->AddEntry(gYFreeBoth, "M and #Gamma profiled", "l");
    legY->AddEntry(gYFixedM, "M fixed and #Gamma profiled", "l");
    legY->AddEntry(gYFixedBoth, "M and #Gamma fixed", "l");
    legY->AddEntry(gZeroPt, Form("Bkg.#minus only (q_{0} = %.2f)", q0Yield), "p");
    // legY->AddEntry((TObject *)0, Form("#it{N}_{sig} = %.1f #pm %.1f", nHat, nErr), "");
    // legY->AddEntry((TObject *)0, Form("Local significance (#sqrt{q_{0}}_ = %.2f (mass and width profiled)", TMath::Sqrt(q0Yield)), "");
    legY->Draw();

    TLatex *latY = new TLatex();
    latY->SetNDC();
    latY->SetTextFont(42);
    latY->SetTextSize(0.03);
    latY->DrawLatex(0.22, 0.68, Form("#it{N}_{sig} = %.1f #pm %.1f", nHat, nErr));
    // latY->DrawLatex(0.18, 0.80, Form("#it{N}_{sig}/#delta#it{N}_{sig} = %.2f", wald));
    latY->DrawLatex(0.22, 0.63, Form("Significance (#sqrt{q_{0}}) = %.2f (M and #Gamma profiled)", TMath::Sqrt(q0Yield)));

    cYieldProf->Update();
    // cYieldProf->SaveAs(savepath + Form("/YieldProfile_%.2f-%.2f.pdf", FIT_MIN, FIT_MAX));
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