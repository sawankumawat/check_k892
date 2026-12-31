#include <iostream>
#include "../src/style.h"

TFile *OpenFile(const string &path);
template <typename T>
T *GetHisto(TFile *f, const std::string &name);

Double_t expPol3(Double_t *x, Double_t *par)
{
    return (pow(x[0], par[0])) * TMath::Exp(par[1] * x[0] + par[2] * x[0] * x[0] + par[3] * x[0] * x[0] * x[0]);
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

void doublePhiOpti5Voigt()
{
    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);
    TString savepath = "/home/sawan/Storage/check_k892/output/doublePhi/LocalTests/TetraquarkFit/New";
    int rebinFactor = 8;
    float minPhiPhipT = 9.0;
    float maxPhiPhipT = 100.0; // 100.0
    const double FIT_MIN = 2.42;
    const double FIT_MAX = 2.90;
    double deltaMCut = 0.005;
    bool is2025 = false;
    string variationName = "Default";

    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);
    ////======Pair=========
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/Pair/processopti5/AnalysisResults.root");

    ////=====New===========
    TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults_opti5_PID2003_coarseBins.root");
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults26_opti5_2003.root");
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults25aiam_opti5_2003.root"); // 2025
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults26_opti5_noTrigger.root"); // no trigger
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults26_PhiPt3.root"); // pT(Phi) > 3 GeV
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/DeltaMPhi/AnalysisResults_25DeltaMPhi.root"); // Modified deltaM cut
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/AnalysisResults.root");

    ////Paths used from laptop
    // TFile *fInput = OpenFile("../../../OutputDoublePhi/New/processopti5/AnalysisResults_opti5_PID2003_coarseBins.root");
    // TFile *fInput = OpenFile("../../../OutputDoublePhi/New/processopti5/AnalysisResults26_opti5_noTrigger.root"); // no trigger
    // TFile *fInput = OpenFile("../../../OutputDoublePhi/AnalysisResults_LHC25aiam.root");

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

    cout << "Number of bins in projection 0 (Invariant Mass): " << hUnlike->GetAxis(0)->GetNbins() << endl;
    cout << "Min mass " << hUnlike->GetAxis(0)->GetXmin() << ", Max mass " << hUnlike->GetAxis(0)->GetXmax() << endl;

    int lowpT = hUnlike->GetAxis(1)->FindBin(minPhiPhipT + 0.001);
    int highpT = hUnlike->GetAxis(1)->FindBin(maxPhiPhipT - 0.001);

    int lowPhiPtAsymmetry = hUnlike->GetAxis(2)->FindBin(0.0 + 0.0001);
    int highPhiPtAsymmetry = hUnlike->GetAxis(2)->FindBin(1.0 - 0.0001);

    int lowRapidity = hUnlike->GetAxis(3)->FindBin(-0.8 + 0.0001);
    int highRapidity = hUnlike->GetAxis(3)->FindBin(0.8 - 0.0001);

    int lowPhi1Mass = hUnlike->GetAxis(4)->FindBin(1.019461 - 0.005 + 1e-7);
    int highPhi1Mass = hUnlike->GetAxis(4)->FindBin(1.019461 + 0.005 - 1e-7);

    int lowPhi2Mass = hUnlike->GetAxis(5)->FindBin(1.019461 - 0.005 + 1e-7);
    int highPhi2Mass = hUnlike->GetAxis(5)->FindBin(1.019461 + 0.005 - 1e-7);

    int lowDeltaM = hUnlike->GetAxis(6)->FindBin(0.0 + 0.00001);
    int highDeltaM = hUnlike->GetAxis(6)->FindBin(deltaMCut - 0.00001);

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
    hInvMass->GetXaxis()->SetTitle("#it{M}_{#phi#phi} (GeV/#it{c}^{2})");
    hInvMass->GetYaxis()->SetTitle(Form("Counts/%.1f MeV/#it{c}^{2}", hInvMass->GetBinWidth(1) * 1000));
    hInvMass->GetXaxis()->SetNdivisions(505);

    int lowDeltaMBkg = hUnlikeClone->GetAxis(6)->FindBin(deltaMCut + 0.00001);
    int highDeltaMBkg = hUnlikeClone->GetAxis(6)->FindBin(100 - 0.00001);
    hUnlikeClone->GetAxis(6)->SetRange(lowDeltaMBkg, highDeltaMBkg);

    TH1D *hInvMassBkg = hUnlikeClone->Projection(0, "E");
    SetHistoQA(hInvMassBkg);
    hInvMassBkg->Rebin(rebinFactor);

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
    // hInvMass->GetYaxis()->SetRangeUser(1.9e3, 4.7e3); // pT>9
    // hInvMass->GetYaxis()->SetRangeUser(1.1e3, 2.9e3); // pT>10
    // hInvMass->GetYaxis()->SetRangeUser(5.9e3, 13.5e3); // 6 < pT < 7
    // hInvMass->GetYaxis()->SetRangeUser(2.8e3, 6.3e3); // 7 < pT < 8
    // hInvMass->GetYaxis()->SetRangeUser(80, 780); // 2025
    hInvMass->GetYaxis()->SetRangeUser(hInvMass->GetMinimum() * 0.89, hInvMass->GetMaximum() * 1.05);
    hInvMass->Draw("pe");

    TLatex *latex = new TLatex();
    latex->SetNDC();
    latex->SetTextFont(22);
    latex->SetTextSize(0.03);
    // latex->DrawLatex(0.50, 0.88, "#Delta#it{M}_{#phi} < 0.005 GeV/#it{c}^{2}");
    // latex->DrawLatex(0.50, 0.80, Form("#it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", minPhiPhipT));
    // cInvMass->SaveAs(savepath + "/New/InvariantMassWithoutFit.png");

    //// File to obtain the phi-phi peak resolution
    // TFile *fileRes = OpenFile("../../massresol_LHC26pp_apass1_cent0-100_pythia8_seed42_graphs.root");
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

    double resolution = (totalWeight > 0) ? weightedResolution / totalWeight : 0.0;

    cout << "Weighted resolution for pT > 9 GeV/c: " << resolution << " GeV/c^2" << endl;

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
    fInitialCombinedFit->SetParameter(3, 0.012);      // Lorentzian Width (Resonance Width)
    fInitialCombinedFit->SetParameter(4, fitBkg->GetParameter(0));
    fInitialCombinedFit->SetParameter(5, fitBkg->GetParameter(1));
    fInitialCombinedFit->SetParameter(6, fitBkg->GetParameter(2));
    fInitialCombinedFit->SetParameter(7, fitBkg->GetParameter(3));
    fInitialCombinedFit->SetParLimits(0, 0.0, 1.0e4);
    fInitialCombinedFit->SetParLimits(1, 2.65, 2.75);
    fInitialCombinedFit->SetParLimits(3, 0.00, 0.05);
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
    fitFunc->SetParameter(3, 0.012);                                // Lorentzian Width (Resonance Width)

    fitFunc->SetParameter(4, fInitialCombinedFit->GetParameter(4));
    fitFunc->SetParameter(5, fInitialCombinedFit->GetParameter(5));
    fitFunc->SetParameter(6, fInitialCombinedFit->GetParameter(6));
    fitFunc->SetParameter(7, fInitialCombinedFit->GetParameter(7));

    // fitFunc->SetParLimits(0, 0.0, 1.0e4);
    // fitFunc->SetParLimits(1, 2.65, 2.75);
    // fitFunc->SetParLimits(3, 0.008, 0.08);
    // fitFunc->SetParLimits(3, 0.0018, 0.0292); // Limited in the width from 2026 data
    // fitFunc->FixParameter(3, 0.0155); // Fixing value to the obtained from 2026 fit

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

    // cout << "S+B MinFcnValue = " << logL_SB << endl;
    // cout << "B-only MinFcnValue = " << logL_B << endl;
    // cout << "q0 = " << q0 << endl;
    cout << "Variation: " << variationName << endl;
    cout << "Chi2/NDF = " << fitFunc->GetChisquare() << " / " << fitFunc->GetNDF() << endl;
    cout << "Mass  = " << massFit << " +/- " << massErr << " GeV/c2" << endl;
    cout << "Width = " << widthFit << " +/- " << widthErr << " GeV/c2" << endl;
    cout << "Signal yield S = " << nSigCounts << " +/- " << nSigCountsErr << endl;
    cout << "Significance Z = " << significance << " sigma" << endl;
    // cout << "p0 = " << pValue << endl;
    cout << "==========================================" << endl;

    //============================================================
    // Draw S+B fit
    //============================================================

    // S+B total fit
    fitFunc->SetLineColor(kRed + 1);
    fitFunc->SetLineWidth(2);
    fitFunc->Draw("same");

    // Background from S+B fit
    TF1 *fitBkgFinal = new TF1("fitBkgFinal", expPol3, FIT_MIN, FIT_MAX, 4);

    fitBkgFinal->SetParameters(fitFunc->GetParameter(4), fitFunc->GetParameter(5), fitFunc->GetParameter(6), fitFunc->GetParameter(7));

    fitBkgFinal->SetLineColor(kBlue);
    fitBkgFinal->SetLineStyle(2);
    fitBkgFinal->Draw("same");

    // Signal component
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
    legend->AddEntry((TObject *)0, Form("#it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", minPhiPhipT), "");
    legend->AddEntry((TObject *)0, Form("#Delta M < %.3f GeV/#it{c}^{2}", deltaMCut), "");
    // legend->AddEntry((TObject *)0, Form("%.1f < #it{p}_{T}^{#phi#phi} < %.1f GeV/#it{c}", minPhiPhipT, maxPhiPhipT), "");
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
    latex->DrawLatex(0.2, 0.19, Form("Local Significance = %.2f #sigma", significance));
    (is2025) ? latex->DrawLatex(0.22, 0.85, "LHC25aiam_pass1_skimmed") : latex->DrawLatex(0.22, 0.85, "LHC26_pass1_skimmed");

    // latex->DrawLatex(0.2, 0.27, Form("#Chi^{2}/NDF = %.2f / %d", fitFunc->GetChisquare(), fitFunc->GetNDF()));
    // latex->DrawLatex(0.2, 0.23, Form("M = %.4f #pm %.4f GeV/c^{2}", massFit, massErr));

    latex->SetTextFont(22);
    latex->SetTextSize(0.035);
    // latex->DrawLatex(0.55, 0.90, Form("Fit range: [%.2f, %.2f] GeV/#it{c}^{2}", FIT_MIN, FIT_MAX));
    // latex->DrawLatex(0.35, 0.96, "Voigt + expol3 fit");

    TString year = (is2025) ? "25" : "26";

    // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/Fit_expolVar_%.2f-%.2f.pdf", FIT_MIN, FIT_MAX));
    // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/DeltaMPhi/Fit%s_%.2f-%.2f_pT%.0f_deltaM%.0f_rebin%d.png", year.Data(), FIT_MIN, FIT_MAX, minPhiPhipT, deltaMCut * 1000, rebinFactor));
    // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/FitSquareCut_NoLimits_%s_%.2f-%.2f_pT%.0f_deltaM%.0f_rebin%d.pdf", year.Data(), FIT_MIN, FIT_MAX, minPhiPhipT, deltaMCut * 1000, rebinFactor));
    // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/Fit_expol_NoTrigger_%.2f-%.2f.pdf", FIT_MIN, FIT_MAX));

    // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/Systematics/Fit_%s.pdf", variationName.c_str()));
    cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/Fit_%s.pdf", variationName.c_str()));
    cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/Fit_%s.png", variationName.c_str()));

    // //============================================================
    // // 2-Panel Plot: Voigt (fixed 12.7 MeV) + expol3 & Local p0 scan
    // //============================================================
    // const double fixedRes = 0.0127; // Fixed detector resolution: 12.7 MeV/c^2
    // const double scanGammaNominal = widthFit;
    // const double wlo = std::max(0.008, widthFit - widthErr);
    // const double whi = std::min(0.050, widthFit + widthErr);

    // // Helper: fast one-sided local p0 (no "I" bin-integration inside the loop)
    // auto evalLocalP0 = [&](double mTest, double gTest, double &zOut) -> double
    // {
    //     static TF1 fScan("fScan", VoigtExpol, FIT_MIN, FIT_MAX, 8);
    //     fScan.SetParameters(
    //         std::max(10.0, signalYield * 0.2),
    //         mTest,
    //         fixedRes,
    //         gTest,
    //         fitBOnly->GetParameter(0),
    //         fitBOnly->GetParameter(1),
    //         fitBOnly->GetParameter(2),
    //         fitBOnly->GetParameter(3));

    //     fScan.SetParLimits(0, 0.0, 1.0e5); // One-sided discovery test: S >= 0
    //     fScan.FixParameter(1, mTest);
    //     fScan.FixParameter(2, fixedRes);
    //     fScan.FixParameter(3, gTest);

    //     // "LRMQSN0": removed "I" (numerical integration) to prevent hang
    //     TFitResultPtr rScan = hInvMass->Fit(&fScan, "LRMQSN0");
    //     double q0Loc = 0.0;
    //     if (rScan.Get())
    //     {
    //         q0Loc = 2.0 * (logL_B - rScan->MinFcnValue());
    //         if (q0Loc < 0.0)
    //             q0Loc = 0.0;
    //     }
    //     zOut = TMath::Sqrt(q0Loc);
    //     return 0.5 * TMath::Erfc(zOut / TMath::Sqrt(2.0));
    // };

    // TGraph *gLocalP0 = new TGraph();
    // TGraphAsymmErrors *gWidthBand = new TGraphAsymmErrors();
    // double zMaxScan = 0.0;

    // const int nWidthSteps = 6; // Fewer width points for the shaded band
    // for (int mMeV = 2420; mMeV <= 2900; mMeV += 4)
    // {
    //     double mTest = 0.001 * mMeV;
    //     double zNom = 0.0;
    //     double pNom = evalLocalP0(mTest, scanGammaNominal, zNom);
    //     zMaxScan = std::max(zMaxScan, zNom);

    //     int idx = gLocalP0->GetN();
    //     gLocalP0->SetPoint(idx, mTest, pNom);

    //     double pMin = pNom, pMax = pNom;
    //     for (int j = 0; j <= nWidthSteps; ++j)
    //     {
    //         double gTest = wlo + (whi - wlo) * j / double(nWidthSteps);
    //         double zTmp = 0.0;
    //         double pTmp = evalLocalP0(mTest, gTest, zTmp);
    //         pMin = std::min(pMin, pTmp);
    //         pMax = std::max(pMax, pTmp);
    //     }
    //     gWidthBand->SetPoint(idx, mTest, pNom);
    //     gWidthBand->SetPointError(idx, 0.0, 0.0, pNom - pMin, pMax - pNom);

    //     if (mMeV % 40 == 0)
    //         std::cout << "Scanning mass " << mTest << " GeV/c2 | Z = " << zNom << std::endl;
    // }

    // // Build 2-panel canvas matching Fig2_spectrum_local
    // TCanvas *cFig2 = new TCanvas("cFig2_VoigtExpol", "Spectrum and Local p0", 1150, 520);
    // cFig2->Divide(2, 1, 0.001, 0.001);

    // const double labelSz = 0.052;
    // const double titleSz = 0.058;

    // // ---------------- Left Panel: M_4K spectrum + Voigt + expol3 ----------------
    // cFig2->cd(1);
    // gPad->SetMargin(0.15, 0.04, 0.15, 0.08);
    // gPad->SetTicks(1, 1);

    // TH1D *hMassPanel = (TH1D *)hInvMass->Clone("hMassPanel");
    // hMassPanel->GetXaxis()->SetRangeUser(FIT_MIN, FIT_MAX);
    // hMassPanel->GetXaxis()->SetTitle("#it{M}_{#phi#phi} (GeV/#it{c}^{2})");
    // hMassPanel->GetXaxis()->SetLabelSize(labelSz);
    // hMassPanel->GetXaxis()->SetTitleSize(titleSz);
    // hMassPanel->GetXaxis()->SetTitleOffset(1.10);
    // hMassPanel->GetXaxis()->CenterTitle(true);
    // hMassPanel->GetXaxis()->SetNdivisions(505);

    // hMassPanel->GetYaxis()->SetTitle(Form("Candidates / (%.0f MeV/#it{c}^{2})", hMassPanel->GetBinWidth(1) * 1000.0));
    // hMassPanel->GetYaxis()->SetLabelSize(labelSz);
    // hMassPanel->GetYaxis()->SetTitleSize(titleSz);
    // hMassPanel->GetYaxis()->SetTitleOffset(1.20);
    // hMassPanel->GetYaxis()->CenterTitle(true);
    // hMassPanel->GetYaxis()->SetNdivisions(508);
    // hMassPanel->GetYaxis()->SetRangeUser(hMassPanel->GetMinimum() * 1.05, hMassPanel->GetMaximum() * 1.15);
    // hMassPanel->SetMarkerStyle(20);
    // hMassPanel->SetMarkerSize(0.8);
    // hMassPanel->Draw("pe");

    // fitFunc->SetLineColor(kRed + 1);
    // fitFunc->SetLineWidth(2);
    // fitFunc->Draw("same");

    // fitBkgFinal->SetLineColor(kBlue + 1);
    // fitBkgFinal->SetLineStyle(kDashed);
    // fitBkgFinal->SetLineWidth(2);
    // fitBkgFinal->Draw("same");

    // fitSignal->SetLineColor(kMagenta + 1);
    // fitSignal->SetLineStyle(kDotted);
    // fitSignal->SetLineWidth(2);
    // fitSignal->Draw("same");

    // TLatex lTxt;
    // lTxt.SetNDC();
    // lTxt.SetTextFont(42);
    // lTxt.SetTextSize(0.055);
    // lTxt.DrawLatex(0.19, 0.81, "#bf{ALICE}");
    // lTxt.SetTextSize(0.044);
    // lTxt.DrawLatex(0.19, 0.73, Form("#it{p}_{T}^{#phi#phi} > %.0f GeV/#it{c}", minPhiPhipT));
    // lTxt.DrawLatex(0.19, 0.66, Form("#Delta#it{M}_{#phi} < %.3f GeV/#it{c}^{2}", deltaMCut));
    // lTxt.SetTextSize(0.040);
    // // lTxt.DrawLatex(0.19, 0.21, Form("#sigma_{res} = %.1f MeV/#it{c}^{2} (fixed)", fixedRes * 1000.0));

    // TLegend *legL = new TLegend(0.59, 0.62, 0.93, 0.87);
    // legL->SetBorderSize(0);
    // legL->SetFillStyle(0);
    // legL->SetTextFont(42);
    // legL->SetTextSize(0.042);
    // legL->AddEntry(hMassPanel, "Data", "pe");
    // legL->AddEntry(fitFunc, "Voigt + expol3", "l");
    // legL->AddEntry(fitBkgFinal, "Continuum: expol3", "l");
    // legL->AddEntry(fitSignal, "Voigt signal", "l");
    // legL->Draw();

    // // ---------------- Right Panel: Test mass vs Local p0 ----------------
    // cFig2->cd(2);
    // gPad->SetMargin(0.16, 0.10, 0.15, 0.08);
    // gPad->SetTicks(1, 1);
    // gPad->SetLogy();

    // double pMinAxis = std::max(1.e-300, ROOT::Math::normal_cdf_c(std::max(zMaxScan + 0.7, 5.4)));
    // TH1F *frameP0 = gPad->DrawFrame(FIT_MIN, pMinAxis, FIT_MAX, 1.0);
    // frameP0->SetTitle(";Test mass (GeV/#it{c}^{2});Local #it{p}_{0}");
    // frameP0->GetXaxis()->SetLabelSize(labelSz);
    // frameP0->GetXaxis()->SetTitleSize(titleSz);
    // frameP0->GetXaxis()->SetTitleOffset(1.10);
    // frameP0->GetXaxis()->CenterTitle(true);
    // frameP0->GetXaxis()->SetNdivisions(508);

    // frameP0->GetYaxis()->SetLabelSize(labelSz);
    // frameP0->GetYaxis()->SetTitleSize(titleSz);
    // frameP0->GetYaxis()->SetTitleOffset(1.35);
    // frameP0->GetYaxis()->CenterTitle(true);

    // // 1σ to 5σ reference lines
    // for (int sig = 1; sig <= 5; ++sig)
    // {
    //     double pGuide = ROOT::Math::normal_cdf_c(double(sig));
    //     TLine *lGuide = new TLine(FIT_MIN, pGuide, FIT_MAX, pGuide);
    //     lGuide->SetLineColor(kGray + 1);
    //     lGuide->SetLineStyle(3);
    //     lGuide->Draw();

    //     TLatex tSig;
    //     tSig.SetTextFont(42);
    //     tSig.SetTextSize(0.042);
    //     tSig.SetTextAlign(12);
    //     tSig.SetTextColor(kGray + 2);
    //     tSig.DrawLatex(FIT_MAX + 0.005, pGuide, Form("%d#sigma", sig));
    // }

    // gWidthBand->SetFillColor(kAzure - 9);
    // gWidthBand->Draw("3 SAME");

    // gLocalP0->SetLineColor(kBlue + 2);
    // gLocalP0->SetLineWidth(2);
    // gLocalP0->Draw("L SAME");

    // TLegend *legR = new TLegend(0.18, 0.18, 0.80, 0.28);
    // legR->SetBorderSize(0);
    // legR->SetFillStyle(0);
    // legR->SetTextFont(42);
    // legR->SetTextSize(0.044);
    // legR->AddEntry(gWidthBand, Form("Width scan: %.0f#minus%.0f MeV/#it{c}^{2}", wlo * 1000.0, whi * 1000.0), "f");
    // legR->Draw();

    // lTxt.SetTextSize(0.044);
    // lTxt.DrawLatex(0.17, 0.935, Form("Voigt (#sigma = 12.7 MeV) + expol3, #Gamma = %.1f MeV/#it{c}^{2}", scanGammaNominal * 1000.0));

    // cFig2->Update();
    // cFig2->SaveAs(savepath + "/Fig2_Voigt_expol3_localP0.pdf");

    /*
       //============================================================
        // Extract and Draw the 2D Correlation Matrix Heatmap
        //============================================================
        TMatrixDSym corMat = fitResultSB->GetCorrelationMatrix();

        // Collect only free parameter indices and display labels
        std::vector<int> freeIdx;
        std::vector<TString> parNames;
        for (int i = 0; i < fitFunc->GetNpar(); ++i)
        {
            if (fitResultSB->IsParameterFixed(i))
                continue;
            freeIdx.push_back(i);
            TString name = fitFunc->GetParName(i);
            if (name == "SignalYield") name = "N_{sig}";
            else if (name == "Mass")   name = "M";
            else if (name == "Width")  name = "Gamma";
            parNames.push_back(name);
        }

        int nFreePars = freeIdx.size();

        TCanvas *cCorMat = new TCanvas("cCorMat", "Correlation Matrix", 800, 720);
        cCorMat->SetLeftMargin(0.16);
        cCorMat->SetRightMargin(0.15);
        cCorMat->SetBottomMargin(0.16);
        cCorMat->SetTopMargin(0.08);

        TH2D *hCor = new TH2D("hCor", "Correlation matrix;;", nFreePars, 0, nFreePars, nFreePars, 0, nFreePars);
        hCor->SetStats(0);
        hCor->GetZaxis()->SetRangeUser(-1.0, 1.0);

        for (int i = 0; i < nFreePars; ++i)
        {
            hCor->GetXaxis()->SetBinLabel(i + 1, parNames[i]);
            // Invert Y labels so N_{sig} is at the top (matching matrix layout)
            hCor->GetYaxis()->SetBinLabel(nFreePars - i, parNames[i]);
            for (int j = 0; j < nFreePars; ++j)
            {
                hCor->SetBinContent(i + 1, nFreePars - j, corMat(freeIdx[i], freeIdx[j]));
            }
        }

        hCor->GetXaxis()->SetLabelSize(0.05);
        hCor->GetXaxis()->LabelsOption("d");
        hCor->GetXaxis()->SetTickLength(0.02);
        hCor->GetYaxis()->SetLabelSize(0.05);
        hCor->GetYaxis()->SetTickLength(0.02);

        gStyle->SetPaintTextFormat("5.2f");
        hCor->SetMarkerSize(1.3);
        hCor->SetMarkerColor(kBlack);

        // Blue -> light grey -> red palette (coolwarm-like)
        const Int_t nStops = 3;
        Double_t stops[nStops] = {0.00, 0.50, 1.00};
        Double_t red[nStops]   = {0.23, 0.87, 0.71};
        Double_t green[nStops] = {0.30, 0.87, 0.02};
        Double_t blue[nStops]  = {0.75, 0.87, 0.15};
        TColor::CreateGradientColorTable(nStops, stops, red, green, blue, 255);
        hCor->SetContour(255);

        hCor->Draw("COLZ TEXT");

        cCorMat->Update();
        cCorMat->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/CorrelationMatrix_%.2f-%.2f_.pdf", FIT_MIN, FIT_MAX));
        // cCorMat->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/CorrelationMatrix_%.2f-%.2f_.png", FIT_MIN, FIT_MAX));
        */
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
