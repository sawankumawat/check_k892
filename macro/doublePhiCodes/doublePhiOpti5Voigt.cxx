#include <iostream>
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
    TString savepath = "/home/sawan/Storage/check_k892/output/doublePhi/LocalTests/TetraquarkFit";
    int rebinFactor = 12;
    float minPhiPhipT = 9.0;
    float maxPhiPhipT = 100.0; // 100.0
    const double FIT_MIN = 2.40;
    const double FIT_MAX = 3.00;
    double deltaMCut = 0.005;
    bool is2025 = true;

    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);
    ////======Pair=========
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/Pair/processopti5/AnalysisResults.root");

    ////=====New===========
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults_opti5_PID2003_coarseBins.root");
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults26_opti5_2003.root");
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults25aiam_opti5_2003.root"); // 2025
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults26_opti5_noTrigger.root"); // no trigger
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults26_PhiPt3.root"); // pT(Phi) > 3 GeV
    TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/DeltaMPhi/AnalysisResults_25DeltaMPhi.root"); // Modified deltaM cut

    ////Paths used from laptop
    // TFile *fInput = OpenFile("../../../OutputDoublePhi/New/processopti5/AnalysisResults_opti5_PID2003_coarseBins.root");
    // TFile *fInput = OpenFile("../../../OutputDoublePhi/New/processopti5/AnalysisResults26_opti5_noTrigger.root"); // no trigger
    // TFile *fInput = OpenFile("../../../OutputDoublePhi/AnalysisResults_LHC25aiam.root");

    THnSparseF *hUnlike = GetHisto<THnSparseF>(fInput, "doublephimeson/SEMassDoublePhi");
    THnSparseF *hUnlikeClone = (THnSparseF *)hUnlike->Clone("hUnlikeClone");
    THnSparseF *hUnlikeClone2 = (THnSparseF *)hUnlike->Clone("hUnlikeClone2");

    TH1D *hPt = hUnlike->Projection(1, "E");
    TH1D *hPhiPtAsymmetry = hUnlike->Projection(2, "E");
    TH1D *hRapidity = hUnlike->Projection(3, "E");
    TH1D *hPhi1Mass = hUnlike->Projection(4, "E");
    TH1D *hPhi2Mass = hUnlike->Projection(5, "E");
    TH1D *hDeltaM = hUnlike->Projection(6, "E");
    TH1D *hnKaonTOF = hUnlike->Projection(7, "E");
    TH1D *hCombinedPID4Kaon = hUnlike->Projection(8, "E");

    cout << "Number of bins in projection 0 (Invariant Mass): " << hUnlike->GetAxis(0)->GetNbins() << endl;
    cout << "Min mass "<< hUnlike->GetAxis(0)->GetXmin() << ", Max mass " << hUnlike->GetAxis(0)->GetXmax() << endl;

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

    TH1D *hInvMass = hUnlike->Projection(0, "E");
    SetHistoQA(hInvMass);
    hInvMass->Rebin(rebinFactor);
    hInvMass->GetXaxis()->SetRangeUser(FIT_MIN, FIT_MAX);
    hInvMass->GetXaxis()->SetTitle("#it{M}_{#phi#phi} (GeV/#it{c}^{2})");
    hInvMass->GetYaxis()->SetTitle(Form("Counts/%.1f MeV/#it{c}^{2}", hInvMass->GetBinWidth(1) * 1000));
    hInvMass->GetXaxis()->SetNdivisions(505);

    int lowDeltaMBkg = hUnlikeClone->GetAxis(6)->FindBin(deltaMCut + 0.00001);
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
    // hInvMass->GetYaxis()->SetRangeUser(1.9e3, 4.7e3); // pT>9
    // hInvMass->GetYaxis()->SetRangeUser(1.1e3, 2.9e3); // pT>10
    // hInvMass->GetYaxis()->SetRangeUser(5.9e3, 13.5e3); // 6 < pT < 7
    // hInvMass->GetYaxis()->SetRangeUser(2.8e3, 6.3e3); // 7 < pT < 8
    // hInvMass->GetYaxis()->SetRangeUser(80, 780); // 2025
    hInvMass->GetYaxis()->SetRangeUser(hInvMass->GetMinimum() * 0.6, hInvMass->GetMaximum() * 1.2);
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
    fInitialCombinedFit->SetParameter(3, 0.012);      // Lorentzian Width (Resonance Width)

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
    // fitFunc->SetParLimits(3, 0.008, 0.08);
    fitFunc->SetParLimits(3, 0.008, 0.0437);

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
    // legend->AddEntry((TObject *)0, Form("%.1f < #it{p}_{T}^{#phi#phi} < %.1f GeV/#it{c}", minPhiPhipT, maxPhiPhipT), "");
    legend->AddEntry((TObject *)0, Form("#it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", minPhiPhipT), "");
    legend->AddEntry((TObject *)0, Form("#Delta M < %.3f GeV/#it{c}^{2}", deltaMCut), "");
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
    (is2025) ? latex->DrawLatex(0.22, 0.85, "LHC25aiam_pass1_skimmed") : latex->DrawLatex(0.22, 0.85, "LHC26_pass1_skimmed");
    // cInvMass->SaveAs(savepath + "/InvariantMassWithFit.png");
    latex->SetTextFont(22);
    latex->SetTextSize(0.035);
    // latex->DrawLatex(0.55, 0.90, Form("Fit range: [%.2f, %.2f] GeV/#it{c}^{2}", FIT_MIN, FIT_MAX));
    latex->DrawLatex(0.35, 0.96, "Voigt + expol3 fit");

    TString year = (is2025) ? "25" : "26";

    // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/Fit_expolVar_%.2f-%.2f.pdf", FIT_MIN, FIT_MAX));
    // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/DeltaMPhi/Fit%s_%.2f-%.2f_pT%.0f_deltaM%.0f_rebin%d.png", year.Data(), FIT_MIN, FIT_MAX, minPhiPhipT, deltaMCut * 1000, rebinFactor));
    // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/Fit_expol_NoTrigger_%.2f-%.2f.pdf", FIT_MIN, FIT_MAX));

    //    //============================================================
    //     // Extract and Draw the 2D Correlation Matrix Heatmap
    //     //============================================================
    //     TMatrixDSym corMat = fitResultSB->GetCorrelationMatrix();

    //     // Collect only free parameter indices and display labels
    //     std::vector<int> freeIdx;
    //     std::vector<TString> parNames;
    //     for (int i = 0; i < fitFunc->GetNpar(); ++i)
    //     {
    //         if (fitResultSB->IsParameterFixed(i))
    //             continue;
    //         freeIdx.push_back(i);
    //         TString name = fitFunc->GetParName(i);
    //         if (name == "SignalYield") name = "N_{sig}";
    //         else if (name == "Mass")   name = "M";
    //         else if (name == "Width")  name = "Gamma";
    //         parNames.push_back(name);
    //     }

    //     int nFreePars = freeIdx.size();

    //     TCanvas *cCorMat = new TCanvas("cCorMat", "Correlation Matrix", 800, 720);
    //     cCorMat->SetLeftMargin(0.16);
    //     cCorMat->SetRightMargin(0.15);
    //     cCorMat->SetBottomMargin(0.16);
    //     cCorMat->SetTopMargin(0.08);

    //     TH2D *hCor = new TH2D("hCor", "Correlation matrix;;", nFreePars, 0, nFreePars, nFreePars, 0, nFreePars);
    //     hCor->SetStats(0);
    //     hCor->GetZaxis()->SetRangeUser(-1.0, 1.0);

    //     for (int i = 0; i < nFreePars; ++i)
    //     {
    //         hCor->GetXaxis()->SetBinLabel(i + 1, parNames[i]);
    //         // Invert Y labels so N_{sig} is at the top (matching matrix layout)
    //         hCor->GetYaxis()->SetBinLabel(nFreePars - i, parNames[i]);
    //         for (int j = 0; j < nFreePars; ++j)
    //         {
    //             hCor->SetBinContent(i + 1, nFreePars - j, corMat(freeIdx[i], freeIdx[j]));
    //         }
    //     }

    //     hCor->GetXaxis()->SetLabelSize(0.05);
    //     hCor->GetXaxis()->LabelsOption("d");
    //     hCor->GetXaxis()->SetTickLength(0.02);
    //     hCor->GetYaxis()->SetLabelSize(0.05);
    //     hCor->GetYaxis()->SetTickLength(0.02);

    //     gStyle->SetPaintTextFormat("5.2f");
    //     hCor->SetMarkerSize(1.3);
    //     hCor->SetMarkerColor(kBlack);

    //     // Blue -> light grey -> red palette (coolwarm-like)
    //     const Int_t nStops = 3;
    //     Double_t stops[nStops] = {0.00, 0.50, 1.00};
    //     Double_t red[nStops]   = {0.23, 0.87, 0.71};
    //     Double_t green[nStops] = {0.30, 0.87, 0.02};
    //     Double_t blue[nStops]  = {0.75, 0.87, 0.15};
    //     TColor::CreateGradientColorTable(nStops, stops, red, green, blue, 255);
    //     hCor->SetContour(255);

    //     hCor->Draw("COLZ TEXT");

    //     cCorMat->Update();
    //     cCorMat->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/CorrelationMatrix_%.2f-%.2f_.pdf", FIT_MIN, FIT_MAX));
    //     // cCorMat->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/CorrelationMatrix_%.2f-%.2f_.png", FIT_MIN, FIT_MAX));

    // //============================================================
    // // 4-panel plot for deltaM cut variations
    // //============================================================
    // std::vector<double> deltaMCuts = {0.005, 0.003, 0.007, 0.009};

    // TCanvas *cDeltaMVar = new TCanvas("cDeltaMVar", "DeltaM Cut Variations", 1440, 1440);
    // cDeltaMVar->Divide(2, 2);

    // // Clone the original sparse histogram and keep the same pT range
    // THnSparseF *hUnlikeDM = (THnSparseF *)hUnlike->Clone("hUnlikeDM");
    // hUnlikeDM->GetAxis(1)->SetRange(lowpT, highpT);

    // for (size_t i = 0; i < deltaMCuts.size(); ++i)
    // {
    //     double dmCut = deltaMCuts[i];
    //     TPad *pad = (TPad *)cDeltaMVar->cd(i + 1);
    //     pad->SetLeftMargin(0.15);
    //     pad->SetRightMargin(0.03);
    //     pad->SetTopMargin(0.05);
    //     pad->SetBottomMargin(0.15);

    //     int lowDM = hUnlikeDM->GetAxis(6)->FindBin(0.0 + 0.00001);
    //     int highDM = hUnlikeDM->GetAxis(6)->FindBin(dmCut - 0.00001);
    //     hUnlikeDM->GetAxis(6)->SetRange(lowDM, highDM);

    //     // --------------------------------------------------------
    //     // Calculate pT-weighted resolution for this deltaM cut
    //     // --------------------------------------------------------
    //     hUnlikeClone2->GetAxis(6)->SetRange(lowDM, highDM);

    //     double weightedResDM = 0.0;
    //     double totalWeightDM = 0.0;

    //     for (int j = 0; j < gResVspT->GetN(); ++j)
    //     {
    //         double pT = 0., res = 0.;
    //         gResVspT->GetPoint(j, pT, res);

    //         int ptBin = ptAxis->FindBin(pT);
    //         double lowpt = ptAxis->GetBinLowEdge(ptBin);
    //         double highpt = ptAxis->GetBinUpEdge(ptBin);

    //         if (highpt <= minPhiPhipT)
    //             continue;

    //         hUnlikeClone2->GetAxis(1)->SetRange(ptBin, ptBin);
    //         TH1D *hRawPhiPhiDM = hUnlikeClone2->Projection(0, "E");
    //         double weight = hRawPhiPhiDM->GetEntries();

    //         weightedResDM += res * weight;
    //         totalWeightDM += weight;

    //         delete hRawPhiPhiDM;
    //     }

    //     // Reset pT axis range after looping over bins
    //     hUnlikeClone2->GetAxis(1)->SetRange(0, 0);

    //     double resDM = (totalWeightDM > 0) ? weightedResDM / totalWeightDM : 0.0;

    //     // --------------------------------------------------------
    //     // Project invariant mass for this deltaM cut
    //     // --------------------------------------------------------
    //     TH1D *hDM = hUnlikeDM->Projection(0, "E");
    //     hDM->SetName(Form("hInvMass_dm_%zu", i));
    //     SetHistoQA(hDM);
    //     hDM->Rebin(rebinFactor);
    //     hDM->GetXaxis()->SetRangeUser(FIT_MIN, FIT_MAX);
    //     hDM->GetXaxis()->SetTitle("#it{M}_{#phi#phi} (GeV/#it{c}^{2})");
    //     hDM->GetYaxis()->SetTitle(Form("Counts/%.1f MeV/#it{c}^{2}", hDM->GetBinWidth(1) * 1000));
    //     hDM->GetXaxis()->SetNdivisions(505);

    //     // Build sideband-only histogram (exclude signal region 2.65 - 2.75)
    //     TH1D *hBkgDM = (TH1D *)hDM->Clone(Form("hBkg_dm_%zu", i));
    //     hBkgDM->Reset();
    //     for (int bin = 1; bin <= hDM->GetNbinsX(); ++bin)
    //     {
    //         double x = hDM->GetBinCenter(bin);
    //         if (x >= 2.65 && x <= 2.75)
    //             continue;
    //         hBkgDM->SetBinContent(bin, hDM->GetBinContent(bin));
    //         hBkgDM->SetBinError(bin, hDM->GetBinError(bin));
    //     }

    //     // Sideband background fit
    //     TF1 *fitBkgDM = new TF1(Form("fitBkg_dm_%zu", i), expPol3, FIT_MIN, FIT_MAX, 4);
    //     fitBkgDM->SetParNames("p0", "p1", "p2", "p3");
    //     fitBkgDM->SetParameters(1.0, 1.0, 1.0, 1.0);
    //     hBkgDM->Fit(fitBkgDM, "REBMQ0");

    //     // Initial combined fit
    //     TF1 *fInitDM = new TF1(Form("fInit_dm_%zu", i), VoigtExpol, FIT_MIN, FIT_MAX, 8);
    //     fInitDM->SetParNames("SignalYield", "Mass", "Resolution", "Width", "p0", "p1", "p2", "p3");
    //     fInitDM->SetParameter(0, 100.0);
    //     fInitDM->SetParameter(1, 2.70);
    //     fInitDM->FixParameter(2, resDM);
    //     fInitDM->SetParameter(3, 0.012);
    //     fInitDM->SetParameter(4, fitBkgDM->GetParameter(0));
    //     fInitDM->SetParameter(5, fitBkgDM->GetParameter(1));
    //     fInitDM->SetParameter(6, fitBkgDM->GetParameter(2));
    //     fInitDM->SetParameter(7, fitBkgDM->GetParameter(3));
    //     fInitDM->SetParLimits(0, 0.0, 1.0e4);
    //     fInitDM->SetParLimits(1, 2.65, 2.75);
    //     fInitDM->SetParLimits(3, 0.008, 0.08);
    //     hDM->Fit(fInitDM, "REBMSQ0");

    //     // Likelihood fit (S + B)
    //     TF1 *fitFuncDM = new TF1(Form("fitFunc_dm_%zu", i), VoigtExpol, FIT_MIN, FIT_MAX, 8);
    //     fitFuncDM->SetParNames("SignalYield", "Mass", "Resolution", "Width", "p0", "p1", "p2", "p3");
    //     fitFuncDM->SetParameter(0, fInitDM->GetParameter(0));
    //     fitFuncDM->SetParameter(1, fInitDM->GetParameter(1));
    //     fitFuncDM->FixParameter(2, resDM);
    //     fitFuncDM->SetParameter(3, 0.015);
    //     fitFuncDM->SetParameter(4, fInitDM->GetParameter(4));
    //     fitFuncDM->SetParameter(5, fInitDM->GetParameter(5));
    //     fitFuncDM->SetParameter(6, fInitDM->GetParameter(6));
    //     fitFuncDM->SetParameter(7, fInitDM->GetParameter(7));
    //     fitFuncDM->SetParLimits(0, 0.0, 1.0e4);
    //     fitFuncDM->SetParLimits(1, 2.65, 2.75);
    //     fitFuncDM->SetParLimits(3, 0.008, 0.08);

    //     TFitResultPtr resSBDM = hDM->Fit(fitFuncDM, "LIRMSQ");
    //     if (resSBDM.Get() == nullptr)
    //     {
    //         cout << "ERROR: S+B fit failed for deltaM < " << dmCut << endl;
    //         continue;
    //     }

    //     // Background-only likelihood fit
    //     TF1 *fitBOnlyDM = new TF1(Form("fitBOnly_dm_%zu", i), expPol3, FIT_MIN, FIT_MAX, 4);
    //     fitBOnlyDM->SetParNames("p0", "p1", "p2", "p3");
    //     fitBOnlyDM->SetParameters(fInitDM->GetParameter(4), fInitDM->GetParameter(5),
    //                               fInitDM->GetParameter(6), fInitDM->GetParameter(7));
    //     TFitResultPtr resBDM = hDM->Fit(fitBOnlyDM, "RILMES0Q");
    //     if (resBDM.Get() == nullptr)
    //     {
    //         cout << "ERROR: B-only fit failed for deltaM < " << dmCut << endl;
    //         continue;
    //     }

    //     // Extract fit quantities
    //     double sigY = fitFuncDM->GetParameter(0);
    //     double sigYErr = fitFuncDM->GetParError(0);
    //     double mFit = fitFuncDM->GetParameter(1);
    //     double mErr = fitFuncDM->GetParError(1);
    //     double wFit = fitFuncDM->GetParameter(3);
    //     double wErr = fitFuncDM->GetParError(3);
    //     double bw = hDM->GetBinWidth(1);
    //     double nSig = sigY / bw;
    //     double nSigErr = sigYErr / bw;

    //     double q0DM = 2.0 * (resBDM->MinFcnValue() - resSBDM->MinFcnValue());
    //     if (q0DM < 0)
    //         q0DM = 0.0;
    //     double sigZ = TMath::Sqrt(q0DM);
    //     double pValDM = 0.5 * TMath::Erfc(sigZ / TMath::Sqrt(2.0));

    //     // Print summary for each cut
    //     cout << Form("\n--- deltaM < %.3f ---", dmCut) << endl;
    //     cout << Form("Weighted resolution = %.5f GeV/c2 (%.2f MeV/c2)", resDM, resDM * 1000) << endl;
    //     cout << Form("Mass = %.4f +/- %.4f GeV/c2 | Width = %.1f +/- %.1f MeV/c2",
    //                  mFit, mErr, wFit * 1000, wErr * 1000)
    //          << endl;
    //     cout << Form("N_sig = %.1f +/- %.1f | Z = %.2f sigma | p0 = %.3e",
    //                  nSig, nSigErr, sigZ, pValDM)
    //          << endl;

    //     // Auto-scale Y axis with headroom for legend/labels
    //     double yMin = hDM->GetMinimum(0.0);
    //     double yMax = hDM->GetMaximum();
    //     hDM->GetYaxis()->SetRangeUser(yMin * 0.8, yMax * 1.18);
    //     hDM->Draw("pe");

    //     // Total S+B fit
    //     fitFuncDM->SetLineColor(kRed + 1);
    //     fitFuncDM->SetLineWidth(2);
    //     fitFuncDM->Draw("same");

    //     // Background component
    //     TF1 *fitBkgFinalDM = new TF1(Form("fitBkgFinal_dm_%zu", i), expPol3, FIT_MIN, FIT_MAX, 4);
    //     fitBkgFinalDM->SetParameters(fitFuncDM->GetParameter(4), fitFuncDM->GetParameter(5),
    //                                  fitFuncDM->GetParameter(6), fitFuncDM->GetParameter(7));
    //     fitBkgFinalDM->SetLineColor(kBlue);
    //     fitBkgFinalDM->SetLineStyle(2);
    //     fitBkgFinalDM->Draw("same");

    //     // Signal component
    //     TF1 *fitSigDM = new TF1(Form("fitSig_dm_%zu", i), voigt, FIT_MIN, FIT_MAX, 4);
    //     fitSigDM->SetParameters(fitFuncDM->GetParameter(0), fitFuncDM->GetParameter(1), fitFuncDM->GetParameter(2), fitFuncDM->GetParameter(3));
    //     fitSigDM->SetLineColor(kRed);
    //     fitSigDM->SetLineStyle(2);
    //     fitSigDM->Draw("same");

    //     // --------------------------------------------------------
    //     // Signal purity S / (S + B) in the signal window
    //     // --------------------------------------------------------
    //     double sigWinMin = 2.6749;
    //     double sigWinMax = 2.7049;
    //     double S_win = fitSigDM->Integral(sigWinMin, sigWinMax) / bw;
    //     double B_win = fitBkgFinalDM->Integral(sigWinMin, sigWinMax) / bw;
    //     double purity = (S_win + B_win > 0) ? S_win / (S_win + B_win) : 0.0;

    //     cout << Form("Purity [%.2f, %.2f] = %.4f (%.2f%%)", sigWinMin, sigWinMax, purity, purity * 100.0) << endl;

    //     TLegend *legDM = new TLegend(0.50, 0.63, 0.91, 0.88); // lowered y1 slightly to fit extra line
    //     legDM->SetBorderSize(0);
    //     legDM->SetFillStyle(0);
    //     legDM->SetTextFont(42);
    //     legDM->SetTextSize(0.03);
    //     legDM->AddEntry((TObject *)0, Form("#it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", minPhiPhipT), "");
    //     legDM->AddEntry((TObject *)0, Form("#Delta M < %.3f GeV/#it{c}^{2}", dmCut), "");
    //     legDM->AddEntry((TObject *)0, Form("Purity (S/(S+B)) = %.1f%%", purity * 100.0), "");
    //     legDM->AddEntry(fitFuncDM, "Voigt + expol3", "l");
    //     legDM->AddEntry(fitBkgFinalDM, "expol3 (bkg)", "l");
    //     legDM->AddEntry(fitSigDM, "Voigt", "l");
    //     legDM->Draw();

    //     TLatex *texDM = new TLatex();
    //     texDM->SetNDC();
    //     texDM->SetTextFont(22);
    //     texDM->SetTextSize(0.032);
    //     texDM->DrawLatex(0.20, 0.43, Form("M = %.4f #pm %.4f GeV/c^{2}", mFit, mErr));
    //     texDM->DrawLatex(0.20, 0.39, Form("#Gamma = %.1f #pm %.1f MeV/c^{2}", wFit * 1000, wErr * 1000));
    //     texDM->DrawLatex(0.20, 0.35, Form("Resolution = %.1f MeV/c^{2} (fixed)", resDM * 1000));
    //     texDM->DrawLatex(0.20, 0.31, Form("N_{sig} = %.1f #pm %.1f", nSig, nSigErr));
    //     texDM->DrawLatex(0.20, 0.27, Form("#Chi^{2}/NDF = %.2f / %d", fitFuncDM->GetChisquare(), fitFuncDM->GetNDF()));
    //     texDM->DrawLatex(0.20, 0.23, Form("p-value = %.3e", pValDM));
    //     texDM->DrawLatex(0.20, 0.19, Form("Significance (Z) = %.2f #sigma", sigZ));
    //     texDM->DrawLatex(0.22, 0.85, "LHC26_pass1_skimmed");
    //     texDM->SetTextSize(0.036);
    //     texDM->DrawLatex(0.35, 0.96, Form("#Delta M < %.3f GeV/#it{c}^{2}", dmCut));
    // }

    // cDeltaMVar->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/DeltaMVariation_4panel_%.2f-%.2f.pdf", FIT_MIN, FIT_MAX));

    //============================================================
    // Calculation of global significance from LEE
    //============================================================
    // LEEConfig cfg;
    // cfg.mLo = 2.55;
    // cfg.mHi = 2.85;   // allowed peak positions
    // cfg.step = 0.003; // GeV, smaller than the resolution
    // cfg.nToys = 30000;
    // cfg.widths = {widthFit}; // fixed width(s) used in the scan
    // GlobalSignificance(hInvMass, fitFunc, fitBOnly, FIT_MIN, FIT_MAX, cfg);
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
