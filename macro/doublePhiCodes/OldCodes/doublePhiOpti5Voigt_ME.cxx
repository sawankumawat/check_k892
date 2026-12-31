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

void doublePhiOpti5Voigt_ME()
{
    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);
    TString savepath = "/home/sawan/Storage/check_k892/output/doublePhi/LocalTests/TetraquarkFit";
    int rebinFactor = 8;
    float minPhiPhipT = 9.0;
    float maxPhiPhipT = 100.0; // 100.0
    const double FIT_MIN = 2.42;
    const double FIT_MAX = 2.90;

    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);

    ////=====New===========
    TFile *fInput = OpenFile("/home/sawan/Storage/check_k892/data/doublePhi/837769.root");

    THnSparseF *hUnlike = GetHisto<THnSparseF>(fInput, "doublephimeson/SEMassDoublePhi");
    THnSparseF *hUnlikeClone = (THnSparseF *)hUnlike->Clone("hUnlikeClone");
    THnSparseF *hUnlikeClone2 = (THnSparseF *)hUnlike->Clone("hUnlikeClone2");

    int lowpT = hUnlike->GetAxis(1)->FindBin(minPhiPhipT + 0.001);
    int highpT = hUnlike->GetAxis(1)->FindBin(maxPhiPhipT - 0.001);

    int lowDeltaM = hUnlike->GetAxis(6)->FindBin(0.0 + 0.00001);
    int highDeltaM = hUnlike->GetAxis(6)->FindBin(0.005 - 0.00001);

    hUnlike->GetAxis(1)->SetRange(lowpT, highpT);
    hUnlike->GetAxis(6)->SetRange(lowDeltaM, highDeltaM);

    TH1D *hInvMass = hUnlike->Projection(0, "E");
    SetHistoQA(hInvMass);
    hInvMass->Rebin(rebinFactor);
    hInvMass->GetXaxis()->SetRangeUser(FIT_MIN, FIT_MAX);
    hInvMass->GetXaxis()->SetTitle("#it{M}_{#phi#phi} (GeV/#it{c}^{2})");
    hInvMass->GetYaxis()->SetTitle(Form("Counts/%.1f MeV/#it{c}^{2}", hInvMass->GetBinWidth(1) * 1000));
    hInvMass->GetXaxis()->SetNdivisions(505);

    THnSparseF *hUnlikeME = GetHisto<THnSparseF>(fInput, "doublephimeson/MEMassUnlike_AllVars");

    int lowpT_ME = hUnlikeME->GetAxis(1)->FindBin(minPhiPhipT + 0.001);
    int highpT_ME = hUnlikeME->GetAxis(1)->FindBin(maxPhiPhipT - 0.001);

    int lowDeltaM_ME = hUnlikeME->GetAxis(6)->FindBin(0.0 + 0.00001);
    int highDeltaM_ME = hUnlikeME->GetAxis(6)->FindBin(0.005 - 0.00001);

    hUnlikeME->GetAxis(1)->SetRange(lowpT_ME, highpT_ME);
    hUnlikeME->GetAxis(6)->SetRange(lowDeltaM_ME, highDeltaM_ME);

    TH1D *hInvMassBkg = hUnlikeME->Projection(0, "E");
    SetHistoQA(hInvMassBkg);
    hInvMassBkg->Rebin(rebinFactor);
    hInvMassBkg->GetXaxis()->SetRangeUser(FIT_MIN, FIT_MAX);

    // Normalize the ME bkg with the SE in mass range 2.85-2.95 GeV/c^2
    cout << "Number of mass bins in SE and ME are " << hInvMass->GetNbinsX() << " and " << hInvMassBkg->GetNbinsX() << endl;
    int lowNormBin = hInvMassBkg->GetXaxis()->FindBin(2.85 + 0.00001);
    int highNormBin = hInvMassBkg->GetXaxis()->FindBin(2.90 - 0.00001);
    double SigCounts = hInvMass->Integral(lowNormBin, highNormBin);
    double BkgCounts = hInvMassBkg->Integral(lowNormBin, highNormBin);
    double scaleFactor = (BkgCounts > 0) ? SigCounts / BkgCounts : 1.0;
    hInvMassBkg->Scale(scaleFactor);

    TCanvas *cInvMass = new TCanvas("cInvMass", "Invariant Mass", 720, 720);
    SetCanvasStyle(cInvMass, 0.15, 0.03, 0.05, 0.15);
    hInvMass->GetYaxis()->SetRangeUser(1.9e3, 4.7e3); // pT>9
    hInvMass->Draw("pe");
    hInvMassBkg->SetLineColor(kRed);
    hInvMassBkg->SetMarkerColor(kRed);
    hInvMassBkg->Draw("pe same");

    TLatex *latex = new TLatex();
    latex->SetNDC();
    latex->SetTextFont(22);
    latex->SetTextSize(0.03);
    // latex->DrawLatex(0.50, 0.88, "#Delta#it{M}_{#phi} < 0.005 GeV/#it{c}^{2}");
    // latex->DrawLatex(0.50, 0.80, Form("#it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", minPhiPhipT));
    // cInvMass->SaveAs(savepath + "/New/InvariantMassWithoutFit.png");

    // //// File to obtain the phi-phi peak resolution
    // // TFile *fileRes = OpenFile("../../massresol_LHC26pp_apass1_cent0-100_pythia8_seed42_graphs.root");
    // TFile *fileRes = OpenFile("massresol_LHC26pp_apass1_cent0-100_pythia8_seed42_graphs.root");

    // TGraphAsymmErrors *gResVspT = (TGraphAsymmErrors *)fileRes->Get("graph_res_pre_PhiPhi");
    // TAxis *ptAxis = hUnlikeClone2->GetAxis(1);

    // int lowDeltaMBkg = hUnlikeClone->GetAxis(6)->FindBin(0.005 + 0.00001);
    // int highDeltaMBkg = hUnlikeClone->GetAxis(6)->FindBin(100 - 0.00001);
    // hUnlikeClone->GetAxis(6)->SetRange(lowDeltaMBkg, highDeltaMBkg);
    // // Multiplicity selection
    // hUnlikeClone2->GetAxis(6)->SetRange(lowDeltaMBkg, highDeltaMBkg);

    // double weightedResolution = 0.0;
    // double totalWeight = 0.0;

    // for (int i = 0; i < gResVspT->GetN(); i++)
    // {
    //     double pT = 0., res = 0.;
    //     gResVspT->GetPoint(i, pT, res);

    //     // Find corresponding pT bin
    //     int ptBin = ptAxis->FindBin(pT);

    //     double lowpt = ptAxis->GetBinLowEdge(ptBin);
    //     double highpt = ptAxis->GetBinUpEdge(ptBin);

    //     // Select only pT > 9 GeV/c
    //     // if (highpt <= minPhiPhipT || lowpt >= maxPhiPhipT)
    //     if (highpt <= minPhiPhipT)
    //         continue;

    //     // Set pT range
    //     hUnlikeClone2->GetAxis(1)->SetRange(ptBin, ptBin);

    //     // Project invariant mass
    //     TH1D *hRawPhiPhi = hUnlikeClone2->Projection(0, "E");

    //     // Raw counts
    //     double weight = hRawPhiPhi->GetEntries();

    //     weightedResolution += res * weight;
    //     totalWeight += weight;

    //     cout << "Graph point: " << i << ", pT value " << pT << ", " << " histogram pT range: [" << lowpt << ", " << highpt << "] Resolution: " << res << " Raw counts: " << weight << endl;

    //     delete hRawPhiPhi;
    // }

    // double resolution = (totalWeight > 0)
    //                         ? weightedResolution / totalWeight
    //                         : 0.0;

    // cout << "Weighted resolution for pT > 9 GeV/c: "
    //      << resolution << " GeV/c^2" << endl;

    // TF1 *fitBkg = new TF1("fitBkg", expPol3, FIT_MIN, FIT_MAX, 4);
    // TH1D *hBkg = (TH1D *)hInvMass->Clone("hBkg");
    // hBkg->Reset();

    // for (int i = 1; i <= hInvMass->GetNbinsX(); i++)
    // {
    //     double x = hInvMass->GetBinCenter(i);

    //     // Exclude signal region
    //     if (x >= 2.65 && x <= 2.75)
    //         continue;

    //     hBkg->SetBinContent(i, hInvMass->GetBinContent(i));
    //     hBkg->SetBinError(i, hInvMass->GetBinError(i));
    // }
    // fitBkg->SetParNames("p0", "p1", "p2", "p3");
    // fitBkg->SetParameters(1.0, 1.0, 1.0, 1.0);
    // hBkg->Fit(fitBkg, "REBM");

    // TF1 *fInitialCombinedFit = new TF1("fInitialCombinedFit", VoigtExpol, FIT_MIN, FIT_MAX, 8);
    // fInitialCombinedFit->SetParNames("SignalYield", "Mass", "Resolution", "Width", "p0", "p1", "p2", "p3");
    // fInitialCombinedFit->SetParameter(0, 100.0);      // Signal yield
    // fInitialCombinedFit->SetParameter(1, 2.70);       // Mass
    // fInitialCombinedFit->FixParameter(2, resolution); // Gaussian Width (Detector Resolution)
    // fInitialCombinedFit->SetParameter(3, 0.012);      // Lorentzian Width (Resonance Width)

    // fInitialCombinedFit->SetParameter(4, fitBkg->GetParameter(0));
    // fInitialCombinedFit->SetParameter(5, fitBkg->GetParameter(1));
    // fInitialCombinedFit->SetParameter(6, fitBkg->GetParameter(2));
    // fInitialCombinedFit->SetParameter(7, fitBkg->GetParameter(3));

    // fInitialCombinedFit->SetParLimits(0, 0.0, 1.0e4);
    // fInitialCombinedFit->SetParLimits(1, 2.65, 2.75);
    // fInitialCombinedFit->SetParLimits(3, 0.008, 0.08);
    // fInitialCombinedFit->SetLineStyle(2);
    // fInitialCombinedFit->SetLineColor(kMagenta);
    // hInvMass->Fit(fInitialCombinedFit, "REBMS");

    // //============================================================
    // // Likelihood fit (S + B)
    // //============================================================

    // TF1 *fitFunc = new TF1("fitFunc", VoigtExpol, FIT_MIN, FIT_MAX, 8);
    // fitFunc->SetParNames("SignalYield", "Mass", "Resolution", "Width", "p0", "p1", "p2", "p3");

    // fitFunc->SetParameter(0, fInitialCombinedFit->GetParameter(0)); // Signal yield
    // fitFunc->SetParameter(1, fInitialCombinedFit->GetParameter(1)); // Mass
    // fitFunc->FixParameter(2, resolution);                           // Gaussian Width (detector Resolution)
    // fitFunc->SetParameter(3, 0.015);                                // Lorentzian Width (Resonance Width)

    // fitFunc->SetParameter(4, fInitialCombinedFit->GetParameter(4));
    // fitFunc->SetParameter(5, fInitialCombinedFit->GetParameter(5));
    // fitFunc->SetParameter(6, fInitialCombinedFit->GetParameter(6));
    // fitFunc->SetParameter(7, fInitialCombinedFit->GetParameter(7));

    // fitFunc->SetParLimits(0, 0.0, 1.0e4);
    // fitFunc->SetParLimits(1, 2.65, 2.75);
    // fitFunc->SetParLimits(3, 0.008, 0.08);

    // // ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(20000);
    // TFitResultPtr fitResultSB = hInvMass->Fit(fitFunc, "LIRMS");

    // if (fitResultSB.Get() == nullptr)
    // {
    //     cout << "ERROR: S+B likelihood fit failed!" << endl;
    //     return;
    // }

    // double signalYield = fitFunc->GetParameter(0);
    // double signalYieldErr = fitFunc->GetParError(0);
    // double massFit = fitFunc->GetParameter(1);
    // double massErr = fitFunc->GetParError(1);
    // double widthFit = fitFunc->GetParameter(3);
    // double widthErr = fitFunc->GetParError(3);

    // double binWidth = hInvMass->GetBinWidth(1);
    // double nSigCounts = signalYield / binWidth;
    // double nSigCountsErr = signalYieldErr / binWidth;

    // cout << endl;
    // cout << "==========================================" << endl;
    // cout << "       S + B LIKELIHOOD FIT" << endl;
    // cout << "==========================================" << endl;

    // cout << "Mass  = " << massFit << " +/- " << massErr << " GeV/c2" << endl;
    // cout << "Width = " << widthFit << " +/- " << widthErr << " GeV/c2" << endl;
    // cout << "Signal yield S = " << nSigCounts << " +/- " << nSigCountsErr << endl;

    // double logL_SB = fitResultSB->MinFcnValue();

    // //============================================================
    // //      Background-only likelihood fit
    // //============================================================
    // TF1 *fitBOnly = new TF1("fitBOnly", expPol3, FIT_MIN, FIT_MAX, 4);
    // fitBOnly->SetParNames("p0", "p1", "p2", "p3");
    // fitBOnly->SetParameters(fInitialCombinedFit->GetParameter(4), fInitialCombinedFit->GetParameter(5), fInitialCombinedFit->GetParameter(6), fInitialCombinedFit->GetParameter(7));
    // TFitResultPtr fitResultB = hInvMass->Fit(fitBOnly, "RILMES0");

    // if (fitResultB.Get() == nullptr)
    // {
    //     cout << "ERROR: Background-only likelihood fit failed!" << endl;
    //     return;
    // }
    // double logL_B = fitResultB->MinFcnValue();

    // //============================================================
    // // Likelihood-ratio test statistic and significance
    // //============================================================
    // double q0 = 2.0 * (logL_B - logL_SB);

    // if (q0 < 0)
    //     q0 = 0.0;

    // double significance = TMath::Sqrt(q0);

    // //============================================================
    // // p-value
    // //
    // // For a one-sided discovery test:
    // // p0 = 0.5 * erfc(Z/sqrt(2))
    // //
    // // The factor 0.5 accounts for the physical boundary
    // // S >= 0 in the asymptotic Cowan et al. treatment.
    // //============================================================

    // double pValue = 0.5 * TMath::Erfc(significance / TMath::Sqrt(2.0));

    // cout << endl;
    // cout << "==========================================" << endl;
    // cout << "       LIKELIHOOD-RATIO RESULTS" << endl;
    // cout << "==========================================" << endl;

    // cout << "S+B MinFcnValue = " << logL_SB << endl;
    // cout << "B-only MinFcnValue = " << logL_B << endl;
    // cout << "q0 = " << q0 << endl;
    // cout << "Signal yield S = " << nSigCounts << " +/- " << nSigCountsErr << endl;
    // cout << "Significance Z = " << significance << " sigma" << endl;
    // cout << "p0 = " << pValue << endl;
    // cout << "==========================================" << endl;

    // //============================================================
    // // Draw S+B fit
    // //============================================================

    // // S+B total fit
    // fitFunc->SetLineColor(kRed + 1);
    // fitFunc->SetLineWidth(2);
    // fitFunc->Draw("same");

    // // Background from S+B fit
    // TF1 *fitBkgFinal = new TF1("fitBkgFinal", expPol3, FIT_MIN, FIT_MAX, 4);

    // fitBkgFinal->SetParameters(fitFunc->GetParameter(4), fitFunc->GetParameter(5), fitFunc->GetParameter(6), fitFunc->GetParameter(7));

    // fitBkgFinal->SetLineColor(kBlue);
    // fitBkgFinal->SetLineStyle(2);
    // fitBkgFinal->Draw("same");

    // // Signal component
    // TF1 *fitSignal = new TF1("fitSignal", voigt, FIT_MIN, FIT_MAX, 4);

    // fitSignal->SetParameters(fitFunc->GetParameter(0), fitFunc->GetParameter(1), fitFunc->GetParameter(2), fitFunc->GetParameter(3));

    // fitSignal->SetLineColor(kRed);
    // fitSignal->SetLineStyle(2);
    // fitSignal->Draw("same");
    // cout << "Signal in +-3sigma is " << fitSignal->Integral(massFit - 10 * widthFit, massFit + 10 * widthFit) << endl;
    // cout << "bkg p0 " << fitBkgFinal->GetParameter(0) << " p1 " << fitBkgFinal->GetParameter(1) << " p2 " << fitBkgFinal->GetParameter(2) << " p3 " << fitBkgFinal->GetParameter(3) << endl;

    // TLegend *legend = new TLegend(0.51, 0.67, 0.9, 0.88);
    // legend->SetBorderSize(0);
    // legend->SetFillStyle(0);
    // legend->SetTextFont(42);
    // legend->SetTextSize(0.03);
    // // legend->AddEntry((TObject *)0, Form("%.1f < #it{p}_{T}^{#phi#phi} < %.1f GeV/#it{c}", minPhiPhipT, maxPhiPhipT), "");
    // legend->AddEntry((TObject *)0, Form("#it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", minPhiPhipT), "");
    // legend->AddEntry((TObject *)0, "#Delta M < 0.005", "");
    // // legend->AddEntry(hInvMass, Form("#Delta M < 0.005, #it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", minPhiPhipT), "pe");
    // // legend->AddEntry((TObject *)0, Form("Fit range: [%.2f, %.2f] GeV/#it{c}^{2}", FIT_MIN, FIT_MAX), "");
    // legend->AddEntry(fitFunc, "Voigt + expol3", "l");
    // legend->AddEntry(fitBkgFinal, "expol3 (bkg)", "l");
    // legend->AddEntry(fitSignal, "Voigt", "l");
    // legend->Draw();

    // latex->DrawLatex(0.2, 0.43, Form("M = %.4f #pm %.4f GeV/c^{2}", massFit, massErr));
    // latex->DrawLatex(0.2, 0.39, Form("#Gamma = %.1f #pm %.1f MeV/c^{2}", widthFit * 1000, widthErr * 1000));
    // latex->DrawLatex(0.2, 0.35, Form("Resolution = %.1f MeV/c^{2} (fixed)", resolution * 1000));
    // latex->DrawLatex(0.2, 0.31, Form("N_{sig} = %.1f #pm %.1f", nSigCounts, nSigCountsErr));
    // latex->DrawLatex(0.2, 0.27, Form("#Chi^{2}/NDF = %.2f / %d", fitFunc->GetChisquare(), fitFunc->GetNDF()));
    // latex->DrawLatex(0.2, 0.23, Form("p-value = %.3e", pValue));
    // latex->DrawLatex(0.2, 0.19, Form("Significance (Z) = %.2f #sigma", significance));
    // latex->DrawLatex(0.22, 0.85, "LHC26_pass1_skimmed");
    // // latex->DrawLatex(0.22, 0.85, "LHC26_pass1_thin");
    // // latex->DrawLatex(0.22, 0.85, "LHC25aiam_pass1_skimmed");
    // // cInvMass->SaveAs(savepath + "/InvariantMassWithFit.png");
    // latex->SetTextFont(22);
    // latex->SetTextSize(0.035);
    // // latex->DrawLatex(0.55, 0.90, Form("Fit range: [%.2f, %.2f] GeV/#it{c}^{2}", FIT_MIN, FIT_MAX));
    // latex->DrawLatex(0.35, 0.96, "Voigt + expol3 fit");

    // // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/Fit_expolVar_%.2f-%.2f.pdf", FIT_MIN, FIT_MAX));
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
