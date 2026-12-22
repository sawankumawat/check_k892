#include <iostream>
#include "../../src/style.h"
#include "../../src/fitfunc.h"

void Efficiency()
{
    gStyle->SetOptStat(0);
    // TFile *file = new TFile("/home/sawan/Downloads/AnalysisResults2.root", "READ");
    // TFile *file = new TFile("/home/sawan/alice/practice/AnalysisResults_Dec2.root", "READ");
    // TFile *file = new TFile("/home/sawan/Storage/check_k892/mc/PhiPhi/819485.root", "READ");
    TFile *file = new TFile("../../../AnalysisResults.root", "READ");
    if (file->IsZombie())
    {
        std::cerr << "Error: Could not open the file." << std::endl;
        return;
    }

    THnSparse *hPhiPhiGen = (THnSparse *)file->Get("phi-phi-m-c-injected/Generated/hSparse_T4s");
    THnSparse *hPhiPhiRec = (THnSparse *)file->Get("phi-phi-m-c-injected/Reconstructed/Exotic/hSparse_PhiPhi_T4s");

    if (!hPhiPhiGen || !hPhiPhiRec)
    {
        std::cerr << "Error: Could not retrieve the THnSparse objects." << std::endl;
        return;
    }

    int lowDeltaMGen = hPhiPhiGen->GetAxis(2)->FindBin(0.0 + 0.00001);
    int highDeltaMGen = hPhiPhiGen->GetAxis(2)->FindBin(0.005 - 0.00001);
    hPhiPhiGen->GetAxis(2)->SetRange(lowDeltaMGen, highDeltaMGen); // Set the range for deltaM
    TH1D *h1Gen = hPhiPhiGen->Projection(1); // Projecting onto the second axis (pt) (delta M is already below 0.001)

    int lowDeltaM = hPhiPhiRec->GetAxis(2)->FindBin(0.0 + 0.00001);
    int highDeltaM = hPhiPhiRec->GetAxis(2)->FindBin(0.005 - 0.00001);
    hPhiPhiRec->GetAxis(2)->SetRange(lowDeltaM, highDeltaM); // Set the range for delta M
    TH1D *h1RecOnlyInjected = hPhiPhiRec->Projection(1);     // Projecting onto the second axis (pt)

    double pTbins[] = {0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.4, 1.8, 2.2, 2.6, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0};
    int nPtBins = sizeof(pTbins) / sizeof(pTbins[0]) - 1;

    TH1D *hEfficiency = new TH1D("hEfficiency", "Reconstruction Efficiency (Only Injected) vs pT;#it{p}_{T} (GeV/#it{c});Efficiency", nPtBins, pTbins);

    for (int i = 0; i < nPtBins; ++i)
    {
        double genCount = h1Gen->Integral(h1Gen->GetXaxis()->FindBin(pTbins[i] + 0.00001), h1Gen->GetXaxis()->FindBin(pTbins[i + 1] - 0.00001));
        double recCount = h1RecOnlyInjected->Integral(h1RecOnlyInjected->GetXaxis()->FindBin(pTbins[i] + 0.00001), h1RecOnlyInjected->GetXaxis()->FindBin(pTbins[i + 1] - 0.00001));

        double efficiency = (genCount > 0) ? recCount / genCount : 0.0;
        hEfficiency->SetBinContent(i + 1, efficiency);

        double efficiencyErr = sqrt(abs(((recCount + 1) / (genCount + 2)) * ((recCount + 2) / (genCount + 3) - (recCount + 1) / (genCount + 2))));
        hEfficiency->SetBinError(i + 1, efficiencyErr);
    }

    TCanvas *cEfficiency = new TCanvas("cEfficiency", "Reconstruction Efficiency", 720, 720);
    SetCanvasStyle(cEfficiency, 0.16, 0.06, 0.06, 0.13);
    SetHistoQA(hEfficiency);
    hEfficiency->GetXaxis()->SetTitle("#it{p}_{T}^{#phi#phi} (GeV/#it{c})");
    hEfficiency->GetYaxis()->SetTitle("Acc x Eff");
    hEfficiency->GetYaxis()->SetTitleOffset(1.65);
    hEfficiency->SetMinimum(0);
    hEfficiency->SetMaximum(0.18);
    hEfficiency->Draw("pe");

    TLatex *latex = new TLatex();
    latex->SetTextSize(0.035);
    latex->SetTextFont(42);
    latex->SetNDC();
    latex->DrawLatexNDC(0.2, 0.88, "Injected T4s(M: 2.714 GeV/#it{c}^{2}, #Gamma: 12 MeV/#it{c}^{2}) #rightarrow #phi#phi");
    latex->DrawLatexNDC(0.65, 0.81, "|y| < 0.5");
    latex->DrawLatexNDC(0.65, 0.75, "#Delta#it{M} < 0.005");
    // latex->DrawLatexNDC(0.55, 0.76, "2.4 < #it{M}_{#phi#phi} < 3.2 GeV/#it{c}^{2}");

    TFile *fOutput = new TFile("EfficiencyT4s.root", "RECREATE");
    hEfficiency->Write("EffOnlyInjected");
    fOutput->Close();
    cEfficiency->SaveAs("../../../output/doublePhi/LocalTests/EfficiencyT4s.pdf");
}