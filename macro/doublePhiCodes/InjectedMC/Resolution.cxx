#include <iostream>
#include "../../src/style.h"
#include "../../src/fitfunc.h"

Double_t voigtFunction(Double_t *x, Double_t *par)
{
    return (par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]));
}

Double_t breitWigner(Double_t *x, Double_t *par)
{
    double m = x[0];
    double amp = par[0];
    double mass = par[1];
    double width = par[2];

    double denominator = (m - mass) * (m - mass) + width * width / 4.0;

    return amp * width / (TMath::Pi() * 2 * denominator);
}

void Resolution()
{
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(1111);
    TFile *file = new TFile("/home/sawan/Storage/check_k892/mc/PhiPhi/819485.root", "READ");
    if (file->IsZombie())
    {
        std::cerr << "Error: Could not open the file." << std::endl;
        return;
    }

    THnSparse *hPhiPhiRec = (THnSparse *)file->Get("phi-phi-m-c-injected/Reconstructed/Exotic/hSparse_PhiPhi_T4s");
    int lowDeltaM = hPhiPhiRec->GetAxis(2)->FindBin(0.0 + 0.00001);
    int highDeltaM = hPhiPhiRec->GetAxis(2)->FindBin(0.005 - 0.00001);
    hPhiPhiRec->GetAxis(2)->SetRange(lowDeltaM, highDeltaM); // Set the range for delta M
    
    int pTBinLow = hPhiPhiRec->GetAxis(1)->FindBin(9.0);
    int pTBinHigh = hPhiPhiRec->GetAxis(1)->FindBin(100.0);
    hPhiPhiRec->GetAxis(1)->SetRange(pTBinLow, pTBinHigh);

    TH1D *hInvMass = hPhiPhiRec->Projection(0); // Projecting onto the second axis (invariant mass)

    TCanvas *cResolution = new TCanvas("cResolution", "Mass Resolution", 720, 720);
    SetCanvasStyle(cResolution, 0.16, 0.06, 0.06, 0.13);
    SetHistoQA(hInvMass);
    hInvMass->Rebin(4);
    hInvMass->GetXaxis()->SetTitle("Invariant Mass (GeV/#it{c}^{2})");
    hInvMass->GetYaxis()->SetTitle(Form("Counts/%.1f MeV/#it{c}^{2}", hInvMass->GetBinWidth(1) * 1000));
    hInvMass->GetXaxis()->SetRangeUser(2.2, 3.3);
    hInvMass->Draw("pe");

    // TF1 *voigtFit = new TF1("voigtFit", voigtFunction, 2.55, 2.9, 4);
    // voigtFit->SetParNames("Amplitude", "Mean", "Sigma", "Gamma");
    // voigtFit->SetParameter(0, 4.8e4);
    // voigtFit->SetParameter(1, 2.7);
    // voigtFit->SetParameter(2, 0.017);
    // voigtFit->FixParameter(3, 0.012); // Width of resonance is 12 MeV
    // hInvMass->Fit(voigtFit, "REBMS");

    TF1 *BWFit = new TF1("BWFit", breitWigner, 2.55, 2.9, 3);
    BWFit->SetParNames("Amplitude", "Mean", "Width");
    BWFit->SetParameter(0, 4.8e4);
    BWFit->SetParameter(1, 2.7);
    BWFit->SetParameter(2, 0.012); // Width of resonance is 12 MeV
    hInvMass->Fit(BWFit, "REBMS");

    TLatex *latex = new TLatex();
    latex->SetNDC();
    latex->SetTextFont(22);
    latex->SetTextSize(0.04);
    latex->DrawLatex(0.19, 0.85, "p^{T4s}_{T} > 9 GeV/#it{c}");
}