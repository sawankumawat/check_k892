using namespace std;
#include "../../src/style.h"

void closure()
{
    TFile *fTemplate = new TFile("paper6/results.root");
    if (!fTemplate || fTemplate->IsZombie())
    {
        cerr << "ERROR: cannot open paper6/results.root" << endl;
        return;
    }
    TH1D *hPhiPhi = (TH1D *)fTemplate->Get("twoPhi");
    TH1D *hBkg = (TH1D *)fTemplate->Get("background");
    if (!hPhiPhi || !hBkg)
    {
        cerr << "ERROR: cannot find twoPhi or background histogram in paper6/results.root" << endl;
        return;
    }
    TH1D *hClosure = (TH1D *)hPhiPhi->Clone("hClosure");
    hClosure->Add(hBkg, 1.0);

    TH1D *hInvMass = (TH1D *)fTemplate->Get("native");
    SetHistoQA(hInvMass);
    hInvMass->Rebin(8);
    hInvMass->SetMarkerStyle(20);
    hInvMass->GetXaxis()->SetTitle("#it{M}_{#phi#phi} (GeV/#it{c}^{2})");
    hInvMass->GetYaxis()->SetTitle(Form("Counts/%.1f MeV/#it{c}^{2}", hInvMass->GetBinWidth(1) * 1000));

    TCanvas *cInvMass = new TCanvas("cInvMass", "Invariant Mass", 720, 720);
    SetCanvasStyle(cInvMass, 0.15, 0.03, 0.05, 0.15);
    hInvMass->Draw("pe");
    SetHistoQA(hClosure);
    hClosure->SetMarkerStyle(25);
    hClosure->SetLineColor(kRed);
    hClosure->SetMarkerColor(kRed);
    hClosure->Draw("same");

    TLegend *legend = new TLegend(0.55, 0.73, 0.88, 0.92);
    legend->AddEntry(hInvMass, "Data", "pe");
    legend->AddEntry(hClosure, "SS + non-SS #phi#phi pairs", "pe");
    legend->Draw("same");
}