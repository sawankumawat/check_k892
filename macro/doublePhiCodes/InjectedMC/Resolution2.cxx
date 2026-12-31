#include <iostream>
#include "../../src/style.h"
#include "../../src/fitfunc.h"

void Resolution2()
{
    TFile *file = new TFile("/home/sawan/Downloads/AnalysisResults.root", "READ");
    if (file->IsZombie())
    {
        std::cerr << "Error: Could not open the file." << std::endl;
        return;
    }
    TH2D *hMassResVsPt = (TH2D *)file->Get("phimassshiftstudy/DoublePhi/hMassResidualVsPtGen");

    //xaxis is pT and yaxis is rec - gen mass
    int lowpTbin = hMassResVsPt->GetXaxis()->FindBin(9.0 + 0.00001);
    int highpTbin = hMassResVsPt->GetXaxis()->FindBin(200.0 - 0.00001);
    TH1D *hMassRes = hMassResVsPt->ProjectionY("hMassRes", lowpTbin, highpTbin, "e");
    cout << "Minimum pT in the bin is "<< hMassResVsPt->GetXaxis()->GetBinLowEdge(lowpTbin) << " GeV/c" << endl;
    cout << "Maximum pT in the bin is "<< hMassResVsPt->GetXaxis()->GetBinUpEdge(highpTbin) << " GeV/c" << endl;

    TCanvas *cResolution = new TCanvas("cResolution", "Mass Resolution", 720, 720);
    SetCanvasStyle(cResolution, 0.16, 0.06, 0.06, 0.13);
    SetHistoQA(hMassRes);
    // hMassRes->Rebin(4);
    hMassRes->GetXaxis()->SetTitle("Rec Mass - Gen Mass (GeV/#it{c}^{2})");
    hMassRes->GetYaxis()->SetTitle(Form("Counts/%.1f MeV/#it{c}^{2}", hMassRes->GetBinWidth(1) * 1000));
    hMassRes->GetXaxis()->SetRangeUser(-0.05, 0.05);
    hMassRes->Draw("pe");

    TF1 *gausFit = new TF1("gausFit", "gaus", -0.04, 0.04);
    gausFit->SetParameters(hMassRes->GetMaximum(), 0.0, 0.01);
    hMassRes->Fit(gausFit, "REBM"); 

    gStyle->SetOptStat(1110);
    gStyle->SetOptFit(1111);
}