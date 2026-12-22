#include <iostream>
#include "../src/style.h"

TFile *OpenFile(const string &path);
template <typename T>
T *GetHisto(TFile *f, const std::string &name);

void comparePhiFitParameters()
{
    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);
    TString savepath = "../../output/doublePhi/LocalTests/PhiInvMass/PeriodWise";

    string suffixes[] = {"25ac", "25ah", "25ai", "25am", "26ac", "26ad", "26ae", "26af", "26ag", "26ai"};
    const int totalFiles = sizeof(suffixes) / sizeof(suffixes[0]);
    int markerStyles[] = {20, 21, 22, 23, 24, 25, 26, 27, 28, 29};
    int colors[] = {kRed, kBlue, kGreen + 2, kMagenta, kCyan + 2, kOrange + 7, kViolet + 1, kTeal + 3, kPink + 1, kAzure + 1};

    TCanvas *cMassVsPt = new TCanvas("cMassVsPt", "Phi Mass vs Pt", 1080, 720);
    SetCanvasStyle(cMassVsPt, 0.15, 0.13, 0.05, 0.15);
    TCanvas *cResolutionVsPt = new TCanvas("cResolutionVsPt", "Phi Resolution vs Pt", 1080, 720);
    SetCanvasStyle(cResolutionVsPt, 0.13, 0.13, 0.05, 0.15);
    TCanvas *cPurityVsPt = new TCanvas("cPurityVsPt", "Phi Purity vs Pt", 1080, 720);
    SetCanvasStyle(cPurityVsPt, 0.13, 0.13, 0.05, 0.15);

    // Combined canvas for Resolution (top) and Purity (bottom)
    TCanvas *cResPurityVsPt = new TCanvas("cResPurityVsPt", "Phi Resolution and Purity vs Pt", 1080, 900);
    cResPurityVsPt->cd();

    // Stop pads at x = 0.86 so the right strip stays open for the legend
    TPad *padTop = new TPad("padTop", "Resolution", 0.0, 0.5, 0.86, 1.0);
    padTop->SetTopMargin(0.08);
    padTop->SetBottomMargin(0.01);
    padTop->SetLeftMargin(0.15);
    padTop->SetRightMargin(0.02);
    padTop->Draw();

    TPad *padBottom = new TPad("padBottom", "Purity", 0.0, 0.0, 0.86, 0.5);
    padBottom->SetTopMargin(0.01);
    padBottom->SetBottomMargin(0.22);
    padBottom->SetLeftMargin(0.15);
    padBottom->SetRightMargin(0.02);
    padBottom->Draw();

    TLegend *legend = new TLegend(0.9, 0.25, 1.03, 0.75);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextSize(0.035);

    // Legend sits in the open strip on the right side of cResPurityVsPt
    TLegend *legendComb = new TLegend(0.86, 0.25, 0.99, 0.75);
    legendComb->SetBorderSize(0);
    legendComb->SetFillStyle(0);
    legendComb->SetTextSize(0.032);

    for (int ifiles = 0; ifiles < totalFiles; ifiles++)
    {
        string suffix = suffixes[ifiles];
        TFile *fInput = OpenFile("../../output/doublePhi/LocalTests/PhiInvMass/PeriodWise/PhiParams" + suffix + ".root");
        TGraphErrors *hPhiMass = GetHisto<TGraphErrors>(fInput, "gMassVsPt");
        TGraphErrors *hPhiResolution = GetHisto<TGraphErrors>(fInput, "gResolutionVsPt");
        TGraphErrors *hPhiPurity = GetHisto<TGraphErrors>(fInput, "gPurity");

        SetGraphErrorStyle(hPhiMass);
        SetGraphErrorStyle(hPhiResolution);
        SetGraphErrorStyle(hPhiPurity);

        hPhiMass->SetMarkerStyle(markerStyles[ifiles]);
        hPhiMass->SetMarkerColor(colors[ifiles]);
        hPhiMass->SetLineColor(colors[ifiles]);
        hPhiMass->GetYaxis()->SetRangeUser(1.0185, 1.0203);

        hPhiResolution->SetMarkerStyle(markerStyles[ifiles]);
        hPhiResolution->SetMarkerColor(colors[ifiles]);
        hPhiResolution->SetLineColor(colors[ifiles]);
        hPhiResolution->SetMarkerSize(1.5);
        hPhiResolution->SetLineWidth(1);
        hPhiResolution->GetYaxis()->SetTitleOffset(1.3);

        hPhiPurity->GetYaxis()->SetTitleOffset(1.3);
        hPhiPurity->SetMarkerStyle(markerStyles[ifiles]);
        hPhiPurity->SetMarkerColor(colors[ifiles]);
        hPhiPurity->SetMarkerSize(1.5);
        hPhiPurity->SetLineWidth(1);
        hPhiPurity->SetLineColor(colors[ifiles]);

        // Mass
        cMassVsPt->cd();
        hPhiMass->Draw(ifiles == 0 ? "AP" : "P SAME");

        // Resolution (standalone)
        cResolutionVsPt->cd();
        hPhiResolution->Draw(ifiles == 0 ? "AP" : "P SAME");

        // Purity (standalone)
        cPurityVsPt->cd();
        hPhiPurity->Draw(ifiles == 0 ? "AP" : "P SAME");

        // Combined: Top pad (Resolution, X-axis hidden)
        padTop->cd();
        TGraphErrors *hPhiResTop = (TGraphErrors *)hPhiResolution->Clone(Form("hPhiResTop_%d", ifiles));
        hPhiResTop->GetXaxis()->SetLabelSize(0);
        hPhiResTop->GetXaxis()->SetTitleSize(0);
        hPhiResTop->GetYaxis()->SetTitleSize(0.065);
        hPhiResTop->GetYaxis()->SetLabelSize(0.06);
        hPhiResTop->GetYaxis()->SetTitleOffset(0.85);
        hPhiResTop->Draw(ifiles == 0 ? "AP" : "P SAME");

        // Combined: Bottom pad (Purity, shared X-axis shown)
        padBottom->cd();
        TGraphErrors *hPhiPurBot = (TGraphErrors *)hPhiPurity->Clone(Form("hPhiPurBot_%d", ifiles));
        hPhiPurBot->GetXaxis()->SetTitleSize(0.07);
        hPhiPurBot->GetXaxis()->SetLabelSize(0.06);
        hPhiPurBot->GetYaxis()->SetTitleSize(0.065);
        hPhiPurBot->GetYaxis()->SetLabelSize(0.06);
        hPhiPurBot->GetYaxis()->SetTitleOffset(0.85);
        hPhiPurBot->Draw(ifiles == 0 ? "AP" : "P SAME");

        // Add a blank line between 25xx and 26xx entries
        if (ifiles > 0 && suffix.substr(0, 2) != suffixes[ifiles - 1].substr(0, 2))
        {
            legend->AddEntry((TObject *)nullptr, "", "");
            legendComb->AddEntry((TObject *)nullptr, "", "");
        }

        legend->AddEntry(hPhiPurity, Form("%s", suffix.c_str()), "p");
        legendComb->AddEntry(hPhiPurBot, Form("%s", suffix.c_str()), "p");
    }

    cMassVsPt->cd();
    legend->Draw();
    cResolutionVsPt->cd();
    legend->Draw();
    cPurityVsPt->cd();
    legend->Draw();

    cResPurityVsPt->cd();
    legendComb->Draw();

    cMassVsPt->SaveAs(savepath + "/PhiMassVsPt_PeriodWise.pdf");
    cResolutionVsPt->SaveAs(savepath + "/PhiResolutionVsPt_PeriodWise.pdf");
    cPurityVsPt->SaveAs(savepath + "/PhiPurityVsPt_PeriodWise.pdf");
    cResPurityVsPt->SaveAs(savepath + "/PhiResAndPurityVsPt_PeriodWise.pdf");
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