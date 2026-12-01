#include <iostream>
#include <fstream>
#include <iomanip>
#include "../../src/style.h"

Double_t voigt(Double_t *x, Double_t *par)
{
    return (par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]));
}

Double_t polynomial2(Double_t *x, Double_t *par)
{
    double z = x[0] - 1.0019; // Shift the x-axis to center around the phi meson mass
    // double poly2 = par[0] + par[1] * x[0] + par[2] * x[0] * x[0];
    double poly2 = par[0] + par[1] * z + par[2] * z * z;
    return (poly2);
}
Double_t voigtpol2(Double_t *x, Double_t *par)
{
    double vgt = par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3], 4);
    double poly2 = polynomial2(x, &par[4]);
    return (vgt + poly2);
}

Double_t expPol3(Double_t *x, Double_t *par)
{
    return (pow(x[0], par[0])) * TMath::Exp(
                                     par[1] * x[0] +
                                     par[2] * x[0] * x[0] +
                                     par[3] * x[0] * x[0] * x[0]);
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

Double_t BWExpol(Double_t *x, Double_t *par)
{
    return breitWigner(x, par) + expPol3(x, &par[3]);
}

// double pTBins[] = {0.0, 0.5, 0.8, 1.2, 1.6, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0};
// double pTBins[] = {0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.6, 2.0, 2.5, 3.0, 4.0, 5.0, 10.0, 15.0, 20.0};
double pTBins[] = {-10.0, -5.0, -4.0, -3.0, -2.5, -2.0, -1.6, -1.2, -1.0, -0.8, -0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.6, 2.0, 2.5, 3.0, 4.0, 5.0, 10.0};
double pTBinsPositive[] = {0.4, 0.6, 0.8, 1.0, 1.2, 1.6, 2.0, 2.5, 3.0, 4.0, 5.0, 10.0, 15.0, 20.0};
void canvas_style(TCanvas *c, double &pad1Size, double &pad2Size);

void PlotMassShift(TH2 *h25ac, TH2 *h25ai, TH2 *h26, bool momentumOnX = true, TString particle = "Phi", TString whichShift = "Mass", TString xLabel = "#it{p}_{T} (GeV/#it{c})", double maxPlotRange = 15.0);

void momentumShiftMC()
{
    gStyle->SetOptStat(0);
    int nBins = sizeof(pTBins) / sizeof(pTBins[0]) - 1;
    int nBinsPositive = sizeof(pTBinsPositive) / sizeof(pTBinsPositive[0]) - 1;

    TFile *file25ac = TFile::Open("/home/sawan/Storage/check_k892/mc/PhiPhi/PhiMomentumShift/PxPyPz_withNegativeAxes/AnalysisResults_LHC25ac.root");
    TFile *file25ai = TFile::Open("/home/sawan/Storage/check_k892/mc/PhiPhi/PhiMomentumShift/PxPyPz_withNegativeAxes/AnalysisResults_LHC25ai.root");
    TFile *file26 = TFile::Open("/home/sawan/Storage/check_k892/mc/PhiPhi/PhiMomentumShift/PxPyPz_withNegativeAxes/AnalysisResults_LHC26.root");

    if (!file25ac || !file25ai || !file26 || file25ac->IsZombie() || file25ai->IsZombie() || file26->IsZombie())
    {
        std::cerr << "Error opening ROOT files!" << std::endl;
        return;
    }

    TH2D *hGenMass25ac = (TH2D *)file25ac->Get("kstarqa/hShift/h2D_MassPhiGenVsPt");
    TH2D *hGenMass25ai = (TH2D *)file25ai->Get("kstarqa/hShift/h2D_MassPhiGenVsPt");
    TH2D *hGenMass26 = (TH2D *)file26->Get("kstarqa/hShift/h2D_MassPhiGenVsPt");

    TH2D *hRecMass25ac = (TH2D *)file25ac->Get("kstarqa/hShift/h2D_MassPhiRecVsPt");
    TH2D *hRecMass25ai = (TH2D *)file25ai->Get("kstarqa/hShift/h2D_MassPhiRecVsPt");
    TH2D *hRecMass26 = (TH2D *)file26->Get("kstarqa/hShift/h2D_MassPhiRecVsPt");

    TCanvas *cGenMassPhi = new TCanvas("cGenMassPhi", "Generated Mass Distribution", 1440, 1080);
    SetCanvasStyle(cGenMassPhi, 0.16, 0.06, 0.06, 0.13);
    cGenMassPhi->Divide(4, 4);

    TCanvas *cRecMassPhi = new TCanvas("cRecMassPhi", "Reconstructed Mass Distribution", 1440, 1080);
    SetCanvasStyle(cRecMassPhi, 0.16, 0.06, 0.06, 0.13);
    cRecMassPhi->Divide(4, 4);

    TLegend *legendGenMass = new TLegend(0.5, 0.7, 0.88, 0.88);
    legendGenMass->SetBorderSize(0);
    legendGenMass->SetFillStyle(0);
    legendGenMass->SetTextFont(42);
    legendGenMass->SetTextSize(0.025);

    struct PhiFitOutput
    {
        TF1 *total;
        TF1 *signal;
        TF1 *background;
        double mass;
        double massError;
        int status;
        int covQual;
        bool isValid;
        double edm;
    };

    // Added 'isGen' flag: Generated MC mass has no background, so polynomial parameters are fixed to 0
    auto fitPhiMass = [](TH1D *h, const char *name, bool isGen = false) -> PhiFitOutput
    {
        double fitRangeLow = 1.001;
        double fitRangeHigh = 1.039;

        if (!h || h->Integral(h->FindBin(fitRangeLow), h->FindBin(fitRangeHigh)) <= 10)
        {
            std::cout << "\n"
                      << name << ": Empty or too few entries. Skipping fit!" << std::endl;
            return {nullptr, nullptr, nullptr, -1, -1, -1, -1, false, -1};
        }

        // Normalize BEFORE fitting so initial parameter guesses work uniformly across all pT bins
        double integral = h->Integral("width");
        if (integral > 0)
            h->Scale(1.0 / integral);

        TF1 *fitfunc = new TF1(Form("fitfunc_%s", name), voigtpol2, fitRangeLow, fitRangeHigh, 7);

        fitfunc->SetParameter(0, 0.8);
        fitfunc->SetParLimits(0, 0.0, 5.0);

        fitfunc->SetParameter(1, 1.01946);
        fitfunc->SetParLimits(1, 1.015, 1.024);

        // Generated mass has virtually zero detector resolution (sigma); Rec has finite resolution
        if (isGen)
        {
            fitfunc->SetParameter(2, 0.0001);
            fitfunc->SetParLimits(2, 0.0, 0.002);
        }
        else
        {
            fitfunc->SetParameter(2, 0.0012);
            fitfunc->SetParLimits(2, 0.0001, 0.006);
        }

        fitfunc->FixParameter(3, 0.004249); // PDG Phi width

        if (isGen)
        {
            // No combinatorial background in pure generated MC truth
            fitfunc->FixParameter(4, 0.0);
            fitfunc->FixParameter(5, 0.0);
            fitfunc->FixParameter(6, 0.0);
        }
        else
        {
            double sidebandVal = 0.5 * (h->GetBinContent(h->FindBin(fitRangeLow)) + h->GetBinContent(h->FindBin(fitRangeHigh)));
            fitfunc->SetParameter(4, sidebandVal);
            fitfunc->SetParameter(5, 0.0);
            fitfunc->SetParameter(6, 0.0);
        }

        TVirtualFitter::SetDefaultFitter("Minuit2");
        TVirtualFitter::SetMaxIterations(20000);
        ROOT::Math::MinimizerOptions::SetDefaultMinimizer("Minuit2", "Migrad");

        // Preliminary fit
        h->Fit(fitfunc, "Q0ERN");

        // Final fit
        TFitResultPtr result = h->Fit(fitfunc, "QERSN");

        int fitStatus = static_cast<int>(result);
        int covQual = result.Get() ? result->CovMatrixStatus() : -1;
        bool isValid = result.Get() ? result->IsValid() : false;
        double edm = result.Get() ? result->Edm() : -1;

        double mass = fitfunc->GetParameter(1);
        double massError = fitfunc->GetParError(1);

        TF1 *fitBkg = new TF1(Form("fitBkg_%s", name), polynomial2, fitRangeLow, fitRangeHigh, 3);
        TF1 *fitSig = new TF1(Form("fitSig_%s", name), voigt, fitRangeLow, fitRangeHigh, 4);

        fitBkg->SetParameters(fitfunc->GetParameter(4), fitfunc->GetParameter(5), fitfunc->GetParameter(6));
        fitSig->SetParameters(fitfunc->GetParameter(0), fitfunc->GetParameter(1), fitfunc->GetParameter(2), fitfunc->GetParameter(3));

        return {fitfunc, fitSig, fitBkg, mass, massError, fitStatus, covQual, isValid, edm};
    };

    TH1D *hMassShift25ac = new TH1D("hMassShift25ac", "", nBinsPositive, pTBinsPositive);
    TH1D *hMassShift25ai = new TH1D("hMassShift25ai", "", nBinsPositive, pTBinsPositive);
    TH1D *hMassShift26 = new TH1D("hMassShift26", "", nBinsPositive, pTBinsPositive);

    TH1D *hGenMassFit25ac = new TH1D("hGenMassFit25ac", "", nBinsPositive, pTBinsPositive);
    TH1D *hGenMassFit25ai = new TH1D("hGenMassFit25ai", "", nBinsPositive, pTBinsPositive);
    TH1D *hGenMassFit26 = new TH1D("hGenMassFit26", "", nBinsPositive, pTBinsPositive);

    TH1D *hRecMassFit25ac = new TH1D("hRecMassFit25ac", "", nBinsPositive, pTBinsPositive);
    TH1D *hRecMassFit25ai = new TH1D("hRecMassFit25ai", "", nBinsPositive, pTBinsPositive);
    TH1D *hRecMassFit26 = new TH1D("hRecMassFit26", "", nBinsPositive, pTBinsPositive);

    for (int ibin = 0; ibin < nBinsPositive; ++ibin)
    {
        cGenMassPhi->cd(ibin + 1);

        double lowpT = pTBinsPositive[ibin];
        double highpT = pTBinsPositive[ibin + 1];

        int lowpTbin = hGenMass25ac->GetYaxis()->FindBin(lowpT + 1e-6);
        int highpTbin = hGenMass25ac->GetYaxis()->FindBin(highpT - 1e-6);

        TH1D *hGenMass25acProj = hGenMass25ac->ProjectionX(Form("hGenMass25acProj_pt%.1f_%.1f", lowpT, highpT), lowpTbin, highpTbin);
        TH1D *hGenMass25aiProj = hGenMass25ai->ProjectionX(Form("hGenMass25aiProj_pt%.1f_%.1f", lowpT, highpT), lowpTbin, highpTbin);
        TH1D *hGenMass26Proj = hGenMass26->ProjectionX(Form("hGenMass26Proj_pt%.1f_%.1f", lowpT, highpT), lowpTbin, highpTbin);
        SetHistoQA(hGenMass25acProj);
        SetHistoQA(hGenMass25aiProj);
        SetHistoQA(hGenMass26Proj);

        hGenMass25acProj->GetXaxis()->SetTitle("#it{M}_{#phi} (GeV/#it{c}^{2})");
        hGenMass25acProj->GetYaxis()->SetTitle("Normalized Counts");

        hGenMass25acProj->SetLineColor(kBlue);
        hGenMass25aiProj->SetLineColor(kRed);
        hGenMass26Proj->SetLineColor(kGreen + 2);
        hGenMass25acProj->SetMarkerColor(kBlue);
        hGenMass25aiProj->SetMarkerColor(kRed);
        hGenMass26Proj->SetMarkerColor(kGreen + 2);

        // Fit generated mass distributions (isGen = true)
        PhiFitOutput fitGen25ac = fitPhiMass(hGenMass25acProj, Form("Gen25ac_%d", ibin), true);
        PhiFitOutput fitGen25ai = fitPhiMass(hGenMass25aiProj, Form("Gen25ai_%d", ibin), true);
        PhiFitOutput fitGen26 = fitPhiMass(hGenMass26Proj, Form("Gen26_%d", ibin), true);

        // Draw histograms
        hGenMass25acProj->Draw("hist");
        hGenMass25aiProj->Draw("hist same");
        hGenMass26Proj->Draw("hist same");

        // Draw total fit functions safely
        if (fitGen25ac.total)
        {
            fitGen25ac.total->SetLineColor(kBlue);
            fitGen25ac.total->Draw("same");
        }
        if (fitGen25ai.total)
        {
            fitGen25ai.total->SetLineColor(kRed);
            fitGen25ai.total->Draw("same");
        }
        if (fitGen26.total)
        {
            fitGen26.total->SetLineColor(kGreen + 2);
            fitGen26.total->Draw("same");
        }

        if (ibin == 0)
        {
            legendGenMass->AddEntry(hGenMass25acProj, Form("LHC25ac: #it{M}_{#phi} = %.3f #pm %.3f MeV/#it{c}^{2}", fitGen25ac.mass * 1000, fitGen25ac.massError * 1000), "l");
            legendGenMass->AddEntry(hGenMass25aiProj, Form("LHC25ai: #it{M}_{#phi} = %.3f #pm %.3f MeV/#it{c}^{2}", fitGen25ai.mass * 1000, fitGen25ai.massError * 1000), "l");
            legendGenMass->AddEntry(hGenMass26Proj, Form("LHC26: #it{M}_{#phi} = %.3f #pm %.3f MeV/#it{c}^{2}", fitGen26.mass * 1000, fitGen26.massError * 1000), "l");
            legendGenMass->Draw();
        }

        cRecMassPhi->cd(ibin + 1);

        TH1D *hRecMass25acProj = hRecMass25ac->ProjectionX(Form("hRecMass25acProj_pt%.1f_%.1f", lowpT, highpT), lowpTbin, highpTbin);
        TH1D *hRecMass25aiProj = hRecMass25ai->ProjectionX(Form("hRecMass25aiProj_pt%.1f_%.1f", lowpT, highpT), lowpTbin, highpTbin);
        TH1D *hRecMass26Proj = hRecMass26->ProjectionX(Form("hRecMass26Proj_pt%.1f_%.1f", lowpT, highpT), lowpTbin, highpTbin);
        SetHistoQA(hRecMass25acProj);
        SetHistoQA(hRecMass25aiProj);
        SetHistoQA(hRecMass26Proj);

        hRecMass25acProj->GetXaxis()->SetTitle("#it{M}_{#phi} (GeV/#it{c}^{2})");
        hRecMass25acProj->GetYaxis()->SetTitle("Normalized Counts");

        hRecMass25acProj->SetLineColor(kBlue);
        hRecMass25aiProj->SetLineColor(kRed);
        hRecMass26Proj->SetLineColor(kGreen + 2);
        hRecMass25acProj->SetMarkerColor(kBlue);
        hRecMass25aiProj->SetMarkerColor(kRed);
        hRecMass26Proj->SetMarkerColor(kGreen + 2);

        // Fit reconstructed mass distributions (isGen = false)
        PhiFitOutput fitRec25ac = fitPhiMass(hRecMass25acProj, Form("Rec25ac_%d", ibin), false);
        PhiFitOutput fitRec25ai = fitPhiMass(hRecMass25aiProj, Form("Rec25ai_%d", ibin), false);
        PhiFitOutput fitRec26 = fitPhiMass(hRecMass26Proj, Form("Rec26_%d", ibin), false);

        auto validFit = [](const PhiFitOutput &fit)
        {
            return fit.isValid && fit.mass > 0 && fit.massError > 0;
        };

        auto fillMassShift = [&](int bin, const PhiFitOutput &gen, const PhiFitOutput &rec, TH1D *hGen, TH1D *hRec, TH1D *hShift, const char *label)
        {
            if (!validFit(gen) || !validFit(rec))
            {
                std::cout << "Skipping mass shift for " << label << ", pT bin " << bin << " due to unsuccessful fit." << std::endl;
                return;
            }

            double genMass = gen.mass * 1000.0;
            double recMass = rec.mass * 1000.0;

            double genError = gen.massError * 1000.0;
            double recError = rec.massError * 1000.0;

            double massShift = genMass - recMass;
            double massShiftError = TMath::Sqrt(genError * genError + recError * recError);

            hGen->SetBinContent(bin + 1, genMass);
            hGen->SetBinError(bin + 1, genError);

            hRec->SetBinContent(bin + 1, recMass);
            hRec->SetBinError(bin + 1, recError);

            hShift->SetBinContent(bin + 1, massShift);
            hShift->SetBinError(bin + 1, massShiftError);

            std::cout << std::setprecision(6);
            std::cout << "\n========== Phi Mass Shift: " << label << " ==========" << std::endl;
            std::cout << "pT bin       : " << pTBinsPositive[bin] << " - " << pTBinsPositive[bin + 1] << " GeV/c" << std::endl;
            std::cout << "Generated    : " << genMass << " +/- " << genError << " MeV/c^2" << std::endl;
            std::cout << "Reconstructed: " << recMass << " +/- " << recError << " MeV/c^2" << std::endl;
            std::cout << "Gen - Rec    : " << massShift << " +/- " << massShiftError << " MeV/c^2" << std::endl;
            std::cout << "=================================================" << std::endl;
        };

        fillMassShift(ibin, fitGen25ac, fitRec25ac, hGenMassFit25ac, hRecMassFit25ac, hMassShift25ac, "LHC25ac");
        fillMassShift(ibin, fitGen25ai, fitRec25ai, hGenMassFit25ai, hRecMassFit25ai, hMassShift25ai, "LHC25ai");
        fillMassShift(ibin, fitGen26, fitRec26, hGenMassFit26, hRecMassFit26, hMassShift26, "LHC26");

        // Draw histograms
        hRecMass25acProj->Draw("hist");
        hRecMass25aiProj->Draw("hist same");
        hRecMass26Proj->Draw("hist same");

        // Draw fit functions safely
        if (fitRec25ac.total)
        {
            fitRec25ac.total->SetLineColor(kBlue);
            fitRec25ac.total->Draw("same");
        }
        if (fitRec25ai.total)
        {
            fitRec25ai.total->SetLineColor(kRed);
            fitRec25ai.total->Draw("same");
        }
        if (fitRec26.total)
        {
            fitRec26.total->SetLineColor(kGreen + 2);
            fitRec26.total->Draw("same");
        }

        if (ibin == 0)
        {
            legendGenMass->Draw();
        }
    }

    cGenMassPhi->SaveAs("GeneratedMassPhi.png");
    cRecMassPhi->SaveAs("ReconstructedMassPhi.png");

    // =========================================================================
    // Phi mass shift (Generated - Reconstructed) using fitted peak positions
    // =========================================================================

    TCanvas *cMassShiftPhi = new TCanvas("cMassShiftPhi", "Phi Mass Shift", 800, 720);
    SetCanvasStyle(cMassShiftPhi, 0.16, 0.06, 0.06, 0.13);

    SetHistoQA(hMassShift25ac);
    SetHistoQA(hMassShift25ai);
    SetHistoQA(hMassShift26);

    hMassShift25ac->SetLineColor(kBlue);
    hMassShift25ai->SetLineColor(kRed);
    hMassShift26->SetLineColor(kGreen + 2);

    hMassShift25ac->SetMarkerColor(kBlue);
    hMassShift25ai->SetMarkerColor(kRed);
    hMassShift26->SetMarkerColor(kGreen + 2);

    hMassShift25ac->SetMarkerStyle(20);
    hMassShift25ai->SetMarkerStyle(21);
    hMassShift26->SetMarkerStyle(22);

    hMassShift25ac->SetMarkerSize(1.2);
    hMassShift25ai->SetMarkerSize(1.2);
    hMassShift26->SetMarkerSize(1.2);

    hMassShift25ac->SetLineWidth(2);
    hMassShift25ai->SetLineWidth(2);
    hMassShift26->SetLineWidth(2);

    hMassShift25ac->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
    hMassShift25ac->GetYaxis()->SetTitle("#Delta M_{#phi} (MeV/#it{c}^{2})");

    hMassShift25ac->GetXaxis()->SetRangeUser(0, 20);

    // Dynamically determine Y-axis range using all three histograms
    double minY = 1e9;
    double maxY = -1e9;
    bool hasData = false;

    for (int i = 1; i <= nBinsPositive; i++)
    {
        for (TH1D *h : {hMassShift25ac, hMassShift25ai, hMassShift26})
        {
            if (h->GetBinError(i) > 0) // Check bin error > 0 so genuine 0 shifts are included
            {
                minY = std::min(minY, h->GetBinContent(i) - h->GetBinError(i));
                maxY = std::max(maxY, h->GetBinContent(i) + h->GetBinError(i));
                hasData = true;
            }
        }
    }

    if (hasData)
    {
        double yMargin = 0.25 * (maxY - minY);
        if (yMargin <= 0)
            yMargin = 0.5;
        hMassShift25ac->SetMinimum(minY - yMargin);
        hMassShift25ac->SetMaximum(maxY + yMargin);
    }
    else
    {
        hMassShift25ac->SetMinimum(-1.0);
        hMassShift25ac->SetMaximum(1.0);
    }

    hMassShift25ac->Draw("pe");
    hMassShift25ai->Draw("pe same");
    hMassShift26->Draw("pe same");

    // Zero reference line
    TLine *lineZero = new TLine(0, 0, 20, 0);
    lineZero->SetLineColor(kBlack);
    lineZero->SetLineStyle(2);
    lineZero->SetLineWidth(2);
    lineZero->Draw("same");

    // Legend
    TLegend *legendMassShift = new TLegend(0.55, 0.72, 0.88, 0.88);
    legendMassShift->SetBorderSize(0);
    legendMassShift->SetFillStyle(0);
    legendMassShift->SetTextFont(42);
    legendMassShift->SetTextSize(0.03);

    legendMassShift->SetHeader("M_{#phi}^{Gen,fit} - M_{#phi}^{Rec,fit}");

    legendMassShift->AddEntry(hMassShift25ac, "LHC25ac", "lep");
    legendMassShift->AddEntry(hMassShift25ai, "LHC25ai", "lep");
    legendMassShift->AddEntry(hMassShift26, "LHC26", "lep");

    legendMassShift->Draw();

    cMassShiftPhi->SaveAs("MassShiftPhiVsPt_Fitted.png");

    // =========================================================================
    // Helper lambda to plot Fitted Generated and Reconstructed Mass vs pT
    // =========================================================================
    auto plotFittedMass = [&](const char *canvasName, const char *canvasTitle,
                              const char *yTitle, const char *legendHeader,
                              const char *outFileName,
                              TH1D *h25ac, TH1D *h25ai, TH1D *h26)
    {
        TCanvas *c = new TCanvas(canvasName, canvasTitle, 800, 720);
        SetCanvasStyle(c, 0.20, 0.03, 0.06, 0.13);

        TH1D *histos[3] = {h25ac, h25ai, h26};
        int colors[3] = {kBlue, kRed, kGreen + 2};
        int markers[3] = {20, 21, 22};

        for (int j = 0; j < 3; ++j)
        {
            SetHistoQA(histos[j]);
            histos[j]->SetLineColor(colors[j]);
            histos[j]->SetMarkerColor(colors[j]);
            histos[j]->SetMarkerStyle(markers[j]);
            histos[j]->SetMarkerSize(1.2);
            histos[j]->SetLineWidth(2);
            histos[j]->GetYaxis()->SetTitleOffset(2.1);
        }

        h25ac->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
        h25ac->GetYaxis()->SetTitle(yTitle);
        h25ac->GetXaxis()->SetRangeUser(0, 20);

        // Dynamically calculate Y-axis range including the PDG mass value
        double pdgMass = 1019.461; // MeV/c^2
        double minY = pdgMass;
        double maxY = pdgMass;

        for (int i = 1; i <= nBinsPositive; ++i)
        {
            for (int j = 0; j < 3; ++j)
            {
                if (histos[j]->GetBinError(i) > 0)
                {
                    minY = std::min(minY, histos[j]->GetBinContent(i) - histos[j]->GetBinError(i));
                    maxY = std::max(maxY, histos[j]->GetBinContent(i) + histos[j]->GetBinError(i));
                }
            }
        }

        double yMargin = std::max(0.35 * (maxY - minY), 0.15);
        h25ac->SetMinimum(minY - yMargin);
        h25ac->SetMaximum(maxY + yMargin);

        h25ac->Draw("pe");
        h25ai->Draw("pe same");
        h26->Draw("pe same");

        // PDG reference line
        TLine *linePDG = new TLine(0, pdgMass, 20, pdgMass);
        linePDG->SetLineColor(kBlack);
        linePDG->SetLineStyle(2);
        linePDG->SetLineWidth(2);
        linePDG->Draw("same");

        // Legend
        TLegend *leg = new TLegend(0.52, 0.70, 0.88, 0.88);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextFont(42);
        leg->SetTextSize(0.03);
        leg->SetHeader(legendHeader);

        leg->AddEntry(h25ac, "LHC25ac", "lep");
        leg->AddEntry(h25ai, "LHC25ai", "lep");
        leg->AddEntry(h26, "LHC26", "lep");
        leg->AddEntry(linePDG, "PDG #it{M}_{#phi} (1019.46 MeV/#it{c}^{2})", "l");
        leg->Draw();

        c->SaveAs(outFileName);
    };

    // Plot 1: Fitted Generated Phi Mass vs pT
    plotFittedMass("cGenMassFitPhi", "Fitted Generated Phi Mass",
                   "#it{M}_{#phi}^{Gen,fit} (MeV/#it{c}^{2})",
                   "Generated #phi Mass (Fit)",
                   "GenMassPhiVsPt_Fitted.png",
                   hGenMassFit25ac, hGenMassFit25ai, hGenMassFit26);

    // Plot 2: Fitted Reconstructed Phi Mass vs pT
    plotFittedMass("cRecMassFitPhi", "Fitted Reconstructed Phi Mass",
                   "#it{M}_{#phi}^{Rec,fit} (MeV/#it{c}^{2})",
                   "Reconstructed #phi Mass (Fit)",
                   "RecMassPhiVsPt_Fitted.png",
                   hRecMassFit25ac, hRecMassFit25ai, hRecMassFit26);

    // Phi mass shift: pT on X-axis
    PlotMassShift(
        (TH2 *)file25ac->Get("kstarqa/hShift/h2D_pt_massShiftPhi"),
        (TH2 *)file25ai->Get("kstarqa/hShift/h2D_pt_massShiftPhi"),
        (TH2 *)file26->Get("kstarqa/hShift/h2D_pt_massShiftPhi"),
        true, "Phi", "Mass", "#it{p}_{T} (GeV/#it{c})", 15.0);

    // Phi pT shift
    PlotMassShift(
        (TH2 *)file25ac->Get("kstarqa/hShift/h2D_dpt_vs_pt_Phi"),
        (TH2 *)file25ai->Get("kstarqa/hShift/h2D_dpt_vs_pt_Phi"),
        (TH2 *)file26->Get("kstarqa/hShift/h2D_dpt_vs_pt_Phi"),
        false, "Phi", "p_{T}", "#it{p}_{T} (GeV/#it{c})", 10.0);

    // Phi px shift
    PlotMassShift(
        (TH2 *)file25ac->Get("kstarqa/hShift/h2D_dpx_vs_px_Phi"),
        (TH2 *)file25ai->Get("kstarqa/hShift/h2D_dpx_vs_px_Phi"),
        (TH2 *)file26->Get("kstarqa/hShift/h2D_dpx_vs_px_Phi"),
        false, "Phi", "p_{x}", "p_{x} (GeV/#it{c})", 10.0);

    // Phi py shift
    PlotMassShift(
        (TH2 *)file25ac->Get("kstarqa/hShift/h2D_dpy_vs_py_Phi"),
        (TH2 *)file25ai->Get("kstarqa/hShift/h2D_dpy_vs_py_Phi"),
        (TH2 *)file26->Get("kstarqa/hShift/h2D_dpy_vs_py_Phi"),
        false, "Phi", "p_{y}", "p_{y} (GeV/#it{c})", 10.0);

    // Phi pz shift
    PlotMassShift(
        (TH2 *)file25ac->Get("kstarqa/hShift/h2D_dpz_vs_pz_Phi"),
        (TH2 *)file25ai->Get("kstarqa/hShift/h2D_dpz_vs_pz_Phi"),
        (TH2 *)file26->Get("kstarqa/hShift/h2D_dpz_vs_pz_Phi"),
        false, "Phi", "p_{z}", "p_{z} (GeV/#it{c})", 10.0);

    // Kaon pT shift (All kaons)
    PlotMassShift(
        (TH2 *)file25ac->Get("kstarqa/hShift/h2D_dpt_vs_pt_AllKaons"),
        (TH2 *)file25ai->Get("kstarqa/hShift/h2D_dpt_vs_pt_AllKaons"),
        (TH2 *)file26->Get("kstarqa/hShift/h2D_dpt_vs_pt_AllKaons"),
        false, "Kaon", "p_{T}", "#it{p}_{T} (GeV/#it{c})", 10.0);

    // Kaon px shift (All kaons)
    PlotMassShift(
        (TH2 *)file25ac->Get("kstarqa/hShift/h2D_dpx_vs_px_AllKaons"),
        (TH2 *)file25ai->Get("kstarqa/hShift/h2D_dpx_vs_px_AllKaons"),
        (TH2 *)file26->Get("kstarqa/hShift/h2D_dpx_vs_px_AllKaons"),
        false, "Kaon", "p_{x}", "p_{x} (GeV/#it{c})", 10.0);

    // Kaon py shift (All kaons)
    PlotMassShift(
        (TH2 *)file25ac->Get("kstarqa/hShift/h2D_dpy_vs_py_AllKaons"),
        (TH2 *)file25ai->Get("kstarqa/hShift/h2D_dpy_vs_py_AllKaons"),
        (TH2 *)file26->Get("kstarqa/hShift/h2D_dpy_vs_py_AllKaons"),
        false, "Kaon", "p_{y}", "p_{y} (GeV/#it{c})", 10.0);

    // Kaon pz shift (All kaons)
    PlotMassShift(
        (TH2 *)file25ac->Get("kstarqa/hShift/h2D_dpz_vs_pz_AllKaons"),
        (TH2 *)file25ai->Get("kstarqa/hShift/h2D_dpz_vs_pz_AllKaons"),
        (TH2 *)file26->Get("kstarqa/hShift/h2D_dpz_vs_pz_AllKaons"),
        false, "Kaon", "p_{z}", "p_{z} (GeV/#it{c})", 10.0);

    // kaon pT shift (Kaons from Phi)
    PlotMassShift(
        (TH2 *)file25ac->Get("kstarqa/hShift/h2D_dpt_vs_pt_KaonFromPhi"),
        (TH2 *)file25ai->Get("kstarqa/hShift/h2D_dpt_vs_pt_KaonFromPhi"),
        (TH2 *)file26->Get("kstarqa/hShift/h2D_dpt_vs_pt_KaonFromPhi"),
        false, "Kaon (#phi daughters)", "#it{p}_{T} (GeV/#it{c})", 10.0);

    // kaon px shift (Kaons from Phi)
    PlotMassShift(
        (TH2 *)file25ac->Get("kstarqa/hShift/h2D_dpx_vs_px_KaonFromPhi"),
        (TH2 *)file25ai->Get("kstarqa/hShift/h2D_dpx_vs_px_KaonFromPhi"),
        (TH2 *)file26->Get("kstarqa/hShift/h2D_dpx_vs_px_KaonFromPhi"),
        false, "Kaon (#phi daughters)", "p_{x}", "p_{x} (GeV/#it{c})", 10.0);

    // kaon py shift (Kaons from Phi)
    PlotMassShift(
        (TH2 *)file25ac->Get("kstarqa/hShift/h2D_dpy_vs_py_KaonFromPhi"),
        (TH2 *)file25ai->Get("kstarqa/hShift/h2D_dpy_vs_py_KaonFromPhi"),
        (TH2 *)file26->Get("kstarqa/hShift/h2D_dpy_vs_py_KaonFromPhi"),
        false, "Kaon (#phi daughters)", "p_{y}", "p_{y} (GeV/#it{c})", 10.0);

    // kaon pz shift (Kaons from Phi)
    PlotMassShift(
        (TH2 *)file25ac->Get("kstarqa/hShift/h2D_dpz_vs_pz_KaonFromPhi"),
        (TH2 *)file25ai->Get("kstarqa/hShift/h2D_dpz_vs_pz_KaonFromPhi"),
        (TH2 *)file26->Get("kstarqa/hShift/h2D_dpz_vs_pz_KaonFromPhi"),
        false, "Kaon (#phi daughters)", "p_{z}", "p_{z} (GeV/#it{c})", 10.0);
}

void PlotMassShift(TH2 *h25ac, TH2 *h25ai, TH2 *h26, bool momentumOnX = true, TString particle = "Phi", TString whichShift = "Mass", TString xLabel = "#it{p}_{T} (GeV/#it{c})", double maxPlotRange = 15.0)
{
    if (!h25ac || !h25ai || !h26 || h25ac == nullptr || h25ai == nullptr || h26 == nullptr)
    {
        std::cerr << "Error: One or more histograms are null!" << std::endl;
        return;
    }

    int totalBins = sizeof(pTBins) / sizeof(pTBins[0]) - 1;

    TH2 *h2D[3] = {h25ac, h25ai, h26};
    TString labels[3] = {"LHC25ac", "LHC25ai", "LHC26"};
    int colors[3] = {kBlue, kRed, kGreen + 2};
    int markers[3] = {20, 21, 22};

    TH1D *hMean[3];

    TCanvas *cMassShift = new TCanvas(Form("cMassShift_%s_%s", particle.Data(), whichShift.Data()), Form("%s %s Shift", particle.Data(), whichShift.Data()), 1280, 720);
    cMassShift->Divide(4, 4);

    for (int j = 0; j < 3; j++)
    {
        hMean[j] = new TH1D(Form("hMeanMassShift_%s_%s", particle.Data(), labels[j].Data()), "", totalBins, pTBins);
        hMean[j]->SetDirectory(nullptr);
        SetHistoQA(hMean[j]);
        hMean[j]->SetLineColor(colors[j]);
        hMean[j]->SetMarkerColor(colors[j]);
        hMean[j]->SetMarkerStyle(markers[j]);
        hMean[j]->SetMarkerSize(1.3);
    }

    for (int i = 0; i < totalBins; i++)
    {
        double lowPt = pTBins[i];
        double highPt = pTBins[i + 1];

        TH1D *hShift[3] = {nullptr, nullptr, nullptr};

        for (int j = 0; j < 3; j++)
        {
            TAxis *pTAxis = momentumOnX ? h2D[j]->GetXaxis() : h2D[j]->GetYaxis();

            int lowBin = pTAxis->FindFixBin(lowPt + 1e-6);
            int highBin = pTAxis->FindFixBin(highPt - 1e-6);

            lowBin = std::max(1, lowBin);
            highBin = std::min(pTAxis->GetNbins(), highBin);

            if (lowBin > highBin)
                continue;

            TString histName = Form("hShift_%s_%s_bin%d", particle.Data(), labels[j].Data(), i);

            if (momentumOnX)
                hShift[j] = h2D[j]->ProjectionY(histName, lowBin, highBin, "e");
            else
                hShift[j] = h2D[j]->ProjectionX(histName, lowBin, highBin, "e");

            hShift[j]->SetDirectory(nullptr);

            // Calculate mean and statistical error before normalization
            double mean = hShift[j]->GetMean() * 1000;           // Convert to MeV/c or MeV/c^2
            double meanError = hShift[j]->GetMeanError() * 1000; // Convert to MeV/c or MeV/c^2

            hMean[j]->SetBinContent(i + 1, mean);
            hMean[j]->SetBinError(i + 1, meanError);

            double integral = hShift[j]->Integral();
            if (integral > 0)
                hShift[j]->Scale(1.0 / integral);

            SetHistoQA(hShift[j]);
            hShift[j]->SetLineColor(colors[j]);
            hShift[j]->SetMarkerColor(colors[j]);
            hShift[j]->SetLineWidth(2);
        }

        cMassShift->cd(i + 1);
        gPad->SetTicks(1, 1);

        double maxY = 0;
        for (int j = 0; j < 3; j++)
        {
            if (hShift[j])
                maxY = std::max(maxY, hShift[j]->GetMaximum());
        }

        bool firstDraw = true;

        for (int j = 0; j < 3; j++)
        {
            if (!hShift[j])
                continue;

            hShift[j]->SetTitle(Form("%.1f < #it{p}_{T} < %.1f GeV/#it{c}", lowPt, highPt));
            hShift[j]->GetXaxis()->SetTitle(xLabel);
            hShift[j]->GetYaxis()->SetTitle("Normalized counts");
            hShift[j]->GetXaxis()->SetRangeUser(-0.02, 0.02);
            hShift[j]->SetMaximum(maxY * 1.5);
            hShift[j]->SetMinimum(hShift[j]->GetMinimum() * 0.8);

            if (firstDraw)
            {
                hShift[j]->Draw("hist");
                firstDraw = false;
            }
            else
                hShift[j]->Draw("hist same");
        }
    }

    // =========================================================================
    // Write momentum shift data as horizontal comma-separated lists
    // =========================================================================
    if (whichShift != "Mass")
    {
        TString cleanParticle = particle;
        cleanParticle.ReplaceAll("Kaon (#phi daughters)", "KaonFromPhi");
        cleanParticle.ReplaceAll(" ", "_");

        TString cleanVar = whichShift;
        cleanVar.ReplaceAll("{", "");
        cleanVar.ReplaceAll("}", ""); // Converts p_{x} -> px, p_{T} -> pT

        gSystem->Exec("mkdir -p TextOutputs");

        TString outFileName = Form("TextOutputs/%s_%s_vs_d%s.txt", cleanParticle.Data(), cleanVar.Data(), cleanVar.Data());
        std::ofstream outFile(outFileName.Data());

        if (outFile.is_open())
        {
            outFile << "# " << cleanParticle << " : " << cleanVar << " (GeV/c) vs d" << cleanVar << " (MeV/c)\n";

            auto writeArray = [&](const char *name, auto getter, int precision)
            {
                outFile << name << " = {" << std::fixed << std::setprecision(precision);
                for (int i = 0; i < totalBins; i++)
                {
                    outFile << getter(i) << (i < totalBins - 1 ? ", " : "");
                }
                outFile << "};\n";
            };

            writeArray("BinLow", [&](int i)
                       { return pTBins[i]; }, 2);
            writeArray("BinHigh", [&](int i)
                       { return pTBins[i + 1]; }, 2);
            // writeArray("BinCenter", [&](int i)
            //            { return 0.5 * (pTBins[i] + pTBins[i + 1]); }, 3);

            writeArray("Mean_25ac", [&](int i)
                       { return hMean[0]->GetBinContent(i + 1); }, 6);
            // writeArray("Err_25ac", [&](int i)
            //            { return hMean[0]->GetBinError(i + 1); }, 6);

            writeArray("Mean_25ai", [&](int i)
                       { return hMean[1]->GetBinContent(i + 1); }, 6);
            // writeArray("Err_25ai", [&](int i)
            //            { return hMean[1]->GetBinError(i + 1); }, 6);

            writeArray("Mean_26", [&](int i)
                       { return hMean[2]->GetBinContent(i + 1); }, 6);
            // writeArray("Err_26", [&](int i)
            //            { return hMean[2]->GetBinError(i + 1); }, 6);

            outFile.close();
            std::cout << "Saved text output: " << outFileName << std::endl;
        }
        else
        {
            std::cerr << "Error: Could not open " << outFileName << " for writing!" << std::endl;
        }
    }

    // =========================================================================
    // Plot and save PNG canvases
    // =========================================================================
    TCanvas *cMean = new TCanvas(Form("cMeanMassShift_%s_%s", particle.Data(), whichShift.Data()), Form("Mean %s %s Shift", particle.Data(), whichShift.Data()), 720, 720);
    SetCanvasStyle(cMean, 0.16, 0.06, 0.06, 0.13);

    hMean[2]->GetXaxis()->SetTitle(xLabel);
    hMean[2]->GetYaxis()->SetTitle(Form("Mean %s shift (MeV/#it{c}^{2})", whichShift.Data()));
    if (xLabel == "#it{p}_{T} (GeV/#it{c})")
        hMean[2]->GetXaxis()->SetRangeUser(0, maxPlotRange);
    else
        hMean[2]->GetXaxis()->SetRangeUser(-maxPlotRange, maxPlotRange);

    double maxMeanY = 0;
    for (int j = 0; j < 3; j++)
        maxMeanY = std::max(maxMeanY, hMean[j]->GetMaximum());

    hMean[2]->SetMaximum(hMean[2]->GetMaximum() * 1.9);
    hMean[2]->Draw("pe");
    hMean[0]->Draw("pe same");
    hMean[1]->Draw("pe same");

    TLegend *legend = new TLegend(0.55, 0.7, 0.92, 0.88);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.022);
    legend->SetHeader(Form("%s %s shift (Gen - Rec)", particle.Data(), whichShift.Data()));

    for (int j = 0; j < 3; j++)
        legend->AddEntry(hMean[j], labels[j], "lep");

    legend->Draw();

    cMassShift->Update();
    cMean->Update();

    gSystem->Exec("mkdir -p GaussianDistributions MeanShifts");
    cMassShift->SaveAs(Form("GaussianDistributions/MomentumShift_%s_%s.png", particle.Data(), whichShift.Data()));
    cMean->SaveAs(Form("MeanShifts/MeanMomentumShift_%s_%s.png", particle.Data(), whichShift.Data()));
}

void canvas_style(TCanvas *c, double &pad1Size, double &pad2Size)
{
    SetCanvasStyle(c, 0.15, 0.005, 0.05, 0.15);
    c->Divide(1, 2, 0, 0);
    TPad *pad1 = (TPad *)c->GetPad(1);
    TPad *pad2 = (TPad *)c->GetPad(2);
    pad2Size = 0.3; // Size of the first pad
    pad1Size = 1 - pad2Size;

    pad1->SetPad(0, 0.3, 1, 1); // x1, y1, x2, y2 (top pad)
    pad2->SetPad(0, 0, 1, 0.3);
    pad1->SetRightMargin(0.06);
    pad2->SetRightMargin(0.06);
    pad2->SetBottomMargin(0.33);
    pad1->SetLeftMargin(0.16);
    pad2->SetLeftMargin(0.16);
    pad1->SetTopMargin(0.02);
    pad1->SetBottomMargin(0.001);
    pad2->SetTopMargin(0.001);
    pad1->SetTickx(1);
    pad1->SetTicky(1);
    pad2->SetTickx(1);
    pad2->SetTicky(1);
}
