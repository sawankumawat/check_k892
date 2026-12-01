#include <iostream>
#include "../src/style.h"

TFile *OpenFile(const string &path);
template <typename T>
T *GetHisto(TFile *f, const std::string &name);
void canvas_style(TCanvas *c, double &pad1Size, double &pad2Size);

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

void phiFitParameters2()
{
    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);
    TString dataset = "25ai";
    bool savePlots = false;

    TFile *fInput = OpenFile(Form("/home/sawan/alice/practice/AnalysisResults%s_opti10_allKa.root", dataset.Data()));
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/AnalysisResults.root");

    // //=========================================
    // //=======Phi Inv mass fit (1D)=============
    // //=========================================

    ////Phi mass vs pT plots
    TH2F *hPhiMassVsPt2D_shifted = GetHisto<TH2F>(fInput, "doublephimeson/hPhiMassVsPtShifted");
    TH2F *hPhiMassVsPt2D = GetHisto<TH2F>(fInput, "doublephimeson/hPhiMassVsPt");

    TCanvas *cPhiVsPt_Shifted = new TCanvas("cPhiVsPt_Shifted", "Phi Mass vs Pt (shifted)", 1280, 720);
    cPhiVsPt_Shifted->Divide(4, 4);
    double pTBins[15] = {0.5, 0.8, 1.2, 1.6, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0};
    TLatex *latex = new TLatex();
    latex->SetNDC();
    latex->SetTextFont(22);
    latex->SetTextSize(0.06);

    TGraphErrors *gPurityShifted = new TGraphErrors();
    TGraphErrors *gMassVsPt_Shifted = new TGraphErrors();

    for (int ibin = 0; ibin < 14; ibin++)
    {
        int lowpTBin = hPhiMassVsPt2D_shifted->GetYaxis()->FindBin(pTBins[ibin] + 0.0001);
        int highpTBin = hPhiMassVsPt2D_shifted->GetYaxis()->FindBin(pTBins[ibin + 1] - 0.0001);
        TH1D *hPhi1 = hPhiMassVsPt2D_shifted->ProjectionX(Form("hPhi1_pT_%.1f_%.1f", pTBins[ibin], pTBins[ibin + 1]), lowpTBin, highpTBin, "E");

        cPhiVsPt_Shifted->cd(ibin + 1);

        SetHistoQA(hPhi1);
        hPhi1->SetMarkerSize(0.8);
        hPhi1->GetYaxis()->SetTitle(Form("Counts / %.1f MeV/#it{c}^{2}", hPhi1->GetXaxis()->GetBinWidth(1) * 1000));
        hPhi1->Draw("pe");

        float fitRangeLow = 1.001;
        float fitRangeHigh = 1.039;

        //******Fitting for Phi*********************
        TF1 *fitfunc = new TF1(Form("fitfunc_%d", ibin), voigtpol2, fitRangeLow, fitRangeHigh, 7);
        TF1 *fitfuncBkg = new TF1(Form("fitfuncBkg_%d", ibin), polynomial2, fitRangeLow, fitRangeHigh, 3); // only residualbkg
        TF1 *fitFcnSig = new TF1(Form("fitFcnSig_%d", ibin), voigt, fitRangeLow, fitRangeHigh, 4);         // only signal

        if (ibin == 0 || ibin == 13)
        {
            hPhi1->Rebin(2);
        }

        // For voigtian distribution
        fitfunc->SetParameter(0, 5000);          // yield
        fitfunc->SetParLimits(0, 0, 1e6);        // yield
        fitfunc->SetParameter(1, 1.0198);        // mass peak
        fitfunc->SetParLimits(1, 1.0175, 1.022); // mass peak
        fitfunc->SetParameter(2, 0.0012);        //  Gaussian width (Detector resolution)
        fitfunc->SetParLimits(2, 0.0008, 0.006); // Gaussian width.
        // fitfunc->SetParameter(3, 0.0042);   //lorentzian width (Resonance width)
        fitfunc->FixParameter(3, 0.0042); // lorentzian width

        fitfunc->SetParameter(4, 4e4);    // Pol2 p0
        fitfunc->SetParameter(5, 4.1e5);  // Pol2 p1
        fitfunc->SetParameter(6, -5.0e6); // Pol2 p2

        // if (ibin != 0 && ibin != 13)
        // {
        //     fitfunc->SetParLimits(4, 1e2, 3e6);   // Pol2 p0
        //     fitfunc->SetParLimits(5, 1e2, 3e7);   // Pol2 p1
        //     fitfunc->SetParLimits(6, -1e9, -1e2); // Pol2 p2
        // }

        TVirtualFitter::SetDefaultFitter("Minuit2");
        TVirtualFitter::SetMaxIterations(20000);
        ROOT::Math::MinimizerOptions::SetDefaultMinimizer("Minuit2", "Migrad");

        // // Perform the 2D fit and store result
        hPhi1->Fit(fitfunc, "Q0ERN");
        TFitResultPtr r = hPhi1->Fit(fitfunc, "ERSN");
        int fitStatus = static_cast<int>(r);
        int covQual = r.Get() ? r->CovMatrixStatus() : -1;

        fitfuncBkg->SetParameters(fitfunc->GetParameter(4), fitfunc->GetParameter(5), fitfunc->GetParameter(6));
        fitFcnSig->SetParameters(fitfunc->GetParameter(0), fitfunc->GetParameter(1), fitfunc->GetParameter(2), fitfunc->GetParameter(3));
        fitfuncBkg->SetLineColor(kBlue);
        fitFcnSig->SetLineColor(kGreen + 2);
        fitfuncBkg->SetLineStyle(2);
        fitFcnSig->SetLineStyle(2);
        // fitFcnSig->SetNpx(10000);
        fitfunc->Draw("same");
        fitfuncBkg->Draw("same");
        fitFcnSig->Draw("same");
        latex->DrawLatex(0.25, 0.92, Form("%.1f < #it{p}_{T} < %.1f GeV/c", pTBins[ibin], pTBins[ibin + 1]));
        // latex->DrawLatex(0.12, 0.82, Form("#Chi^{2}/NDF = %d", static_cast<int>(r->Chi2() / r->Ndf())));
        latex->DrawLatex(0.12, 0.82, Form("#Gamma = %.4f", fitFcnSig->GetParameter(2)));
        latex->DrawLatex(0.12, 0.74, Form("M_{#Phi} = %.4f", fitFcnSig->GetParameter(1)));
        latex->DrawLatex(0.12, 0.66, Form("Fit Status = %d", fitStatus));

        double intLow = fitFcnSig->GetParameter(1) - 1 * 0.005;
        double intHigh = fitFcnSig->GetParameter(1) + 1 * 0.005;

        double sigBkg = hPhi1->Integral(hPhi1->GetXaxis()->FindBin(intLow), hPhi1->GetXaxis()->FindBin(intHigh));
        double signal = fitFcnSig->Integral(intLow, intHigh) / hPhi1->GetBinWidth(1);
        double bkgOnly = fitfuncBkg->Integral(intLow, intHigh) / hPhi1->GetBinWidth(1);

        double signalOnly = sigBkg - bkgOnly;
        double purity = signalOnly / sigBkg;
        double purity2 = signal / (signal + bkgOnly);

        gPurityShifted->SetPoint(ibin, (pTBins[ibin] + pTBins[ibin + 1]) / 2.0, purity);
        gPurityShifted->SetPointError(ibin, (pTBins[ibin + 1] - pTBins[ibin]) / 2.0, 0);

        gMassVsPt_Shifted->SetPoint(ibin, (pTBins[ibin] + pTBins[ibin + 1]) / 2.0, fitFcnSig->GetParameter(1));
        gMassVsPt_Shifted->SetPointError(ibin, (pTBins[ibin + 1] - pTBins[ibin]) / 2.0, fitFcnSig->GetParError(1));
    }

    TCanvas *cPhiVsPt = new TCanvas("cPhiVsPt", "Phi Mass vs Pt (No shift)", 1280, 720);
    cPhiVsPt->Divide(4, 4);

    TGraphErrors *gMassVsPt = new TGraphErrors();
    TGraphErrors *gPurity = new TGraphErrors();
    for (int ibin = 0; ibin < 14; ibin++)
    {
        int lowpTBin = hPhiMassVsPt2D->GetYaxis()->FindBin(pTBins[ibin] + 0.0001);
        int highpTBin = hPhiMassVsPt2D->GetYaxis()->FindBin(pTBins[ibin + 1] - 0.0001);
        TH1D *hPhi2 = hPhiMassVsPt2D->ProjectionX(Form("hPhi2_pT_%.1f_%.1f", pTBins[ibin], pTBins[ibin + 1]), lowpTBin, highpTBin, "E");
        // TH1D *hPhi1 = hPhiMassVsPt2D_shifted->ProjectionX(Form("hPhi1_pT_%.1f_%.1f", pTBins[ibin], pTBins[ibin + 1]), lowpTBin, highpTBin, "E");

        cPhiVsPt->cd(ibin + 1);

        SetHistoQA(hPhi2);
        hPhi2->SetMarkerSize(0.8);
        hPhi2->Draw("pe");
        // hPhi1->SetMarkerSize(0.8);
        // hPhi1->SetMarkerColor(kRed);
        // hPhi1->SetLineColor(kRed);
        // hPhi1->Draw("pe same");

        float fitRangeLow = 1.001;
        float fitRangeHigh = 1.039;

        //******Fitting for Phi*********************
        TF1 *fitfunc2 = new TF1(Form("fitfunc2_%d", ibin), voigtpol2, fitRangeLow, fitRangeHigh, 7);         // sig+bkg fit function
        TF1 *fitfuncBkg2 = new TF1(Form("fitfuncBkg2_%d", ibin), polynomial2, fitRangeLow, fitRangeHigh, 3); // only residualbkg
        TF1 *fitFcnSig2 = new TF1(Form("fitFcnSig2_%d", ibin), voigt, fitRangeLow, fitRangeHigh, 4);         // only signal

        if (ibin == 0 || ibin == 13)
        {
            hPhi2->Rebin(2);
        }

        // For voigtian distribution
        fitfunc2->SetParameter(0, 5000); // yield
        fitfunc2->SetParLimits(0, 0, 1e6);
        fitfunc2->SetParameter(1, 1.0198);        // mass peak
        fitfunc2->SetParLimits(1, 1.0175, 1.022); // mass peak
        fitfunc2->SetParameter(2, 0.0012);        //  Gaussian width (Detector resolution)
        fitfunc2->SetParLimits(2, 0.0008, 0.006); // Gaussian width.
        // fitfunc2->SetParameter(3, 0.0042);   //lorentzian width (Resonance width)
        fitfunc2->FixParameter(3, 0.0042); // lorentzian width

        fitfunc2->SetParameter(4, 4e4);    // Pol2 p0
        fitfunc2->SetParameter(5, 4.1e5);  // Pol2 p1
        fitfunc2->SetParameter(6, -5.0e6); // Pol2 p2

        // if (ibin != 0 && ibin != 13)
        // {
        //     fitfunc2->SetParLimits(4, 1e2, 3e6);   // Pol2 p0
        //     fitfunc2->SetParLimits(5, 1e2, 3e7);   // Pol2 p1
        //     fitfunc2->SetParLimits(6, -1e9, -1e2); // Pol2 p2
        // }

        TVirtualFitter::SetDefaultFitter("Minuit2");
        TVirtualFitter::SetMaxIterations(20000);
        ROOT::Math::MinimizerOptions::SetDefaultMinimizer("Minuit2", "Migrad");

        // Perform the 2D fit and store result
        hPhi2->Fit(fitfunc2, "Q0ERN");
        TFitResultPtr r = hPhi2->Fit(fitfunc2, "ERSN");
        int fitStatus = static_cast<int>(r);
        int covQual = r.Get() ? r->CovMatrixStatus() : -1;

        fitfuncBkg2->SetParameters(fitfunc2->GetParameter(4), fitfunc2->GetParameter(5), fitfunc2->GetParameter(6));
        fitFcnSig2->SetParameters(fitfunc2->GetParameter(0), fitfunc2->GetParameter(1), fitfunc2->GetParameter(2), fitfunc2->GetParameter(3));
        fitfuncBkg2->SetLineColor(kBlue);
        fitFcnSig2->SetLineColor(kGreen + 2);
        fitfuncBkg2->SetLineStyle(2);
        fitFcnSig2->SetLineStyle(2);
        // fitFcnSig2->SetNpx(10000);
        fitfunc2->Draw("same");
        fitfuncBkg2->Draw("same");
        fitFcnSig2->Draw("same");
        latex->DrawLatex(0.25, 0.92, Form("%.1f < #it{p}_{T} < %.1f GeV/c", pTBins[ibin], pTBins[ibin + 1]));
        // latex->DrawLatex(0.12, 0.82, Form("#Chi^{2}/NDF = %d", static_cast<int>(r->Chi2() / r->Ndf())));
        latex->DrawLatex(0.12, 0.82, Form("#Gamma = %.4f", fitFcnSig2->GetParameter(2)));
        latex->DrawLatex(0.12, 0.74, Form("M_{#Phi} = %.4f", fitFcnSig2->GetParameter(1)));
        latex->DrawLatex(0.12, 0.66, Form("Fit Status = %d", fitStatus));

        double intLow = fitFcnSig2->GetParameter(1) - 1 * 0.005;
        double intHigh = fitFcnSig2->GetParameter(1) + 1 * 0.005;

        double sigBkg = hPhi2->Integral(hPhi2->GetXaxis()->FindBin(intLow), hPhi2->GetXaxis()->FindBin(intHigh));
        double signal = fitFcnSig2->Integral(intLow, intHigh) / hPhi2->GetBinWidth(1);
        double bkgOnly = fitfuncBkg2->Integral(intLow, intHigh) / hPhi2->GetBinWidth(1);

        double signalOnly = sigBkg - bkgOnly;
        double purity = signalOnly / sigBkg;
        double purity2 = signal / (signal + bkgOnly);

        gPurity->SetPoint(ibin, (pTBins[ibin] + pTBins[ibin + 1]) / 2.0, purity);
        gPurity->SetPointError(ibin, (pTBins[ibin + 1] - pTBins[ibin]) / 2.0, 0);

        gMassVsPt->SetPoint(ibin, (pTBins[ibin] + pTBins[ibin + 1]) / 2.0, fitFcnSig2->GetParameter(1));
        gMassVsPt->SetPointError(ibin, (pTBins[ibin + 1] - pTBins[ibin]) / 2.0, fitFcnSig2->GetParError(1));
    }

    TCanvas *cMassVsPt = new TCanvas("cMassVsPt", "Mass vs Pt", 720, 720);
    SetCanvasStyle(cMassVsPt, 0.20, 0.03, 0.05, 0.15);
    double pad1Size, pad2Size;
    canvas_style(cMassVsPt, pad1Size, pad2Size);
    cMassVsPt->cd(1);

    SetGraphErrorStyle(gMassVsPt);
    SetGraphErrorStyle(gMassVsPt_Shifted);
    gMassVsPt->SetMarkerStyle(20);
    gMassVsPt->GetXaxis()->SetTitle("#it{p}_{T} (GeV/c)");
    gMassVsPt->GetYaxis()->SetTitle("M_{#Phi} (GeV/#it{c}^{2})");
    gMassVsPt->GetYaxis()->SetRangeUser(1.0187, 1.0205);
    gMassVsPt->GetXaxis()->SetRangeUser(0, 15);
    gMassVsPt->GetXaxis()->SetTitleSize(0.04 / pad1Size);
    gMassVsPt->GetYaxis()->SetTitleSize(0.04 / pad1Size);
    gMassVsPt->GetXaxis()->SetLabelSize(0.04 / pad1Size);
    gMassVsPt->GetYaxis()->SetLabelSize(0.04 / pad1Size);
    gMassVsPt->GetYaxis()->SetTitleOffset(2.3 * pad1Size);
    gMassVsPt->Draw("APE");
    gMassVsPt_Shifted->SetMarkerStyle(21);
    gMassVsPt_Shifted->SetMarkerColor(kRed);
    gMassVsPt_Shifted->SetLineColor(kRed);
    gMassVsPt_Shifted->Draw("PE same");

    TLine *linePDGMass = new TLine(0, 1.01946, 15, 1.01946);
    linePDGMass->SetLineColor(kRed);
    linePDGMass->SetLineStyle(2);
    linePDGMass->SetLineWidth(2);
    linePDGMass->Draw("same");

    TLine *lineGenerated = new TLine(0, 1.01963, 15, 1.01963);
    lineGenerated->SetLineColor(kBlue);
    lineGenerated->SetLineStyle(2);
    lineGenerated->SetLineWidth(2);
    lineGenerated->Draw("same");

    TLegend *legend = new TLegend(0.63, 0.73, 0.9, 0.92);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.025);
    legend->AddEntry(linePDGMass, "PDG Mass", "l");
    legend->AddEntry(lineGenerated, "Generated Mass", "l");
    legend->AddEntry(gMassVsPt, "Fitted Mass (No shift)", "p");
    legend->AddEntry(gMassVsPt_Shifted, "Fitted Mass (Shifted)", "p");
    legend->Draw("same");

    latex->SetTextSize(0.03);
    latex->DrawLatex(0.25, 0.88, "Dataset: LHC25ai");
    latex->DrawLatex(0.25, 0.83, "Fit: Voigtian + Pol2");
    latex->DrawLatex(0.25, 0.78, "Px,Py,Pz shift: All kaons");

    TFile *fOutput = new TFile(Form("outputMC%s.root", dataset.Data()), "recreate");
    fOutput->cd();
     gMassVsPt->Write("noShift");
    gMassVsPt_Shifted->Write("shifted");
    fOutput->Close();


    cMassVsPt->cd(2);
    TGraphErrors *gRatio = new TGraphErrors();
    for (int i = 0; i < gMassVsPt->GetN(); i++)
    {
        double x, y;
        gMassVsPt->GetPoint(i, x, y);
        double yShifted;
        gMassVsPt_Shifted->GetPoint(i, x, yShifted);
        double ratio = yShifted / y;
        double ratioError = ratio * sqrt(pow(gMassVsPt->GetErrorY(i) / y, 2) + pow(gMassVsPt_Shifted->GetErrorY(i) / yShifted, 2));
        gRatio->SetPoint(i, x, ratio);
        gRatio->SetPointError(i, 0, ratioError);
    }
    SetGraphErrorStyle(gRatio);
    gRatio->GetXaxis()->SetTitle("#it{p}_{T} (GeV/c)");
    gRatio->GetYaxis()->SetTitle("Shifted/ No shift");
    gRatio->GetYaxis()->SetRangeUser(0.99993, 1.00017);
    gRatio->GetXaxis()->SetRangeUser(0, 15);
    gRatio->GetYaxis()->SetTitleOffset(1.25);
    gRatio->GetYaxis()->SetTitleSize(0.025 / pad2Size);
    gRatio->GetXaxis()->SetTitleSize(0.04 / pad2Size);
    gRatio->GetYaxis()->SetLabelSize(0.04 / pad2Size);
    gRatio->GetXaxis()->SetLabelSize(0.04 / pad2Size);
    gRatio->GetYaxis()->SetNdivisions(505);
    gRatio->Draw("APE");

    TLine *lineOne = new TLine(0, 1, 15, 1);
    lineOne->SetLineColor(kBlack);
    lineOne->SetLineStyle(2);
    lineOne->Draw("same");

    if (savePlots)
    {
        cMassVsPt->SaveAs("MomentumShift/RecPhiMassShifts/PhiShift" + dataset + "_allKa.png");
        cPhiVsPt_Shifted->SaveAs("MomentumShift/RecPhiMassShifts/InvMassFits/PhiInvMassFit" + dataset + "_allKa_shifted.png");
        cPhiVsPt->SaveAs("MomentumShift/RecPhiMassShifts/InvMassFits/PhiInvMassFit" + dataset + "_allKa_noShift.png");
    }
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
    pad1->SetRightMargin(0.03);
    pad2->SetRightMargin(0.03);
    pad2->SetBottomMargin(0.33);
    pad1->SetLeftMargin(0.19);
    pad2->SetLeftMargin(0.19);
    pad1->SetTopMargin(0.02);
    pad1->SetBottomMargin(0.001);
    pad2->SetTopMargin(0.001);

    pad1->SetTickx(1);
    pad1->SetTicky(1);
    pad2->SetTickx(1);
    pad2->SetTicky(1);
}