#include <iostream>
#include "../../src/style.h"
#include "../../src/fitfunc.h"
#include "../../spectra/YieldMean.C"

TFile *OpenFile(const string &path);
template <typename T>
T *GetHisto(TFile *f, const std::string &name);
void canvas_style(TCanvas *c, double &pad1Size, double &pad2Size);

double LevyTsallisFit(double *x, double *par)
{
    double pT = x[0];
    double n = par[0];
    double T = par[1];
    double amp = par[2];
    double mass = par[3];
    double part1 = 1 + (sqrt(pT * pT + mass * mass) - mass) / (n * T);
    double func = amp * pT * pow(part1, -n);
    return func;
}

double spectralShapeFromMeson(double *x, double *par)
{
    double pT = x[0];
    double n = par[0];
    double T = par[1];
    double mass = par[2];
    double norm = par[3];
    double part1 = sqrt(2.0 * pT);
    double part2 = 1 + (sqrt(4.0 * pT * pT + mass * mass) - mass) / (n * T);
    double func = norm * part1 * pow(part2, -n / 2.0);
    return func;
}

double spectralShapeFromBaryon(double *x, double *par)
{
    double pT = x[0];
    double n = par[0];
    double T = par[1];
    double mass = par[2];
    double norm = par[3];
    double part1 = pow(3.0 * pT, 1.0 / 3.0); // cube root
    double part2 = 1 + (sqrt(9.0 * pT * pT + mass * mass) - mass) / (n * T);
    double func = norm * part1 * pow(part2, -n / 3.0);
    return func;
}

double ResonanceShapeFromMeson(double *x, double *par)
{
    double pT = x[0];
    double n = par[0];
    double T = par[1];
    double mass = par[2];
    double norm = par[3];
    double quarks = par[4]; // Number of quarks in the resonance
    pT = pT / quarks;       // Scale pT by the number of quarks

    double part1 = sqrt(2.0 * pT);
    double part2 = 1 + (sqrt(4.0 * pT * pT + mass * mass) - mass) / (n * T);
    double quarkShape = part1 * pow(part2, -n / 2.0);
    double resShape = norm * pow(quarkShape, quarks);
    return resShape;
}

double ResonanceShapeFromBaryon(double *x, double *par)
{
    double pT = x[0];
    double n = par[0];
    double T = par[1];
    double mass = par[2];
    double norm = par[3];
    double quarks = par[4]; // Number of quarks in the resonance
    pT = pT / quarks;       // Scale pT by the number of quarks

    double part1 = pow(3.0 * pT, 1.0 / 3.0); // cube root
    double part2 = 1 + (sqrt(9.0 * pT * pT + mass * mass) - mass) / (n * T);
    double quarkShape = part1 * pow(part2, -n / 3.0);
    double resShape = norm * pow(quarkShape, quarks);
    return resShape;
}

double ResonanceShapeGeneralized(double *x, double *par)
{

    double pT = x[0];

    double ns = par[0];
    double Ts = par[1];
    double nl = par[2];
    double Tl = par[3];

    double sQuarks = par[4];
    double lightQuarks = par[5];
    double norm = par[6];

    double totalQuarks = sQuarks + lightQuarks;

    if (totalQuarks <= 0)
        return 0.0;

    // Equal momentum sharing among ALL constituent quarks
    double pTQuark = pT / totalQuarks;

    double parS[4] = {ns, Ts, 1.01946, 1.0}; // assuming that spectral shape of strange quarks is taken from phi meson
    double parL[4] = {nl, Tl, 0.938, 1.0};   // assuming that spectral shape of light quarks is taken from proton

    // Evaluate individual constituent-quark distributions
    double strange = 1.0;
    double light = 1.0;

    if (sQuarks > 0)
    {
        strange = spectralShapeFromMeson(&pTQuark, parS);
    }

    if (lightQuarks > 0)
    {
        light = spectralShapeFromBaryon(&pTQuark, parL);
    }

    return norm * pow(strange, sQuarks) * pow(light, lightQuarks);
}

template <typename T>
void SetSpectrumErrors(T *hSpectrum, T *hStat, T *hSyst);

void setStyleTopPanel(TH1 *hFrame, TH1 *hstat, TH1 *hsys, double &pad1Size, double minY, double maxY)
{
    SetHistoQA(hFrame);
    SetHistoQA(hstat);
    SetHistoQA(hsys);
    hFrame->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
    hFrame->GetYaxis()->SetTitle("1/#it{N}_{evt} d#it{N}/d#it{p}_{T} (GeV/#it{c})^{-1}");
    hFrame->SetMinimum(minY);
    hFrame->SetMaximum(maxY);
    hFrame->GetXaxis()->SetTitleSize(0.04 / pad1Size);
    hFrame->GetYaxis()->SetTitleSize(0.04 / pad1Size);
    hFrame->GetXaxis()->SetLabelSize(0.04 / pad1Size);
    hFrame->GetYaxis()->SetLabelSize(0.04 / pad1Size);
    hFrame->GetYaxis()->SetTitleOffset(1.9 * pad1Size);
    hstat->SetMarkerStyle(20);
    hsys->SetFillStyle(0);
}

void setStyleBottomPanel(TH1 *hFrame, double &pad2Size, double minY, double maxY)
{
    SetHistoQA(hFrame);
    hFrame->SetMinimum(minY);
    hFrame->SetMaximum(maxY);
    hFrame->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
    hFrame->GetYaxis()->SetTitle("Data / Fit");
    hFrame->GetYaxis()->SetNdivisions(505);
    hFrame->GetXaxis()->SetTitleSize(0.04 / pad2Size);
    hFrame->GetYaxis()->SetTitleSize(0.035 / pad2Size);
    hFrame->GetXaxis()->SetLabelSize(0.04 / pad2Size);
    hFrame->GetYaxis()->SetLabelSize(0.04 / pad2Size);
    hFrame->GetYaxis()->SetTitleOffset(1.9 * pad2Size);
}

void DrawFitLegend(TH1F *hist, const char *particle, TF1 *fitFcn, double x1 = 0.5, double y1 = 0.65, double x2 = 0.88, double y2 = 0.88)
{
    TLegend *legend = new TLegend(x1, y1, x2, y2);

    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextSize(0.05);

    double chi2NDF = fitFcn->GetChisquare() / fitFcn->GetNDF();

    legend->AddEntry(hist, particle, "p");
    legend->AddEntry(fitFcn, Form("EVC: #chi^{2}/NDF = %.2f", chi2NDF), "l");

    legend->Draw();
}

void fitEVC()
{
    bool showEVC_Validationfits = false;
    gStyle->SetOptFit(1110);
    gStyle->SetOptStat(0);
    string pathHEPdat = "/home/sawan/Storage/check_k892/macro/SpectraRatios/HEP_data";
    TFile *fPhi13TeV = OpenFile(pathHEPdat + "/pp13TeV_INEL.root");

    TH1F *hPhiSpectra = GetHisto<TH1F>(fPhi13TeV, "Table 5/Hist1D_y1");
    TH1F *hPhiSpectraStat = GetHisto<TH1F>(fPhi13TeV, "Table 5/Hist1D_y1_e1");
    TH1F *hPhiSpectraSyst = GetHisto<TH1F>(fPhi13TeV, "Table 5/Hist1D_y1_e2");
    SetSpectrumErrors(hPhiSpectra, hPhiSpectraStat, hPhiSpectraSyst);

    TH1F *hProtonSpectra = GetHisto<TH1F>(fPhi13TeV, "Table 6/Hist1D_y1");
    TH1F *hProtonSpectraStat = GetHisto<TH1F>(fPhi13TeV, "Table 6/Hist1D_y1_e1");
    TH1F *hProtonSpectraSyst = GetHisto<TH1F>(fPhi13TeV, "Table 6/Hist1D_y1_e2");
    SetSpectrumErrors(hProtonSpectra, hProtonSpectraStat, hProtonSpectraSyst);

    TH1F *hPionSpectra = GetHisto<TH1F>(fPhi13TeV, "Table 1/Hist1D_y1");
    TH1F *hPionSpectraStat = GetHisto<TH1F>(fPhi13TeV, "Table 1/Hist1D_y1_e1");
    TH1F *hPionSpectraSyst = GetHisto<TH1F>(fPhi13TeV, "Table 1/Hist1D_y1_e2");
    SetSpectrumErrors(hPionSpectra, hPionSpectraStat, hPionSpectraSyst);

    TH1F *hKstarSpectra = GetHisto<TH1F>(fPhi13TeV, "Table 4/Hist1D_y1");
    TH1F *hKstarSpectraStat = GetHisto<TH1F>(fPhi13TeV, "Table 4/Hist1D_y1_e1");
    TH1F *hKstarSpectraSyst = GetHisto<TH1F>(fPhi13TeV, "Table 4/Hist1D_y1_e2");
    SetSpectrumErrors(hKstarSpectra, hKstarSpectraStat, hKstarSpectraSyst);

    TH1F *hLambdaSpectra = GetHisto<TH1F>(fPhi13TeV, "Table 7/Hist1D_y1");
    TH1F *hLambdaSpectraStat = GetHisto<TH1F>(fPhi13TeV, "Table 7/Hist1D_y1_e1");
    TH1F *hLambdaSpectraSyst = GetHisto<TH1F>(fPhi13TeV, "Table 7/Hist1D_y1_e2");
    SetSpectrumErrors(hLambdaSpectra, hLambdaSpectraStat, hLambdaSpectraSyst);

    TH1F *hXiSpectra = GetHisto<TH1F>(fPhi13TeV, "Table 8/Hist1D_y1");
    TH1F *hXiSpectraStat = GetHisto<TH1F>(fPhi13TeV, "Table 8/Hist1D_y1_e1");
    TH1F *hXiSpectraSyst = GetHisto<TH1F>(fPhi13TeV, "Table 8/Hist1D_y1_e2");
    SetSpectrumErrors(hXiSpectra, hXiSpectraStat, hXiSpectraSyst);

    TH1F *hOmegaSpectra = GetHisto<TH1F>(fPhi13TeV, "Table 9/Hist1D_y1");
    TH1F *hOmegaSpectraStat = GetHisto<TH1F>(fPhi13TeV, "Table 9/Hist1D_y1_e1");
    TH1F *hOmegaSpectraSyst = GetHisto<TH1F>(fPhi13TeV, "Table 9/Hist1D_y1_e2");
    SetSpectrumErrors(hOmegaSpectra, hOmegaSpectraStat, hOmegaSpectraSyst);

    TCanvas *cPhiSpectra = new TCanvas("cPhiSpectra", "Phi Spectra", 720, 720);
    SetCanvasStyle(cPhiSpectra, 0.16, 0.06, 0.06, 0.13);
    double pad1Size, pad2Size;
    canvas_style(cPhiSpectra, pad1Size, pad2Size);
    cPhiSpectra->cd(1);
    gPad->SetLogy();
    SetHistoQA(hPhiSpectraStat);
    SetHistoQA(hPhiSpectraSyst);
    setStyleTopPanel(hPhiSpectraStat, hPhiSpectraStat, hPhiSpectraSyst, pad1Size, 2e-6, 9e-2);
    hPhiSpectraStat->GetXaxis()->SetRangeUser(-1, 13);
    hPhiSpectraStat->Draw("pe");
    hPhiSpectraSyst->SetFillStyle(0);
    hPhiSpectraSyst->Draw("e2 same");

    double TotalYield = 0.0;

    for (int ibin = 1; ibin <= hPhiSpectraStat->GetNbinsX(); ibin++)
    {
        double yield = hPhiSpectraStat->GetBinContent(ibin);
        double pt = hPhiSpectraStat->GetBinCenter(ibin);
        double ptBinWidth = hPhiSpectraStat->GetBinWidth(ibin);

        TotalYield += yield * ptBinWidth;
    }

    cout << "Total Yield (integrated over pT) for phi meson: " << TotalYield << endl;

    TVirtualFitter::SetDefaultFitter("Minuit2");
    TVirtualFitter::SetMaxIterations(20000);
    ROOT::Math::MinimizerOptions::SetDefaultMinimizer("Minuit2", "Migrad");

    TF1 *fitFcn = new TF1("fitFcn", LevyTsallisFit, 0.0, 11.0, 4);
    fitFcn->SetParameters(10.0, 0.5, 0.1);
    fitFcn->FixParameter(3, 1.01946); // Fixing the mass of phi meson
    fitFcn->SetParNames("n", "T", "Amplitude");
    hPhiSpectraStat->Fit(fitFcn, "Q0ERN");
    hPhiSpectraStat->Fit(fitFcn, "ERSN");
    fitFcn->SetLineColor(kRed);
    fitFcn->Draw("same");

    TLegend *lFitParameters = new TLegend(0.52, 0.65, 0.85, 0.9);
    lFitParameters->SetBorderSize(0);
    lFitParameters->SetFillStyle(0);
    lFitParameters->SetTextSize(0.035);
    lFitParameters->AddEntry(hPhiSpectraStat, "#phi(1020)", "p");
    lFitParameters->AddEntry((TObject *)0, ("#Chi^{2}/NDF = " + std::to_string(fitFcn->GetChisquare() / fitFcn->GetNDF())).c_str(), "");
    lFitParameters->AddEntry((TObject *)0, Form("n = %.2f #pm %.2f", fitFcn->GetParameter(0), fitFcn->GetParError(0)), "");
    lFitParameters->AddEntry((TObject *)0, Form("T = %.2f #pm %.2f GeV", fitFcn->GetParameter(1), fitFcn->GetParError(1)), "");
    lFitParameters->AddEntry((TObject *)0, Form("Amplitude = %.1e #pm %.1e", fitFcn->GetParameter(2), fitFcn->GetParError(2)), "");
    lFitParameters->Draw();

    cPhiSpectra->cd(2);
    // plot here the ratio of data to fit function
    TH1F *hRatio = (TH1F *)hPhiSpectraStat->Clone("hRatio");
    hRatio->GetXaxis()->SetRangeUser(-1, 13);
    for (int i = 1; i <= hPhiSpectraStat->GetNbinsX(); ++i)
    {
        double binContent = hPhiSpectraStat->GetBinContent(i);
        double binError = hPhiSpectraSyst->GetBinError(i);
        double xValue = hPhiSpectraStat->GetBinCenter(i);
        double fitValue = fitFcn->Eval(xValue);

        if (fitValue != 0)
        {
            double ratio = binContent / fitValue;
            double ratioError = binError / fitValue;
            hRatio->SetBinContent(i, ratio);
            hRatio->SetBinError(i, ratioError);
        }
        else
        {
            hRatio->SetBinContent(i, 0.0);
            hRatio->SetBinError(i, 0.0);
        }
    }
    SetHistoQA(hRatio);
    hRatio->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
    hRatio->GetYaxis()->SetTitle("Data /Fit");
    hRatio->GetYaxis()->SetTitleOffset(1.6 * pad2Size);
    hRatio->GetXaxis()->SetTitleSize(0.04 / pad2Size);
    hRatio->GetYaxis()->SetTitleSize(0.04 / pad2Size);
    hRatio->GetXaxis()->SetLabelSize(0.04 / pad2Size);
    hRatio->GetYaxis()->SetLabelSize(0.04 / pad2Size);
    hRatio->GetYaxis()->SetNdivisions(505);
    hRatio->SetMaximum(1.5);
    hRatio->SetMinimum(0.5);
    hRatio->Draw("pe");

    TLine *line = new TLine(0, 1, 11, 1);
    line->SetLineColor(kBlack);
    line->SetLineStyle(2);
    line->Draw("same");
    cPhiSpectra->SaveAs("PhiSpectraLevy_Fit.png");

    // // Plotting spectral shape of strange meson
    // TCanvas *cSpectralShape = new TCanvas("cSpectralShape", "Spectral Shape", 720, 720);
    // SetCanvasStyle(cSpectralShape, 0.16, 0.06, 0.06, 0.13);
    // gPad->SetLogy();

    TF1 *spectralShapeStrangeQuark = new TF1("spectralShapeStrangeQuark", spectralShapeFromMeson, 0.0, 30.0, 4);
    spectralShapeStrangeQuark->SetParameter(0, fitFcn->GetParameter(0));
    spectralShapeStrangeQuark->SetParameter(1, fitFcn->GetParameter(1));
    spectralShapeStrangeQuark->SetParameter(2, 1.01946); // Fixing the mass of phi meson
    spectralShapeStrangeQuark->SetParameter(3, 1.0);     // Normalization factor
    double integral = spectralShapeStrangeQuark->Integral(0, 30.0);
    spectralShapeStrangeQuark->SetParameter(3, 1.0 / integral); // Normalization factor to make the integral equal to 1
    spectralShapeStrangeQuark->SetLineColor(kBlue);
    spectralShapeStrangeQuark->SetLineWidth(2);
    spectralShapeStrangeQuark->SetNpx(5000);
    spectralShapeStrangeQuark->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
    spectralShapeStrangeQuark->GetYaxis()->SetTitle("Normalized Spectral Shape");
    // spectralShapeStrangeQuark->Draw();
    // cSpectralShape->SaveAs("SpectralShape_s_quark.png");

    // Plotting spectral shape for ssss tetraquark
    TCanvas *cSpectralShapeTetraquark = new TCanvas("cSpectralShapeTetraquark", "Spectral Shape Tetraquark", 720, 720);
    SetCanvasStyle(cSpectralShapeTetraquark, 0.16, 0.06, 0.06, 0.13);
    gPad->SetLogy();
    TF1 *spectralShapeTetraquark = new TF1("", ResonanceShapeFromMeson, 0.0, 30.0, 5);
    spectralShapeTetraquark->SetParameter(0, fitFcn->GetParameter(0));
    spectralShapeTetraquark->SetParameter(1, fitFcn->GetParameter(1));
    spectralShapeTetraquark->SetParameter(2, 1.01946); // Fixing the mass of phi meson
    spectralShapeTetraquark->SetParameter(3, 1.0);     // Normalization factor
    spectralShapeTetraquark->SetParameter(4, 4);       // Number of quarks in the tetra
    double integralTetraquark = spectralShapeTetraquark->Integral(0, 30.0);
    // spectralShapeTetraquark->SetParameter(3, (1.0266e-5 * 1.6) / integralTetraquark); // Normalization factor to make the integral equal to SHM yield and correction for rapidity in |y| < 0.5 range
    spectralShapeTetraquark->SetParameter(3, 1.0 / integralTetraquark); // Normalization factor to make the integral equal to SHM yield

    spectralShapeTetraquark->SetLineColor(kRed);
    spectralShapeTetraquark->SetLineWidth(2);
    spectralShapeTetraquark->SetNpx(5000);
    spectralShapeTetraquark->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
    spectralShapeTetraquark->GetYaxis()->SetTitle("Normalized Spectral Shape");
    spectralShapeTetraquark->Draw();
    TLatex *latex = new TLatex();
    latex->SetTextSize(0.035);
    latex->SetTextFont(42);
    latex->SetNDC();
    latex->DrawLatexNDC(0.45, 0.85, "#it{p}_{T} spectrum of (ss#bar{s}#bar{s}) from EVC");
    cSpectralShapeTetraquark->SaveAs("SpectralShape_tetraquark.png");

    // Efficiency correction
    TFile *fEfficiency = OpenFile("../InjectedMC/EfficiencyT4s.root");
    TH1D *hEffOnlyInjected = GetHisto<TH1D>(fEfficiency, "EffOnlyInjected");

    TH1D *hCorrectedSpectra = (TH1D *)hEffOnlyInjected->Clone("hCorrectedSpectra");

    int totalEffBins = hEffOnlyInjected->GetNbinsX();
    for (int i = 1; i <= totalEffBins; ++i)
    {
        double ptLow = hEffOnlyInjected->GetBinLowEdge(i);
        double ptHigh = hEffOnlyInjected->GetBinLowEdge(i + 1);

        double efficiency = hEffOnlyInjected->GetBinContent(i);
        double effError = hEffOnlyInjected->GetBinError(i);

        double spectrum = spectralShapeTetraquark->Integral(ptLow, ptHigh) / (ptHigh - ptLow); // Average value in the bin
        double correctedValue = spectrum * efficiency;
        double correctedError = correctedValue * (effError / efficiency); // Propagate the error

        cout << "Bin " << i << ": pT [" << ptLow << ", " << ptHigh << "], Eff = " << efficiency
             << ", Spectrum = " << spectrum << ", Corrected Value = " << correctedValue
             << endl;

        hCorrectedSpectra->SetBinContent(i, correctedValue);
        hCorrectedSpectra->SetBinError(i, correctedError);
    }

    TCanvas *cCorrectedSpectra = new TCanvas("cCorrectedSpectra", "Corrected Spectra", 720, 720);
    SetCanvasStyle(cCorrectedSpectra, 0.16, 0.06, 0.06, 0.13);
    gPad->SetLogy();
    hCorrectedSpectra->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
    hCorrectedSpectra->GetYaxis()->SetTitle("Corrected Spectra");
    hCorrectedSpectra->SetMarkerStyle(20);
    hCorrectedSpectra->SetMarkerColor(kBlack);
    hCorrectedSpectra->SetLineColor(kBlack);
    // hCorrectedSpectra->GetYaxis()->SetRangeUser(1e-10, 1e3);
    hCorrectedSpectra->GetYaxis()->SetRangeUser(5e-14, 5e-3);
    hCorrectedSpectra->Draw("pe");
    cCorrectedSpectra->SaveAs("CorrectedSpectraTetraquark.png");

    // Calculate the yield from pT >= 9 GeV/c
    double yield = 0;
    for (int i = 1; i <= totalEffBins; ++i)
    {
        double ptLow = hCorrectedSpectra->GetBinLowEdge(i);
        double ptHigh = hCorrectedSpectra->GetBinLowEdge(i + 1);

        if (ptLow >= 9.0)
        {
            double binContent = hCorrectedSpectra->GetBinContent(i);
            double binWidth = ptHigh - ptLow;
            yield += binContent * binWidth;
        }
    }
    cout << "Yield from pT >= 9 GeV/c: " << yield << endl;
    double yieldDirectly = hCorrectedSpectra->Integral(hCorrectedSpectra->GetXaxis()->FindBin(9.0), hCorrectedSpectra->GetNbinsX(), "width");
    cout << "Yield from pT >= 9 GeV/c (using TH1::Integral): " << yieldDirectly << endl;

    // TCanvas *cPionSpectra = new TCanvas("cPionSpectra", "Pion Spectra", 720, 720);
    // SetCanvasStyle(cPionSpectra, 0.16, 0.06, 0.06, 0.13);
    // canvas_style(cPionSpectra, pad1Size, pad2Size);
    // cPionSpectra->cd(1);
    // gPad->SetLogy();
    // setStyleTopPanel(hPionSpectraStat, hPionSpectraStat, hPionSpectraSyst, pad1Size, 5e-7, 35);
    // hPionSpectraStat->GetXaxis()->SetRangeUser(-1, 21);
    // hPionSpectraStat->Draw("pe");
    // hPionSpectraSyst->Draw("e2 same");
    // TF1 *fitFcnPion = new TF1("fitFcnPion", LevyTsallisFit, 0.0, 20.0, 4);
    // fitFcnPion->SetParameters(7.0, 0.26, 0.7);
    // fitFcnPion->FixParameter(3, 0.13957); // Fixing the mass of pion
    // fitFcnPion->SetParNames("n", "T", "Amplitude");
    // fitFcnPion->SetNpx(5000);
    // hPionSpectraSyst->Fit(fitFcnPion, "Q0ERN");
    // hPionSpectraSyst->Fit(fitFcnPion, "ERSN");
    // fitFcnPion->SetLineColor(kRed);
    // fitFcnPion->Draw("same"); // Does not fit the data well in low pT region.
    // TLegend *lFitParametersPion = new TLegend(0.52, 0.65, 0.85, 0.9);
    // lFitParametersPion->SetBorderSize(0);
    // lFitParametersPion->SetFillStyle(0);
    // lFitParametersPion->SetTextSize(0.035);
    // lFitParametersPion->AddEntry(hPionSpectraStat, "#pi^{#pm}", "p");
    // lFitParametersPion->AddEntry((TObject *)0, ("#Chi^{2}/NDF = " + std::to_string(fitFcnPion->GetChisquare() / fitFcnPion->GetNDF())).c_str(), "");
    // lFitParametersPion->AddEntry((TObject *)0, Form("n = %.2f #pm %.2f", fitFcnPion->GetParameter(0), fitFcnPion->GetParError(0)), "");
    // lFitParametersPion->AddEntry((TObject *)0, Form("T = %.2f #pm %.2f GeV", fitFcnPion->GetParameter(1), fitFcnPion->GetParError(1)), "");
    // lFitParametersPion->AddEntry((TObject *)0, Form("Amplitude = %.1e #pm %.1e", fitFcnPion->GetParameter(2), fitFcnPion->GetParError(2)), "");
    // lFitParametersPion->Draw();
    // cPionSpectra->cd(2);
    // TH1F *hRatioPion = (TH1F *)hPionSpectraStat->Clone("hRatioPion");
    // hRatioPion->GetXaxis()->SetRangeUser(-1, 21);
    // for (int i = 1; i <= hPionSpectraStat->GetNbinsX(); ++i)
    // {
    //     double binContent = hPionSpectraStat->GetBinContent(i);
    //     double binError = hPionSpectraSyst->GetBinError(i);
    //     double xValue = hPionSpectraStat->GetBinCenter(i);
    //     double fitValue = fitFcnPion->Eval(xValue);
    //     hRatioPion->SetBinContent(i, binContent / fitValue);
    //     hRatioPion->SetBinError(i, binError / fitValue);
    // }
    // setStyleBottomPanel(hRatioPion, pad2Size, 0.5, 1.5);
    // hRatioPion->Draw("pe");
    // TLine *linePion = new TLine(0, 1, 21, 1);
    // linePion->SetLineColor(kBlack);
    // linePion->SetLineStyle(2);
    // linePion->Draw("same");
    // cPionSpectra->SaveAs("PionSpectraLevy_Fit.png");
    // TF1 *spectralShapeLightQuarkFromPion = new TF1("spectralShapeLightQuarkFromPion", spectralShapeFromMeson, 0.0, 15.0, 4);
    // spectralShapeLightQuarkFromPion->SetParameter(0, fitFcnPion->GetParameter(0));
    // spectralShapeLightQuarkFromPion->SetParameter(1, fitFcnPion->GetParameter(1));
    // spectralShapeLightQuarkFromPion->SetParameter(2, 0.13957); // Fixing the mass of pion
    // spectralShapeLightQuarkFromPion->SetParameter(3, 1.0);     // Normalization factor
    // double integralLightQuarkFromPion = spectralShapeLightQuarkFromPion->Integral(0, 15.0);
    // spectralShapeLightQuarkFromPion->SetParameter(3, 1.0 / integralLightQuarkFromPion); // Normalization factor to make the integral equal to 1
    // spectralShapeLightQuarkFromPion->SetLineColor(kMagenta);
    // spectralShapeLightQuarkFromPion->SetLineWidth(2);
    // spectralShapeLightQuarkFromPion->SetNpx(5000);
    // spectralShapeLightQuarkFromPion->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
    // spectralShapeLightQuarkFromPion->GetYaxis()->SetTitle("Normalized Spectral Shape");

    TCanvas *cOmegaSpectraLevy = new TCanvas("cOmegaSpectraLevy", "Omega Spectra", 720, 720);
    SetCanvasStyle(cOmegaSpectraLevy, 0.16, 0.06, 0.06, 0.13);
    canvas_style(cOmegaSpectraLevy, pad1Size, pad2Size);
    cOmegaSpectraLevy->cd(1);
    gPad->SetLogy();
    setStyleTopPanel(hOmegaSpectraStat, hOmegaSpectraStat, hOmegaSpectraSyst, pad1Size, 5e-8, 1e-2);
    hOmegaSpectraStat->GetXaxis()->SetRangeUser(-1, 10);
    hOmegaSpectraStat->Draw("pe");
    hOmegaSpectraSyst->Draw("e2 same");

    TF1 *fitLevyOmega = new TF1("fitLevyOmega", LevyTsallisFit, 0.0, 10.0, 4);
    fitLevyOmega->SetParameters(7.0, 0.26, 0.7);
    fitLevyOmega->FixParameter(3, 1.67245); // Fixing the mass of omega
    fitLevyOmega->SetParNames("n", "T", "Amplitude");
    fitLevyOmega->SetNpx(5000);
    hOmegaSpectraSyst->Fit(fitLevyOmega, "Q0ERN");
    hOmegaSpectraSyst->Fit(fitLevyOmega, "ERSN");
    fitLevyOmega->SetLineColor(kRed);
    fitLevyOmega->Draw("same");

    TLegend *lFitParametersOmega = new TLegend(0.52, 0.65, 0.85, 0.9);
    lFitParametersOmega->SetBorderSize(0);
    lFitParametersOmega->SetFillStyle(0);
    lFitParametersOmega->SetTextSize(0.035);
    lFitParametersOmega->AddEntry(hOmegaSpectraStat, "#Omega^{#pm}", "p");
    lFitParametersOmega->AddEntry((TObject *)0, ("#Chi^{2}/NDF = " + std::to_string(fitLevyOmega->GetChisquare() / fitLevyOmega->GetNDF())).c_str(), "");
    lFitParametersOmega->AddEntry((TObject *)0, Form("n = %.2f #pm %.2f", fitLevyOmega->GetParameter(0), fitLevyOmega->GetParError(0)), "");
    lFitParametersOmega->AddEntry((TObject *)0, Form("T = %.2f #pm %.2f GeV", fitLevyOmega->GetParameter(1), fitLevyOmega->GetParError(1)), "");
    lFitParametersOmega->AddEntry((TObject *)0, Form("Amplitude = %.1e #pm %.1e", fitLevyOmega->GetParameter(2), fitLevyOmega->GetParError(2)), "");
    lFitParametersOmega->Draw();

    cOmegaSpectraLevy->cd(2);
    TH1F *hRatioOmegaLevy = (TH1F *)hOmegaSpectraStat->Clone("hRatioOmegaLevy");
    hRatioOmegaLevy->GetXaxis()->SetRangeUser(-1, 10);
    for (int i = 1; i <= hOmegaSpectraStat->GetNbinsX(); ++i)
    {
        double binContent = hOmegaSpectraStat->GetBinContent(i);
        double binError = hOmegaSpectraSyst->GetBinError(i);
        double xValue = hOmegaSpectraStat->GetBinCenter(i);
        double fitValue = fitLevyOmega->Eval(xValue);
        hRatioOmegaLevy->SetBinContent(i, binContent / fitValue);
        hRatioOmegaLevy->SetBinError(i, binError / fitValue);
    }
    setStyleBottomPanel(hRatioOmegaLevy, pad2Size, 0.5, 1.5);
    hRatioOmegaLevy->Draw("pe");
    TLine *lineOmega2 = new TLine(0, 1, 10, 1);
    lineOmega2->SetLineColor(kBlack);
    lineOmega2->SetLineStyle(2);
    lineOmega2->Draw("same");

    TF1 *spectralShapeStrangeQuarkFromOmega = new TF1("spectralShapeStrangeQuarkFromOmega", spectralShapeFromBaryon, 0.0, 15.0, 4);
    spectralShapeStrangeQuarkFromOmega->SetParameter(0, fitLevyOmega->GetParameter(0));
    spectralShapeStrangeQuarkFromOmega->SetParameter(1, fitLevyOmega->GetParameter(1));
    spectralShapeStrangeQuarkFromOmega->SetParameter(2, 1.67245); // Fixing the mass of omega
    spectralShapeStrangeQuarkFromOmega->SetParameter(3, 1.0);     // Normalization factor
    double integralStrangeQuarkFromOmega = spectralShapeStrangeQuarkFromOmega->Integral(0, 15.0);
    spectralShapeStrangeQuarkFromOmega->SetParameter(3, 1.0 / integralStrangeQuarkFromOmega); // Normalization factor to make the integral equal to 1
    spectralShapeStrangeQuarkFromOmega->SetLineColor(kMagenta);
    spectralShapeStrangeQuarkFromOmega->SetLineWidth(2);
    spectralShapeStrangeQuarkFromOmega->SetNpx(5000);

    TCanvas *cProtonSpectra = new TCanvas("cProtonSpectra", "Proton Spectra", 720, 720);
    SetCanvasStyle(cProtonSpectra, 0.16, 0.06, 0.06, 0.13);
    canvas_style(cProtonSpectra, pad1Size, pad2Size);
    cProtonSpectra->cd(1);
    gPad->SetLogy();
    setStyleTopPanel(hProtonSpectraStat, hProtonSpectraStat, hProtonSpectraSyst, pad1Size, 9e-8, 8e-1);
    hProtonSpectraStat->GetXaxis()->SetRangeUser(-1, 21);
    hProtonSpectraStat->Draw("pe");
    hProtonSpectraSyst->Draw("e2 same");

    TF1 *fitFcnProton = new TF1("fitFcnProton", LevyTsallisFit, 0.0, 20.0, 4);
    fitFcnProton->SetParameters(7.0, 0.26, 0.7);
    fitFcnProton->FixParameter(3, 0.938); // Fixing the mass of proton
    fitFcnProton->SetParNames("n", "T", "Amplitude");
    hProtonSpectraSyst->Fit(fitFcnProton, "Q0ERN");
    hProtonSpectraSyst->Fit(fitFcnProton, "ERSN");
    fitFcnProton->SetLineColor(kRed);
    fitFcnProton->Draw("same");

    TLegend *lFitParametersProton = new TLegend(0.52, 0.65, 0.85, 0.9);
    lFitParametersProton->SetBorderSize(0);
    lFitParametersProton->SetFillStyle(0);
    lFitParametersProton->SetTextSize(0.035);
    lFitParametersProton->AddEntry(hProtonSpectraStat, "Proton", "p");
    lFitParametersProton->AddEntry((TObject *)0, ("#Chi^{2}/NDF = " + std::to_string(fitFcnProton->GetChisquare() / fitFcnProton->GetNDF())).c_str(), "");
    lFitParametersProton->AddEntry((TObject *)0, Form("n = %.2f #pm %.2f", fitFcnProton->GetParameter(0), fitFcnProton->GetParError(0)), "");
    lFitParametersProton->AddEntry((TObject *)0, Form("T = %.2f #pm %.2f GeV", fitFcnProton->GetParameter(1), fitFcnProton->GetParError(1)), "");
    lFitParametersProton->AddEntry((TObject *)0, Form("Amplitude = %.1e #pm %.1e", fitFcnProton->GetParameter(2), fitFcnProton->GetParError(2)), "");
    lFitParametersProton->Draw();

    cProtonSpectra->cd(2);
    TH1F *hRatioProton = (TH1F *)hProtonSpectraStat->Clone("hRatioProton");
    hRatioProton->GetXaxis()->SetRangeUser(-1, 21);
    for (int i = 1; i <= hProtonSpectraStat->GetNbinsX(); ++i)
    {
        double binContent = hProtonSpectraStat->GetBinContent(i);
        double binError = hProtonSpectraSyst->GetBinError(i);
        double xValue = hProtonSpectraStat->GetBinCenter(i);
        double fitValue = fitFcnProton->Eval(xValue);
        hRatioProton->SetBinContent(i, binContent / fitValue);
        hRatioProton->SetBinError(i, binError / fitValue);
    }
    SetHistoQA(hRatioProton);
    setStyleBottomPanel(hRatioProton, pad2Size, 0.0, 2.1);
    hRatioProton->Draw("pe");

    TLine *lineProton = new TLine(0, 1, 20, 1);
    lineProton->SetLineColor(kBlack);
    lineProton->SetLineStyle(2);
    lineProton->Draw("same");
    cProtonSpectra->SaveAs("ProtonSpectraLevy_Fit.png");

    // Plotting spectral shape of light quark (u/d)
    TCanvas *cSpectralShapeLightQuark = new TCanvas("cSpectralShapeLightQuark", "Spectral Shape Quarks comparison", 720, 720);
    SetCanvasStyle(cSpectralShapeLightQuark, 0.16, 0.06, 0.06, 0.13);
    TF1 *spectralShapeLightQuarkFromProton = new TF1("", spectralShapeFromBaryon, 0.0, 15.0, 4);
    spectralShapeLightQuarkFromProton->SetParameter(0, fitFcnProton->GetParameter(0));
    spectralShapeLightQuarkFromProton->SetParameter(1, fitFcnProton->GetParameter(1));
    spectralShapeLightQuarkFromProton->SetParameter(2, 0.938); // Fixing the mass of proton
    spectralShapeLightQuarkFromProton->SetParameter(3, 1.0);   // Normalization factor
    double integralLightQuark = spectralShapeLightQuarkFromProton->Integral(0, 15.0);
    spectralShapeLightQuarkFromProton->SetParameter(3, 1.0 / integralLightQuark); // Normalization factor to make the integral equal to 1
    spectralShapeLightQuarkFromProton->SetLineColor(kGreen + 2);
    spectralShapeLightQuarkFromProton->SetLineWidth(2);
    spectralShapeLightQuarkFromProton->SetNpx(5000);
    spectralShapeLightQuarkFromProton->GetXaxis()->SetTitle("#it{p}_{T} (GeV/#it{c})");
    spectralShapeLightQuarkFromProton->GetYaxis()->SetTitle("Normalized Spectral Shape");
    spectralShapeLightQuarkFromProton->SetMinimum(1e-4);
    spectralShapeLightQuarkFromProton->Draw();
    gPad->SetLogy();
    spectralShapeStrangeQuark->Draw("same");

    TLegend *lSpectralShape = new TLegend(0.52, 0.65, 0.85, 0.9);
    lSpectralShape->SetBorderSize(0);
    lSpectralShape->SetFillStyle(0);
    lSpectralShape->SetTextSize(0.035);
    lSpectralShape->AddEntry(spectralShapeLightQuarkFromProton, "F_{u/d} (#it{p}_{T}) from Proton", "l");
    lSpectralShape->AddEntry(spectralShapeStrangeQuark, "F_{s} (#it{p}_{T}) from #Phi", "l");
    lSpectralShape->Draw();
    cSpectralShapeLightQuark->SaveAs("SpectralShape_quarks.png");

    cSpectralShapeLightQuark->cd();
    gPad->SetLogy(0);
    spectralShapeLightQuarkFromProton->GetXaxis()->SetRangeUser(0, 5);
    spectralShapeStrangeQuarkFromOmega->Draw("same");
    lSpectralShape->AddEntry(spectralShapeStrangeQuarkFromOmega, "F_{s} (#it{p}_{T}) from #Omega", "l");
    // spectralShapeLightQuarkFromPion->SetLineColor(kBrown);
    // spectralShapeLightQuarkFromPion->Draw("same");
    cSpectralShapeLightQuark->SaveAs("SpectralShape_quarks_WithSfromOmega.png");

    ////Validation of EVC
    if (showEVC_Validationfits)
    {
        TCanvas *cKstarSpectra = new TCanvas("cKstarSpectra", "Kstar Spectra", 720, 720);
        SetCanvasStyle(cKstarSpectra, 0.16, 0.06, 0.06, 0.13);
        canvas_style(cKstarSpectra, pad1Size, pad2Size);
        cKstarSpectra->cd(1);
        gPad->SetLogy();
        setStyleTopPanel(hKstarSpectraStat, hKstarSpectraStat, hKstarSpectraSyst, pad1Size, 3e-7, 8e-1);
        hKstarSpectraStat->GetXaxis()->SetRangeUser(-1, 15);
        hKstarSpectraStat->Draw("pe");
        hKstarSpectraSyst->Draw("e2 same");

        TF1 *fitFcnKstar = new TF1("fitFcnKstar", ResonanceShapeGeneralized, 0.0, 15.0, 7);

        fitFcnKstar->FixParameter(0, fitFcn->GetParameter(0));
        fitFcnKstar->FixParameter(1, fitFcn->GetParameter(1));
        fitFcnKstar->FixParameter(2, fitFcnProton->GetParameter(0));
        fitFcnKstar->FixParameter(3, fitFcnProton->GetParameter(1));

        fitFcnKstar->FixParameter(4, 1.0); // One strange quark
        fitFcnKstar->FixParameter(5, 1.0); // One light quark
        fitFcnKstar->SetParameter(6, 1.0); // Normalization

        hKstarSpectraSyst->Fit(fitFcnKstar, "Q0ERN");
        hKstarSpectraSyst->Fit(fitFcnKstar, "ERSN");

        fitFcnKstar->SetLineColor(kRed);
        fitFcnKstar->Draw("SAME");
        DrawFitLegend(hKstarSpectraStat, "K*^{0} (q#bar{s})", fitFcnKstar);

        cKstarSpectra->cd(2);
        TH1F *hRatioKstar = (TH1F *)hKstarSpectraStat->Clone("hRatioKstar");
        hRatioKstar->GetXaxis()->SetRangeUser(-1, 15);
        for (int i = 1; i <= hKstarSpectraStat->GetNbinsX(); ++i)
        {
            double binContent = hKstarSpectraStat->GetBinContent(i);
            double binError = hKstarSpectraSyst->GetBinError(i);
            double xValue = hKstarSpectraStat->GetBinCenter(i);
            double fitValue = fitFcnKstar->Eval(xValue);
            hRatioKstar->SetBinContent(i, binContent / fitValue);
            hRatioKstar->SetBinError(i, binError / fitValue);
        }
        setStyleBottomPanel(hRatioKstar, pad2Size, 0.0, 2.15);
        hRatioKstar->Draw("pe");

        TLine *lineKstar = new TLine(0, 1, 15, 1);
        lineKstar->SetLineColor(kBlack);
        lineKstar->SetLineStyle(2);
        lineKstar->Draw("same");
        cKstarSpectra->SaveAs("KstarSpectraEVC_Fit.png");

        TCanvas *cLambdaSpectra = new TCanvas("cLambdaSpectra", "Lambda Spectra", 720, 720);
        SetCanvasStyle(cLambdaSpectra, 0.16, 0.06, 0.06, 0.13);
        canvas_style(cLambdaSpectra, pad1Size, pad2Size);
        cLambdaSpectra->cd(1);
        gPad->SetLogy();
        TH1F *hLambdaFrame = new TH1F("hLambdaFrame", "Lambda Spectra", 100, 0, 11);
        setStyleTopPanel(hLambdaFrame, hLambdaSpectraStat, hLambdaSpectraSyst, pad1Size, 2e-6, 8e-1);
        hLambdaFrame->Draw();
        hLambdaSpectraStat->Draw("pe same");
        hLambdaSpectraSyst->Draw("e2 same");

        TF1 *fitFcnLambda = new TF1("fitFcnLambda", ResonanceShapeGeneralized, 0, 10.0, 7);
        fitFcnLambda->FixParameter(0, fitFcn->GetParameter(0));
        fitFcnLambda->FixParameter(1, fitFcn->GetParameter(1));
        fitFcnLambda->FixParameter(2, fitFcnProton->GetParameter(0));
        fitFcnLambda->FixParameter(3, fitFcnProton->GetParameter(1));

        fitFcnLambda->FixParameter(4, 1.0); // One strange quark
        fitFcnLambda->FixParameter(5, 2.0); // two light quarks
        fitFcnLambda->SetParameter(6, 1.0); // Normalization
        hLambdaSpectraSyst->Fit(fitFcnLambda, "Q0ERN");
        hLambdaSpectraSyst->Fit(fitFcnLambda, "ERSN");
        fitFcnLambda->SetLineColor(kRed);
        fitFcnLambda->Draw("same");
        DrawFitLegend(hLambdaSpectraStat, "#Lambda (qqs)", fitFcnLambda);

        cLambdaSpectra->cd(2);
        TH1F *hRatioLambda = (TH1F *)hLambdaSpectraStat->Clone("hRatioLambda");
        hRatioLambda->GetXaxis()->SetRangeUser(0, 11);
        for (int i = 1; i <= hLambdaSpectraStat->GetNbinsX(); ++i)
        {
            double binContent = hLambdaSpectraStat->GetBinContent(i);
            double binError = hLambdaSpectraSyst->GetBinError(i);
            double xValue = hLambdaSpectraStat->GetBinCenter(i);
            double fitValue = fitFcnLambda->Eval(xValue);
            hRatioLambda->SetBinContent(i, binContent / fitValue);
            hRatioLambda->SetBinError(i, binError / fitValue);
        }
        setStyleBottomPanel(hRatioLambda, pad2Size, 0.0, 2.15);
        hRatioLambda->Draw("pe");

        TLine *lineLambda = new TLine(0, 1, 11, 1);
        lineLambda->SetLineColor(kBlack);
        lineLambda->SetLineStyle(2);
        lineLambda->Draw("same");
        cLambdaSpectra->SaveAs("LambdaSpectraEVC_Fit.png");

        TCanvas *cXiSpectra = new TCanvas("cXiSpectra", "Xi Spectra", 720, 720);
        SetCanvasStyle(cXiSpectra, 0.16, 0.06, 0.06, 0.13);
        canvas_style(cXiSpectra, pad1Size, pad2Size);
        cXiSpectra->cd(1);
        gPad->SetLogy();
        TH1F *hXiFrame = new TH1F("hXiFrame", "Xi Spectra", 100, 0, 8);
        setStyleTopPanel(hXiFrame, hXiSpectraStat, hXiSpectraSyst, pad1Size, 2e-6, 9e-2);
        hXiFrame->Draw();
        hXiSpectraStat->Draw("pe same");
        hXiSpectraSyst->Draw("e2 same");

        TF1 *fitFcnXi = new TF1("fitFcnXi", ResonanceShapeGeneralized, 0, 7.0, 9);
        fitFcnXi->FixParameter(0, fitFcn->GetParameter(0));
        fitFcnXi->FixParameter(1, fitFcn->GetParameter(1));
        fitFcnXi->FixParameter(2, fitFcnProton->GetParameter(0));
        fitFcnXi->FixParameter(3, fitFcnProton->GetParameter(1));

        fitFcnXi->FixParameter(4, 2.0); // Two strange quarks
        fitFcnXi->FixParameter(5, 1.0); // One light quark
        fitFcnXi->SetParameter(6, 1.0); // Normalization
        hXiSpectraSyst->Fit(fitFcnXi, "Q0ERN");
        hXiSpectraSyst->Fit(fitFcnXi, "ERSN");
        fitFcnXi->SetLineColor(kRed);
        fitFcnXi->Draw("same");
        DrawFitLegend(hXiSpectraStat, "#Xi (qss)", fitFcnXi);

        cXiSpectra->cd(2);
        TH1F *hRatioXi = (TH1F *)hXiSpectraStat->Clone("hRatioXi");
        hRatioXi->GetXaxis()->SetRangeUser(0, 8);
        for (int i = 1; i <= hXiSpectraStat->GetNbinsX(); ++i)
        {
            double binContent = hXiSpectraStat->GetBinContent(i);
            double binError = hXiSpectraSyst->GetBinError(i);
            double xValue = hXiSpectraStat->GetBinCenter(i);
            double fitValue = fitFcnXi->Eval(xValue);
            hRatioXi->SetBinContent(i, binContent / fitValue);
            hRatioXi->SetBinError(i, binError / fitValue);
        }
        setStyleBottomPanel(hRatioXi, pad2Size, 0.0, 2.15);
        hRatioXi->Draw("pe");

        TLine *lineXi = new TLine(0, 1, 8, 1);
        lineXi->SetLineColor(kBlack);
        lineXi->SetLineStyle(2);
        lineXi->Draw("same");
        cXiSpectra->SaveAs("XiSpectraEVC_Fit.png");

        TCanvas *cOmegaSpectra = new TCanvas("cOmegaSpectra", "Omega Spectra", 720, 720);
        SetCanvasStyle(cOmegaSpectra, 0.16, 0.06, 0.06, 0.13);
        canvas_style(cOmegaSpectra, pad1Size, pad2Size);
        cOmegaSpectra->cd(1);
        gPad->SetLogy();
        TH1D *hFrameOmega = new TH1D("hFrameOmega", "hFrameOmega", 100, 0, 10);
        setStyleTopPanel(hFrameOmega, hOmegaSpectraStat, hOmegaSpectraSyst, pad1Size, 7e-7, 8e-3);
        hFrameOmega->GetXaxis()->SetRangeUser(0, 6);
        hFrameOmega->Draw();
        hOmegaSpectraStat->Draw("pe same");
        hOmegaSpectraSyst->Draw("e2 same");

        TF1 *fitFcnOmega = new TF1("fitFcnOmega", ResonanceShapeFromMeson, 0.0, 6.0, 5);
        double parametersOmega[] = {fitFcn->GetParameter(0), fitFcn->GetParameter(1), 0.892, 1.0, 3};
        fitFcnOmega->FixParameter(0, parametersOmega[0]);
        fitFcnOmega->FixParameter(1, parametersOmega[1]);
        fitFcnOmega->FixParameter(2, parametersOmega[2]);
        fitFcnOmega->SetParameter(3, 1.0); // Normalization factor
        fitFcnOmega->FixParameter(4, parametersOmega[4]);
        fitFcnOmega->SetNpx(5000);
        hOmegaSpectraSyst->Fit(fitFcnOmega, "Q0ERN");
        hOmegaSpectraSyst->Fit(fitFcnOmega, "ERSN");
        fitFcnOmega->SetLineColor(kRed);
        fitFcnOmega->Draw("same");
        DrawFitLegend(hOmegaSpectraStat, "#Omega (sss)", fitFcnOmega);

        cOmegaSpectra->cd(2);
        TH1F *hRatioOmega = (TH1F *)hOmegaSpectraStat->Clone("hRatioOmega");
        for (int i = 1; i <= hOmegaSpectraStat->GetNbinsX(); ++i)
        {
            double binContent = hOmegaSpectraStat->GetBinContent(i);
            double binError = hOmegaSpectraSyst->GetBinError(i);
            double xValue = hOmegaSpectraStat->GetBinCenter(i);
            double fitValue = fitFcnOmega->Eval(xValue);
            hRatioOmega->SetBinContent(i, binContent / fitValue);
            hRatioOmega->SetBinError(i, binError / fitValue);
        }
        TH1D *hFrameRatioOmega = new TH1D("hFrameRatioOmega", "hFrameRatioOmega", 100, 0, 10);
        setStyleBottomPanel(hFrameRatioOmega, pad2Size, 0, 2.15);
        hFrameRatioOmega->GetXaxis()->SetRangeUser(0, 6);
        hFrameRatioOmega->Draw();
        hRatioOmega->Draw("pe same");

        TLine *lineOmega = new TLine(0, 1, 6.0, 1);
        lineOmega->SetLineColor(kBlack);
        lineOmega->SetLineStyle(2);
        lineOmega->Draw("same");
        cOmegaSpectra->SaveAs("OmegaSpectraEVC_Fit.png");

        TFile *fXiStarSigmaRun2 = OpenFile(pathHEPdat + "/pp13TeV_XiStar_Sigma.root");
        TH1F *hSigma = GetHisto<TH1F>(fXiStarSigmaRun2, "sigma1385plus pT spectrum in VII+VIII V0M mult class/Hist1D_y1");
        TH1F *hSigmaStat = GetHisto<TH1F>(fXiStarSigmaRun2, "sigma1385plus pT spectrum in VII+VIII V0M mult class/Hist1D_y1_e1");
        TH1F *hSigmaSyst = GetHisto<TH1F>(fXiStarSigmaRun2, "sigma1385plus pT spectrum in VII+VIII V0M mult class/Hist1D_y1_e2");
        TH1F *SigmaMinus = GetHisto<TH1F>(fXiStarSigmaRun2, "sigma1385minus pT spectrum in VII+VIII V0M mult class/Hist1D_y1");
        TH1F *SigmaMinusStat = GetHisto<TH1F>(fXiStarSigmaRun2, "sigma1385minus pT spectrum in VII+VIII V0M mult class/Hist1D_y1_e1");
        TH1F *SigmaMinusSyst = GetHisto<TH1F>(fXiStarSigmaRun2, "sigma1385minus pT spectrum in VII+VIII V0M mult class/Hist1D_y1_e2");
        hSigma->Add(SigmaMinus);
        hSigmaStat->Add(SigmaMinusStat);
        hSigmaSyst->Add(SigmaMinusSyst);
        SetSpectrumErrors(hSigma, hSigmaStat, hSigmaSyst);

        TH1F *hSigmaRatioToMB = GetHisto<TH1F>(fXiStarSigmaRun2, "sigma1385p pT spectrum ratio to MB in VII+VIII V0M mult class/Hist1D_y1");
        TH1F *hSigmaRatioToMBStat = GetHisto<TH1F>(fXiStarSigmaRun2, "sigma1385p pT spectrum ratio to MB in VII+VIII V0M mult class/Hist1D_y1_e1");
        TH1F *hSigmaRatioToMBSyst = GetHisto<TH1F>(fXiStarSigmaRun2, "sigma1385p pT spectrum ratio to MB in VII+VIII V0M mult class/Hist1D_y1_e2");
        TH1F *SigmaMinusRatioToMB = GetHisto<TH1F>(fXiStarSigmaRun2, "sigma1385n pT spectrum ratio to MB in VII+VIII V0M mult class/Hist1D_y1");
        TH1F *SigmaMinusRatioToMBStat = GetHisto<TH1F>(fXiStarSigmaRun2, "sigma1385n pT spectrum ratio to MB in VII+VIII V0M mult class/Hist1D_y1_e1");
        TH1F *SigmaMinusRatioToMBSyst = GetHisto<TH1F>(fXiStarSigmaRun2, "sigma1385n pT spectrum ratio to MB in VII+VIII V0M mult class/Hist1D_y1_e2");
        hSigmaRatioToMB->Add(SigmaMinusRatioToMB);
        hSigmaRatioToMBStat->Add(SigmaMinusRatioToMBStat);
        hSigmaRatioToMBSyst->Add(SigmaMinusRatioToMBSyst);
        SetSpectrumErrors(hSigmaRatioToMB, hSigmaRatioToMBStat, hSigmaRatioToMBSyst);

        hSigmaStat->Divide(hSigmaRatioToMBStat);
        hSigmaSyst->Divide(hSigmaRatioToMBSyst);

        TH1F *hXiStar = GetHisto<TH1F>(fXiStarSigmaRun2, "xi1530zero pT spectrum in VII+VIII V0M mult class/Hist1D_y1");
        TH1F *hXiStarStat = GetHisto<TH1F>(fXiStarSigmaRun2, "xi1530zero pT spectrum in VII+VIII V0M mult class/Hist1D_y1_e1");
        TH1F *hXiStarSyst = GetHisto<TH1F>(fXiStarSigmaRun2, "xi1530zero pT spectrum in VII+VIII V0M mult class/Hist1D_y1_e2");
        SetSpectrumErrors(hXiStar, hXiStarStat, hXiStarSyst);

        TH1F *hXiStarRatioToMB = GetHisto<TH1F>(fXiStarSigmaRun2, "xi1530zero pT spectrum ratio to MB in VII+VIII V0M mult class/Hist1D_y1");
        TH1F *hXiStarRatioToMBStat = GetHisto<TH1F>(fXiStarSigmaRun2, "xi1530zero pT spectrum ratio to MB in VII+VIII V0M mult class/Hist1D_y1_e1");
        TH1F *hXiStarRatioToMBSyst = GetHisto<TH1F>(fXiStarSigmaRun2, "xi1530zero pT spectrum ratio to MB in VII+VIII V0M mult class/Hist1D_y1_e2");
        SetSpectrumErrors(hXiStarRatioToMB, hXiStarRatioToMBStat, hXiStarRatioToMBSyst);

        hXiStarStat->Divide(hXiStarRatioToMBStat);
        hXiStarSyst->Divide(hXiStarRatioToMBSyst);

        TCanvas *cSigmaSpectra = new TCanvas("cSigmaSpectra", "Sigma Spectra", 720, 720);
        SetCanvasStyle(cSigmaSpectra, 0.16, 0.06, 0.06, 0.13);
        canvas_style(cSigmaSpectra, pad1Size, pad2Size);
        cSigmaSpectra->cd(1);
        gPad->SetLogy();
        TH1F *hSigmaFrame = new TH1F("hSigmaFrame", "Sigma Spectra", 100, 0, 10);
        setStyleTopPanel(hSigmaFrame, hSigmaStat, hSigmaSyst, pad1Size, 3e-7, 8e-1);
        hSigmaFrame->GetXaxis()->SetRangeUser(0, 8);
        hSigmaFrame->Draw();
        hSigmaFrame->Draw("pe same");
        hSigmaSyst->Draw("e2 same");

        TF1 *fitFcnSigma = new TF1("fitFcnSigma", ResonanceShapeGeneralized, 0.0, 10.0, 7);
        fitFcnSigma->FixParameter(0, fitFcn->GetParameter(0));
        fitFcnSigma->FixParameter(1, fitFcn->GetParameter(1));
        fitFcnSigma->FixParameter(2, fitFcnProton->GetParameter(0));
        fitFcnSigma->FixParameter(3, fitFcnProton->GetParameter(1));
        fitFcnSigma->FixParameter(4, 1.0); // One strange quark
        fitFcnSigma->FixParameter(5, 2.0); // two light quarks
        fitFcnSigma->SetParameter(6, 1.0); // Normalization
        hSigmaSyst->Fit(fitFcnSigma, "Q0ERN");
        hSigmaSyst->Fit(fitFcnSigma, "ERSN");
        fitFcnSigma->SetLineColor(kRed);
        fitFcnSigma->Draw("SAME");
        DrawFitLegend(hSigmaStat, "#Sigma (1385) (qqs)", fitFcnSigma);

        cSigmaSpectra->cd(2);
        TH1F *hRatioSigma = (TH1F *)hSigmaStat->Clone("hRatioSigma");
        for (int i = 1; i <= hSigmaStat->GetNbinsX(); ++i)
        {
            double binContent = hSigmaStat->GetBinContent(i);
            double binError = hSigmaSyst->GetBinError(i);
            double xValue = hSigmaStat->GetBinCenter(i);
            double fitValue = fitFcnSigma->Eval(xValue);
            hRatioSigma->SetBinContent(i, binContent / fitValue);
            hRatioSigma->SetBinError(i, binError / fitValue);
        }
        TH1F *hFrameRatioSigma = new TH1F("hFrameRatioSigma", "hFrameRatioSigma", 100, 0, 10);
        setStyleBottomPanel(hFrameRatioSigma, pad2Size, 0, 2.15);
        hFrameRatioSigma->GetXaxis()->SetRangeUser(0, 8);
        hFrameRatioSigma->Draw();
        hRatioSigma->Draw("pe same");

        TLine *lineSigma = new TLine(0, 1, 8, 1);
        lineSigma->SetLineColor(kBlack);
        lineSigma->SetLineStyle(2);
        lineSigma->Draw("same");
        cSigmaSpectra->SaveAs("SigmaSpectraEVC_Fit.png");

        TCanvas *cXiStarSpectra = new TCanvas("cXiStarSpectra", "XiStar Spectra", 720, 720);
        SetCanvasStyle(cXiStarSpectra, 0.16, 0.06, 0.06, 0.13);
        canvas_style(cXiStarSpectra, pad1Size, pad2Size);
        cXiStarSpectra->cd(1);
        gPad->SetLogy();
        TH1F *hXiStarFrame = new TH1F("hXiStarFrame", "XiStar Spectra", 100, 0, 10);
        setStyleTopPanel(hXiStarFrame, hXiStarStat, hXiStarSyst, pad1Size, 3e-7, 8e-1);
        hXiStarFrame->GetXaxis()->SetRangeUser(0, 10);
        hXiStarFrame->Draw();
        hXiStarStat->Draw("pe same");
        hXiStarSyst->Draw("e2 same");

        TF1 *fitFcnXiStar = new TF1("fitFcnXiStar", ResonanceShapeGeneralized, 0.0, 9.0, 7);
        fitFcnXiStar->FixParameter(0, fitFcn->GetParameter(0));
        fitFcnXiStar->FixParameter(1, fitFcn->GetParameter(1));
        fitFcnXiStar->FixParameter(2, fitFcnProton->GetParameter(0));
        fitFcnXiStar->FixParameter(3, fitFcnProton->GetParameter(1));
        fitFcnXiStar->FixParameter(4, 2.0); // Two strange quarks
        fitFcnXiStar->FixParameter(5, 1.0); // One light quark
        fitFcnXiStar->SetParameter(6, 1.0); // Normalization
        hXiStarSyst->Fit(fitFcnXiStar, "Q0ERN");
        hXiStarSyst->Fit(fitFcnXiStar, "ERSN");
        fitFcnXiStar->SetLineColor(kRed);
        fitFcnXiStar->Draw("SAME");
        DrawFitLegend(hXiStarStat, "#Xi^{*}(1530)^{0} (qss)", fitFcnXiStar);

        cXiStarSpectra->cd(2);
        TH1F *hRatioXiStar = (TH1F *)hXiStarStat->Clone("hRatioXiStar");
        for (int i = 1; i <= hXiStarStat->GetNbinsX(); ++i)
        {
            double binContent = hXiStarStat->GetBinContent(i);
            double binError = hXiStarSyst->GetBinError(i);
            double xValue = hXiStarStat->GetBinCenter(i);
            double fitValue = fitFcnXiStar->Eval(xValue);
            hRatioXiStar->SetBinContent(i, binContent / fitValue);
            hRatioXiStar->SetBinError(i, binError / fitValue);
        }
        TH1F *hFrameRatioXiStar = new TH1F("hFrameRatioXiStar", "hFrameRatioXiStar", 100, 0, 10);
        setStyleBottomPanel(hFrameRatioXiStar, pad2Size, 0, 2.15);
        hFrameRatioXiStar->GetXaxis()->SetRangeUser(0, 8);
        hFrameRatioXiStar->Draw();
        hRatioXiStar->Draw("pe same");

        TLine *lineXiStar = new TLine(0, 1, 8, 1);
        lineXiStar->SetLineColor(kBlack);
        lineXiStar->SetLineStyle(2);
        lineXiStar->Draw("same");
        cXiStarSpectra->SaveAs("XiStarSpectraEVC_Fit.png");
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

template <typename T>
void SetSpectrumErrors(T *hSpectrum, T *hStat, T *hSyst)
{
    if (!hSpectrum || !hStat || !hSyst)
    {
        std::cerr << "Error: One or more histograms are nullptr!" << std::endl;
        return;
    }

    int totalBins = hSpectrum->GetNbinsX();

    if (hStat->GetNbinsX() != totalBins ||
        hSyst->GetNbinsX() != totalBins)
    {
        std::cerr << "Error: Histogram bin mismatch!" << std::endl;
        return;
    }

    for (int i = 1; i <= totalBins; ++i)
    {

        double binContent = hSpectrum->GetBinContent(i);

        double binErrorStat = hStat->GetBinContent(i);
        double binErrorSyst = hSyst->GetBinContent(i);

        hStat->SetBinContent(i, binContent);
        hSyst->SetBinContent(i, binContent);

        hStat->SetBinError(i, binErrorStat);
        hSyst->SetBinError(i, binErrorSyst);
    }
}
