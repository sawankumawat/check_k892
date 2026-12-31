#include <TCanvas.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <cmath>
#include <iostream>
#include <vector>
#include <iomanip>

double calcRMSDeviation(double defaultVal, const std::vector<double> &variations)
{
    double sumSq = 0.0;
    for (double v : variations)
    {
        double dev = defaultVal - v;
        sumSq += dev * dev;
    }
    return std::sqrt(sumSq / variations.size());
}

void systematics()
{
    // Default mass (GeV/c^2)
    double defaultMass = 2.68986;

    // Correlated groups of variations (GeV/c^2)
    std::vector<double> deltaMVars = {
        2.69044, // SquareDeltaMCut_5MeV
        2.68417, // DeltaM_4MeV
        2.69005, // DeltaM_6MeV
        2.69062  // DeltaM_8MeV
    };

    std::vector<double> fitRangeVars = {
        2.68951, // FitRangeVar_2p5to2p9
        2.68948, // FitRangeVar_2p42to2p82
        2.69045  // FitRangeVar_2p50to2p96

    };

    std::vector<double> fitFuncVars = {
        2.68865, // FitFunc_Cheby3
        2.68851, // FitFunc_pol3
        2.68972  // FitFunc_expol4
    };

    std::vector<double> rebinVars = {
        2.69058, // Rebin6
        2.69008  // Rebin8
    };

    // Single uncorrelated variation (GeV/c^2)
    double ptRangeVar = 2.69167; // pT range (from pol0 fit)

    // Calculate individual systematic uncertainties (GeV/c^2)
    double rms1 = calcRMSDeviation(defaultMass, deltaMVars);
    double rms2 = calcRMSDeviation(defaultMass, fitRangeVars);
    double rms3 = calcRMSDeviation(defaultMass, fitFuncVars);
    double var4 = std::fabs(defaultMass - ptRangeVar);
    double rms5 = calcRMSDeviation(defaultMass, rebinVars);

        // Total systematic uncertainty (quadrature sum)
        double totalSys = std::sqrt(rms1 * rms1 + rms2 * rms2 + rms3 * rms3 + var4 * var4 + rms5 * rms5);

    // Convert to percentage relative to default mass
    std::vector<double> sysAbs = {rms1, rms2, rms3, var4};
    std::vector<double> sysPct = {
        (rms1 / defaultMass) * 100.0,
        (rms2 / defaultMass) * 100.0,
        (rms3 / defaultMass) * 100.0,
        (var4 / defaultMass) * 100.0,
        (rms5 / defaultMass) * 100};
    double totalPct = (totalSys / defaultMass) * 100.0;

    std::vector<const char *> labels = {
        "#DeltaM Cut",
        "Fit Range",
        "Fit Function",
        "p_{T} Range",
        "Rebin"};

    // Print summary table
    std::cout << "-------------------------------------------------------------\n";
    for (size_t i = 0; i < labels.size(); ++i)
    {
        std::cout << labels[i] << ": "
                  << sysAbs[i] << " GeV/c^2 (" << sysAbs[i] * 1000.0 << " MeV/c^2)  ->  "
                  << sysPct[i] << "%\n";
    }
    std::cout << "Total Systematic: "
              << totalSys << " GeV/c^2 (" << totalSys * 1000.0 << " MeV/c^2)  ->  "
              << totalPct << "%\n";
    std::cout << "-------------------------------------------------------------\n";

    // Plotting
    gStyle->SetOptStat(0);
    TCanvas *c1 = new TCanvas("c1", "Mass Systematic Uncertainty", 800, 550);
    c1->SetLeftMargin(0.14);
    c1->SetBottomMargin(0.14);
    // c1->SetGridy();

    TH1F *hSys = new TH1F("hSys",
                          "Systematic Uncertainty Contributions to Mass;Systematic Variation Source;Relative Systematic Uncertainty (%)",
                          5, 0, 5);

    for (int i = 0; i < 5; ++i)
    {
        hSys->SetBinContent(i + 1, sysPct[i]);
        hSys->GetXaxis()->SetBinLabel(i + 1, labels[i]);
    }

    hSys->SetFillColor(kAzure - 4);
    hSys->SetLineColor(kBlack);
    hSys->SetBarWidth(0.6);
    hSys->SetBarOffset(0.2);
    hSys->GetXaxis()->SetLabelSize(0.045);
    hSys->GetYaxis()->SetTitleOffset(1.3);
    hSys->SetMinimum(0.0);
    hSys->SetMaximum(totalPct * 1.25);
    hSys->Draw("BAR");

    // Draw reference line for total systematic uncertainty
    TLine *lineTotal = new TLine(0, totalPct, 4, totalPct);
    lineTotal->SetLineColor(kRed + 1);
    lineTotal->SetLineStyle(2);
    lineTotal->SetLineWidth(2);
    lineTotal->Draw("same");

    // Add value labels above each bar
    TLatex tex;
    tex.SetTextAlign(21);
    tex.SetTextSize(0.035);
    for (int i = 0; i < 5; ++i)
    {
        tex.DrawLatex(i + 0.5, sysPct[i] + 0.004, Form("%.4f%%", sysPct[i]));
    }

    TLegend *leg = new TLegend(0.25, 0.78, 0.65, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.035);
    // leg->SetNColumns(2);
    leg->AddEntry(lineTotal, Form("Total Systematic (%.4f%%)", totalPct), "l");
    leg->AddEntry((TObject *)0, Form("#bf{Mass} = %.2f #pm %.2f (stat.) #pm %.2f (syst.) MeV/c^{2}", defaultMass * 1000.0, 3.79989, totalSys * 1000.0), "");
    leg->Draw();

    // c1->SaveAs("mass_systematic_uncertainty_pct.pdf");
    // c1->SaveAs("mass_systematic_uncertainty_pct.png");

    // Add inside mass_systematics() after printing the individual contributions:
    double defaultStatErr = 0.00379989; // GeV/c^2

    std::cout << std::fixed << std::setprecision(2);
    std::cout << "Mass = " << defaultMass * 1000.0 << " +/- " << defaultStatErr * 1000.0
              << " (stat.) +/- " << totalSys * 1000.0 << " (syst. from signal extraction) MeV/c^2\n";
}