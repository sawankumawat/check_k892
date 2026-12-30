#include <iostream>
#include <vector>
#include <cmath>
#include <limits>
#include <TRandom3.h>
#include <TGraph.h>
#include <TLine.h>
#include <TSystem.h>
#include <Math/MinimizerOptions.h>
#include "../src/style.h"

TFile *OpenFile(const string &path);
template <typename T>
T *GetHisto(TFile *f, const std::string &name);

// Double_t expPol3(Double_t *x, Double_t *par)
// {
//     return (pow(x[0], par[0])) * TMath::Exp(par[1] * x[0] + par[2] * x[0] * x[0] + par[3] * x[0] * x[0] * x[0]);
// }

Double_t expPol3(Double_t *x, Double_t *par)
{
    const double u = (x[0] - 2.66) / 0.24; // maps [2.42, 2.90] -> [-1, 1]
    return TMath::Exp(par[0] + par[1] * u + par[2] * u * u + par[3] * u * u * u);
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

//======================================================================
// Gross-Vitells Look-Elsewhere Effect utilities
//======================================================================

struct GVScanResult
{
    std::vector<double> masses;
    std::vector<double> qValues;
    double qMax = 0.0;
    double massAtMax = 0.0;
    double minNllB = 0.0;
    double bkgPar[4] = {0., 0., 0., 0.};
    bool valid = false;
};

// Perform a one-dimensional mass scan.
// At each mass: fix the signal mass and detector resolution; profile
// signal yield, intrinsic width, and the four background parameters.
GVScanResult RunGVMassScan(TH1D *h, double resolution,
                           const double *initialBkgPars,
                           double scanMin, double scanMax, double scanStep,
                           const TString &tag,
                           double prefitBkgNll = std::numeric_limits<double>::quiet_NaN())
{
    GVScanResult out;
    if (!h || resolution <= 0.0 || scanStep <= 0.0)
        return out;

    auto isFitGood = [](const TFitResultPtr &r, int status)
    {
        return r.Get() && std::isfinite(r->MinFcnValue()) &&
               (status == 0 || (status == 1 && r->Edm() < 1e-4 && r->CovMatrixStatus() >= 2));
    };

    // The GV procedure performs O(N_toys x N_mass_points) fits.
    // Suppress per-fit Minuit output; explicit progress messages are printed below.
    ROOT::Math::MinimizerOptions::SetDefaultPrintLevel(-1);

    // For the observed data, the main macro has already performed the
    // background-only likelihood fit over FIT_MIN..FIT_MAX. Reuse that
    // exact minimum instead of repeating a numerically ill-conditioned fit.
    // This is valid only when the GV scan range equals the original B-only
    // fit range and the same likelihood/bin-integration options were used.
    if (std::isfinite(prefitBkgNll))
    {
        out.minNllB = prefitBkgNll;
        for (int ip = 0; ip < 4; ++ip)
            out.bkgPar[ip] = initialBkgPars[ip];
    }
    else
    {
        TString bName = Form("gv_bonly_%s", tag.Data());
        TF1 *fB = new TF1(bName, expPol3, scanMin, scanMax, 4);
        for (int ip = 0; ip < 4; ++ip)
            fB->SetParameter(ip, initialBkgPars[ip]);

        // Retry with a more robust minimizer strategy if the first attempt
        // does not converge. Keep the likelihood and integral options identical.
        ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(50000);
        ROOT::Math::MinimizerOptions::SetDefaultStrategy(1);
        ROOT::Math::MinimizerOptions::SetDefaultPrintLevel(-1);
        TFitResultPtr rB = h->Fit(fB, "LIRQ0S");
        int bStatus = rB.Get() ? int(rB) : -999;
        if (!isFitGood(rB, bStatus))
        {
            std::cout << "[GV] B-only fit retry for " << tag
                      << ", first status = " << bStatus << std::endl;
            for (int ip = 0; ip < 4; ++ip)
                fB->SetParameter(ip, initialBkgPars[ip]);
            rB = h->Fit(fB, "LIRQ0S");
            bStatus = rB.Get() ? int(rB) : -999;
        }

        if (!isFitGood(rB, bStatus))
        {
            std::cout << "[GV] Background-only fit failed for " << tag
                      << " (ROOT status=" << bStatus << ")" << std::endl;
            if (rB.Get())
                std::cout << "     MinFcnValue=" << rB->MinFcnValue()
                          << ", EDM=" << rB->Edm()
                          << ", CovMatrixStatus=" << rB->CovMatrixStatus() << std::endl;
            delete fB;
            return out;
        }

        out.minNllB = rB->MinFcnValue();
        for (int ip = 0; ip < 4; ++ip)
            out.bkgPar[ip] = fB->GetParameter(ip);
        delete fB;
    }

    int nSteps = static_cast<int>(std::floor((scanMax - scanMin) / scanStep + 0.5));
    int fitCounter = 0;

    for (int im = 0; im <= nSteps; ++im)
    {
        if (tag == "data" && (im % 10 == 0 || im == nSteps))
            std::cout << "[GV] Observed scan point " << im + 1 << "/" << nSteps + 1
                      << " at m=" << scanMin + im * scanStep << " GeV/c^2" << std::endl;

        const double massHyp = scanMin + im * scanStep;
        TString sName = Form("gv_sb_%s_%d", tag.Data(), im);

        TF1 *fSB = new TF1(sName, VoigtExpol, scanMin, scanMax, 8);
        fSB->SetParNames("SignalYield", "Mass", "Resolution", "Width",
                         "p0", "p1", "p2", "p3");

        // Starting values
        fSB->SetParameter(0, 1.0);
        fSB->SetParameter(1, massHyp);
        fSB->SetParameter(2, resolution);
        fSB->SetParameter(3, 0.020);

        for (int ip = 0; ip < 4; ++ip)
            fSB->SetParameter(4 + ip, out.bkgPar[ip]);

        // Physical/statistical constraints and fixed scan parameters
        fSB->SetParLimits(0, 0.0, 1.0e7);
        fSB->FixParameter(1, massHyp);
        fSB->FixParameter(2, resolution);
        fSB->SetParLimits(3, 0.008, 0.080);

        TFitResultPtr rSB = h->Fit(fSB, "LRQ0S");
        int sbStatus = rSB.Get() ? int(rSB) : -999;
        if (!isFitGood(rSB, sbStatus))
        {
            // Retry failed mass points with the robust minimizer strategy.
            ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(50000);
            ROOT::Math::MinimizerOptions::SetDefaultStrategy(1);
            ROOT::Math::MinimizerOptions::SetDefaultPrintLevel(-1);
            rSB = h->Fit(fSB, "LRQ0S");
            sbStatus = rSB.Get() ? int(rSB) : -999;
        }
        if (isFitGood(rSB, sbStatus))
        {
            double q = 2.0 * (out.minNllB - rSB->MinFcnValue());
            if (q < 0.0)
                q = 0.0;

            out.masses.push_back(massHyp);
            out.qValues.push_back(q);

            if (q > out.qMax)
            {
                out.qMax = q;
                out.massAtMax = massHyp;
            }
            ++fitCounter;
        }
        else
        {
            // Preserve scan-grid indexing: failed fits are represented by q=0.
            out.masses.push_back(massHyp);
            out.qValues.push_back(std::numeric_limits<double>::quiet_NaN());
        }

        delete fSB;
    }

    // delete fB;
    out.valid = (fitCounter > 0 && out.masses.size() > 1);
    return out;
}

// Count upward threshold crossings, using linear interpolation only for
// locating the crossing (the crossing count itself is integer-valued).
int CountUpcrossings(const std::vector<double> &q, double threshold)
{
    int nUp = 0;
    for (size_t i = 1; i < q.size(); ++i)
    {
        if (std::isfinite(q[i - 1]) && std::isfinite(q[i]) &&
            q[i - 1] < threshold && q[i] >= threshold)
            ++nUp;
    }
    return nUp;
}

double OneSidedPFromQ(double q)
{
    if (q <= 0.0)
        return 0.5;
    return 0.5 * TMath::Erfc(TMath::Sqrt(q / 2.0));
}

double SignificanceFromP(double p)
{
    if (p <= 0.0)
        return 99.0;
    if (p >= 0.5)
        return 0.0;
    return TMath::NormQuantile(1.0 - p);
}

// Main Gross-Vitells routine. Toys are generated from the fitted
// background-only model and scanned using exactly the same test statistic.
void RunGrossVitells(TH1D *hData, double resolution,
                     TF1 *fittedBackground,
                     double scanMin = 2.42, double scanMax = 2.90,
                     double scanStep = 0.008, int nToys = 10,
                     unsigned int seed = 12345,
                     TString outputDir = "GrossVitells_phiPhi",
                     double observedBkgNll = std::numeric_limits<double>::quiet_NaN())
{
    if (!hData || !fittedBackground || resolution <= 0.0)
    {
        std::cout << "[GV] Invalid input. Gross-Vitells calculation skipped." << std::endl;
        return;
    }

    gSystem->mkdir(outputDir, true);

    const double c0Values[] = {1.0, 2.0, 4.0};
    const int nC0 = sizeof(c0Values) / sizeof(double);

    double initialBkgPars[4];
    for (int ip = 0; ip < 4; ++ip)
        initialBkgPars[ip] = fittedBackground->GetParameter(ip);

    std::cout << "\n====================================================\n";
    std::cout << " GROSS-VITELLS LOOK-ELSEWHERE EFFECT\n";
    std::cout << "====================================================\n";
    std::cout << "[GV PATCH v2] Mass scan: " << scanMin << " to " << scanMax
              << " GeV/c^2, step = " << scanStep << " GeV/c^2\n";
    std::cout << "Number of background-only toys = " << nToys << "\n";
    std::cout << "Reference thresholds c0 = 1, 2, 4\n";
    std::cout << "Signal resolution fixed to " << resolution << " GeV/c^2\n";
    std::cout << "Signal width profiled in [0.008, 0.080] GeV/c^2\n";

    // Observed-data mass scan
    GVScanResult observed = RunGVMassScan(
        hData, resolution, initialBkgPars,
        scanMin, scanMax, scanStep, "data", observedBkgNll);

    if (!observed.valid)
    {
        std::cout << "[GV] Observed-data mass scan failed. Aborting." << std::endl;
        return;
    }

    const double qObserved = observed.qMax;
    const double pLocal = OneSidedPFromQ(qObserved);
    const double zLocal = TMath::Sqrt(qObserved);

    std::cout << "\n[GV] Observed maximum q = " << qObserved
              << " at mass = " << observed.massAtMax << " GeV/c^2\n";
    std::cout << "[GV] Local significance from mass scan = "
              << zLocal << " sigma\n";
    std::cout << "[GV] Local p-value = " << pLocal << "\n";

    // Background-only toy generation
    TRandom3 random(seed);
    std::vector<double> sumUp(nC0, 0.0);
    std::vector<double> sumUp2(nC0, 0.0);
    std::vector<int> nValidToys(nC0, 0);
    std::vector<int> allUpAtC0_1;
    std::vector<double> toyQMaxima;

    TH1D *hNUpC0_1 = new TH1D("hGV_NUp_c01", "Upcrossings per background-only toy;N_{up}(c_{0}=1);Toys", 21, -0.5, 20.5);
    TH1D *hToyQMax = new TH1D("hGV_ToyQMax", "Background-only toy maximum;max q(m);Toys", 60, 0.0, 30.0);

    // Use a clone to preserve the original histogram and its binning.
    TH1D *hToy = (TH1D *)hData->Clone("hGV_toy_template");
    hToy->SetDirectory(nullptr);

    TF1 *fToyB = new TF1("gv_toy_background", expPol3, scanMin, scanMax, 4);
    for (int ip = 0; ip < 4; ++ip)
        fToyB->SetParameter(ip, observed.bkgPar[ip]);

    int successfulToys = 0;
    for (int itoy = 0; itoy < nToys; ++itoy)
    {
        hToy->Reset("ICES");

        // Generate Poisson fluctuations around the fitted background-only
        // expectation, using the same bin-content convention as the fits.
        for (int ib = 1; ib <= hToy->GetNbinsX(); ++ib)
        {
            const double x = hToy->GetBinCenter(ib);
            if (x < scanMin || x > scanMax)
                continue;

            const double xLow = hToy->GetXaxis()->GetBinLowEdge(ib);
            const double xHigh = hToy->GetXaxis()->GetBinUpEdge(ib);
            // The fits use ROOT's "I" option, so generate the expected
            // bin count from the integral of the fitted function in that bin.
            double expected = fToyB->Integral(xLow, xHigh);
            if (!std::isfinite(expected) || expected < 0.0)
                expected = 0.0;

            const double n = random.PoissonD(expected);
            hToy->SetBinContent(ib, n);
            hToy->SetBinError(ib, (n > 0.0) ? TMath::Sqrt(n) : 1.0);
        }

        GVScanResult toyScan = RunGVMassScan(
            hToy, resolution, observed.bkgPar,
            scanMin, scanMax, scanStep, Form("toy%d", itoy));

        if (!toyScan.valid)
        {
            std::cout << "[GV] Warning: toy " << itoy
                      << " scan failed and is excluded." << std::endl;
            continue;
        }

        ++successfulToys;
        toyQMaxima.push_back(toyScan.qMax);
        hToyQMax->Fill(toyScan.qMax);

        for (int ic = 0; ic < nC0; ++ic)
        {
            const int nUp = CountUpcrossings(toyScan.qValues, c0Values[ic]);
            sumUp[ic] += nUp;
            sumUp2[ic] += static_cast<double>(nUp) * nUp;
            ++nValidToys[ic];

            if (ic == 0)
            {
                hNUpC0_1->Fill(nUp);
                allUpAtC0_1.push_back(nUp);
            }
        }

        std::cout << "[GV] Completed toy " << itoy + 1 << "/" << nToys
                  << " (qMax=" << toyScan.qMax << ")" << std::endl;

        if ((itoy + 1) % 10 == 0 || itoy == nToys - 1)
            std::cout << "[GV] Completed toy " << itoy + 1
                      << "/" << nToys << std::endl;
    }

    delete hToy;
    delete fToyB;

    if (successfulToys < 10)
    {
        std::cout << "[GV] Too few successful toys (" << successfulToys
                  << "). No reliable result can be reported." << std::endl;
        return;
    }

    // Results versus c0
    TGraph *gMeanUp = new TGraph();
    TGraph *gGlobalZ = new TGraph();
    TGraph *gGlobalP = new TGraph();

    std::cout << "\n----------------------------------------------------\n";
    std::cout << " Gross-Vitells results\n";
    std::cout << "----------------------------------------------------\n";
    std::cout << "Successful toys = " << successfulToys << "/" << nToys << "\n";
    std::cout << "Observed qmax = " << qObserved
              << ", Zlocal = " << zLocal << " sigma\n\n";

    for (int ic = 0; ic < nC0; ++ic)
    {
        const double meanUp = sumUp[ic] / nValidToys[ic];

        double variance = 0.0;
        if (nValidToys[ic] > 1)
        {
            variance = (sumUp2[ic] -
                        sumUp[ic] * sumUp[ic] / nValidToys[ic]) /
                       (nValidToys[ic] - 1);
        }
        if (variance < 0.0)
            variance = 0.0;

        const double meanUpErr = TMath::Sqrt(variance / nValidToys[ic]);
        const double exponent = -0.5 * (qObserved - c0Values[ic]);
        const double pUpcross = meanUp * TMath::Exp(exponent);
        double pGlobal = pLocal + pUpcross;

        if (pGlobal > 1.0)
            pGlobal = 1.0;

        const double zGlobal = SignificanceFromP(pGlobal);

        gMeanUp->SetPoint(ic, c0Values[ic], meanUp);
        gGlobalP->SetPoint(ic, c0Values[ic], pGlobal);
        gGlobalZ->SetPoint(ic, c0Values[ic], zGlobal);

        std::cout << "c0 = " << c0Values[ic]
                  << " : <Nup(c0)> = " << meanUp << " +/- " << meanUpErr
                  << ", p_upcross = " << pUpcross
                  << ", p_global = " << pGlobal
                  << ", Z_global = " << zGlobal << " sigma\n";
    }

    std::cout << "----------------------------------------------------\n";
    std::cout << "Use the stability across c0 = 1, 2, 4 as a diagnostic.\n";
    std::cout << "Do not quote a result if the estimates vary strongly with c0.\n";
    std::cout << "====================================================\n";

    // Plot 1: observed q(m) scan
    TGraph *gObservedQ = new TGraph();
    int observedPoint = 0;
    for (size_t i = 0; i < observed.masses.size(); ++i)
    {
        if (!std::isfinite(observed.qValues[i]))
            continue;
        gObservedQ->SetPoint(observedPoint++, observed.masses[i], observed.qValues[i]);
    }

    TCanvas *cGVScan = new TCanvas("cGVScan", "Gross-Vitells observed scan", 900, 650);
    gObservedQ->SetTitle(";M_{#phi#phi} (GeV/#it{c}^{2});q(m)");
    gObservedQ->SetLineWidth(2);
    gObservedQ->SetLineColor(kBlue + 1);
    gObservedQ->SetMarkerStyle(20);
    gObservedQ->SetMarkerSize(0.45);
    gObservedQ->Draw("AL");
    TLine *lineC1 = new TLine(scanMin, 1.0, scanMax, 1.0);
    lineC1->SetLineStyle(2);
    lineC1->SetLineColor(kGreen + 2);
    lineC1->Draw("same");
    TLine *lineC2 = new TLine(scanMin, 2.0, scanMax, 2.0);
    lineC2->SetLineStyle(2);
    lineC2->SetLineColor(kOrange + 7);
    lineC2->Draw("same");
    TLine *lineC4 = new TLine(scanMin, 4.0, scanMax, 4.0);
    lineC4->SetLineStyle(2);
    lineC4->SetLineColor(kMagenta + 1);
    lineC4->Draw("same");
    TLine *lineQMax = new TLine(observed.massAtMax, 0.0,
                                observed.massAtMax, qObserved);
    lineQMax->SetLineStyle(3);
    lineQMax->SetLineColor(kRed + 1);
    lineQMax->SetLineWidth(2);
    lineQMax->Draw("same");
    cGVScan->SaveAs(outputDir + "/GV_Observed_q_vs_Mass.png");
    cGVScan->SaveAs(outputDir + "/GV_Observed_q_vs_Mass.pdf");

    // Plot 2: upcrossing-count distribution at c0=1
    TCanvas *cUp = new TCanvas("cGVUpcrossings", "Upcrossings", 800, 600);
    hNUpC0_1->SetLineColor(kBlue + 1);
    hNUpC0_1->SetLineWidth(2);
    hNUpC0_1->Draw("hist");
    cUp->SaveAs(outputDir + "/GV_Upcrossings_c0_1.png");
    cUp->SaveAs(outputDir + "/GV_Upcrossings_c0_1.pdf");

    // Plot 3: toy maximum-q distribution
    TCanvas *cQMax = new TCanvas("cGVToyQMax", "Toy maximum q", 800, 600);
    hToyQMax->SetLineColor(kBlue + 1);
    hToyQMax->SetLineWidth(2);
    hToyQMax->Draw("hist");
    cQMax->SaveAs(outputDir + "/GV_Toy_Maximum_q.png");
    cQMax->SaveAs(outputDir + "/GV_Toy_Maximum_q.pdf");

    // Plot 4: mean upcrossings versus c0
    TCanvas *cMeanUp = new TCanvas("cGVMeanUp", "Mean upcrossings", 800, 600);
    gMeanUp->SetTitle(";Reference threshold c_{0};#LT N_{up}(c_{0}) #GT");
    gMeanUp->SetMarkerStyle(20);
    gMeanUp->SetMarkerSize(1.2);
    gMeanUp->SetLineWidth(2);
    gMeanUp->Draw("APL");
    cMeanUp->SaveAs(outputDir + "/GV_MeanUpcrossings_vs_c0.png");
    cMeanUp->SaveAs(outputDir + "/GV_MeanUpcrossings_vs_c0.pdf");

    // Plot 5: global significance stability versus c0
    TCanvas *cGlobalZ = new TCanvas("cGVGlobalZ", "Global significance", 800, 600);
    gGlobalZ->SetTitle(";Reference threshold c_{0};Z_{global} (#sigma)");
    gGlobalZ->SetMarkerStyle(20);
    gGlobalZ->SetMarkerSize(1.2);
    gGlobalZ->SetLineWidth(2);
    gGlobalZ->Draw("APL");
    cGlobalZ->SaveAs(outputDir + "/GV_GlobalSignificance_vs_c0.png");
    cGlobalZ->SaveAs(outputDir + "/GV_GlobalSignificance_vs_c0.pdf");

    // Save numerical objects for later inspection
    TFile *fOut = TFile::Open(outputDir + "/GrossVitellsResults.root", "RECREATE");
    if (fOut && !fOut->IsZombie())
    {
        gObservedQ->Write("gObserved_q_vs_mass");
        hNUpC0_1->Write();
        hToyQMax->Write();
        gMeanUp->Write("gMeanUpcrossings_vs_c0");
        gGlobalP->Write("gGlobalP_vs_c0");
        gGlobalZ->Write("gGlobalSignificance_vs_c0");
        fOut->Close();
        delete fOut;
    }

    std::cout << "[GV] Plots and ROOT output saved in: "
              << outputDir << std::endl;
}

void doublePhiOpti5VoigtGS()
{
    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);
    TString savepath = "/home/sawan/Storage/check_k892/output/doublePhi/LocalTests/TetraquarkFit";
    int rebinFactor = 8;
    float minPhiPhipT = 9.0;
    float maxPhiPhipT = 500.0; // 100.0
    const double FIT_MIN = 2.42;
    const double FIT_MAX = 2.90;
    double deltaMCut = 0.005;
    bool is2025 = false;

    gStyle->SetOptFit(0);
    gStyle->SetOptStat(0);
    ////======Pair=========
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/Pair/processopti5/AnalysisResults.root");

    ////=====New===========
    TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults_opti5_PID2003_coarseBins.root");
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults26_opti5_2003.root");
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults25aiam_opti5_2003.root"); // 2025
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults26_opti5_noTrigger.root"); // no trigger
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults26_PhiPt3.root"); // pT(Phi) > 3 GeV
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/DeltaMPhi/AnalysisResults_25DeltaMPhi.root"); // Modified deltaM cut
    // TFile *fInput = OpenFile("/home/sawan/alice/practice/AnalysisResults.root");

    ////Paths used from laptop
    // TFile *fInput = OpenFile("../../../OutputDoublePhi/New/processopti5/AnalysisResults_opti5_PID2003_coarseBins.root");
    // TFile *fInput = OpenFile("../../../OutputDoublePhi/New/processopti5/AnalysisResults26_opti5_noTrigger.root"); // no trigger
    // TFile *fInput = OpenFile("../../../OutputDoublePhi/AnalysisResults_LHC25aiam.root");

    THnSparseF *hUnlike = GetHisto<THnSparseF>(fInput, "doublephimeson/SEMassDoublePhi");
    THnSparseF *hUnlikeClone = (THnSparseF *)hUnlike->Clone("hUnlikeClone");
    THnSparseF *hUnlikeClone2 = (THnSparseF *)hUnlike->Clone("hUnlikeClone2");

    // TH1D *hPt = hUnlike->Projection(1, "E");
    // TH1D *hPhiPtAsymmetry = hUnlike->Projection(2, "E");
    // TH1D *hRapidity = hUnlike->Projection(3, "E");
    // TH1D *hPhi1Mass = hUnlike->Projection(4, "E");
    // TH1D *hPhi2Mass = hUnlike->Projection(5, "E");
    // TH1D *hDeltaM = hUnlike->Projection(6, "E");
    // TH1D *hnKaonTOF = hUnlike->Projection(7, "E");
    // TH1D *hCombinedPID4Kaon = hUnlike->Projection(8, "E");

    cout << "Number of bins in projection 0 (Invariant Mass): " << hUnlike->GetAxis(0)->GetNbins() << endl;
    cout << "Min mass " << hUnlike->GetAxis(0)->GetXmin() << ", Max mass " << hUnlike->GetAxis(0)->GetXmax() << endl;

    int lowpT = hUnlike->GetAxis(1)->FindBin(minPhiPhipT + 0.001);
    int highpT = hUnlike->GetAxis(1)->FindBin(maxPhiPhipT - 0.001);

    int lowPhiPtAsymmetry = hUnlike->GetAxis(2)->FindBin(0.0 + 0.0001);
    int highPhiPtAsymmetry = hUnlike->GetAxis(2)->FindBin(1.0 - 0.0001);

    int lowRapidity = hUnlike->GetAxis(3)->FindBin(-0.8 + 0.0001);
    int highRapidity = hUnlike->GetAxis(3)->FindBin(0.8 - 0.0001);

    int lowPhi1Mass = hUnlike->GetAxis(4)->FindBin(1.019461 - 0.005 + 1e-7);
    int highPhi1Mass = hUnlike->GetAxis(4)->FindBin(1.019461 + 0.005 - 1e-7);

    int lowPhi2Mass = hUnlike->GetAxis(5)->FindBin(1.019461 - 0.005 + 1e-7);
    int highPhi2Mass = hUnlike->GetAxis(5)->FindBin(1.019461 + 0.005 - 1e-7);

    int lowDeltaM = hUnlike->GetAxis(6)->FindBin(0.0 + 0.00001);
    int highDeltaM = hUnlike->GetAxis(6)->FindBin(deltaMCut - 0.00001);

    int lownKaonTOF = hUnlike->GetAxis(7)->FindBin(0.0 + 0.0001);
    int highnKaonTOF = hUnlike->GetAxis(7)->FindBin(4.0 - 0.0001);

    int lowCombinedPID4Kaon = hUnlike->GetAxis(8)->FindBin(0.0 + 0.0001);
    int highCombinedPID4Kaon = hUnlike->GetAxis(8)->FindBin(4.0 - 0.0001);

    hUnlike->GetAxis(1)->SetRange(lowpT, highpT);
    // hUnlike->GetAxis(2)->SetRange(lowPhiPtAsymmetry, highPhiPtAsymmetry);
    // hUnlike->GetAxis(3)->SetRange(lowRapidity, highRapidity);
    // hUnlike->GetAxis(4)->SetRange(lowPhi1Mass, highPhi1Mass);
    // hUnlike->GetAxis(5)->SetRange(lowPhi2Mass, highPhi2Mass);
    hUnlike->GetAxis(6)->SetRange(lowDeltaM, highDeltaM);
    // hUnlike->GetAxis(7)->SetRange(lownKaonTOF, highnKaonTOF);
    // hUnlike->GetAxis(8)->SetRange(lowCombinedPID4Kaon, highCombinedPID4Kaon);

    TH1D *hInvMass = hUnlike->Projection(0, "E");
    SetHistoQA(hInvMass);
    hInvMass->Rebin(rebinFactor);
    hInvMass->GetXaxis()->SetRangeUser(FIT_MIN, FIT_MAX);
    hInvMass->GetXaxis()->SetTitle("#it{M}_{#phi#phi} (GeV/#it{c}^{2})");
    hInvMass->GetYaxis()->SetTitle(Form("Counts/%.1f MeV/#it{c}^{2}", hInvMass->GetBinWidth(1) * 1000));
    hInvMass->GetXaxis()->SetNdivisions(505);

    int lowDeltaMBkg = hUnlikeClone->GetAxis(6)->FindBin(deltaMCut + 0.00001);
    int highDeltaMBkg = hUnlikeClone->GetAxis(6)->FindBin(100 - 0.00001);
    hUnlikeClone->GetAxis(6)->SetRange(lowDeltaMBkg, highDeltaMBkg);

    TH1D *hInvMassBkg = hUnlikeClone->Projection(0, "E");
    SetHistoQA(hInvMassBkg);
    hInvMassBkg->Rebin(rebinFactor);
    hInvMassBkg->GetXaxis()->SetRangeUser(FIT_MIN, FIT_MAX);

    TH1D *hBkg = (TH1D *)hInvMass->Clone("hBkg");
    hBkg->Reset();

    for (int i = 1; i <= hInvMass->GetNbinsX(); i++)
    {
        double x = hInvMass->GetBinCenter(i);

        // Exclude signal region
        if (x >= 2.65 && x <= 2.75)
            continue;

        hBkg->SetBinContent(i, hInvMass->GetBinContent(i));
        hBkg->SetBinError(i, hInvMass->GetBinError(i));
    }

    TCanvas *cBkg = new TCanvas("cBkg", "Background", 720, 720);
    SetCanvasStyle(cBkg, 0.15, 0.03, 0.05, 0.15);
    hBkg->Draw("pe");

    TF1 *fitBkg = new TF1("fitBkg", expPol3, FIT_MIN, FIT_MAX, 4);
    fitBkg->SetParNames("p0", "p1", "p2", "p3");
    fitBkg->SetParameters(1.0, 1.0, 1.0, 1.0);
    hBkg->Fit(fitBkg, "REBM");

    TCanvas *cInvMass = new TCanvas("cInvMass", "Invariant Mass", 720, 720);
    SetCanvasStyle(cInvMass, 0.15, 0.03, 0.05, 0.15);
    // hInvMass->GetYaxis()->SetRangeUser(1.9e3, 4.7e3); // pT>9
    // hInvMass->GetYaxis()->SetRangeUser(1.1e3, 2.9e3); // pT>10
    // hInvMass->GetYaxis()->SetRangeUser(5.9e3, 13.5e3); // 6 < pT < 7
    // hInvMass->GetYaxis()->SetRangeUser(2.8e3, 6.3e3); // 7 < pT < 8
    // hInvMass->GetYaxis()->SetRangeUser(80, 780); // 2025
    hInvMass->GetYaxis()->SetRangeUser(hInvMass->GetMinimum() * 0.9, hInvMass->GetMaximum() * 1.1);
    hInvMass->Draw("pe");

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

    double resolution = 0.0127; // Obtained from the above commented code for pT>9 GeV/c
    // // double resolution = 0.0133; // for pT>10 GeV/c

    // TCanvas *cpTresolution = new TCanvas("cpTresolution", "pT Resolution", 720, 720);
    // SetCanvasStyle(cpTresolution, 0.16, 0.03, 0.05, 0.15);
    // gResVspT->SetTitle(0);
    // gResVspT->SetMarkerStyle(20);
    // gResVspT->SetMarkerSize(1.0);
    // gResVspT->SetLineWidth(2);
    // gResVspT->GetXaxis()->CenterTitle(true);
    // gResVspT->GetXaxis()->SetLabelOffset(0.015);
    // gResVspT->GetXaxis()->SetLabelFont(42);
    // gResVspT->GetXaxis()->SetTitleFont(42);
    // gResVspT->GetXaxis()->SetLabelSize(0.045);
    // gResVspT->GetXaxis()->SetTitleSize(0.05);
    // gResVspT->GetXaxis()->SetTickLength(0.04);
    // gResVspT->GetXaxis()->SetTitleOffset(1.4);
    // gResVspT->GetYaxis()->SetTitleOffset(1.5);
    // gResVspT->GetYaxis()->CenterTitle(true);
    // gResVspT->GetYaxis()->SetLabelOffset(0.015);
    // gResVspT->GetYaxis()->SetLabelFont(42);
    // gResVspT->GetYaxis()->SetLabelSize(0.045);
    // gResVspT->GetYaxis()->SetTickLength(0.04);
    // gResVspT->GetYaxis()->SetTitleSize(0.05);
    // gResVspT->GetYaxis()->SetTitleFont(42);
    // gResVspT->GetYaxis()->SetMaxDigits(3);
    // gResVspT->SetTitle(0);
    // gResVspT->GetXaxis()->SetTitle("#it{p}_{T}^{#phi#phi} (GeV/#it{c})");
    // gResVspT->GetYaxis()->SetTitle("#sigma_{#it{M}_{#phi#phi}} (GeV/#it{c}^{2})");
    // gResVspT->Draw("AP");
    // cpTresolution->SaveAs("../../output/doublePhi/LocalTests/TetraquarkFit/New/pTResolution.pdf");

    // // Normalize the background from deltaM>0.005
    int lowNormBin = hInvMassBkg->GetXaxis()->FindBin(2.85 + 0.00001);
    int highNormBin = hInvMassBkg->GetXaxis()->FindBin(2.90 - 0.00001);
    double SigCounts = hInvMass->Integral(lowNormBin, highNormBin);
    double BkgCounts = hInvMassBkg->Integral(lowNormBin, highNormBin);
    double scaleFactor = SigCounts / BkgCounts;
    hInvMassBkg->Scale(scaleFactor);
    hInvMassBkg->SetLineColor(kRed);
    hInvMassBkg->SetMarkerColor(kRed);
    // hInvMassBkg->Draw("HISTe same");

    // TLegend *legTemp = new TLegend(0.35, 0.75, 0.9, 0.92);
    // legTemp->SetBorderSize(0);
    // legTemp->SetFillStyle(0);
    // legTemp->SetTextFont(42);
    // legTemp->SetTextSize(0.03);
    // legTemp->AddEntry(hInvMass, "#Delta#it{M}_{#phi} < 0.005", "pe");
    // legTemp->AddEntry(hInvMassBkg, "#Delta#it{M}_{#phi} #geq 0.005", "l");
    // legTemp->AddEntry((TObject *)0, "Normalized in 2.85 < #it{M}_{#phi#phi} < 2.90 GeV/#it{c}^{2}", "");
    // legTemp->Draw();
    // cInvMass->SaveAs(savepath + "/InvariantMassWithoutFit.png");

    TF1 *fInitialCombinedFit = new TF1("fInitialCombinedFit", VoigtExpol, FIT_MIN, FIT_MAX, 8);
    fInitialCombinedFit->SetParNames("SignalYield", "Mass", "Resolution", "Width", "p0", "p1", "p2", "p3");
    fInitialCombinedFit->SetParameter(0, 100.0);      // Signal yield
    fInitialCombinedFit->SetParameter(1, 2.70);       // Mass
    fInitialCombinedFit->FixParameter(2, resolution); // Gaussian Width (Detector Resolution)
    fInitialCombinedFit->SetParameter(3, 0.012);      // Lorentzian Width (Resonance Width)

    fInitialCombinedFit->SetParameter(4, fitBkg->GetParameter(0));
    fInitialCombinedFit->SetParameter(5, fitBkg->GetParameter(1));
    fInitialCombinedFit->SetParameter(6, fitBkg->GetParameter(2));
    fInitialCombinedFit->SetParameter(7, fitBkg->GetParameter(3));

    fInitialCombinedFit->SetParLimits(0, 0.0, 1.0e4);
    fInitialCombinedFit->SetParLimits(1, 2.65, 2.75);
    fInitialCombinedFit->SetParLimits(3, 0.008, 0.08);
    fInitialCombinedFit->SetLineStyle(2);
    fInitialCombinedFit->SetLineColor(kMagenta);
    hInvMass->Fit(fInitialCombinedFit, "REBMS");

    //============================================================
    // Likelihood fit (S + B)
    //============================================================

    TF1 *fitFunc = new TF1("fitFunc", VoigtExpol, FIT_MIN, FIT_MAX, 8);
    fitFunc->SetParNames("SignalYield", "Mass", "Resolution", "Width", "p0", "p1", "p2", "p3");

    fitFunc->SetParameter(0, fInitialCombinedFit->GetParameter(0)); // Signal yield
    fitFunc->SetParameter(1, fInitialCombinedFit->GetParameter(1)); // Mass
    fitFunc->FixParameter(2, resolution);                           // Gaussian Width (detector Resolution)
    fitFunc->SetParameter(3, 0.015);                                // Lorentzian Width (Resonance Width)

    fitFunc->SetParameter(4, fInitialCombinedFit->GetParameter(4));
    fitFunc->SetParameter(5, fInitialCombinedFit->GetParameter(5));
    fitFunc->SetParameter(6, fInitialCombinedFit->GetParameter(6));
    fitFunc->SetParameter(7, fInitialCombinedFit->GetParameter(7));

    fitFunc->SetParLimits(0, 0.0, 1.0e6);
    fitFunc->SetParLimits(1, 2.65, 2.75);
    fitFunc->SetParLimits(3, 0.008, 0.08);
    // fitFunc->SetParLimits(3, 0.008, 0.18);
    // fitFunc->SetParLimits(3, 0.0018, 0.0292); // Limited in the width from 2026 data
    // fitFunc->FixParameter(3, 0.0155); // Fixing value to the obtained from 2026 fit

    // ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(20000);
    TFitResultPtr fitResultSB = hInvMass->Fit(fitFunc, "LIRMS");

    if (fitResultSB.Get() == nullptr)
    {
        cout << "ERROR: S+B likelihood fit failed!" << endl;
        return;
    }

    double signalYield = fitFunc->GetParameter(0);
    double signalYieldErr = fitFunc->GetParError(0);
    double massFit = fitFunc->GetParameter(1);
    double massErr = fitFunc->GetParError(1);
    double widthFit = fitFunc->GetParameter(3);
    double widthErr = fitFunc->GetParError(3);

    double binWidth = hInvMass->GetBinWidth(1);
    double nSigCounts = signalYield / binWidth;
    double nSigCountsErr = signalYieldErr / binWidth;

    cout << endl;
    cout << "==========================================" << endl;
    cout << "       S + B LIKELIHOOD FIT" << endl;
    cout << "==========================================" << endl;

    cout << "Mass  = " << massFit << " +/- " << massErr << " GeV/c2" << endl;
    cout << "Width = " << widthFit << " +/- " << widthErr << " GeV/c2" << endl;
    cout << "Signal yield S = " << nSigCounts << " +/- " << nSigCountsErr << endl;

    double logL_SB = fitResultSB->MinFcnValue();

    //============================================================
    //      Background-only likelihood fit
    //============================================================
    TF1 *fitBOnly = new TF1("fitBOnly", expPol3, FIT_MIN, FIT_MAX, 4);
    fitBOnly->SetParNames("p0", "p1", "p2", "p3");
    fitBOnly->SetParameters(fitFunc->GetParameter(4), fitFunc->GetParameter(5), fitFunc->GetParameter(6), fitFunc->GetParameter(7));
    TFitResultPtr fitResultB = hInvMass->Fit(fitBOnly, "RILMES0");

    if (fitResultB.Get() == nullptr)
    {
        cout << "ERROR: Background-only likelihood fit failed!" << endl;
        return;
    }
    double logL_B = fitResultB->MinFcnValue();

    //============================================================
    // Likelihood-ratio test statistic and significance
    //============================================================
    double q0 = 2.0 * (logL_B - logL_SB);

    if (q0 < 0)
        q0 = 0.0;

    double significance = TMath::Sqrt(q0);

    //============================================================
    // p-value
    //
    // For a one-sided discovery test:
    // p0 = 0.5 * erfc(Z/sqrt(2))
    //
    // The factor 0.5 accounts for the physical boundary
    // S >= 0 in the asymptotic Cowan et al. treatment.
    //============================================================

    double pValue = 0.5 * TMath::Erfc(significance / TMath::Sqrt(2.0));

    cout << endl;
    cout << "==========================================" << endl;
    cout << "       LIKELIHOOD-RATIO RESULTS" << endl;
    cout << "==========================================" << endl;

    cout << "S+B MinFcnValue = " << logL_SB << endl;
    cout << "B-only MinFcnValue = " << logL_B << endl;
    cout << "q0 = " << q0 << endl;
    cout << "Signal yield S = " << nSigCounts << " +/- " << nSigCountsErr << endl;
    cout << "Significance Z = " << significance << " sigma" << endl;
    cout << "p0 = " << pValue << endl;
    cout << "==========================================" << endl;

    //============================================================
    // Gross-Vitells Look-Elsewhere Effect
    // Scan 2.40-3.00 GeV/c^2 using background-only toys.
    // Start with 200 toys; increase after checking runtime/stability.
    //============================================================
    // IMPORTANT: use exactly the same mass interval as the B-only fit above.
    // fitResultB is the already-converged background-only likelihood fit.
    RunGrossVitells(hInvMass, resolution, fitBOnly, FIT_MIN, FIT_MAX, 0.008, 1500, 12345, "GrossVitells_phiPhi", fitResultB->MinFcnValue());

    //============================================================
    // Draw S+B fit
    //============================================================

    // S+B total fit
    fitFunc->SetLineColor(kRed + 1);
    fitFunc->SetLineWidth(2);
    fitFunc->Draw("same");

    // Background from S+B fit
    TF1 *fitBkgFinal = new TF1("fitBkgFinal", expPol3, FIT_MIN, FIT_MAX, 4);

    fitBkgFinal->SetParameters(fitFunc->GetParameter(4), fitFunc->GetParameter(5), fitFunc->GetParameter(6), fitFunc->GetParameter(7));

    fitBkgFinal->SetLineColor(kBlue);
    fitBkgFinal->SetLineStyle(2);
    fitBkgFinal->Draw("same");

    // Signal component
    TF1 *fitSignal = new TF1("fitSignal", voigt, FIT_MIN, FIT_MAX, 4);

    fitSignal->SetParameters(fitFunc->GetParameter(0), fitFunc->GetParameter(1), fitFunc->GetParameter(2), fitFunc->GetParameter(3));

    fitSignal->SetLineColor(kRed);
    fitSignal->SetLineStyle(2);
    fitSignal->Draw("same");
    cout << "Signal in +-3sigma is " << fitSignal->Integral(massFit - 10 * widthFit, massFit + 10 * widthFit) << endl;
    cout << "bkg p0 " << fitBkgFinal->GetParameter(0) << " p1 " << fitBkgFinal->GetParameter(1) << " p2 " << fitBkgFinal->GetParameter(2) << " p3 " << fitBkgFinal->GetParameter(3) << endl;

    TLegend *legend = new TLegend(0.51, 0.67, 0.9, 0.88);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.03);
    legend->AddEntry((TObject *)0, Form("#it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", minPhiPhipT), "");
    legend->AddEntry((TObject *)0, Form("#Delta M < %.3f GeV/#it{c}^{2} (square cut)", deltaMCut), "");
    // legend->AddEntry((TObject *)0, Form("%.1f < #it{p}_{T}^{#phi#phi} < %.1f GeV/#it{c}", minPhiPhipT, maxPhiPhipT), "");
    // legend->AddEntry(hInvMass, Form("#Delta M < 0.005, #it{p}_{T}^{#phi#phi} > %.1f GeV/#it{c}", minPhiPhipT), "pe");
    // legend->AddEntry((TObject *)0, Form("Fit range: [%.2f, %.2f] GeV/#it{c}^{2}", FIT_MIN, FIT_MAX), "");
    legend->AddEntry(fitFunc, "Voigt + expol3", "l");
    legend->AddEntry(fitBkgFinal, "expol3 (bkg)", "l");
    legend->AddEntry(fitSignal, "Voigt", "l");
    legend->Draw();

    latex->DrawLatex(0.2, 0.43, Form("M = %.4f #pm %.4f GeV/c^{2}", massFit, massErr));
    latex->DrawLatex(0.2, 0.39, Form("#Gamma = %.1f #pm %.1f MeV/c^{2}", widthFit * 1000, widthErr * 1000));
    latex->DrawLatex(0.2, 0.35, Form("Resolution = %.1f MeV/c^{2} (fixed)", resolution * 1000));
    latex->DrawLatex(0.2, 0.31, Form("N_{sig} = %.1f #pm %.1f", nSigCounts, nSigCountsErr));
    latex->DrawLatex(0.2, 0.27, Form("#Chi^{2}/NDF = %.2f / %d", fitFunc->GetChisquare(), fitFunc->GetNDF()));
    latex->DrawLatex(0.2, 0.23, Form("p-value = %.3e", pValue));
    latex->DrawLatex(0.2, 0.19, Form("Significance (Z) = %.2f #sigma", significance));
    (is2025) ? latex->DrawLatex(0.22, 0.85, "LHC25aiam_pass1_skimmed") : latex->DrawLatex(0.22, 0.85, "LHC26_pass1_skimmed");

    // latex->DrawLatex(0.2, 0.27, Form("#Chi^{2}/NDF = %.2f / %d", fitFunc->GetChisquare(), fitFunc->GetNDF()));
    // latex->DrawLatex(0.2, 0.23, Form("M = %.4f #pm %.4f GeV/c^{2}", massFit, massErr));

    latex->SetTextFont(22);
    latex->SetTextSize(0.035);
    latex->DrawLatex(0.55, 0.90, Form("Fit range: [%.2f, %.2f] GeV/#it{c}^{2}", FIT_MIN, FIT_MAX));
    latex->DrawLatex(0.35, 0.96, "Voigt + expol3 fit");

    TString year = (is2025) ? "25" : "26";

    // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/Fit_expolVar_%.2f-%.2f.pdf", FIT_MIN, FIT_MAX));
    // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/DeltaMPhi/Fit%s_%.2f-%.2f_pT%.0f_deltaM%.0f_rebin%d.png", year.Data(), FIT_MIN, FIT_MAX, minPhiPhipT, deltaMCut * 1000, rebinFactor));
    // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/FitSquareCut_NoLimits_%s_%.2f-%.2f_pT%.0f_deltaM%.0f_rebin%d.pdf", year.Data(), FIT_MIN, FIT_MAX, minPhiPhipT, deltaMCut * 1000, rebinFactor));
    // cInvMass->SaveAs(Form("../../output/doublePhi/LocalTests/TetraquarkFit/New/Fit_expol_NoTrigger_%.2f-%.2f.pdf", FIT_MIN, FIT_MAX));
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
