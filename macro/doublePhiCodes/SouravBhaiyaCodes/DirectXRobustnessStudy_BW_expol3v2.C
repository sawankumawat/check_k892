// DirectXRobustnessStudy_BW_expol3.C
//
// Standalone DIRECT X -> phi phi robustness study using:
//     Breit-Wigner + smooth background
//
// No template fitting is used.
//
// Keep this file in the same directory as:
//     DoublePhi_analysis_Voigtian.C
//
// Example (single pT):
// root -l -b -q 'DirectXRobustnessStudy_BW_expol3.C+("AnalysisResults.root","doublephimeson/SEMassDoublePhi",6,100,0.004,"XStudyBW_pt6")'
//
// Example (automatic 3x2 grids for pT = 6, 7, 8, 9, 10, 11 GeV/c):
// root -l -b -q 'DirectXRobustnessStudy_BW_expol3.C+("AnalysisResults.root","doublephimeson/SEMassDoublePhi",100,0.004,"XStudyBW")'

#include "DoublePhi_analysis_Voigtian.C"

#include <iomanip>
#include <vector>

namespace
{

    double gBWStudyBinWidth = 0.01;
    double gBWStudyFitMin = 2.42;
    double gBWStudyFitMax = 2.9;
    int gBWStudyBackgroundModel = kChebyshev3;

    double BWStudySignal(double *x, double *p)
    {
        const double nX = std::max(0.0, p[0]);
        const double gamma = std::max(1.0e-12, p[1]);
        const double mean = p[2];

        return gBWStudyBinWidth * nX *
               TMath::BreitWigner(x[0], mean, gamma);
    }

    double BWStudyBackground(double *x, double *p)
    {
        return BackgroundValue(
            gBWStudyBackgroundModel,
            x[0],
            gBWStudyFitMin,
            gBWStudyFitMax,
            p);
    }

    double BWStudyTotal(double *x, double *p)
    {
        return BWStudySignal(x, p) + BWStudyBackground(x, p + 3);
    }

    double BWIntegralFraction(double xmin,
                              double xmax,
                              double mean,
                              double gamma)
    {
        if (!(xmax > xmin) || !(gamma > 0.0))
            return 0.0;

        const double a = 2.0 * (xmin - mean) / gamma;
        const double b = 2.0 * (xmax - mean) / gamma;

        return (std::atan(b) - std::atan(a)) / TMath::Pi();
    }

    struct DirectFitSnapshotBW
    {
        bool ok = false;
        int status = -999;
        int covStatus = -999;

        double chi2 = 0.0;
        int ndf = 0;

        double nSig = 0.0;
        double nSigErr = 0.0;

        double gamma = 0.0;
        double gammaErr = 0.0;

        double mean = 0.0;
        double meanErr = 0.0;

        double corrNGamma = 0.0;
        double maxAbsCorrGammaBkg = 0.0;
        double maxAbsCorrNBkg = 0.0;

        std::vector<double> pars;
        std::vector<double> errs;
    };

    struct GammaProfileResult
    {
        bool ok = false;
        TGraph *graph = nullptr;
        TH1D *hMassClone = nullptr;
        DirectFitSnapshotBW nominal;
    };

    TF1 *MakeDirectBWFitFunction(TH1D *hMass,
                                 const char *name,
                                 double fitMin,
                                 double fitMax,
                                 double meanMin,
                                 double meanMax,
                                 double gammaMin,
                                 double gammaMax,
                                 int directBkgModel,
                                 const std::vector<double> *seed = nullptr,
                                 double gammaStart = -1.0,
                                 double meanStart = -1.0)
    {
        if (!hMass)
            return nullptr;

        gBWStudyBinWidth = hMass->GetXaxis()->GetBinWidth(1);
        gBWStudyFitMin = fitMin;
        gBWStudyFitMax = fitMax;
        gBWStudyBackgroundModel = directBkgModel;

        const int firstBin = hMass->FindBin(fitMin + 1.e-9);
        const int lastBin = hMass->FindBin(fitMax - 1.e-9);

        const double nTot = hMass->Integral(firstBin, lastBin);
        const int nBins = std::max(1, lastBin - firstBin + 1);
        const double average = std::max(1.0, nTot / nBins);

        const double meanInit =
            (meanStart > meanMin && meanStart < meanMax)
                ? meanStart
                : 0.5 * (meanMin + meanMax);

        const double gammaInit =
            (gammaStart > gammaMin && gammaStart < gammaMax)
                ? gammaStart
                : 0.5 * (gammaMin + gammaMax);

        const double fracInFit = std::max(
            1.0e-3,
            BWIntegralFraction(fitMin, fitMax, meanInit, gammaInit));

        const double signalYieldInit = 0.03 * nTot / fracInFit;

        auto *f = new TF1(
            name,
            BWStudyTotal,
            fitMin,
            fitMax,
            7);

        f->SetNpx(2000);

        f->SetParameter(0, signalYieldInit);
        f->SetParameter(1, gammaInit);
        f->SetParameter(2, meanInit);

        f->SetParName(0, "N_{X}");
        f->SetParName(1, "#Gamma_{X}");
        f->SetParName(2, "M_{X}");

        f->SetParLimits(0, 0.0, std::max(10.0, 10.0 * nTot));
        f->SetParLimits(1, gammaMin, gammaMax);
        f->SetParLimits(2, meanMin, meanMax);

        ConfigureBackgroundParameters(
            f,
            3,
            directBkgModel,
            average,
            HistogramMaximum(hMass));

        if (seed && seed->size() == 7)
        {
            for (int ip = 0; ip < 7; ++ip)
                f->SetParameter(ip, (*seed)[ip]);
        }

        return f;
    }

    DirectFitSnapshotBW FitDirectBWOneStart(
        TH1D *hMass,
        double fitMin,
        double fitMax,
        double meanMin,
        double meanMax,
        double gammaMin,
        double gammaMax,
        int directBkgModel,
        double fixedGamma = -1.0,
        const std::vector<double> *seed = nullptr,
        double gammaStart = -1.0,
        double meanStart = -1.0)
    {
        DirectFitSnapshotBW out;

        if (!hMass || hMass->Integral() <= 0.0)
            return out;

        static int counter = 0;

        TF1 *f = MakeDirectBWFitFunction(
            hMass,
            Form("fDirectBWStudy_%d", counter++),
            fitMin,
            fitMax,
            meanMin,
            meanMax,
            gammaMin,
            gammaMax,
            directBkgModel,
            seed,
            gammaStart,
            meanStart);

        if (!f)
            return out;

        if (fixedGamma > 0.0)
            f->FixParameter(1, fixedGamma);

        TVirtualFitter::SetDefaultFitter("Minuit");
        TVirtualFitter::SetMaxIterations(100000);
        ROOT::Math::MinimizerOptions::SetDefaultMinimizer("Minuit", "Migrad");

        hMass->Fit(f, "RQN0");
        TFitResultPtr r = hMass->Fit(f, "RQSN0");

        out.status = r.Get() ? r->Status() : static_cast<int>(r);
        out.covStatus = r.Get() ? r->CovMatrixStatus() : -999;
        out.ok = r.Get() && out.status == 0;

        out.chi2 = f->GetChisquare();
        out.ndf = f->GetNDF();

        out.nSig = f->GetParameter(0);
        out.nSigErr = f->GetParError(0);

        out.gamma = f->GetParameter(1);
        out.gammaErr = f->GetParError(1);

        out.mean = f->GetParameter(2);
        out.meanErr = f->GetParError(2);

        out.pars.resize(7);
        out.errs.resize(7);

        for (int ip = 0; ip < 7; ++ip)
        {
            out.pars[ip] = f->GetParameter(ip);
            out.errs[ip] = f->GetParError(ip);
        }

        if (r.Get() && r->CovMatrixStatus() > 0 && fixedGamma <= 0.0)
        {
            const TMatrixDSym corr = r->GetCorrelationMatrix();
            out.corrNGamma = corr(0, 1);

            for (int ip = 3; ip < 7; ++ip)
            {
                out.maxAbsCorrGammaBkg = std::max(out.maxAbsCorrGammaBkg, std::abs(corr(1, ip)));
                out.maxAbsCorrNBkg = std::max(out.maxAbsCorrNBkg, std::abs(corr(0, ip)));
            }
        }

        delete f;
        return out;
    }

    DirectFitSnapshotBW FitDirectBWNoDraw(
        TH1D *hMass,
        double fitMin,
        double fitMax,
        double meanMin,
        double meanMax,
        double gammaMin,
        double gammaMax,
        int directBkgModel,
        double fixedGamma = -1.0,
        const std::vector<double> *seed = nullptr)
    {
        if (fixedGamma > 0.0 || seed)
        {
            return FitDirectBWOneStart(
                hMass,
                fitMin,
                fitMax,
                meanMin,
                meanMax,
                gammaMin,
                gammaMax,
                directBkgModel,
                fixedGamma,
                seed,
                fixedGamma > 0.0 ? fixedGamma : -1.0,
                -1.0);
        }

        DirectFitSnapshotBW best;
        bool haveBest = false;

        std::vector<double> gammaStarts = {
            0.015, 0.025, 0.030, 0.040, 0.045,
            0.5 * (gammaMin + gammaMax)};

        std::vector<double> meanStarts = {
            0.5 * (meanMin + meanMax),
            2.67, 2.69, 2.71};

        for (double g0 : gammaStarts)
        {
            if (!(g0 > gammaMin && g0 < gammaMax))
                continue;

            for (double m0 : meanStarts)
            {
                if (!(m0 > meanMin && m0 < meanMax))
                    continue;

                DirectFitSnapshotBW r = FitDirectBWOneStart(
                    hMass,
                    fitMin,
                    fitMax,
                    meanMin,
                    meanMax,
                    gammaMin,
                    gammaMax,
                    directBkgModel,
                    -1.0,
                    nullptr,
                    g0,
                    m0);

                if (!r.ok || !std::isfinite(r.chi2))
                    continue;

                if (!haveBest || r.chi2 < best.chi2)
                {
                    best = r;
                    haveBest = true;
                }
            }
        }

        if (!haveBest)
        {
            best = FitDirectBWOneStart(
                hMass,
                fitMin,
                fitMax,
                meanMin,
                meanMax,
                gammaMin,
                gammaMax,
                directBkgModel,
                -1.0,
                nullptr,
                0.5 * (gammaMin + gammaMax),
                0.5 * (meanMin + meanMax));
        }

        const double tol = 1.0e-4 * (gammaMax - gammaMin);
        if (best.ok &&
            (std::abs(best.gamma - gammaMin) < tol ||
             std::abs(best.gamma - gammaMax) < tol))
        {
            std::cout
                << "WARNING: best-fit Gamma_X = "
                << 1000.0 * best.gamma
                << " MeV/c2 is on a fit boundary ["
                << 1000.0 * gammaMin << ", "
                << 1000.0 * gammaMax
                << "] MeV/c2. Inspect the profile chi2 scan.\n";
        }

        return best;
    }

    // Helper to style and draw a single Gamma profile onto the currently active TPad
    void RenderGammaProfileOnCurrentPad(
        const GammaProfileResult &res,
        double gammaMin,
        double gammaMax,
        int directBkgModel,
        const char *padTitle,
        bool isGridPanel = false)
    {
        gPad->SetLeftMargin(0.14);
        gPad->SetRightMargin(0.05);
        gPad->SetBottomMargin(isGridPanel ? 0.14 : 0.13);
        gPad->SetTopMargin(isGridPanel ? 0.11 : 0.09);

        // Explicitly disable both X and Y axis grids
        gPad->SetGridx(0);
        gPad->SetGridy(0);

        if (!res.ok || !res.graph || res.graph->GetN() == 0)
        {
            TLatex errLat;
            errLat.SetNDC();
            errLat.SetTextSize(0.045);
            errLat.SetTextAlign(22);
            errLat.DrawLatex(0.5, 0.5, Form("%s: Fit failed", padTitle));
            return;
        }

        res.graph->SetTitle(
            Form("%s;#Gamma_{X} (MeV/#it{c}^{2});#Delta#chi^{2}", padTitle));

        res.graph->SetMarkerStyle(20);
        res.graph->SetMarkerSize(isGridPanel ? 0.65 : 0.8);
        res.graph->SetLineWidth(2);

        if (isGridPanel)
        {
            res.graph->GetXaxis()->SetTitleSize(0.048);
            res.graph->GetXaxis()->SetLabelSize(0.042);
            res.graph->GetYaxis()->SetTitleSize(0.048);
            res.graph->GetYaxis()->SetLabelSize(0.042);
        }

        res.graph->Draw("ALP");
        gPad->Update();

        const double x1 = gPad->GetUxmin();
        const double x2 = gPad->GetUxmax();

        auto *line68 = new TLine(x1, 1.0, x2, 1.0);
        line68->SetLineStyle(2);
        line68->SetLineColor(kGray + 2);
        line68->Draw("same");

        auto *line95 = new TLine(x1, 3.84, x2, 3.84);
        line95->SetLineStyle(3);
        line95->SetLineColor(kGray + 2);
        line95->Draw("same");

        TLatex lat;
        lat.SetNDC();
        lat.SetTextSize(isGridPanel ? 0.040 : 0.035);

        const double xText = isGridPanel ? 0.32 : 0.36;
        lat.DrawLatex(xText, 0.83, Form("free fit: #Gamma_{X} = %.1f #pm %.1f MeV/#it{c}^{2}", 1000.0 * res.nominal.gamma, 1000.0 * res.nominal.gammaErr));
        lat.DrawLatex(xText, 0.77, Form("#chi^{2}/ndf = %.1f/%d", res.nominal.chi2, res.nominal.ndf));
        lat.DrawLatex(xText, 0.71, "#Delta#chi^{2} = 1 (68% CL)");
        lat.DrawLatex(xText, 0.65, "#Delta#chi^{2} = 3.84 (95% CL)");
    }

    // Helper to style and draw the free-width BW + exp(pol3) invariant mass fit onto the current TPad
    void RenderMassFitOnCurrentPad(
        const GammaProfileResult &res,
        double fitMin,
        double fitMax,
        int directBkgModel,
        const char *padTitle,
        bool isGridPanel = true)
    {
        gPad->SetLeftMargin(0.15);
        gPad->SetRightMargin(0.05);
        gPad->SetBottomMargin(isGridPanel ? 0.14 : 0.13);
        gPad->SetTopMargin(isGridPanel ? 0.11 : 0.09);
        gPad->SetGridx(0);
        gPad->SetGridy(0);

        if (!res.hMassClone)
        {
            TLatex errLat;
            errLat.SetNDC();
            errLat.SetTextSize(0.045);
            errLat.SetTextAlign(22);
            errLat.DrawLatex(0.5, 0.5, Form("%s: Empty histogram", padTitle));
            return;
        }

        TH1D *h = res.hMassClone;
        h->SetStats(0);
        h->SetTitle(Form("%s;M(#phi#phi) (GeV/#it{c}^{2});Counts / (%.0f MeV/#it{c}^{2})",
                         padTitle, 1000.0 * h->GetXaxis()->GetBinWidth(1)));
        h->SetMarkerStyle(20);
        h->SetMarkerSize(isGridPanel ? 0.70 : 0.90);
        h->SetMarkerColor(kBlack);
        h->SetLineColor(kBlack);
        h->SetLineWidth(1);

        if (isGridPanel)
        {
            h->GetXaxis()->SetTitleSize(0.048);
            h->GetXaxis()->SetLabelSize(0.042);
            h->GetYaxis()->SetTitleSize(0.048);
            h->GetYaxis()->SetLabelSize(0.042);
            h->GetYaxis()->SetTitleOffset(1.45);
        }

        // Add headroom for legend and parameter text
        const double maxVal = h->GetMaximum();
        const double minVal = std::max(0.0, h->GetMinimum());
        h->SetMaximum(maxVal + 0.35 * (maxVal - minVal));
        h->SetMinimum(std::max(0.0, minVal - 0.05 * (maxVal - minVal)));

        h->Draw("E1");

        if (!res.nominal.ok || res.nominal.pars.size() < 7)
        {
            TLatex errLat;
            errLat.SetNDC();
            errLat.SetTextSize(0.042);
            errLat.DrawLatex(0.22, 0.80, "Free-width fit did not converge");
            return;
        }

        // Ensure global parameters match this histogram and background model before evaluating TF1s
        gBWStudyBinWidth = h->GetXaxis()->GetBinWidth(1);
        gBWStudyFitMin = fitMin;
        gBWStudyFitMax = fitMax;
        gBWStudyBackgroundModel = directBkgModel;

        static int fitDrawCounter = 0;
        const int id = fitDrawCounter++;

        auto *fTot = new TF1(Form("fTotDraw_%d", id), BWStudyTotal, fitMin, fitMax, 7);
        fTot->SetNpx(1000);
        for (int ip = 0; ip < 7; ++ip)
            fTot->SetParameter(ip, res.nominal.pars[ip]);
        fTot->SetLineColor(kRed + 1);
        fTot->SetLineWidth(2);
        fTot->Draw("same");

        auto *fBkg = new TF1(Form("fBkgDraw_%d", id), BWStudyBackground, fitMin, fitMax, 4);
        fBkg->SetNpx(1000);
        for (int ip = 0; ip < 4; ++ip)
            fBkg->SetParameter(ip, res.nominal.pars[ip + 3]);
        fBkg->SetLineColor(kBlue + 1);
        fBkg->SetLineStyle(2);
        fBkg->SetLineWidth(2);
        fBkg->Draw("same");

        auto *fSig = new TF1(Form("fSigDraw_%d", id), BWStudySignal, fitMin, fitMax, 3);
        fSig->SetNpx(1000);
        for (int ip = 0; ip < 3; ++ip)
            fSig->SetParameter(ip, res.nominal.pars[ip]);
        fSig->SetLineColor(kGreen + 2);
        fSig->SetLineStyle(1);
        fSig->SetLineWidth(2);
        fSig->SetFillColorAlpha(kGreen + 2, 0.18);
        fSig->SetFillStyle(1001);
        fSig->Draw("same");

        // Re-draw data points on top so error bars aren't covered by curve shading
        h->Draw("E1 same");

        auto *leg = new TLegend(0.18, 0.72, 0.50, 0.87);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextSize(isGridPanel ? 0.035 : 0.032);
        leg->AddEntry(h, "Data", "lep");
        leg->AddEntry(fTot, "BW + exp(pol3)", "l");
        leg->AddEntry(fBkg, "exp(pol3) bkg", "l");
        // leg->AddEntry(fSig, "BW signal (free #Gamma)", "lf");
        leg->Draw();

        TLatex lat;
        lat.SetNDC();
        lat.SetTextSize(isGridPanel ? 0.036 : 0.032);
        lat.DrawLatex(0.52, 0.83, Form("M_{X} = %.4f #pm %.4f GeV/#it{c}^{2}", res.nominal.mean, res.nominal.meanErr));
        lat.DrawLatex(0.52, 0.77, Form("#Gamma_{X} = %.1f #pm %.1f MeV/#it{c}^{2}", 1000.0 * res.nominal.gamma, 1000.0 * res.nominal.gammaErr));
        lat.DrawLatex(0.52, 0.71, Form("N_{X} = %.1f #pm %.1f", res.nominal.nSig, res.nominal.nSigErr));
        lat.DrawLatex(0.52, 0.65, Form("#chi^{2}/ndf = %.1f/%d", res.nominal.chi2, res.nominal.ndf));
    }

    // Builds the profile graph, saves the CSV & standalone PDF/PNG, and returns both the graph and cloned histogram
    GammaProfileResult BuildAndSaveDirectBWGammaProfile(
        TH1D *hMass,
        double fitMin,
        double fitMax,
        double meanMin,
        double meanMax,
        double gammaMin,
        double gammaMax,
        int directBkgModel,
        const char *outPrefix,
        const char *plotTitle,
        int nScan = 80)
    {
        GammaProfileResult res;
        if (!hMass || nScan < 5)
            return res;

        static int cloneCounter = 0;
        res.hMassClone = dynamic_cast<TH1D *>(hMass->Clone(Form("%s_massClone_%d", hMass->GetName(), cloneCounter++)));
        if (res.hMassClone)
            res.hMassClone->SetDirectory(nullptr);

        res.nominal = FitDirectBWNoDraw(
            hMass,
            fitMin,
            fitMax,
            meanMin,
            meanMax,
            gammaMin,
            gammaMax,
            directBkgModel);

        if (!res.nominal.ok)
        {
            std::cerr << "ERROR: nominal direct BW fit failed for " << outPrefix << "; Gamma profile skipped.\n";
            return res;
        }

        std::vector<double> scanGamma;
        std::vector<double> scanChi2;
        std::vector<double> scanNX;
        std::vector<double> scanMX;
        std::vector<int> scanStatus;
        std::vector<int> scanCovStatus;

        double minProfileChi2 = res.nominal.chi2;

        for (int i = 0; i < nScan; ++i)
        {
            const double gamma =
                gammaMin + (gammaMax - gammaMin) * static_cast<double>(i) / (nScan - 1);

            const DirectFitSnapshotBW p = FitDirectBWNoDraw(
                hMass,
                fitMin,
                fitMax,
                meanMin,
                meanMax,
                gammaMin,
                gammaMax,
                directBkgModel,
                gamma,
                &res.nominal.pars);

            scanGamma.push_back(gamma);
            scanChi2.push_back(p.ok ? p.chi2 : std::numeric_limits<double>::quiet_NaN());
            scanNX.push_back(p.nSig);
            scanMX.push_back(p.mean);
            scanStatus.push_back(p.status);
            scanCovStatus.push_back(p.covStatus);

            if (p.ok && std::isfinite(p.chi2))
            {
                minProfileChi2 = std::min(minProfileChi2, p.chi2);
            }
        }

        if (minProfileChi2 + 1.e-3 < res.nominal.chi2)
        {
            std::cout
                << "WARNING: fixed-Gamma scan found chi2 below nominal free fit by "
                << res.nominal.chi2 - minProfileChi2 << ".\n";
        }

        static int graphCounter = 0;
        auto *graph = new TGraph();
        graph->SetName(Form("gDirectBWGammaProfile_%d", graphCounter++));

        std::ofstream csv(
            Form("%s_directBWGammaProfile_%s.csv", outPrefix, BackgroundTag(directBkgModel).Data()));

        csv << "gamma_GeV,chi2,delta_chi2,status,cov_status,NX,MX\n";

        int point = 0;
        for (int i = 0; i < nScan; ++i)
        {
            if (!std::isfinite(scanChi2[i]))
            {
                csv << scanGamma[i] << ",nan,nan," << scanStatus[i] << ","
                    << scanCovStatus[i] << "," << scanNX[i] << "," << scanMX[i] << "\n";
                continue;
            }

            const double deltaChi2 = scanChi2[i] - minProfileChi2;
            graph->SetPoint(point++, 1000.0 * scanGamma[i], deltaChi2);

            csv << scanGamma[i] << "," << scanChi2[i] << "," << deltaChi2 << ","
                << scanStatus[i] << "," << scanCovStatus[i] << "," << scanNX[i] << "," << scanMX[i] << "\n";
        }
        csv.close();

        res.ok = true;
        res.graph = graph;

        // Save individual profile plot
        auto *c = new TCanvas(
            Form("cDirectBWGammaProfile_%d", graphCounter),
            "Direct BW + exp(pol3) profile scan of Gamma_X",
            900,
            700);

        RenderGammaProfileOnCurrentPad(
            res,
            gammaMin,
            gammaMax,
            directBkgModel,
            plotTitle,
            false);

        c->SaveAs(Form("%s_directBWGammaProfile_%s.png", outPrefix, BackgroundTag(directBkgModel).Data()));
        c->SaveAs(Form("%s_directBWGammaProfile_%s.pdf", outPrefix, BackgroundTag(directBkgModel).Data()));

        delete c;
        return res;
    }

    void DrawDirectBWBackgroundStability(
        TH1D *hMass,
        double fitMin,
        double fitMax,
        double meanMin,
        double meanMax,
        double gammaMin,
        double gammaMax,
        const char *outPrefix)
    {
        if (!hMass)
            return;

        constexpr int nModels = 8;

        auto *hMassStability = new TH1D("hDirectBWMassStability", ";background model;M_{X} (GeV/#it{c}^{2})", nModels, 0.5, nModels + 0.5);
        auto *hGammaStability = new TH1D("hDirectBWGammaStability", ";background model;#Gamma_{X} (MeV/#it{c}^{2})", nModels, 0.5, nModels + 0.5);
        auto *hYieldStability = new TH1D("hDirectBWYieldStability", ";background model;N_{X}", nModels, 0.5, nModels + 0.5);

        std::ofstream csv(Form("%s_directBWBackgroundStability.csv", outPrefix));
        csv << "model_id,model,status,cov_status,chi2,ndf,chi2_ndf,NX,NX_err,Gamma_GeV,Gamma_err_GeV,MX,MX_err,corr_NX_Gamma,max_abs_corr_Gamma_bkg,max_abs_corr_NX_bkg\n";

        for (int model = 0; model < nModels; ++model)
        {
            const DirectFitSnapshotBW r = FitDirectBWNoDraw(
                hMass, fitMin, fitMax, meanMin, meanMax, gammaMin, gammaMax, model);

            for (TH1D *h : {hMassStability, hGammaStability, hYieldStability})
                h->GetXaxis()->SetBinLabel(model + 1, BackgroundLabel(model));

            if (r.ok)
            {
                hMassStability->SetBinContent(model + 1, r.mean);
                hMassStability->SetBinError(model + 1, r.meanErr);
                hGammaStability->SetBinContent(model + 1, 1000.0 * r.gamma);
                hGammaStability->SetBinError(model + 1, 1000.0 * r.gammaErr);
                hYieldStability->SetBinContent(model + 1, r.nSig);
                hYieldStability->SetBinError(model + 1, r.nSigErr);
            }

            csv << model << "," << BackgroundLabel(model) << "," << r.status << "," << r.covStatus << ","
                << r.chi2 << "," << r.ndf << "," << (r.ndf > 0 ? r.chi2 / r.ndf : 0.0) << ","
                << r.nSig << "," << r.nSigErr << "," << r.gamma << "," << r.gammaErr << ","
                << r.mean << "," << r.meanErr << "," << r.corrNGamma << ","
                << r.maxAbsCorrGammaBkg << "," << r.maxAbsCorrNBkg << "\n";
        }
        csv.close();

        auto *c = new TCanvas("cDirectBWBackgroundStability", "Direct BW background stability", 1500, 1200);
        c->Divide(1, 3, 0.001, 0.001);

        c->cd(1);
        gPad->SetLeftMargin(0.12);
        gPad->SetBottomMargin(0.20);
        gPad->SetGridy();
        hMassStability->SetMarkerStyle(20);
        hMassStability->Draw("E1");

        c->cd(2);
        gPad->SetLeftMargin(0.12);
        gPad->SetBottomMargin(0.20);
        gPad->SetGridy();
        hGammaStability->SetMarkerStyle(20);
        hGammaStability->Draw("E1");

        c->cd(3);
        gPad->SetLeftMargin(0.12);
        gPad->SetBottomMargin(0.20);
        gPad->SetGridy();
        hYieldStability->SetMarkerStyle(20);
        hYieldStability->Draw("E1");

        c->SaveAs(Form("%s_directBWBackgroundStability.png", outPrefix));
        c->SaveAs(Form("%s_directBWBackgroundStability.pdf", outPrefix));

        delete c;
        delete hMassStability;
        delete hGammaStability;
        delete hYieldStability;
    }

    // Core worker for a single pT cut
    GammaProfileResult RunSinglePtStudy(
        THnSparseF *hSparse,
        double ptMin,
        double ptMax,
        double deltaMMax,
        const char *outPrefix,
        int nominalDirectBkgModel,
        double phiMassMin,
        double phiMassMax,
        double rapidityMin,
        double rapidityMax,
        double mPairMin,
        double mPairMax,
        double pairBinWidth,
        double xMassMin,
        double xMassMax,
        double gammaMin,
        double gammaMax,
        bool runBkgStability = true)
    {
        GammaProfileResult emptyRes;
        nominalDirectBkgModel = 3; // Force exp(pol3)
        gRapidityMin = rapidityMin;
        gRapidityMax = rapidityMax;

        const int nPairBins = ExactNBinsFromWidth(mPairMin, mPairMax, pairBinWidth, "pairBinWidth");
        if (nPairBins <= 0)
            return emptyRes;

        std::unique_ptr<TH1D> hMass(
            ProjectPairMassNative(
                hSparse,
                Form("hDirectBWMass_pt%.1f_%.1f", ptMin, ptMax),
                ptMin,
                ptMax,
                phiMassMin,
                phiMassMax,
                0.0,
                deltaMMax,
                mPairMin,
                mPairMax,
                nPairBins));

        if (!hMass || hMass->Integral() <= 0.0)
        {
            std::cerr << "ERROR: direct M(phi phi) histogram is empty for pT > " << ptMin << ".\n";
            return emptyRes;
        }

        std::cout
            << "\n============================================================\n"
            << " DIRECT X ROBUSTNESS STUDY -- pT in [" << ptMin << ", " << ptMax << "] GeV/c\n"
            << "============================================================\n";

        {
            TFile fout(Form("%s_directBWStudy.root", outPrefix), "RECREATE");
            hMass->Write("hMphiphi_direct_BW");
            fout.Close();
        }

        const char *plotTitle = Form(
            "p_{T} > %.0f GeV/#it{c} (%s)",
            ptMin,
            BackgroundLabel(nominalDirectBkgModel));

        GammaProfileResult profRes = BuildAndSaveDirectBWGammaProfile(
            hMass.get(),
            mPairMin,
            mPairMax,
            xMassMin,
            xMassMax,
            gammaMin,
            gammaMax,
            nominalDirectBkgModel,
            outPrefix,
            plotTitle,
            80);

        if (profRes.ok)
        {
            std::cout
                << "Nominal fit (pT > " << ptMin << "): "
                << "M_X = " << profRes.nominal.mean << " +/- " << profRes.nominal.meanErr << " GeV/c2, "
                << "Gamma_X = " << 1000.0 * profRes.nominal.gamma << " +/- " << 1000.0 * profRes.nominal.gammaErr << " MeV/c2, "
                << "chi2/ndf = " << profRes.nominal.chi2 << "/" << profRes.nominal.ndf << "\n";
        }

        if (runBkgStability)
        {
            DrawDirectBWBackgroundStability(
                hMass.get(),
                mPairMin,
                mPairMax,
                xMassMin,
                xMassMax,
                gammaMin,
                gammaMax,
                outPrefix);
        }

        return profRes;
    }

} // namespace

// ============================================================================
// 1. Original single-pT entry point (kept intact for compatibility)
// ============================================================================
void DirectXRobustnessStudy_BW_expol3v2(
    const char *inputFile = "../AnalysisResults_pid2003.root",
    const char *sparseName = "doublephimeson/SEMassDoublePhi",
    double ptMin = 9.0,
    double ptMax = 100.0,
    double deltaMMax = 0.005,
    const char *outPrefix = "DirectXStudyBW",
    int nominalDirectBkgModel = 3,
    double phiMassMin = 1.00,
    double phiMassMax = 1.04,
    double rapidityMin = 0.0,
    double rapidityMax = 0.8,
    double mPairMin = 2.42,
    double mPairMax = 2.9,
    double pairBinWidth = 0.010,
    double xMassMin = 2.63,
    double xMassMax = 2.75,
    double gammaMin = 0.001,
    double gammaMax = 0.20)
{
    std::unique_ptr<TFile> f(TFile::Open(inputFile, "READ"));
    if (!f || f->IsZombie())
    {
        std::cerr << "ERROR: cannot open " << inputFile << "\n";
        return;
    }

    THnSparseF *hSparse = dynamic_cast<THnSparseF *>(f->Get(sparseName));
    if (!hSparse)
    {
        std::cerr << "ERROR: cannot find THnSparseF " << sparseName << " in " << inputFile << "\n";
        return;
    }

    GammaProfileResult res = RunSinglePtStudy(
        hSparse, ptMin, ptMax, deltaMMax, outPrefix, nominalDirectBkgModel,
        phiMassMin, phiMassMax, rapidityMin, rapidityMax,
        mPairMin, mPairMax, pairBinWidth, xMassMin, xMassMax, gammaMin, gammaMax, true);

    delete res.graph;
    delete res.hMassClone;
}

// ============================================================================
// 2. Grid entry point: Loops pT = 6, 7, 8, 9, 10, 11 GeV/c and plots TWO 3x2 grids:
//    (a) Gamma_X profile scans
//    (b) Free-width BW + exp(pol3) invariant mass fits
// ============================================================================
void DirectXRobustnessStudy_BW_expol3v2(
    const char *inputFile,
    const char *sparseName,
    double ptMax,
    double deltaMMax,
    const char *basePrefix = "XStudyBW",
    bool alsoRunBkgStability = false,
    double phiMassMin = 1.00,
    double phiMassMax = 1.04,
    double rapidityMin = 0.0,
    double rapidityMax = 0.8,
    double mPairMin = 2.42,
    double mPairMax = 2.9,
    double pairBinWidth = 0.010,
    double xMassMin = 2.63,
    double xMassMax = 2.75,
    double gammaMin = 0.001,
    double gammaMax = 0.20)
{
    std::unique_ptr<TFile> f(TFile::Open(inputFile, "READ"));
    if (!f || f->IsZombie())
    {
        std::cerr << "ERROR: cannot open " << inputFile << "\n";
        return;
    }

    THnSparseF *hSparse = dynamic_cast<THnSparseF *>(f->Get(sparseName));
    if (!hSparse)
    {
        std::cerr << "ERROR: cannot find THnSparseF " << sparseName << " in " << inputFile << "\n";
        return;
    }

    const std::vector<int> ptCuts = {6, 7, 8, 9, 10, 11};
    const int nominalDirectBkgModel = 3; // exp(pol3)

    // Canvas 1: 3x2 Gamma_X profile grid
    auto *cProfileGrid = new TCanvas(
        "cDirectBWGammaProfileGrid3x2",
        "Direct BW + exp(pol3) Gamma_X profile (pT = 6..11 GeV/c)",
        1800,
        1050);
    cProfileGrid->Divide(3, 2, 0.008, 0.012);

    // Canvas 2: 3x2 Free-width invariant mass fit grid
    auto *cMassGrid = new TCanvas(
        "cDirectBWMassFitGrid3x2",
        "Direct BW + exp(pol3) free-width mass fits (pT = 6..11 GeV/c)",
        1800,
        1050);
    cMassGrid->Divide(3, 2, 0.008, 0.012);

    std::vector<GammaProfileResult> allResults;
    allResults.reserve(ptCuts.size());

    for (size_t idx = 0; idx < ptCuts.size(); ++idx)
    {
        const int pt = ptCuts[idx];
        const TString ptPrefix = Form("%s_pt%d", basePrefix, pt);

        GammaProfileResult res = RunSinglePtStudy(
            hSparse,
            static_cast<double>(pt),
            ptMax,
            deltaMMax,
            ptPrefix.Data(),
            nominalDirectBkgModel,
            phiMassMin,
            phiMassMax,
            rapidityMin,
            rapidityMax,
            mPairMin,
            mPairMax,
            pairBinWidth,
            xMassMin,
            xMassMax,
            gammaMin,
            gammaMax,
            alsoRunBkgStability);

        const int padIdx = static_cast<int>(idx) + 1;
        const TString panelTitle = Form(
            "p_{T} > %d GeV/#it{c} (%s)",
            pt,
            BackgroundLabel(nominalDirectBkgModel));

        // Draw panel on Profile 3x2 grid
        cProfileGrid->cd(padIdx);
        RenderGammaProfileOnCurrentPad(
            res,
            gammaMin,
            gammaMax,
            nominalDirectBkgModel,
            panelTitle.Data(),
            true);

        // Draw panel on Invariant Mass Fit 3x2 grid
        cMassGrid->cd(padIdx);
        RenderMassFitOnCurrentPad(
            res,
            mPairMin,
            mPairMax,
            nominalDirectBkgModel,
            panelTitle.Data(),
            true);

        allResults.push_back(res);
    }

    const TString profGridOut = Form(
        "%s_pt6to11_3x2_directBWGammaProfile_%s",
        basePrefix,
        BackgroundTag(nominalDirectBkgModel).Data());

    const TString massGridOut = Form(
        "%s_pt6to11_3x2_directBWMassFit_%s",
        basePrefix,
        BackgroundTag(nominalDirectBkgModel).Data());

    cProfileGrid->SaveAs(Form("%s.pdf", profGridOut.Data()));
    cProfileGrid->SaveAs(Form("%s.png", profGridOut.Data()));

    cMassGrid->SaveAs(Form("%s.pdf", massGridOut.Data()));
    cMassGrid->SaveAs(Form("%s.png", massGridOut.Data()));

    std::cout
        << "\n============================================================\n"
        << " 3x2 GRID STUDY FINISHED\n"
        << " Saved profile grid:\n"
        << "   " << profGridOut.Data() << ".pdf / .png\n"
        << " Saved free-width invariant mass fit grid:\n"
        << "   " << massGridOut.Data() << ".pdf / .png\n"
        << " Individual profiles saved as: " << basePrefix << "_pt<6..11>_directBWGammaProfile_expPol3.pdf\n"
        << "============================================================\n";

    delete cProfileGrid;
    delete cMassGrid;
    for (auto &r : allResults)
    {
        delete r.graph;
        delete r.hMassClone;
    }
}