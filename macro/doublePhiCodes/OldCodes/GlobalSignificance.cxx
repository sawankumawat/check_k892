// ============================================================================
// globalSignificance.C
//
// Look-elsewhere effect (global significance) for a peak search in a 1D
// invariant-mass histogram. Plain ROOT, no RooFit.
//
// Two estimates are produced:
//   (1) Toy MC: background-only pseudo-experiments, each scanned in peak
//       position exactly like the data. p_global = P(q_max,toy >= q_max,data).
//   (2) Gross-Vitells: count upcrossings of q(M) at a low level u0 in the toys,
//       extrapolate to the observed level:  <N(u)> = <N(u0)> exp(-(u-u0)/2)
//       p_global ~ p_local + <N(u)>      (valid for ONE scanned parameter,
//                                          i.e. a fixed width, see notes below)
//
// Required function layout (same as doublePhiOpti5Voigt.cxx):
//   fitSB : par0 = yield, par1 = mass, par2 = resolution (fixed),
//           par3 = width, par4... = background parameters
//   fitB  : background-only function, parameters = par4... of fitSB
//
// Usage (put  #include "globalSignificance.C"  at the top of your macro, then
// call this AFTER the S+B and B-only fits):
//
//   LEEConfig cfg;
//   cfg.mLo = 2.55;  cfg.mHi = 2.85;  cfg.step = 0.003;
//   cfg.nToys = 300;
//   cfg.widths = { widthFit };            // fixed width(s) used in the scan
//   GlobalSignificance(hInvMass, fitFunc, fitBOnly, FIT_MIN, FIT_MAX, cfg);
//
// NOTE: written without access to a ROOT installation; compile/run it on
// a small number of toys first (nToys = 20) to check it behaves.
// ============================================================================

#include <vector>
#include <iostream>
#include <algorithm>
#include "TH1D.h"
#include "TF1.h"
#include "TMath.h"
#include "TRandom3.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLine.h"
#include "TLegend.h"
#include "TStopwatch.h"
#include "TString.h"

struct LEEConfig
{
    // region in which the peak position is allowed to be (GeV). This choice
    // defines the trials factor: use the region you would have been happy to
    // call a discovery in, and report it together with the result.
    double mLo = 2.55;
    double mHi = 2.85;
    double step = 0.003; // scan step, must be < resolution/2 or so

    int nToys = 300;
    double u0 = 0.5; // Gross-Vitells reference level

    // width treatment in the scan
    bool floatWidth = false;    // true: width free in [gMin, gMax] at every mass
    std::vector<double> widths; // false: fixed widths; best q over this list is used
    double gMin = 0.002;        // GeV
    double gMax = 0.05;         // GeV

    bool useIntegral = false; // true: "I" fit option (integral in bin), slower
    int nStart = 1;           // number of starting values for the yield (1 or 2)
    int seed = 12345;
    TString outPng = "globalSignificance.png";
};

// ---------------------------------------------------------------------------
// Poisson negative log-likelihood (n! term dropped). f must be counts/bin.
// Bin selection mirrors ROOT (bin centre inside the fit range).
// ---------------------------------------------------------------------------
double LEE_NLL(TH1D *h, TF1 *f, double xmin, double xmax, bool useInt)
{
    double nll = 0.;
    for (int i = 1; i <= h->GetNbinsX(); ++i)
    {
        const double lo = h->GetXaxis()->GetBinLowEdge(i);
        const double hi = h->GetXaxis()->GetBinUpEdge(i);
        const double xc = 0.5 * (lo + hi);
        if (xc < xmin || xc > xmax)
            continue;
        double mu = useInt ? f->Integral(lo, hi) / (hi - lo) : f->Eval(xc);
        if (mu < 1e-9)
            mu = 1e-9;
        nll += mu - h->GetBinContent(i) * TMath::Log(mu);
    }
    return nll;
}

void LEE_Fit(TH1D *h, TF1 *f, const LEEConfig &c, double xmin, double xmax)
{
    TString opt = "LQN"; // likelihood, quiet, do not store/draw
    if (c.useIntegral)
        opt += "I";
    h->Fit(f, opt, "", xmin, xmax);
}

// ---------------------------------------------------------------------------
// q(M) scan on one histogram (data or toy)
// ---------------------------------------------------------------------------
void LEE_Scan(TH1D *h, TF1 *fSB, TF1 *fB, const std::vector<double> &pB0,
              double yield0, double yMax, double resolution,
              const std::vector<double> &grid, const std::vector<double> &widths,
              const LEEConfig &c, double xmin, double xmax,
              std::vector<double> &q)
{
    const int nB = (int)pB0.size();

    // background-only fit
    for (int i = 0; i < nB; ++i)
        fB->SetParameter(i, pB0[i]);
    LEE_Fit(h, fB, c, xmin, xmax);
    const double nllB = LEE_NLL(h, fB, xmin, xmax, c.useIntegral);

    q.assign(grid.size(), 0.);
    const int nW = c.floatWidth ? 1 : (int)widths.size();

    for (size_t k = 0; k < grid.size(); ++k)
    {
        double best = 0.;
        for (int iw = 0; iw < nW; ++iw)
        {
            for (int s = 0; s < c.nStart; ++s)
            {
                fSB->SetParameter(0, yield0 * (s == 0 ? 1.0 : 0.2));
                fSB->SetParLimits(0, 0., yMax);
                fSB->FixParameter(1, grid[k]);
                fSB->FixParameter(2, resolution);
                if (c.floatWidth)
                {
                    fSB->SetParameter(3, widths[0]);
                    fSB->SetParLimits(3, c.gMin, c.gMax);
                }
                else
                {
                    fSB->FixParameter(3, widths[iw]);
                }
                for (int i = 0; i < nB; ++i) // start from the B-only fit
                    fSB->SetParameter(4 + i, fB->GetParameter(i));

                LEE_Fit(h, fSB, c, xmin, xmax);
                const double nllSB = LEE_NLL(h, fSB, xmin, xmax, c.useIntegral);
                best = TMath::Max(best, 2.0 * (nllB - nllSB));
            }
        }
        q[k] = best;
    }
}

void LEE_FillToy(TH1D *hToy, TF1 *fGen, double xmin, double xmax, bool useInt, TRandom3 &rng)
{
    hToy->Reset();
    for (int i = 1; i <= hToy->GetNbinsX(); ++i)
    {
        const double lo = hToy->GetXaxis()->GetBinLowEdge(i);
        const double hi = hToy->GetXaxis()->GetBinUpEdge(i);
        const double xc = 0.5 * (lo + hi);
        if (xc < xmin || xc > xmax)
            continue;
        const double mu = useInt ? fGen->Integral(lo, hi) / (hi - lo) : fGen->Eval(xc);
        hToy->SetBinContent(i, rng.Poisson(TMath::Max(mu, 0.)));
    }
}

int LEE_Upcrossings(const std::vector<double> &q, double u0)
{
    int n = 0;
    for (size_t i = 1; i < q.size(); ++i)
        if (q[i - 1] < u0 && q[i] >= u0)
            ++n;
    return n;
}

// ---------------------------------------------------------------------------
// Main entry point
// ---------------------------------------------------------------------------
void GlobalSignificance(TH1D *hData, TF1 *fitSB, TF1 *fitB, double xmin, double xmax, LEEConfig c = LEEConfig())
{
    const int nB = fitB->GetNpar();
    if (fitSB->GetNpar() != 4 + nB)
    {
        std::cout << "ERROR: fitSB must have 4 + fitB->GetNpar() parameters "
                  << "(yield, mass, resolution, width, background...)" << std::endl;
        return;
    }

    const bool oldDir = TH1::AddDirectoryStatus();
    TH1::AddDirectory(kFALSE);
    TRandom3 rng(c.seed);

    const double resolution = fitSB->GetParameter(2);
    const double yield0 = TMath::Max(fitSB->GetParameter(0), 1e-6);
    double lo = 0., hi = 0.;
    fitSB->GetParLimits(0, lo, hi);
    const double yMax = (hi > lo) ? hi : 100. * yield0;

    if (c.widths.empty())
        c.widths.push_back(fitSB->GetParameter(3));
    const bool singleFixedWidth = (!c.floatWidth && c.widths.size() == 1);

    // private clones (the caller's functions are not touched)
    TF1 *fSB = (TF1 *)fitSB->Clone("lee_fSB");
    TF1 *fB = (TF1 *)fitB->Clone("lee_fB");
    TF1 *fGen = (TF1 *)fitB->Clone("lee_fGen");
    for (int i = 0; i < nB; ++i)
        fSB->ReleaseParameter(4 + i); // background must float in the S+B fit
    for (int i = 0; i < nB; ++i)
        fB->ReleaseParameter(i);

    std::vector<double> grid;
    for (double m = c.mLo; m <= c.mHi + 1e-9; m += c.step)
        grid.push_back(m);

    std::vector<double> pB0(nB);
    for (int i = 0; i < nB; ++i)
        pB0[i] = fitB->GetParameter(i);

    // ---------------- observed scan ----------------
    std::vector<double> qObs;
    LEE_Scan(hData, fSB, fB, pB0, yield0, yMax, resolution, grid, c.widths, c, xmin, xmax, qObs);

    // null model for the toys = background-only fit to the data
    for (int i = 0; i < nB; ++i)
    {
        fGen->SetParameter(i, fB->GetParameter(i));
        pB0[i] = fB->GetParameter(i);
    }

    double qObsMax = 0., mHat = grid[0];
    for (size_t k = 0; k < grid.size(); ++k)
        if (qObs[k] > qObsMax)
        {
            qObsMax = qObs[k];
            mHat = grid[k];
        }
    const int nUpData = LEE_Upcrossings(qObs, c.u0);

    std::cout << "\n=== Observed scan: " << grid.size() << " mass points in ["
              << c.mLo << ", " << c.mHi << "] GeV ===" << std::endl;
    std::cout << "q_max = " << qObsMax << " at M = " << mHat << " GeV" << std::endl;

    // ---------------- background-only toys ----------------
    TH1D *hToy = new TH1D("lee_hToy", "", hData->GetNbinsX(),
                          hData->GetXaxis()->GetXmin(), hData->GetXaxis()->GetXmax());
    std::vector<double> qmaxToy;
    std::vector<int> nUpToy;
    TStopwatch sw;
    sw.Start();
    for (int t = 0; t < c.nToys; ++t)
    {
        LEE_FillToy(hToy, fGen, xmin, xmax, c.useIntegral, rng);
        std::vector<double> q;
        LEE_Scan(hToy, fSB, fB, pB0, yield0, yMax, resolution, grid, c.widths, c, xmin, xmax, q);
        qmaxToy.push_back(*std::max_element(q.begin(), q.end()));
        nUpToy.push_back(LEE_Upcrossings(q, c.u0));
        if ((t + 1) % 25 == 0 || t + 1 == c.nToys)
            std::cout << "  toy " << (t + 1) << "/" << c.nToys
                      << "   elapsed " << sw.RealTime() << " s" << std::endl;
        sw.Continue();
    }

    // ---------------- statistics ----------------
    const double pLocal = 0.5 * TMath::Prob(qObsMax, 1);
    const double zLocal = TMath::Sqrt(qObsMax);

    int nExceed = 0;
    for (size_t t = 0; t < qmaxToy.size(); ++t)
        if (qmaxToy[t] >= qObsMax)
            ++nExceed;
    const double pToy = (double)nExceed / c.nToys;
    const double pToyErr = TMath::Sqrt(TMath::Max(pToy * (1. - pToy), 0.) / c.nToys);

    double meanNup = 0.;
    for (size_t t = 0; t < nUpToy.size(); ++t)
        meanNup += nUpToy[t];
    meanNup /= TMath::Max(1, (int)nUpToy.size());

    const double nAtObs = meanNup * TMath::Exp(-(qObsMax - c.u0) / 2.0);
    const double pGV = TMath::Min(1.0, pLocal + nAtObs);

    std::cout << "\n==============================================" << std::endl;
    std::cout << "        LOOK-ELSEWHERE RESULT" << std::endl;
    std::cout << "==============================================" << std::endl;
    std::cout << "Search region        : [" << c.mLo << ", " << c.mHi << "] GeV, step " << c.step << std::endl;
    std::cout << "Width treatment      : " << (c.floatWidth ? "floated in scan" : Form("fixed (%d value(s))", (int)c.widths.size())) << std::endl;
    std::cout << "q_max (data)         : " << qObsMax << "  at M = " << mHat << " GeV" << std::endl;
    std::cout << "Local  p, Z          : " << pLocal << " , " << zLocal << " sigma" << std::endl;

    std::cout << "\n[Toys]  N = " << c.nToys << ", exceeding: " << nExceed << std::endl;
    if (nExceed > 0)
    {
        std::cout << "Global p             : " << pToy << " +/- " << pToyErr << std::endl;
        std::cout << "Global Z             : " << -TMath::NormQuantile(pToy) << " sigma" << std::endl;
        std::cout << "Trials factor        : " << pToy / pLocal << std::endl;
    }
    else
    {
        std::cout << "Global p             : < " << 1.0 / c.nToys << " (no toy exceeded q_max)" << std::endl;
        std::cout << "Global Z             : > " << -TMath::NormQuantile(1.0 / c.nToys)
                  << " sigma (use the Gross-Vitells number below)" << std::endl;
    }

    if (singleFixedWidth)
    {
        std::cout << "\n[Gross-Vitells]  u0 = " << c.u0 << std::endl;
        std::cout << "<N(u0)> from toys    : " << meanNup << "   (data scan: " << nUpData << ")" << std::endl;
        std::cout << "<N(q_max)>           : " << nAtObs << std::endl;
        std::cout << "Global p             : " << pGV << std::endl;
        std::cout << "Global Z             : " << -TMath::NormQuantile(pGV) << " sigma" << std::endl;
        std::cout << "Trials factor        : " << pGV / pLocal << std::endl;
    }
    else
    {
        std::cout << "\n[Gross-Vitells] skipped: the formula above is for one scanned "
                  << "parameter (fixed single width). Use the toy result." << std::endl;
    }
    std::cout << "==============================================\n"
              << std::endl;

    // ---------------- plots ----------------
    TCanvas *cv = new TCanvas("cLEE", "Look-elsewhere", 1200, 500);
    cv->Divide(2, 1);

    cv->cd(1);
    TGraph *gq = new TGraph((int)grid.size());
    for (size_t k = 0; k < grid.size(); ++k)
        gq->SetPoint((int)k, grid[k], qObs[k]);
    gq->SetTitle("Observed scan;#it{M} (GeV/#it{c}^{2});#it{q}_{0}(#it{M})");
    gq->SetLineWidth(2);
    gq->Draw("AL");
    TLine *lu0 = new TLine(c.mLo, c.u0, c.mHi, c.u0);
    lu0->SetLineStyle(2);
    lu0->Draw();

    cv->cd(2);
    gPad->SetLogy();
    const double qToyMax = qmaxToy.empty() ? 0. : *std::max_element(qmaxToy.begin(), qmaxToy.end());
    const double uMax = 1.25 * TMath::Max(qObsMax, qToyMax) + 1.0;
    const double yMin = TMath::Max(1e-12, TMath::Min(0.5 / c.nToys, pGV / 5.0));
    gPad->DrawFrame(0, yMin, uMax, 1.5, ";#it{u};P(#it{q}_{max} #geq #it{u})");

    TGraph *gToy = new TGraph();
    TGraph *gGV = new TGraph();
    TGraph *gLoc = new TGraph();
    const int nPts = 120;
    for (int j = 0; j <= nPts; ++j)
    {
        const double u = uMax * j / nPts;
        int cnt = 0;
        for (size_t t = 0; t < qmaxToy.size(); ++t)
            if (qmaxToy[t] >= u)
                ++cnt;
        if (cnt > 0)
            gToy->SetPoint(gToy->GetN(), u, (double)cnt / c.nToys);
        const double pl = TMath::Max(0.5 * TMath::Prob(u, 1), 1e-300);
        if (u > 0)
            gLoc->SetPoint(gLoc->GetN(), u, pl);
        if (singleFixedWidth && u >= c.u0)
            gGV->SetPoint(gGV->GetN(), u,
                          TMath::Min(1.0, pl + meanNup * TMath::Exp(-(u - c.u0) / 2.0)));
    }
    gLoc->SetLineColor(kGray + 1);
    gLoc->SetLineWidth(2);
    gLoc->Draw("L same");
    gToy->SetLineColor(kBlack);
    gToy->SetLineWidth(2);
    if (gToy->GetN() > 0)
        gToy->Draw("L same");
    gGV->SetLineColor(kRed + 1);
    gGV->SetLineStyle(2);
    gGV->SetLineWidth(2);
    if (gGV->GetN() > 0)
        gGV->Draw("L same");
    TLine *lobs = new TLine(qObsMax, yMin, qObsMax, 1.0);
    lobs->SetLineColor(kBlue);
    lobs->SetLineWidth(2);
    lobs->Draw();

    TLegend *leg = new TLegend(0.45, 0.65, 0.9, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->AddEntry(gLoc, "Local (1/2 #chi^{2}_{1})", "l");
    leg->AddEntry(gToy, "Toys: P(q_{max} #geq u)", "l");
    if (gGV->GetN() > 0)
        leg->AddEntry(gGV, "Gross-Vitells", "l");
    leg->AddEntry(lobs, "Observed q_{max}", "l");
    leg->Draw();

    cv->SaveAs(c.outPng);

    // cleanup
    delete fSB;
    delete fB;
    delete fGen;
    delete hToy;
    TH1::AddDirectory(oldDir);
}