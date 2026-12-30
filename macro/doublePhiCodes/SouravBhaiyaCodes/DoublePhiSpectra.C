#include "TGraphAsymmErrors.h"
#include "Math/Minimizer.h"
#include "Math/Factory.h"
#include "Math/Functor.h"
// ROOT 6 macro derived from the supplied DoublePhi_analysis.C.
// Usage: root -l -b -q 'DoublePhiPaperV8.C+("AnalysisResults_MorePhiBins.root","paper",4000,12345)'
// Nominal mass window [2.420,2.900), 8 MeV bins, full stored rapidity.
// Input is a counts histogram. Each call should use a new output directory.
#include <array>
#include <random>
#include <stdexcept>
#include <numeric>
#include "TEfficiency.h"
#include "Math/QuantFuncMathCore.h"
#include "TGraphErrors.h"
#include "TDecompChol.h"
#include "TPad.h"
//                       with Breit-Wigner + exp(pol3), and saves phi purity
//                       S/(S+B) in fitted-mean +/- phiPurityHalfWidth.
//
#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <initializer_list>
#include <limits>
#include <memory>
#include <utility>

#include "TFile.h"
#include "TH1D.h"
#include "TH2.h"
#include "TH2D.h"
#include "TH3D.h"
#include "THnSparse.h"
#include "TAxis.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TEllipse.h"
#include "TGraph.h"
#include "TGraphAsymmErrors.h"
#include "TGaxis.h"
#include "TBox.h"
#include "TMath.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TFitResultPtr.h"
#include "TMatrixDSym.h"
#include "TROOT.h"
#include "TSystem.h"
#include "TNamed.h"
#include "TString.h"
#include "TDirectory.h"
#include "TPaveText.h"

#include "RooRealVar.h"
#include "RooDataHist.h"
#include "RooHistPdf.h"
#include "RooGenericPdf.h"
#include "RooFormulaVar.h"
#include "RooArgList.h"
#include "RooArgSet.h"
#include "RooBreitWigner.h"
#include "RooChebychev.h"
#include "RooProdPdf.h"
#include "RooAddPdf.h"
#include "RooAbsPdf.h"
#include "RooAbsReal.h"
#include "RooPlot.h"
#include "RooFitResult.h"
#include "RooMinimizer.h"
#include "RooMsgService.h"
#include "RooWorkspace.h"
#include "RooVoigtian.h"

#include "RooStats/ModelConfig.h"
#include "RooStats/AsymptoticCalculator.h"
#include "RooStats/HypoTestResult.h"

#include "../../src/style.h"

using namespace RooFit;

int rebinFactor = 8;

namespace
{

  const int kAxisMPair = 0;
  const int kAxisPtPair = 1;
  const int kAxisRapidity = 3;
  const int kAxisM1 = 4;
  const int kAxisM2 = 5;
  const int kAxisDeltaM = 6;

  // Pair-rapidity selection shared by every native sparse projection and by the
  // one explicit posterior loop.  It is configured once in DoublePhi_analysis.
  double gRapidityMin = 0.0;
  double gRapidityMax = 0.8;

  double gRejectMin = -1.0;
  double gRejectMax = -1.0;
  int gContOrder = 3;
  int gContModel = 1;     // 0 = polynomial, 1 = exp(polynomial), 2 = Chebyshev polynomial
  double gContX0 = 0.0;   // centre used for stable polynomial powers: dx = M - gContX0
  double gContXMin = 0.0; // range used for Chebyshev mapping
  double gContXMax = 1.0;

  // Single-phi signal model used in every 2D m(phi1)-m(phi2) fit.
  // The common Breit-Wigner mean and width are fitted globally.
  double gPhiBWGammaInit = 0.0042;
  double gPhiBWGammaMin = 0.0010;
  double gPhiBWGammaMax = 0.0200;

  bool gUseVoigtian = false;
  double gPhiPDGWidth = 0.004249; // PDG phi(1020) full width in GeV/c^2
  double gPhiSigmaInit = 0.0012;  // Initial Gaussian resolution (GeV/c^2)
  double gPhiSigmaMin = 0.0001;
  double gPhiSigmaMax = 0.0100;

  // Direct M(phi phi) background model:
  //   0 = exp(pol3), 1 = Chebyshev-3.
  const char *DirectBackgroundLabel(int model)
  {
    const char *names[] = {"exp(pol3)", "Chebyshev-3", "exp(pol2)", "Pol3", "exp(pol4)", "Chebyshev-4", "threshold times exponential"};
    return names[model];
  }

  TString BackgroundModelTag(int model, int order)
  {
    const int ord = std::max(1, std::min(order, 4));
    if (model == 2)
      return Form("Chebyshev%d", ord);
    if (model == 1)
      return Form("expPol%d", ord);
    return Form("pol%d", ord);
  }

  TString DirectBackgroundTag(int model)
  {
    return model == 1 ? "Chebyshev3" : "expPol3";
  }

  struct Fit2DResult
  {
    double nonSSVariance = 0;
    double yieldCov[4][4]{};
    bool ok = false;

    bool useVoigtian = false;
    double sigma = 0.0; // fitted Gaussian resolution (used when useVoigtian == true)
    double sigmaErr = 0.0;

    double mean = 1.0194;
    double meanErr = 0.0;
    double gamma = 0.0042; // fitted Breit-Wigner width
    double gammaErr = 0.0;

    double nSS = 0.0;
    double nSB = 0.0;
    double nBS = 0.0;
    double nBB = 0.0;

    double nSSErr = 0.0;
    double nSBErr = 0.0;
    double nBSErr = 0.0;
    double nBBErr = 0.0;

    double c1m1 = 0.0, c2m1 = 0.0, c3m1 = 0.0;
    double c1m2 = 0.0, c2m2 = 0.0, c3m2 = 0.0;

    int chebOrder = 2;
    double phiMassMin = 1.000;
    double phiMassMax = 1.040;
  };

  RooFitResult *MinimizeExtendedNLL(RooAbsPdf &model, RooDataHist &data)
  {
    std::unique_ptr<RooAbsReal> nll(model.createNLL(data, Extended(true), Offset(true)));
    RooMinimizer minim(*nll);
    minim.setPrintLevel(-1);
    minim.setStrategy(1);
    minim.setEps(1e-6);
    minim.optimizeConst(2);

    int status = minim.minimize("Minuit2", "Migrad");
    if (status != 0)
    {
      std::cout << "First Migrad status = " << status << ", retry strategy 2\n";
      minim.setStrategy(2);
      status = minim.minimize("Minuit2", "Migrad");
    }
    minim.hesse();
    return minim.save("fit2DResult", "fit2DResult");
  }

  void FillChebCoeffList(RooArgList &list, std::vector<std::unique_ptr<RooRealVar>> &store, const char *prefix, int order)
  {
    const int ord = std::max(1, std::min(order, 3));
    for (int i = 1; i <= ord; ++i)
    {
      store.emplace_back(new RooRealVar(Form("%s_c%d", prefix, i), Form("%s_c%d", prefix, i), 0.0, -1.0, 1.0));
      list.add(*store.back());
    }
  }

  double ChebPdf(double x, double xmin, double xmax, double c1, double c2, double c3, int order);
  double BWPdf(double x, double xmin, double xmax, double mean, double gamma);

  Fit2DResult FitFull2DMass(TH2D *h2, double phiMassMin, double phiMassMax, int chebOrder, const char *outPrefix)
  {
    Fit2DResult res;
    res.phiMassMin = phiMassMin;
    res.phiMassMax = phiMassMax;
    res.chebOrder = std::max(1, std::min(chebOrder, 3));

    if (!h2 || h2->Integral() <= 0.0)
    {
      std::cerr << "ERROR: empty h2 passed to FitFull2DMass.\n";
      return res;
    }

    RooRealVar m1("m1", "M_{#phi,1}", phiMassMin, phiMassMax, "GeV/c^{2}");
    RooRealVar m2("m2", "M_{#phi,2}", phiMassMin, phiMassMax, "GeV/c^{2}");
    RooDataHist data2D("data2D", "data2D", RooArgList(m1, m2), h2);

    res.useVoigtian = gUseVoigtian;

    RooRealVar mean("mean", "m_{#phi}", 1.019461, 1.0170, 1.0215);
    RooRealVar gamma("gamma", "#Gamma_{#phi}",
                     gUseVoigtian ? gPhiPDGWidth : gPhiBWGammaInit,
                     gPhiBWGammaMin, gPhiBWGammaMax);
    RooRealVar sigma("sigma", "#sigma_{#phi}", gPhiSigmaInit, gPhiSigmaMin, gPhiSigmaMax);

    std::unique_ptr<RooAbsPdf> sig1, sig2;
    if (gUseVoigtian)
    {
      gamma.setConstant(true); // Fixed to PDG width (4.249 MeV/c^2)
      sig1.reset(new RooVoigtian("sig1", "Voigt(M1)", m1, mean, gamma, sigma));
      sig2.reset(new RooVoigtian("sig2", "Voigt(M2)", m2, mean, gamma, sigma));
    }
    else
    {
      sigma.setVal(0.0);
      sigma.setConstant(true);
      sig1.reset(new RooBreitWigner("sig1", "BW(M1)", m1, mean, gamma));
      sig2.reset(new RooBreitWigner("sig2", "BW(M2)", m2, mean, gamma));
    }

    RooArgList coeffs1;
    RooArgList coeffs2;
    std::vector<std::unique_ptr<RooRealVar>> coeffStore1;
    std::vector<std::unique_ptr<RooRealVar>> coeffStore2;
    FillChebCoeffList(coeffs1, coeffStore1, "m1", res.chebOrder);
    FillChebCoeffList(coeffs2, coeffStore2, "m2", res.chebOrder);

    RooChebychev bkg1("bkg1", "B(M1)", m1, coeffs1);
    RooChebychev bkg2("bkg2", "B(M2)", m2, coeffs2);

    RooProdPdf pdfSS("pdfSS", "S(M1)S(M2)", RooArgSet(*sig1, *sig2));
    RooProdPdf pdfSB("pdfSB", "S(M1)B(M2)", RooArgSet(*sig1, bkg2));
    RooProdPdf pdfBS("pdfBS", "B(M1)S(M2)", RooArgSet(bkg1, *sig2));
    RooProdPdf pdfBB("pdfBB", "B(M1)B(M2)", RooArgSet(bkg1, bkg2));

    const double nTot = h2->Integral(1, h2->GetNbinsX(), 1, h2->GetNbinsY());

    RooRealVar nSS("nSS", "N_{SS}", 0.20 * nTot, 0.0, 2.0 * nTot);
    RooRealVar nSB("nSB", "N_{SB}", 0.25 * nTot, 0.0, 2.0 * nTot);
    RooRealVar nBS("nBS", "N_{BS}", 0.25 * nTot, 0.0, 2.0 * nTot);
    RooRealVar nBB("nBB", "N_{BB}", 0.30 * nTot, 0.0, 2.0 * nTot);

    RooAddPdf model2D("model2D", "SS+SB+BS+BB", RooArgList(pdfSS, pdfSB, pdfBS, pdfBB), RooArgList(nSS, nSB, nBS, nBB));

    std::unique_ptr<RooFitResult> fit(MinimizeExtendedNLL(model2D, data2D));

    res.ok = fit && fit->status() == 0;
    res.mean = mean.getVal();
    res.meanErr = mean.getError();
    res.gamma = gamma.getVal();
    res.gammaErr = gamma.getError();
    res.nSS = nSS.getVal();
    res.nSB = nSB.getVal();
    res.nBS = nBS.getVal();
    res.nBB = nBB.getVal();
    res.nSSErr = nSS.getError();
    res.nSBErr = nSB.getError();
    res.nBSErr = nBS.getError();
    res.nBBErr = nBB.getError();
    res.sigma = gUseVoigtian ? sigma.getVal() : 0.0;
    res.sigmaErr = gUseVoigtian ? sigma.getError() : 0.0;

    if (coeffStore1.size() > 0)
      res.c1m1 = coeffStore1[0]->getVal();
    if (coeffStore1.size() > 1)
      res.c2m1 = coeffStore1[1]->getVal();
    if (coeffStore1.size() > 2)
      res.c3m1 = coeffStore1[2]->getVal();
    if (coeffStore2.size() > 0)
      res.c1m2 = coeffStore2[0]->getVal();
    if (coeffStore2.size() > 1)
      res.c2m2 = coeffStore2[1]->getVal();
    if (coeffStore2.size() > 2)
      res.c3m2 = coeffStore2[2]->getVal();

    return res;
  }
  double ChebRaw(double x, double xmin, double xmax, double c1, double c2, double c3, int order)
  {
    const double t = 2.0 * (x - xmin) / (xmax - xmin) - 1.0;
    double val = 1.0;
    if (order >= 1)
      val += c1 * t;
    if (order >= 2)
      val += c2 * (2.0 * t * t - 1.0);
    if (order >= 3)
      val += c3 * (4.0 * t * t * t - 3.0 * t);
    return std::max(0.0, val);
  }

  double ChebNormIntegral(double xmin, double xmax, double c2, int order)
  {
    const double width = xmax - xmin;
    double integ = width;
    if (order >= 2)
      integ *= (1.0 - c2 / 3.0);
    if (integ <= 0.0 || !std::isfinite(integ))
      integ = width;
    return integ;
  }

  double ChebPdf(double x, double xmin, double xmax, double c1, double c2, double c3, int order)
  {
    return ChebRaw(x, xmin, xmax, c1, c2, c3, order) / ChebNormIntegral(xmin, xmax, c2, order);
  }

  double BWRaw(double x, double mean, double gamma)
  {
    const double half = 0.5 * gamma;
    return 1.0 / ((x - mean) * (x - mean) + half * half);
  }

  double BWNormIntegral(double xmin, double xmax, double mean, double gamma)
  {
    const double half = 0.5 * gamma;
    if (half <= 0.0)
      return 1.0;
    return (std::atan((xmax - mean) / half) - std::atan((xmin - mean) / half)) / half;
  }

  double BWPdf(double x, double xmin, double xmax, double mean, double gamma)
  {
    const double integ = BWNormIntegral(xmin, xmax, mean, gamma);
    if (integ <= 0.0 || !std::isfinite(integ))
      return 0.0;
    return BWRaw(x, mean, gamma) / integ;
  }

  double VoigtPdf(double x, double xmin, double xmax, double mean, double gamma, double sigma)
  {
    const int nSteps = 200; // Simpson's rule over [xmin, xmax]
    const double h = (xmax - xmin) / nSteps;
    double integ = 0.0;
    for (int i = 0; i <= nSteps; ++i)
    {
      const double xi = xmin + i * h;
      const double w = (i == 0 || i == nSteps) ? 1.0 : ((i % 2 == 1) ? 4.0 : 2.0);
      integ += w * TMath::Voigt(xi - mean, sigma, gamma);
    }
    integ *= (h / 3.0);
    if (integ <= 0.0 || !std::isfinite(integ))
      return 0.0;
    return TMath::Voigt(x - mean, sigma, gamma) / integ;
  }

  double PhiSigPdf(double x, double xmin, double xmax, const Fit2DResult &fit)
  {
    if (fit.useVoigtian)
      return VoigtPdf(x, xmin, xmax, fit.mean, fit.gamma, fit.sigma);
    return BWPdf(x, xmin, xmax, fit.mean, fit.gamma);
  }

  double PosteriorSSProbability(double m1, double m2, const Fit2DResult &fit)
  {
    if (!fit.ok)
      return -1.0;
    const double s1 = PhiSigPdf(m1, fit.phiMassMin, fit.phiMassMax, fit);
    const double s2 = PhiSigPdf(m2, fit.phiMassMin, fit.phiMassMax, fit);
    const double b1 = ChebPdf(m1, fit.phiMassMin, fit.phiMassMax, fit.c1m1, fit.c2m1, fit.c3m1, fit.chebOrder);
    const double b2 = ChebPdf(m2, fit.phiMassMin, fit.phiMassMax, fit.c1m2, fit.c2m2, fit.c3m2, fit.chebOrder);

    const double aSS = std::max(0.0, fit.nSS) * s1 * s2;
    const double total = aSS + std::max(0.0, fit.nSB) * s1 * b2 + std::max(0.0, fit.nBS) * b1 * s2 + std::max(0.0, fit.nBB) * b1 * b2;
    if (!(total > 0.0) || !std::isfinite(total))
      return -1.0;
    return std::max(0.0, std::min(1.0, aSS / total));
  }
  Fit2DResult Fit2DMassOneMPairBin(TH2D *h2, const Fit2DResult &globalFit, double phiMassMin, double phiMassMax, int chebOrder, int yieldMode, const char *savePrefix = "")
  {
    // yieldMode = 1: fix all shape parameters from the global 2D fit; float only SS/SB/BS/BB yields.
    // yieldMode = 2: float shape parameters as well. This is less stable and needs high statistics per bin.
    Fit2DResult res;
    res.phiMassMin = phiMassMin;
    res.phiMassMax = phiMassMax;
    res.chebOrder = std::max(1, std::min(chebOrder, 3));

    if (!h2 || h2->Integral() <= 0.0)
      return res;

    const bool fixShape = (yieldMode == 1);
    const double nTot = h2->Integral(1, h2->GetNbinsX(), 1, h2->GetNbinsY());
    if (nTot <= 0.0)
      return res;

    RooRealVar m1("m1", "M_{#phi,1}", phiMassMin, phiMassMax, "GeV/c^{2}");
    RooRealVar m2("m2", "M_{#phi,2}", phiMassMin, phiMassMax, "GeV/c^{2}");
    RooDataHist data2D("data2D_bin", "data2D_bin", RooArgList(m1, m2), h2);

    res.useVoigtian = globalFit.useVoigtian;

    RooRealVar mean("mean_bin", "m_{#phi}", globalFit.mean, 1.0170, 1.0215);
    RooRealVar gamma("gamma_bin", "#Gamma_{#phi}", globalFit.gamma, gPhiBWGammaMin, gPhiBWGammaMax);
    RooRealVar sigma("sigma_bin", "#sigma_{#phi}",
                     globalFit.useVoigtian ? globalFit.sigma : gPhiSigmaInit,
                     gPhiSigmaMin, gPhiSigmaMax);

    if (fixShape || globalFit.useVoigtian)
      gamma.setConstant(true);
    if (fixShape)
    {
      mean.setConstant(true);
      sigma.setConstant(true);
    }

    std::unique_ptr<RooAbsPdf> sig1, sig2;
    if (globalFit.useVoigtian)
    {
      sig1.reset(new RooVoigtian("sig1_bin", "Voigt(M1)", m1, mean, gamma, sigma));
      sig2.reset(new RooVoigtian("sig2_bin", "Voigt(M2)", m2, mean, gamma, sigma));
    }
    else
    {
      sig1.reset(new RooBreitWigner("sig1_bin", "BW(M1)", m1, mean, gamma));
      sig2.reset(new RooBreitWigner("sig2_bin", "BW(M2)", m2, mean, gamma));
    }

    RooRealVar c1m1("m1_c1_bin", "m1_c1_bin", globalFit.c1m1, -1.0, 1.0);
    RooRealVar c2m1("m1_c2_bin", "m1_c2_bin", globalFit.c2m1, -1.0, 1.0);
    RooRealVar c3m1("m1_c3_bin", "m1_c3_bin", globalFit.c3m1, -1.0, 1.0);
    RooRealVar c1m2("m2_c1_bin", "m2_c1_bin", globalFit.c1m2, -1.0, 1.0);
    RooRealVar c2m2("m2_c2_bin", "m2_c2_bin", globalFit.c2m2, -1.0, 1.0);
    RooRealVar c3m2("m2_c3_bin", "m2_c3_bin", globalFit.c3m2, -1.0, 1.0);

    if (fixShape)
    {
      c1m1.setConstant(true);
      c2m1.setConstant(true);
      c3m1.setConstant(true);
      c1m2.setConstant(true);
      c2m2.setConstant(true);
      c3m2.setConstant(true);
    }

    RooArgList coeffs1;
    RooArgList coeffs2;
    if (res.chebOrder >= 1)
    {
      coeffs1.add(c1m1);
      coeffs2.add(c1m2);
    }
    if (res.chebOrder >= 2)
    {
      coeffs1.add(c2m1);
      coeffs2.add(c2m2);
    }
    if (res.chebOrder >= 3)
    {
      coeffs1.add(c3m1);
      coeffs2.add(c3m2);
    }

    RooChebychev bkg1("bkg1_bin", "B(M1)", m1, coeffs1);
    RooChebychev bkg2("bkg2_bin", "B(M2)", m2, coeffs2);

    RooProdPdf pdfSS("pdfSS_bin", "S(M1)S(M2)", RooArgSet(*sig1, *sig2));
    RooProdPdf pdfSB("pdfSB_bin", "S(M1)B(M2)", RooArgSet(*sig1, bkg2));
    RooProdPdf pdfBS("pdfBS_bin", "B(M1)S(M2)", RooArgSet(bkg1, *sig2));
    RooProdPdf pdfBB("pdfBB_bin", "B(M1)B(M2)", RooArgSet(bkg1, bkg2));

    const double gTot = std::max(1.0, globalFit.nSS + globalFit.nSB + globalFit.nBS + globalFit.nBB);
    const double fSS = std::max(0.02, globalFit.nSS / gTot);
    const double fSB = std::max(0.02, globalFit.nSB / gTot);
    const double fBS = std::max(0.02, globalFit.nBS / gTot);
    const double fBB = std::max(0.02, globalFit.nBB / gTot);

    RooRealVar nSS("nSS_bin", "N_{SS}", fSS * nTot, 0.0, 2.0 * nTot);
    RooRealVar nSB("nSB_bin", "N_{SB}", fSB * nTot, 0.0, 2.0 * nTot);
    RooRealVar nBS("nBS_bin", "N_{BS}", fBS * nTot, 0.0, 2.0 * nTot);
    RooRealVar nBB("nBB_bin", "N_{BB}", fBB * nTot, 0.0, 2.0 * nTot);

    RooAddPdf model2D("model2D_bin", "SS+SB+BS+BB", RooArgList(pdfSS, pdfSB, pdfBS, pdfBB), RooArgList(nSS, nSB, nBS, nBB));

    std::unique_ptr<RooFitResult> fit(MinimizeExtendedNLL(model2D, data2D));

    res.ok = fit && fit->status() == 0;
    res.mean = mean.getVal();
    res.meanErr = mean.getError();
    res.gamma = gamma.getVal();
    res.gammaErr = gamma.getError();
    res.nSS = nSS.getVal();
    res.nSB = nSB.getVal();
    res.nBS = nBS.getVal();
    res.nBB = nBB.getVal();
    res.nSSErr = nSS.getError();
    res.nSBErr = nSB.getError();
    res.nBSErr = nBS.getError();
    res.nBBErr = nBB.getError();
    res.sigma = globalFit.useVoigtian ? sigma.getVal() : 0.0;
    res.sigmaErr = globalFit.useVoigtian ? sigma.getError() : 0.0;
    res.c1m1 = c1m1.getVal();
    res.c2m1 = c2m1.getVal();
    res.c3m1 = c3m1.getVal();
    res.c1m2 = c1m2.getVal();
    res.c2m2 = c2m2.getVal();
    res.c3m2 = c3m2.getVal();

    if (res.ok)
    {
      const auto &pars = fit->floatParsFinal();
      RooRealVar *yields[] = {&nSS, &nSB, &nBS, &nBB};
      for (int j = 0; j < 4; ++j)
        for (int k = 0; k < 4; ++k)
          res.yieldCov[j][k] = fit->covarianceMatrix()(pars.index(yields[j]->GetName()), pars.index(yields[k]->GetName()));
      for (auto *first : {&nSB, &nBS, &nBB})
        for (auto *second : {&nSB, &nBS, &nBB})
          res.nonSSVariance += fit->covarianceMatrix()(pars.index(first->GetName()), pars.index(second->GetName()));
    }
    return res;
  }

  struct AsymptoticPoint
  {
    bool ok = false;
    bool explicitProfile = false;
    int fitStatus = -999;
    double mass = 0.0;
    double gamma = 0.0;
    double nSigHat = 0.0;
    double p0 = 0.5;
    double z = 0.0;
  };

  // Positive exponential-polynomial and ordinary Chebyshev continua.
  int degree(int id)
  {
    const int orders[] = {3, 3, 2, 3, 4, 4, 2};
    return orders[id];
  }
  struct Continuum
  {
    std::vector<std::unique_ptr<RooRealVar>> pars;
    std::vector<std::unique_ptr<RooFormulaVar>> converted;
    std::unique_ptr<RooAbsPdf> pdf;
    Continuum(RooRealVar &mass, int id, double lo, double hi)
    {
      RooArgList terms, args(mass);
      TString exponent;
      for (int j = 1; j <= degree(id); ++j)
      {
        pars.emplace_back(new RooRealVar(Form("coef%d", j), "coefficient", 0., id == 6 ? -20. : -1., id == 6 ? 20. : 1.));
        terms.add(*pars.back());
        args.add(*pars.back());
        exponent += Form("%s@%d*pow((@0-%.12f)/%.12f,%d)", j == 1 ? "" : "+", j, (lo + hi) / 2, (hi - lo) / 2, j);
      }
      // (M-4mK)^alpha exp(beta*t), rewritten in a centred basis for conditioning.
      // Subtracting a linear term from the log leaves the same two-parameter family.
      if (id == 6)
      {
        double mid = (lo + hi) / 2, half = (hi - lo) / 2, d = mid - 4 * .493677;
        TString t = Form("((@0-%.12g)/%.12g)", mid, half);
        exponent = Form("@1*%s+@2*20*(log((@0-%.12g)/%.12g)-%.12g*%s)", t.Data(), 4 * .493677, d, half / d, t.Data());
      }
      if (id == 3)
      {
        // Evaluate 1+a*t+b*t^2+c*t^3 in the equivalent Chebyshev basis
        // to retain an analytic normalisation over the fit interval.
        RooArgList cc;
        for (const char *expr : {"(@0+0.75*@2)/(1+0.5*@1)", "@1/(2+@1)", "@2/(4+2*@1)"})
        {
          converted.emplace_back(new RooFormulaVar(Form("monoToT%zu", converted.size()), expr, terms));
          cc.add(*converted.back());
        }
        pdf.reset(new RooChebychev("continuum", "Pol3", mass, cc));
      }
      else if (id % 2)
        pdf.reset(new RooChebychev("continuum", "Chebyshev", mass, terms));
      else
        pdf.reset(new RooGenericPdf("continuum", "Exponential polynomial", "exp(" + exponent + ")", args));
    }
  };
  AsymptoticPoint ComputeAsymptoticLocalP0(TH1D *hMass, double massHypothesis, double gammaFixed, double fitMin, double fitMax, int pointIndex, int directBkgModel)
  {
    AsymptoticPoint out;
    out.mass = massHypothesis;
    out.gamma = gammaFixed;
    if (!hMass || hMass->Integral() <= 0.0 || !(fitMax > fitMin) ||
        !(gammaFixed > 0.0))
      return out;

    const TString tag = pointIndex < 0 ? "p0_best" : Form("p0_%04d", pointIndex);
    RooRealVar mass(Form("mass_%s", tag.Data()), "M_{#phi#phi}",
                    fitMin, fitMax, "GeV/c^{2}");
    mass.setRange("fitRange", fitMin, fitMax);
    RooDataHist data(Form("data_%s", tag.Data()), "binned pair-mass data",
                     RooArgList(mass), Import(*hMass, false));

    const int bMin = hMass->FindBin(fitMin + 1e-9);
    const int bMax = hMass->FindBin(fitMax - 1e-9);
    const double nTot = hMass->Integral(bMin, bMax);
    if (!(nTot > 0.0))
      return out;

    RooRealVar mean(Form("mean_%s", tag.Data()), "M_{X}", massHypothesis);
    RooRealVar gamma(Form("gamma_%s", tag.Data()), "#Gamma_{X}", gammaFixed);
    mean.setConstant(true);
    gamma.setConstant(true);
    RooBreitWigner signal(Form("signal_%s", tag.Data()), "Breit-Wigner signal", mass, mean, gamma);

    Continuum continuum(mass, directBkgModel, fitMin, fitMax);
    auto &background = continuum.pdf;
    RooRealVar nSig(Form("nSig_%s", tag.Data()), "N_{sig}", 0.02 * nTot, 0.0, 3.0 * nTot);
    RooRealVar nBkg(Form("nBkg_%s", tag.Data()), "N_{bkg}", 0.98 * nTot, 0.0, 3.0 * nTot);
    RooAddPdf model(Form("model_%s", tag.Data()), Form("BW + %s", DirectBackgroundLabel(directBkgModel)), RooArgList(signal, *background), RooArgList(nSig, nBkg));

    auto &msg = RooMsgService::instance();
    const auto oldLevel = msg.globalKillBelow();
    msg.setGlobalKillBelow(RooFit::ERROR);
    std::unique_ptr<RooFitResult> seedFit(model.fitTo(data, Save(true), Extended(true), Range("fitRange"), Strategy(1), PrintLevel(-1), Warnings(false), Verbose(false)));
    if (!seedFit || seedFit->status() != 0)
    {
      nSig.setVal(0.);
      nSig.setConstant(true);
      model.fitTo(data, Extended(true), Range("fitRange"), Strategy(2), PrintLevel(-1));
      nSig.setConstant(false);
      nSig.setVal(std::sqrt(nTot));
      seedFit.reset(model.fitTo(data, Save(true), Extended(true), Range("fitRange"), Strategy(2), PrintLevel(-1)));
    }
    msg.setGlobalKillBelow(oldLevel);

    out.fitStatus = seedFit ? seedFit->status() : -999;
    out.nSigHat = std::max(0.0, nSig.getVal());

    RooWorkspace workspace(Form("workspace_%s", tag.Data()));
    workspace.import(model);
    workspace.import(data);

    auto *wPdf = workspace.pdf(model.GetName());
    auto *wData = workspace.data(data.GetName());
    auto *wMass = workspace.var(mass.GetName());
    auto *wNSig = workspace.var(nSig.GetName());
    auto *wNBkg = workspace.var(nBkg.GetName());
    if (!wPdf || !wData || !wMass || !wNSig || !wNBkg)
      return out;
    RooArgSet observables(*wMass), poi(*wNSig), nuisances(*wNBkg);
    for (auto &p : continuum.pars)
      nuisances.add(*workspace.var(p->GetName()));
    RooStats::ModelConfig sbModel(Form("SPlusB_%s", tag.Data()), &workspace);
    sbModel.SetPdf(*wPdf);
    sbModel.SetObservables(observables);
    sbModel.SetParametersOfInterest(poi);
    sbModel.SetNuisanceParameters(nuisances);
    wNSig->setVal(std::max(1.0e-6, out.nSigHat));
    sbModel.SetSnapshot(poi);

    RooStats::ModelConfig bModel(Form("BOnly_%s", tag.Data()), &workspace);
    bModel.SetPdf(*wPdf);
    bModel.SetObservables(observables);
    bModel.SetParametersOfInterest(poi);
    bModel.SetNuisanceParameters(nuisances);
    wNSig->setVal(0.0);
    bModel.SetSnapshot(poi);

    RooStats::AsymptoticCalculator calculator(*wData, sbModel, bModel);
    calculator.SetOneSidedDiscovery(true);
    RooStats::AsymptoticCalculator::SetPrintLevel(-1);
    std::unique_ptr<RooStats::HypoTestResult> result(calculator.GetHypoTest());
    out.p0 = result ? result->NullPValue() : -1.;
    out.z = result ? result->Significance() : NAN;
    out.ok = std::isfinite(out.p0) && std::isfinite(out.z) &&
             out.p0 >= 0.0 && out.p0 <= 1.0;
    if (!out.ok || out.fitStatus != 0)
    {
      out.ok = false;
      // An Asimov fit can fail even when the observed discovery fits converge.
      // Recover the identical one-sided asymptotic observed profile statistic.
      // Evaluate both minima with one NLL object (no arbitrary offset difference).
      if (!seedFit || seedFit->status() != 0)
      {
        seedFit.reset(MinimizeExtendedNLL(model, data));
        out.fitStatus = seedFit ? seedFit->status() : -99;
        if (out.fitStatus != 0)
          return out;
      }
      std::unique_ptr<RooAbsReal> nll(model.createNLL(data, Extended(true)));
      const double freeNll = nll->getVal();
      nSig.setVal(0.);
      nSig.setConstant(true);
      std::unique_ptr<RooFitResult> nullFit(model.fitTo(data, Save(true), Strategy(2), Extended(true), PrintLevel(-1)));
      if (!nullFit || nullFit->status() != 0)
        return out;
      double delta = nll->getVal() - freeNll;
      if (delta < -0.02 || !std::isfinite(delta))
        return out;
      out.z = std::sqrt(2 * std::max(0., delta));
      out.p0 = ROOT::Math::normal_cdf_c(out.z);
      out.ok = true;
      out.explicitProfile = true;
    }
    return out;
  }

  struct DirectPairFitResult
  {
    bool ok = false;
    int status = -999;
    double nSig = 0.0, nSigErr = 0.0;
    double nBkg = 0.0, nBkgErr = 0.0;
    double mean = 0.0, meanErr = 0.0;
    double gamma = 0.0, gammaErr = 0.0;
    double chi2Ndf = 0.0;
    double localP0 = 0.5;
    double localZ = 0.0;
    RooPlot *frame = nullptr;
  };

  DirectPairFitResult DrawDirectPairMassFit(TH1D *hMass, double dmCut, double fitMin, double fitMax, double meanMin, double meanMax, double gammaMin, double gammaMax, int directBkgModel)
  {
    DirectPairFitResult out;
    if (!hMass || hMass->Integral() <= 0.0)
      return out;

    RooRealVar mass("mass_direct", "M_{#phi#phi}", fitMin, fitMax, "GeV/c^{2}");
    mass.setRange("directRange", fitMin, fitMax);
    RooDataHist data("data_direct", "data_direct", RooArgList(mass), Import(*hMass, false));

    const double nTot = hMass->Integral(hMass->FindBin(fitMin + 1e-9), hMass->FindBin(fitMax - 1e-9));
    RooRealVar mean("mean_direct", "M_{X}", 0.5 * (meanMin + meanMax), meanMin, meanMax);
    RooRealVar gamma("gamma_direct", "#Gamma_{X}", 0.5 * (gammaMin + gammaMax), gammaMin, gammaMax);
    RooBreitWigner signal("signal_direct", "Breit-Wigner signal", mass, mean, gamma);

    Continuum continuum(mass, directBkgModel, fitMin, fitMax);
    auto &background = continuum.pdf;
    RooRealVar nSig("nSig_direct", "N_{sig}", 0.03 * nTot, 0.0, 2.0 * nTot);
    RooRealVar nBkg("nBkg_direct", "N_{bkg}", 0.97 * nTot, 0.0, 2.0 * nTot);
    RooAddPdf model("model_direct", Form("BW + %s", DirectBackgroundLabel(directBkgModel)), RooArgList(signal, *background), RooArgList(nSig, nBkg));

    // Extended Poisson likelihood for integrated bin counts. The Breit-Wigner
    // integral is analytic. Four-point Gauss-Legendre integrates the cubic
    // exactly and resolves the smooth exponential backgrounds within each bin.
    const int order = degree(directBkgModel), bins = hMass->GetNbinsX();
    auto deviance = [&](const double *p)
    {
      std::vector<double> bg(bins), sig(bins);
      double sumB = 0, sumS = 0;
      const double node[] = {-.861136311594, -.339981043585, .339981043585, .861136311594};
      const double weight[] = {.347854845137, .652145154863, .652145154863, .347854845137};
      for (int i = 0; i < bins; ++i)
      {
        double x = hMass->GetBinCenter(i + 1), half = hMass->GetBinWidth(i + 1) / 2;
        sig[i] = std::atan(2 * (x + half - p[0]) / p[1]) - std::atan(2 * (x - half - p[0]) / p[1]);
        sumS += sig[i];
        for (int k = 0; k < 4; ++k)
        {
          double t = 2 * (x + half * node[k] - fitMin) / (fitMax - fitMin) - 1;
          double v = 0;
          for (int a = 1; a <= order; ++a)
            v += p[3 + a] * (directBkgModel == 1 ? std::cos(a * std::acos(t)) : std::pow(t, a));
          double density = directBkgModel % 2 ? 1 + v : std::exp(v);
          if (!(density > 0))
            return 1.e20;
          bg[i] += half * weight[k] * density;
        }
        sumB += bg[i];
      }
      double nll = 0;
      for (int i = 0; i < bins; ++i)
      {
        double expected = p[2] * sig[i] / sumS + p[3] * bg[i] / sumB;
        double n = hMass->GetBinContent(i + 1);
        if (!(expected > 0))
          return 1.e20;
        double d = expected - n;
        nll += n > 0 ? d - n * std::log1p(d / n) : expected;
      }
      return nll;
    };
    std::unique_ptr<ROOT::Math::Minimizer> min(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    ROOT::Math::Functor objective(deviance, 4 + order);
    min->SetFunction(objective);
    min->SetErrorDef(.5);
    min->SetMaxFunctionCalls(100000);
    std::vector<RooRealVar *> parameters = {&mean, &gamma, &nSig, &nBkg};
    for (auto &coef : continuum.pars)
      parameters.push_back(coef.get());
    for (unsigned j = 0; j < parameters.size(); ++j)
    {
      auto r = parameters[j];
      double step = j < 2 ? .001 : (j < 4 ? std::sqrt(nTot) : .01);
      min->SetLimitedVariable(j, r->GetName(), r->getVal(), step, r->getMin(), r->getMax());
    }
    out.ok = min->Minimize() && min->Hesse();
    out.status = min->Status();
    for (unsigned j = 0; j < parameters.size(); ++j)
    {
      parameters[j]->setVal(min->X()[j]);
      parameters[j]->setError(min->Errors()[j]);
    }
    out.mean = mean.getVal();
    out.meanErr = mean.getError();
    out.gamma = gamma.getVal();
    out.gammaErr = gamma.getError();
    out.nSig = nSig.getVal();
    out.nSigErr = nSig.getError();
    out.nBkg = nBkg.getVal();
    out.nBkgErr = nBkg.getError();
    out.frame = mass.frame(Bins(hMass->GetNbinsX()));
    out.frame->createInternalPlotVarClone();
    data.plotOn(out.frame, Binning(mass.getBinning()), Name("directData"), MarkerStyle(2), MarkerSize(.85));
    model.plotOn(out.frame, Name("directTotal"), LineColor(kRed + 1), LineWidth(2));
    model.plotOn(out.frame, Components(*background), Name("directBkg"), LineColor(kBlue + 1), LineStyle(kDashed), LineWidth(2));
    model.plotOn(out.frame, Components(signal), Name("directSig"), LineColor(kMagenta + 1), LineStyle(kDotted), LineWidth(2));
    data.plotOn(out.frame, Binning(mass.getBinning()), Name("directDataFront"), MarkerStyle(2), MarkerSize(.8), MarkerColor(kBlack), LineColor(kBlack));
    out.chi2Ndf = out.frame->chiSquare("directTotal", "directData", degree(directBkgModel) + 4);
    return out;
  }

  void require(bool condition, const TString &reason)
  {
    if (!condition)
      throw std::runtime_error(reason.Data());
  }
  struct Choice
  {
    const char *label;
    int lo, hi, width, model;
  }; // masses in MeV
  const Choice choices[] = {{"Chebyshev-3", 2420, 2900, rebinFactor, 1}, {"Exp(pol3)", 2420, 2900, rebinFactor, 0}, {"Exp(pol4)", 2420, 2900, rebinFactor, 4}, {"Pol3", 2420, 2900, rebinFactor, 3}, {"6 MeV bins", 2420, 2900, 6, 1}, {"12 MeV bins", 2420, 2900, 12, 1}};

  void label(double x, double y, const char *s, double size = .042)
  {
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(size);
    t.DrawLatex(x, y, s);
  }
  TLegend *legend(double x, double y, double u, double v)
  {
    auto l = new TLegend(x, y, u, v);
    l->SetBorderSize(0);
    l->SetFillStyle(0);
    l->SetTextFont(42);
    l->SetTextSize(.039);
    return l;
  }
  void save(TCanvas &c, TFile &f, const TString &path, const char *name)
  {
    c.Update();
    c.SaveAs(path + "/" + name + ".pdf");
    f.cd();
    c.Write(name);
  }

  // The score bank supplies starting points and importance-sampling proposals.
  // Both data and toys use the maximized extended Poisson likelihood ratio.
  struct Global
  {
    double observed, p, se, ess;
  };
  // Binned extended Poisson profile likelihood. Fit continuum coefficients in
  // each toy. The signal amplitude is nonnegative; mass and FWHM are bounded.
  // Fisher scoring with an active set and a decreasing-deviance line search.
  struct ProfileSearch
  {
    using Par = std::array<double, 8>;
    const std::vector<double> &baseline;
    std::vector<Par> b;
    std::vector<double> x;
    int dim;
    bool poly;
    double lo, hi;
    double objective(const std::vector<double> &n, const Par &p, int size,
                     double (*information)[8] = nullptr, double *grad = nullptr) const
    {
      double value = 0;
      for (int i = 0; i < (int)n.size(); ++i)
      {
        double v = 0;
        for (int j = 0; j < dim; ++j)
          v += b[i][j] * p[j];
        double bg = poly ? baseline[i] * (1 + v) : baseline[i] * std::exp(v);
        double dx = x[i] - p[dim + 1], w = p[dim + 2], u = 2 * dx / w;
        const double h = x[1] - x[0], uLo = u - h / w, uHi = u + h / w;
        double shape = w / (2 * h) * std::atan2(2 * h / w, 1 + uLo * uHi), sig = p[dim] * shape, lambda = bg + sig;
        if (!(bg > 0 && lambda > 0 && std::isfinite(lambda)))
          return 1e50;
        double delta = (lambda - n[i]) / std::max(1., n[i]);
        value += n[i] > 0 ? n[i] * (delta - std::log1p(delta)) : lambda;
        if (!information)
          continue;
        Par d{};
        for (int j = 0; j < dim; ++j)
          d[j] = (poly ? baseline[i] : bg) * b[i][j];
        double lLo = 1 / (1 + uLo * uLo), lHi = 1 / (1 + uHi * uHi);
        d[dim] = shape;
        d[dim + 1] = p[dim] * (lLo - lHi) / h;
        d[dim + 2] = p[dim] * (shape / w + (uLo * lLo - uHi * lHi) / (2 * h));
        for (int j = 0; j < size; ++j)
        {
          grad[j] += d[j] * (n[i] / lambda - 1);
          for (int k = 0; k <= j; ++k)
            information[j][k] += d[j] * d[k] / lambda;
        }
      }
      return value;
    }
    double fit(const std::vector<double> &n, Par &p, int size) const
    {
      Par lb, ub;
      lb.fill(-1e10);
      ub.fill(1e10);
      lb[dim] = 0;
      lb[dim + 1] = lo;
      ub[dim + 1] = hi;
      lb[dim + 2] = .010;
      ub[dim + 2] = .050;
      double val = objective(n, p, size);
      for (int iter = 0; iter < 100; ++iter)
      {
        double A[8][8]{}, g[8]{};
        objective(n, p, size, A, g);
        Par scale{}, d{};
        for (int j = 0; j < size; ++j)
          scale[j] = std::sqrt(std::max(1e-18, A[j][j]));
        for (int j = 0; j < size; ++j)
        {
          g[j] /= scale[j];
          for (int k = 0; k <= j; ++k)
          {
            A[j][k] /= scale[j] * scale[k];
            A[k][j] = A[j][k];
          }
          A[j][j] += 1e-7;
        }
        bool blocked[8]{};
        for (int pass = 0; pass <= size; ++pass)
        {
          double U[8][9]{};
          for (int j = 0; j < size; ++j)
          {
            for (int k = 0; k < size; ++k)
              U[j][k] = (blocked[j] || blocked[k]) ? double(j == k) : A[j][k];
            U[j][size] = blocked[j] ? 0 : g[j];
          }
          for (int j = 0; j < size; ++j)
          {
            for (int k = j + 1; k < size; ++k)
            {
              double f = U[k][j] / U[j][j];
              for (int h = j + 1; h <= size; ++h)
                U[k][h] -= f * U[j][h];
            }
          }
          for (int j = size - 1; j >= 0; --j)
          {
            double v = U[j][size];
            for (int k = j + 1; k < size; ++k)
              v -= U[j][k] * d[k];
            d[j] = v / U[j][j];
          }
          bool retry = false;
          for (int j = 0; j < size; ++j)
            if (!blocked[j] && ((p[j] <= lb[j] + 1e-12 && d[j] < 0) || (p[j] >= ub[j] - 1e-12 && d[j] > 0)))
            {
              blocked[j] = true;
              retry = true;
            }
          if (!retry)
            break;
        }
        double prev = val;
        for (double step = 1.; step > 1e-6; step *= .5)
        {
          Par trial = p;
          for (int j = 0; j < size; ++j)
            trial[j] = std::clamp(p[j] + step * d[j] / scale[j], lb[j], ub[j]);
          double next = objective(n, trial, size);
          if (next < val)
          {
            val = next;
            p = trial;
            break;
          }
        }
        if (prev - val < 1e-8)
          break;
      }
      return val;
    }
    double statistic(const std::vector<double> &n, const std::vector<std::pair<double, double>> &starts, bool fixed = false) const
    {
      Par p{};
      p[dim + 1] = .690 + 2;
      p[dim + 2] = .030;
      double null = fit(n, p, dim), best = null;
      for (auto start : starts)
      {
        Par a = p;
        a[dim] = 20.;
        a[dim + 1] = start.first;
        a[dim + 2] = start.second;
        fit(n, a, dim + 1);
        if (!fixed && a[dim] < .00001)
          continue;
        best = std::min(best, fit(n, a, fixed ? dim + 1 : dim + 3));
      }
      return std::sqrt(2 * std::max(0., null - best));
    }
  };

  void localScan(TH1D &h, int model, TGraph *localGraph, std::ostream *localCsv, const char *labelName, double fixedWidth, TGraphAsymmErrors *band = nullptr, double lowWidth = .030, double highWidth = .030)
  {
    const int low = 2420, high = 2900;
    const int bins = h.GetNbinsX();
    const double lo = h.GetXaxis()->GetXmin(), hi = h.GetXaxis()->GetXmax();
    const int dim = degree(model) + 1;
    bool polynomial = model % 2;
    auto basis = [=](double x)
    {double t=2*(x-lo)/(hi-lo)-1;
    double mid=(hi+lo)/2,d=mid-4*.493677;
    double second=model==6?20*(std::log((x-4*.493677)/d)-(x-mid)/d):2*t*t-1;
    return std::array<double,5>{1.,t,second,4*t*t*t-3*t,model==0?4*std::pow(2*d/(hi-lo),4)*(std::log1p((x-mid)/d)-(x-mid)/d+std::pow((x-mid)/d,2)/2-std::pow((x-mid)/d,3)/3):8*t*t*t*t-8*t*t+1}; };
    TF1 nullFit("nullFit", [&](double *x, double *p)
                {
    auto b=basis(*x);double v=std::inner_product(b.begin(),b.begin()+dim,p,0.);
    return h.GetBinWidth(h.FindBin(*x))/h.GetBinWidth(1)*(polynomial?v:std::exp(v)); }, lo, hi, dim);
    double avg = h.Integral() / bins;
    nullFit.SetParameter(0, polynomial ? avg : std::log(avg));
    auto status = h.Fit(&nullFit, "LQSN0");
    require(int(status) == 0, "global null fit failed");
    std::vector<double> mu(bins), data(bins);
    TMatrixDSym gram(dim);
    std::vector<std::array<double, 5>> nuisance(bins);
    for (int i = 0; i < bins; ++i)
    {
      auto x = h.GetBinCenter(i + 1);
      mu[i] = nullFit.Eval(x);
      require(mu[i] > 0, "non-positive null mean");
      data[i] = h.GetBinContent(i + 1) - mu[i];
      auto b = basis(x);
      for (int j = 0; j < dim; ++j)
        nuisance[i][j] = b[j] * (polynomial ? h.GetBinWidth(i + 1) / h.GetBinWidth(1) : mu[i]);
      for (int j = 0; j < dim; ++j)
        for (int k = 0; k < dim; ++k)
          gram(j, k) += nuisance[i][j] * nuisance[i][k] / mu[i];
    }
    ProfileSearch prof{mu, {}, {}, dim, polynomial, .001 * low, .001 * high};
    for (int i = 0; i < bins; ++i)
    {
      ProfileSearch::Par v{};
      for (int j = 0; j < dim; ++j)
        v[j] = nuisance[i][j] / mu[i];
      prof.b.push_back(v);
      prof.x.push_back(h.GetBinCenter(i + 1));
    }
    if (localGraph)
    {
      std::vector<double> counts(bins);
      for (int i = 0; i < bins; ++i)
        counts[i] = h.GetBinContent(i + 1);
      localGraph->Set(0);
      for (int m = low; m <= high; m += 2)
      {
        double val = prof.statistic(counts, {{.001 * m, fixedWidth}}, true);
        double prob = ROOT::Math::normal_cdf_c(val);
        localGraph->SetPoint(localGraph->GetN(), .001 * m, prob);
        if (band)
        {
          double ymin = prob, ymax = prob;
          for (int j = 0; j <= 24; ++j)
          {
            double width = lowWidth + (highWidth - lowWidth) * j / 24.;
            double alt = ROOT::Math::normal_cdf_c(prof.statistic(counts, {{.001 * m, width}}, true));
            ymin = std::min(ymin, alt);
            ymax = std::max(ymax, alt);
          }
          int point = band->GetN();
          band->SetPoint(point, .001 * m, prob);
          band->SetPointError(point, 0, 0, prob - ymin, ymax - prob);
        }
        if (localCsv)
          *localCsv << labelName << ',' << .001 * m << ',' << fixedWidth << ',' << prob << ',' << val << '\n';
      }
    }
  }

  // Posterior sum in the stored radial selection, using the local 2D fit.
  // Conditional statistical covariance uses the linear response of the fitted
  // yields to counts in the full plane, including overlap with selected entries.
  struct Selected
  {
    double ss = 0, other = 0, varSS = 0, varOther = 0, covSSOther = 0;
  };
  Selected selectedYields(const TH2D &full, const TH2D &cut, const Fit2DResult &r)
  {
    struct Cell
    {
      double count, selected, weight;
      std::array<double, 4> score;
    };
    Selected result;
    std::vector<Cell> cells;
    std::array<double, 4> gradient{};
    const double yields[] = {r.nSS, r.nSB, r.nBS, r.nBB};
    for (int i = 1; i <= full.GetNbinsX(); ++i)
      for (int j = 1; j <= full.GetNbinsY(); ++j)
      {
        double n = full.GetBinContent(i, j), c = cut.GetBinContent(i, j);
        if (n <= 0)
          continue;
        double x = full.GetXaxis()->GetBinCenter(i), y = full.GetYaxis()->GetBinCenter(j);
        double s1 = PhiSigPdf(x, 1., 1.039, r), s2 = PhiSigPdf(y, 1., 1.039, r);
        double b1 = ChebPdf(x, 1., 1.039, r.c1m1, r.c2m1, r.c3m1, 3);
        double b2 = ChebPdf(y, 1., 1.039, r.c1m2, r.c2m2, r.c3m2, 3);
        std::array<double, 4> score{s1 * s2, s1 * b2, b1 * s2, b1 * b2};
        double expected = std::inner_product(score.begin(), score.end(), yields, 0.);
        require(expected > 0, "invalid cell expectation");
        for (auto &v : score)
          v /= expected;
        double w = yields[0] * score[0];
        require(w >= 0 && w <= 1.000001, "invalid posterior weight");
        result.ss += c * w;
        result.other += c * (1 - w);
        for (int a = 0; a < 4; ++a)
          gradient[a] += c * ((a == 0 ? score[0] : 0) - w * score[a]);
        cells.push_back({n, c, w, score});
      }
    // With fixed shapes, each Poisson mean is linear in the four yields.
    // Use the observed likelihood curvature directly for the yield response.
    TMatrixDSym information(4);
    for (const auto &cell : cells)
      for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
          information(a, b) += cell.count * cell.score[a] * cell.score[b];
    TDecompChol decomposition(information);
    TVectorD response(4);
    for (int a = 0; a < 4; ++a)
      response[a] = gradient[a];
    require(decomposition.Solve(response), "singular yield information matrix");
    for (auto &cell : cells)
    {
      double change = 0;
      for (int b = 0; b < 4; ++b)
        change += response[b] * cell.score[b];
      double rest = (cell.count - cell.selected) * change * change;
      result.varSS += rest + cell.selected * std::pow(cell.weight + change, 2);
      result.varOther += rest + cell.selected * std::pow(1 - cell.weight - change, 2);
      result.covSSOther += -rest + cell.selected * (cell.weight + change) * (1 - cell.weight - change);
    }
    return result;
  }

  void componentProjection(TH2D &plane, const Fit2DResult &r, bool first, bool sideways, TLegend *key)
  {
    auto h = first ? plane.ProjectionX("mass1") : plane.ProjectionY("mass2");
    auto pts = new TGraphErrors;
    double ymax = 1.24 * h->GetMaximum();
    auto frame = sideways ? gPad->DrawFrame(-ymax, 1., 0., 1.039) : gPad->DrawFrame(1., 0., 1.039, ymax);

    const double labelSz = 0.052;
    const double titleSz = 0.058;

    frame->GetXaxis()->SetLabelSize(labelSz);
    frame->GetXaxis()->SetTitleSize(titleSz);
    frame->GetXaxis()->CenterTitle(true);

    frame->GetYaxis()->SetLabelSize(labelSz);
    frame->GetYaxis()->SetTitleSize(titleSz);
    frame->GetYaxis()->CenterTitle(true);

    if (sideways)
    {
      frame->GetXaxis()->SetLabelSize(0); // Custom positive labels drawn below
      frame->GetXaxis()->SetTitle("Candidates / (1 MeV/#it{c}^{2}) [#times 10^{3}]");
      frame->GetXaxis()->SetTitleOffset(1.30);
      frame->GetYaxis()->SetTitle("#it{m}_{2} (GeV/#it{c}^{2})");
      frame->GetYaxis()->SetTitleOffset(1.45);
      frame->GetYaxis()->SetNdivisions(505);

      TLatex tick;
      tick.SetTextAlign(23);
      tick.SetTextFont(42);
      tick.SetTextSize(labelSz);
      int step = (ymax > 30000) ? 10000 : ((ymax > 10000) ? 5000 : 1000);
      for (int count = 0; count < ymax; count += step)
      {
        tick.DrawLatex(-count, 0.9992, Form("%d", count / 1000));
      }
    }
    else
    {
      frame->GetXaxis()->SetNdivisions(505);
      frame->GetXaxis()->SetTitle("#it{m}_{1} (GeV/#it{c}^{2})");
      frame->GetXaxis()->SetTitleOffset(1.25);
      frame->GetYaxis()->SetTitle("Candidates / (1 MeV/#it{c}^{2})");
      frame->GetYaxis()->SetTitleOffset(1.35);
    }

    const double dx = h->GetBinWidth(1);
    const double c1 = first ? r.c1m1 : r.c1m2;
    const double c2 = first ? r.c2m1 : r.c2m2;
    const double c3 = first ? r.c3m1 : r.c3m2;

    auto evalComp = [=](double m, int idx) -> double
    {
      double s = dx * PhiSigPdf(m, 1., 1.039, r);
      double b = dx * ChebPdf(m, 1., 1.039, c1, c2, c3, 3);
      double y1 = r.nSS * s;
      double y2 = r.nSB * (first ? s : b);
      double y3 = r.nBS * (first ? b : s);
      double y4 = r.nBB * b;
      if (idx == 0)
        return y1 + y2 + y3 + y4;
      if (idx == 1)
        return y1;
      if (idx == 2)
        return y2;
      if (idx == 3)
        return y3;
      return y4;
    };

    int colors[] = {kBlue + 1, kRed + 1, kMagenta + 1, kBlack, kGreen + 2};
    int styles[] = {1, 1, 9, 2, 1};
    std::vector<TGraph *> graphs(5, nullptr);

    const int npx = 1000;
    for (int j = 0; j < 5; ++j)
    {
      auto gr = new TGraph(npx);
      for (int k = 0; k < npx; ++k)
      {
        double m = 1.0 + (0.039 * k) / (npx - 1);
        double val = evalComp(m, j);
        gr->SetPoint(k, sideways ? -val : m, sideways ? m : val);
      }
      gr->SetLineColor(colors[j]);
      gr->SetLineWidth(2);
      gr->SetLineStyle(styles[j]);
      graphs[j] = gr;

      if (j == 1) // Fill only under the phi1 + phi2 signal curve
      {
        auto grFill = new TGraph(npx + 2);
        grFill->SetPoint(0, sideways ? 0.0 : 1.0, sideways ? 1.0 : 0.0);
        for (int k = 0; k < npx; ++k)
        {
          double m = 1.0 + (0.039 * k) / (npx - 1);
          double val = evalComp(m, j);
          grFill->SetPoint(k + 1, sideways ? -val : m, sideways ? m : val);
        }
        grFill->SetPoint(npx + 1, sideways ? 0.0 : 1.039, sideways ? 1.039 : 0.0);
        grFill->SetFillColor(kRed + 1);
        grFill->SetFillStyle(3004);
        grFill->SetLineColor(colors[j]);
        grFill->SetLineWidth(2);
        grFill->Draw("F SAME");
        graphs[j] = grFill;
      }
      gr->Draw("L SAME");
    }

    for (int i = 1; i <= h->GetNbinsX(); ++i)
    {
      double x = h->GetBinCenter(i), v = h->GetBinContent(i), e = h->GetBinError(i);
      pts->SetPoint(i - 1, sideways ? -v : x, sideways ? x : v);
      pts->SetPointError(i - 1, sideways ? e : 0, sideways ? 0 : e);
    }

    SetGraphErrorStyle(pts);
    pts->SetMarkerStyle(20);
    pts->SetMarkerSize(0.85);
    pts->Draw("P SAME");

    if (key && !sideways)
    {
      key->AddEntry(pts, "Data", "pe");
      const char *names[] = {"Total fit", "#phi_{1} + #phi_{2}", "#phi_{1} + B_{2}", "B_{1} + #phi_{2}", "B_{1} + B_{2}"};
      for (int j = 0; j < 5; ++j)
      {
        const char *opt = (j == 1) ? "f" : "l";
        key->AddEntry(graphs[j], names[j], opt);
      }
    }
  }

  void RunClosureAnd2DValidation(
      const TH2D &dataAll,
      const std::vector<std::unique_ptr<TH2D>> &dataPlanes,
      const Fit2DResult &common,
      const std::vector<double> &edges,
      TFile &out,
      const TString &dir,
      int nToys = 20,
      ULong64_t seed = 12345,
      double injMass = 2.690,
      double injGamma = 0.0155,
      double injSigma = 0.0127,
      double injYield = 1200.0)
  {
    if (!common.ok)
    {
      std::cerr << "WARNING: common 2D fit failed; skipping closure tests.\n";
      return;
    }

    const int nb = static_cast<int>(edges.size()) - 1;
    const double mPhiMin = 1.0, mPhiMax = 1.039, m0 = 1.019461, drCut = 0.005;
    const int nbm = dataAll.GetNbinsX();
    TRandom3 rng(seed);

    // -----------------------------------------------------------------------
    // A. Precompute normalized 2D component PDFs per cell (from global fit)
    // -----------------------------------------------------------------------
    std::vector<std::vector<double>> pSS(nbm, std::vector<double>(nbm, 0.0));
    std::vector<std::vector<double>> pSB(nbm, std::vector<double>(nbm, 0.0));
    std::vector<std::vector<double>> pBS(nbm, std::vector<double>(nbm, 0.0));
    std::vector<std::vector<double>> pBB(nbm, std::vector<double>(nbm, 0.0));
    std::vector<std::vector<bool>> inDR(nbm, std::vector<bool>(nbm, false));
    double sumPssDR = 0.0;
    const double dm = (mPhiMax - mPhiMin) / nbm;
    const double dA = dm * dm;

    for (int i = 0; i < nbm; ++i)
    {
      double x = dataAll.GetXaxis()->GetBinCenter(i + 1);
      double s1 = PhiSigPdf(x, mPhiMin, mPhiMax, common);
      double b1 = ChebPdf(x, mPhiMin, mPhiMax, common.c1m1, common.c2m1, common.c3m1, common.chebOrder);
      for (int j = 0; j < nbm; ++j)
      {
        double y = dataAll.GetYaxis()->GetBinCenter(j + 1);
        double s2 = PhiSigPdf(y, mPhiMin, mPhiMax, common);
        double b2 = ChebPdf(y, mPhiMin, mPhiMax, common.c1m2, common.c2m2, common.c3m2, common.chebOrder);
        pSS[i][j] = s1 * s2 * dA;
        pSB[i][j] = s1 * b2 * dA;
        pBS[i][j] = b1 * s2 * dA;
        pBB[i][j] = b1 * b2 * dA;
        inDR[i][j] = (std::hypot(x - m0, y - m0) < drCut);
        if (inDR[i][j])
          sumPssDR += pSS[i][j];
      }
    }

    // Smooth per-bin yields from data fits (for realistic toy background levels)
    std::vector<double> bkgSS(nb, 0.0), bkgSB(nb, 0.0), bkgBS(nb, 0.0), bkgBB(nb, 0.0);
    std::vector<double> mCenters(nb, 0.0);
    for (int b = 0; b < nb; ++b)
      mCenters[b] = 0.5 * (edges[b] + edges[b + 1]);

    // Estimate smooth continuum in each bin via sideband fits of the 4 components
    std::vector<std::unique_ptr<TGraph>> gComp(4);
    for (int c = 0; c < 4; ++c)
      gComp[c].reset(new TGraph());

    for (int b = 0; b < nb; ++b)
    {
      auto r = Fit2DMassOneMPairBin(dataPlanes[b].get(), common, mPhiMin, mPhiMax, 3, 1);
      if (!r.ok)
        continue;
      if (edges[b] < 2.75 - 1e-9 && edges[b + 1] > 2.63 + 1e-9)
        continue;
      gComp[0]->SetPoint(gComp[0]->GetN(), mCenters[b], r.nSS);
      gComp[1]->SetPoint(gComp[1]->GetN(), mCenters[b], r.nSB);
      gComp[2]->SetPoint(gComp[2]->GetN(), mCenters[b], r.nBS);
      gComp[3]->SetPoint(gComp[3]->GetN(), mCenters[b], r.nBB);
    }

    auto cheb3Func = [](double *x, double *p)
    {
      double t = (x[0] - 2.66) / 0.24;
      return p[0] + p[1] * t + p[2] * (2 * t * t - 1) + p[3] * (4 * t * t * t - 3 * t);
    };

    for (int c = 0; c < 4; ++c)
    {
      TF1 f(Form("toy_comp_%d", c), cheb3Func, 2.42, 2.90, 4);
      if (gComp[c]->GetN() > 4)
        gComp[c]->Fit(&f, "QN");
      for (int b = 0; b < nb; ++b)
      {
        double val = std::max(0.0, f.Eval(mCenters[b]));
        if (c == 0)
          bkgSS[b] = val;
        else if (c == 1)
          bkgSB[b] = val;
        else if (c == 2)
          bkgBS[b] = val;
        else
          bkgBB[b] = val;
      }
    }

    // Signal shape per M4K bin (normalized to injYield * inside-dR factor)
    // injYield is the number of injected SS pairs inside DeltaR < 0.005 GeV/c^2
    std::vector<double> sigSS(nb, 0.0);
    double sigNorm = 0.0;
    for (int b = 0; b < nb; ++b)
    {
      double bw = edges[b + 1] - edges[b];
      double v = TMath::Voigt(mCenters[b] - injMass, injSigma, injGamma) * bw;
      sigSS[b] = v;
      sigNorm += v;
    }
    const double totalInjSS = (sumPssDR > 0.0) ? (injYield / sumPssDR) : 0.0;
    for (int b = 0; b < nb; ++b)
      sigSS[b] = (sigNorm > 0.0) ? totalInjSS * (sigSS[b] / sigNorm) : 0.0;

    // -----------------------------------------------------------------------
    // B. Helper to run ONE full end-to-end toy through the exact analysis chain
    // -----------------------------------------------------------------------
    struct ToyOut
    {
      bool ok = false;
      double mass = 0, massErr = 0;
      double gamma = 0, gammaErr = 0;
      double yield = 0, yieldErr = 0;
      double chi2ndf = 0;
      std::unique_ptr<TH1D> hSS, hRes;
      std::unique_ptr<TF1> fCont, fVoigt;
    };

    auto runOneToy = [&](bool injectSignal, int idx) -> ToyOut
    {
      ToyOut res;
      TH2D toyAll(Form("toyAll_%d_%d", injectSignal, idx), "", nbm, mPhiMin, mPhiMax, nbm, mPhiMin, mPhiMax);
      std::vector<std::unique_ptr<TH2D>> toyPlanes(nb), toySel(nb);
      for (int b = 0; b < nb; ++b)
      {
        toyPlanes[b].reset(new TH2D(Form("tp_%d_%d_%d", injectSignal, idx, b), "", nbm, mPhiMin, mPhiMax, nbm, mPhiMin, mPhiMax));
        toySel[b].reset(new TH2D(Form("ts_%d_%d_%d", injectSignal, idx, b), "", nbm, mPhiMin, mPhiMax, nbm, mPhiMin, mPhiMax));
        double nss = bkgSS[b] + (injectSignal ? sigSS[b] : 0.0);
        double nsb = bkgSB[b], nbs = bkgBS[b], nbb = bkgBB[b];
        for (int i = 0; i < nbm; ++i)
        {
          for (int j = 0; j < nbm; ++j)
          {
            double mu = nss * pSS[i][j] + nsb * pSB[i][j] + nbs * pBS[i][j] + nbb * pBB[i][j];
            double cnt = static_cast<double>(rng.Poisson(std::max(0.0, mu)));
            if (cnt > 0.0)
            {
              toyPlanes[b]->SetBinContent(i + 1, j + 1, cnt);
              toyAll.SetBinContent(i + 1, j + 1, toyAll.GetBinContent(i + 1, j + 1) + cnt);
              if (inDR[i][j])
                toySel[b]->SetBinContent(i + 1, j + 1, cnt);
            }
          }
        }
      }

      auto gFit = FitFull2DMass(&toyAll, mPhiMin, mPhiMax, 3, "");
      if (!gFit.ok)
        return res;

      res.hSS.reset(new TH1D(Form("toySS_%d_%d", injectSignal, idx), "", nb, edges.data()));
      TGraphErrors side;
      for (int b = 0; b < nb; ++b)
      {
        auto r = Fit2DMassOneMPairBin(toyPlanes[b].get(), gFit, mPhiMin, mPhiMax, 3, 1);
        if (!r.ok)
          continue;
        Selected y;
        try
        {
          y = selectedYields(*toyPlanes[b], *toySel[b], r);
        }
        catch (const std::runtime_error &)
        {
          continue;
        }
        res.hSS->SetBinContent(b + 1, y.ss);
        res.hSS->SetBinError(b + 1, std::sqrt(std::max(1.0, y.varSS)));
        if (!(edges[b] < 2.75 - 1e-9 && edges[b + 1] > 2.63 + 1e-9))
        {
          int k = side.GetN();
          side.SetPoint(k, mCenters[b], y.ss);
          side.SetPointError(k, 0.0, std::sqrt(std::max(1.0, y.varSS)));
        }
      }
      if (side.GetN() <= 4)
        return res;

      res.fCont.reset(new TF1(Form("toyCont_%d_%d", injectSignal, idx), cheb3Func, 2.42, 2.90, 4));
      auto cFit = side.Fit(res.fCont.get(), "ERMBQSN");
      if (!cFit.Get() || !cFit->IsValid())
        return res;

      res.hRes.reset(static_cast<TH1D *>(res.hSS->Clone(Form("toyRes_%d_%d", injectSignal, idx))));
      for (int b = 0; b < nb; ++b)
        res.hRes->SetBinContent(b + 1, res.hSS->GetBinContent(b + 1) - res.fCont->Eval(mCenters[b]));

      res.fVoigt.reset(new TF1(Form("toyVoigt_%d_%d", injectSignal, idx), [](double *x, double *p)
                               { return p[0] * TMath::Voigt(x[0] - p[1], p[2], p[3]); }, 2.42, 2.90, 4));
      res.fVoigt->SetParNames("Norm", "Mean", "Sigma", "Gamma");
      res.fVoigt->SetParameter(0, injectSignal ? injYield : 0.0);
      res.fVoigt->SetParLimits(0, -5000.0, 10000.0);
      res.fVoigt->SetParameter(1, injMass);
      if (injectSignal)
        res.fVoigt->SetParLimits(1, 2.63, 2.75);
      else
        res.fVoigt->FixParameter(1, injMass);
      res.fVoigt->FixParameter(2, injSigma);
      res.fVoigt->SetParameter(3, injGamma);
      if (injectSignal)
        res.fVoigt->SetParLimits(3, 0.004, 0.080);
      else
        res.fVoigt->FixParameter(3, injGamma);

      auto vFit = res.hRes->Fit(res.fVoigt.get(), "RQMS");
      if (!vFit.Get() || !vFit->IsValid())
        return res;

      const double bw = edges[1] - edges[0];
      res.yield = res.fVoigt->GetParameter(0) / bw;
      res.yieldErr = res.fVoigt->GetParError(0) / bw;
      res.mass = res.fVoigt->GetParameter(1);
      res.massErr = res.fVoigt->GetParError(1);
      res.gamma = res.fVoigt->GetParameter(3);
      res.gammaErr = res.fVoigt->GetParError(3);
      res.chi2ndf = res.fVoigt->GetNDF() > 0 ? res.fVoigt->GetChisquare() / res.fVoigt->GetNDF() : 0.0;
      res.ok = true;
      return res;
    };

    // -----------------------------------------------------------------------
    // C. Run Background-Only & Signal-Injected Toys
    // -----------------------------------------------------------------------
    std::ofstream csv(dir + "/closure_summary.csv");
    csv << "mode,toy,ok,mass,massErr,gamma,gammaErr,yield,yieldErr,chi2ndf\n";

    TH1D hNullYield("hNullYield", ";Extracted yield (#it{N}_{sig});Toys", 20, -1000, 1000);
    TH1D hInjYield("hInjYield", ";Recovered yield (#it{N}_{sig});Toys", 20, injYield - 1200, injYield + 1200);
    TH1D hInjMass("hInjMass", ";Recovered mass (GeV/#it{c}^{2});Toys", 20, injMass - 0.025, injMass + 0.025);
    TH1D hInjGamma("hInjGamma", ";Recovered width #Gamma (MeV/#it{c}^{2});Toys", 20, 0, 60);

    ToyOut exNull, exInj;
    for (int t = 0; t < nToys; ++t)
    {
      ToyOut oNull = runOneToy(false, t);
      csv << "bkg_only," << t << "," << oNull.ok << "," << oNull.mass << "," << oNull.massErr << ","
          << oNull.gamma << "," << oNull.gammaErr << "," << oNull.yield << "," << oNull.yieldErr << "," << oNull.chi2ndf << "\n";
      if (oNull.ok)
      {
        hNullYield.Fill(oNull.yield);
        if (!exNull.ok)
          exNull = std::move(oNull);
      }

      ToyOut oInj = runOneToy(true, t);
      csv << "sig_inj," << t << "," << oInj.ok << "," << oInj.mass << "," << oInj.massErr << ","
          << oInj.gamma << "," << oInj.gammaErr << "," << oInj.yield << "," << oInj.yieldErr << "," << oInj.chi2ndf << "\n";
      if (oInj.ok)
      {
        hInjYield.Fill(oInj.yield);
        hInjMass.Fill(oInj.mass);
        hInjGamma.Fill(oInj.gamma * 1000.0);
        if (!exInj.ok)
          exInj = std::move(oInj);
      }
    }

    // -----------------------------------------------------------------------
    // D. Fig5: Background-only Closure Plot
    // -----------------------------------------------------------------------
    TCanvas c5("closure_bkg", "", 1150, 500);
    c5.Divide(2, 1, 0.01, 0.01);
    if (exNull.ok)
    {
      c5.cd(1);
      gPad->SetMargin(0.16, 0.04, 0.14, 0.08);
      exNull.hRes->SetTitle(";#it{M}_{4K} (GeV/#it{c}^{2});Toy SS minus continuum");
      exNull.hRes->SetMarkerStyle(24);
      exNull.hRes->SetMarkerColor(kBlue + 1);
      exNull.hRes->SetLineColor(kBlue + 1);
      exNull.hRes->SetMinimum(-350);
      exNull.hRes->SetMaximum(350);
      exNull.hRes->Draw("E1");
      TLine z0(2.42, 0, 2.90, 0);
      z0.SetLineStyle(2);
      z0.SetLineColor(kGray + 2);
      z0.Draw("SAME");
      exNull.fVoigt->SetLineColor(kRed + 1);
      exNull.fVoigt->SetLineWidth(2);
      exNull.fVoigt->Draw("SAME");
      label(0.19, 0.85, "#bf{Background-only toy}", 0.048);
      label(0.19, 0.77, Form("N_{fit} = %.0f #pm %.0f", exNull.yield, exNull.yieldErr), 0.042);
    }
    c5.cd(2);
    gPad->SetMargin(0.16, 0.04, 0.14, 0.08);
    hNullYield.SetLineColor(kBlue + 2);
    hNullYield.SetFillColor(kAzure - 9);
    hNullYield.Draw("HIST");
    TLine zNull(0, 0, 0, 1.15 * std::max(1.0, hNullYield.GetMaximum()));
    zNull.SetLineColor(kRed + 1);
    zNull.SetLineStyle(2);
    zNull.SetLineWidth(2);
    zNull.Draw("SAME");
    label(0.19, 0.85, Form("Mean = %.0f #pm %.0f", hNullYield.GetMean(), hNullYield.GetMeanError()), 0.044);
    label(0.19, 0.78, Form("RMS = %.0f", hNullYield.GetRMS()), 0.044);
    save(c5, out, dir, "Fig5_closure_background_only");

    // -----------------------------------------------------------------------
    // E. Fig6: Signal-injected Closure Plot (2 panels: Toy + Recovered Mass)
    // -----------------------------------------------------------------------
    TCanvas c6("closure_sig", "", 1150, 500);
    c6.Divide(2, 1, 0.01, 0.01);
    if (exInj.ok)
    {
      c6.cd(1);
      gPad->SetMargin(0.16, 0.04, 0.14, 0.08);
      exInj.hRes->SetTitle(";#it{M}_{4K} (GeV/#it{c}^{2});Toy SS minus continuum");
      exInj.hRes->SetMarkerStyle(24);
      exInj.hRes->SetMarkerColor(kBlue + 1);
      exInj.hRes->SetLineColor(kBlue + 1);
      exInj.hRes->SetMinimum(-350);
      exInj.hRes->SetMaximum(450);
      exInj.hRes->Draw("E1");
      exInj.fVoigt->SetLineColor(kRed + 1);
      exInj.fVoigt->SetLineWidth(2);
      exInj.fVoigt->Draw("SAME");
      label(0.19, 0.85, "#bf{Signal-injected toy}", 0.048);
      label(0.19, 0.77, Form("In: M=%.3f, #Gamma=%.1f MeV, N=%.0f", injMass, injGamma * 1000, injYield), 0.038);
    }

    c6.cd(2);
    gPad->SetMargin(0.16, 0.04, 0.14, 0.08);
    hInjMass.SetLineColor(kBlue + 2);
    hInjMass.SetFillColor(kAzure - 9);
    hInjMass.Draw("HIST");
    TLine lM(injMass, 0, injMass, 1.15 * std::max(1.0, hInjMass.GetMaximum()));
    lM.SetLineColor(kRed + 1);
    lM.SetLineStyle(2);
    lM.SetLineWidth(2);
    lM.Draw("SAME");
    label(0.19, 0.85, Form("Mean = %.4f GeV/#it{c}^{2}", hInjMass.GetMean()), 0.042);
    save(c6, out, dir, "Fig6_closure_signal_injected");

    // -----------------------------------------------------------------------
    // F. Fig7: Eq. (1) Factorization Pull Map & M4K-binned 2D Shape Stability
    // -----------------------------------------------------------------------
    TH2D hPull("hPull2D", ";#it{m}_{1} (GeV/#it{c}^{2});#it{m}_{2} (GeV/#it{c}^{2});(Data - Fit) / #sqrt{Fit}", nbm, mPhiMin, mPhiMax, nbm, mPhiMin, mPhiMax);
    double sumW = 0, sumX = 0, sumY = 0, sumXX = 0, sumYY = 0, sumXY = 0;
    for (int i = 0; i < nbm; ++i)
    {
      double x = dataAll.GetXaxis()->GetBinCenter(i + 1);
      for (int j = 0; j < nbm; ++j)
      {
        double y = dataAll.GetYaxis()->GetBinCenter(j + 1);
        double mu = common.nSS * pSS[i][j] + common.nSB * pSB[i][j] + common.nBS * pBS[i][j] + common.nBB * pBB[i][j];
        double n = dataAll.GetBinContent(i + 1, j + 1);
        if (mu > 0)
          hPull.SetBinContent(i + 1, j + 1, (n - mu) / std::sqrt(mu));
        // Background-dominated sidebands: both candidates > 8 MeV from m_phi
        if (std::abs(x - m0) > 0.008 && std::abs(y - m0) > 0.008)
        {
          sumW += n;
          sumX += n * x;
          sumY += n * y;
          sumXX += n * x * x;
          sumYY += n * y * y;
          sumXY += n * x * y;
        }
      }
    }
    double rhoBkg = 0.0;
    if (sumW > 0)
    {
      double mx = sumX / sumW, my = sumY / sumW;
      double vx = sumXX / sumW - mx * mx, vy = sumYY / sumW - my * my;
      if (vx > 0 && vy > 0)
        rhoBkg = (sumXY / sumW - mx * my) / std::sqrt(vx * vy);
    }

    // Floating 2D shapes in 6 merged M4K intervals
    const int nSlices = 6;
    const int binsPerSlice = std::max(1, nb / nSlices);
    TGraphErrors gMeanSlice, gGammaSlice;
    for (int s = 0; s < nSlices; ++s)
    {
      int bLo = s * binsPerSlice;
      int bHi = (s == nSlices - 1) ? nb : std::min(nb, (s + 1) * binsPerSlice);
      if (bLo >= bHi)
        continue;
      std::unique_ptr<TH2D> hMerged(static_cast<TH2D *>(dataPlanes[bLo]->Clone(Form("slice_%d", s))));
      for (int b = bLo + 1; b < bHi; ++b)
        hMerged->Add(dataPlanes[b].get());
      auto rs = Fit2DMassOneMPairBin(hMerged.get(), common, mPhiMin, mPhiMax, 3, 2);
      if (!rs.ok)
        continue;
      double mc = 0.5 * (edges[bLo] + edges[bHi]);
      double ex = 0.5 * (edges[bHi] - edges[bLo]);
      int k = gMeanSlice.GetN();
      gMeanSlice.SetPoint(k, mc, rs.mean * 1000.0);
      gMeanSlice.SetPointError(k, ex, rs.meanErr * 1000.0);
      gGammaSlice.SetPoint(k, mc, rs.gamma * 1000.0);
      gGammaSlice.SetPointError(k, ex, rs.gammaErr * 1000.0);
    }

    TCanvas c7("validation_2d", "", 1500, 480);
    c7.Divide(3, 1, 0.01, 0.01);
    c7.cd(1);
    gPad->SetMargin(0.15, 0.18, 0.15, 0.08);
    hPull.SetMinimum(-5.0);
    hPull.SetMaximum(5.0);
    hPull.Draw("COLZ");
    label(0.17, 0.93, Form("Eq. (1) Pulls | Bkg. #rho(m_{1},m_{2}) = %.4f", rhoBkg), 0.042);

    c7.cd(2);
    gPad->SetMargin(0.16, 0.04, 0.15, 0.08);
    auto fM = gPad->DrawFrame(2.42, (common.mean - 0.001) * 1000.0, 2.90, (common.mean + 0.001) * 1000.0);
    fM->SetTitle(";#it{M}_{4K} (GeV/#it{c}^{2});Fitted #it{m}_{#phi} (MeV/#it{c}^{2})");
    TLine lGm(2.42, common.mean * 1000.0, 2.90, common.mean * 1000.0);
    lGm.SetLineColor(kRed + 1);
    lGm.SetLineStyle(2);
    lGm.SetLineWidth(2);
    lGm.Draw("SAME");
    gMeanSlice.SetMarkerStyle(20);
    gMeanSlice.Draw("PE SAME");
    label(0.19, 0.85, "Global fit (dashed) vs slices", 0.042);

    c7.cd(3);
    gPad->SetMargin(0.16, 0.04, 0.15, 0.08);
    auto fG = gPad->DrawFrame(2.42, 1.0, 2.90, std::max(10.0, common.gamma * 1000.0 + 4.0));
    fG->SetTitle(";#it{M}_{4K} (GeV/#it{c}^{2});Fitted #Gamma_{#phi} (MeV/#it{c}^{2})");
    TLine lGg(2.42, common.gamma * 1000.0, 2.90, common.gamma * 1000.0);
    lGg.SetLineColor(kRed + 1);
    lGg.SetLineStyle(2);
    lGg.SetLineWidth(2);
    lGg.Draw("SAME");
    gGammaSlice.SetMarkerStyle(20);
    gGammaSlice.Draw("PE SAME");
    label(0.19, 0.85, "Global fit (dashed) vs slices", 0.042);
    save(c7, out, dir, "Fig7_2D_validation");

    out.cd();
    hNullYield.Write();
    hInjYield.Write();
    hInjMass.Write();
    hInjGamma.Write();
    hPull.Write();
    gMeanSlice.Write("gMeanSlice");
    gGammaSlice.Write("gGammaSlice");
  }

  void canvas_style_3panel(TCanvas *c, double &pad1Size, double &pad2Size, double &pad3Size)
  {
    c->Divide(1, 3, 0.0, 0.0);

    TPad *pad1 = (TPad *)c->GetPad(1);
    TPad *pad2 = (TPad *)c->GetPad(2);
    TPad *pad3 = (TPad *)c->GetPad(3);

    // Relative pad heights
    pad1Size = 0.46;
    pad2Size = 0.24;
    pad3Size = 0.30;

    // Pad positions: (x1, y1, x2, y2)
    pad1->SetPad(0.0, pad2Size + pad3Size, 1.0, 1.0);
    pad2->SetPad(0.0, pad3Size, 1.0, pad2Size + pad3Size);
    pad3->SetPad(0.0, 0.0, 1.0, pad3Size);

    // Margins
    pad1->SetRightMargin(0.04);
    pad2->SetRightMargin(0.04);
    pad3->SetRightMargin(0.04);

    pad1->SetLeftMargin(0.14);
    pad2->SetLeftMargin(0.14);
    pad3->SetLeftMargin(0.14);

    pad1->SetTopMargin(0.08);
    pad2->SetTopMargin(0.00);
    pad3->SetTopMargin(0.00);

    pad1->SetBottomMargin(0.00);
    pad2->SetBottomMargin(0.00);
    pad3->SetBottomMargin(0.32);

    // Ticks on all sides
    pad1->SetTickx(1);
    pad1->SetTicky(1);
    pad2->SetTickx(1);
    pad2->SetTicky(1);
    pad3->SetTickx(1);
    pad3->SetTicky(1);
  }

} // namespace

std::vector<double> massEdges(int lo, int hi, int width)
{
  std::vector<double> e;
  for (int m = lo; m < hi; m += width)
    e.push_back(.001 * m);
  e.push_back(.001 * hi);
  return e;
}

void DoublePhiSpectra(const char *input = "/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/MassShift/AnalysisResults_26Shift.root", const char *output = "paper16", double ptMax = 200., int fitResidual = 1, int runClosure = 0, int nToys = 20, ULong64_t seed = 12345, bool useVoigtian = true)
{
  gUseVoigtian = useVoigtian;
  const auto start = std::chrono::steady_clock::now();

  TFile source(input);
  THnSparseF *sp = nullptr;
  source.GetObject("doublephimeson/SEMassDoublePhi", sp);
  require(sp && sp->GetNdimensions() >= 7, "missing doublephimeson/SEMassDoublePhi");
  auto edge = [&](int axis, double value)
  {
    auto a=sp->GetAxis(axis);for(int i=1;i<=a->GetNbins()+1;++i)if(std::abs(a->GetBinLowEdge(i)-value)<1e-7)return;
    throw std::runtime_error(Form("axis %d: %.4f is not a stored edge",axis,value)); };
  edge(1, 9);
  edge(1, ptMax);
  require(ptMax > 9, "invalid pT range");
  for (int a : {4, 5})
  {
    edge(a, 1.);
    edge(a, 1.039);
    require(std::abs(sp->GetAxis(a)->GetBinWidth(1) - .001) < 1e-8, "requires native 1 MeV daughter bins");
  }
  edge(6, 0);
  edge(6, .005);
  for (int j = 2420; j <= 2900; ++j)
    edge(0, j * .001);
  TString dir(output);
  require(gSystem->mkdir(dir, true) == 0 || !gSystem->AccessPathName(dir), "cannot create output");
  require(gSystem->AccessPathName(dir + "/results.root"), "choose a new output directory");
  TH1::AddDirectory(false);
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetTextFont(42);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);
  gStyle->SetPadLeftMargin(.15);
  gStyle->SetPadBottomMargin(.14);
  RooMsgService::instance().setGlobalKillBelow(RooFit::ERROR);
  TFile out(dir + "/results.root", "CREATE");
  require(!out.IsZombie(), "cannot create results.root");
  auto edges = massEdges(2420, 2900, rebinFactor);
  int nb = edges.size() - 1;
  TH1D native("native", "", 480, 2.42, 2.90), ss("twoPhi", "", nb, edges.data()), other("background", "", nb, edges.data());
  TH1D hSigPur("sig_x_purity", "", nb, edges.data());
  std::ofstream spCsv(dir + "/sig_x_purity.csv");
  spCsv << "lo,hi,S,B,significance,purity,sig_x_purity,sig_x_purity_err\n";
  TH2D all("all", "", 39, 1., 1.039, 39, 1., 1.039);
  std::vector<std::unique_ptr<TH2D>> planes;
  for (int i = 0; i < nb; ++i)
    planes.emplace_back(static_cast<TH2D *>(all.Clone(Form("plane_%02d", i))));
  std::vector<std::unique_ptr<TH2D>> selected;
  for (int i = 0; i < nb; ++i)
    selected.emplace_back(static_cast<TH2D *>(all.Clone(Form("selected_%02d", i))));
  std::vector<int> coord(sp->GetNdimensions());
  for (Long64_t k = 0; k < sp->GetNbins(); ++k)
  {
    double v = sp->GetBinContent(k, coord.data());
    if (v == 0)
      continue;
    bool regular = true;
    for (int a = 0; a < sp->GetNdimensions(); ++a)
      regular &= coord[a] >= 1 && coord[a] <= sp->GetAxis(a)->GetNbins();
    if (!regular)
      continue;
    auto x = [&](int a)
    { return sp->GetAxis(a)->GetBinCenter(coord[a]); };
    double m = x(0), p = x(1), a = x(4), b = x(5);
    if (m < 2.42 || m >= 2.9 || p < 9 || p >= ptMax || a < 1 || a >= 1.039 || b < 1 || b >= 1.039)
      continue;
    require(std::abs(sp->GetBinError2(k) - v) < 1e-6 * std::max(v, 1.) && std::abs(v - std::round(v)) < 1e-7, "Poisson likelihood requires unweighted counts");
    planes[ss.FindBin(m) - 1]->Fill(a, b, v);
    all.Fill(a, b, v);
    if (x(6) >= 0 && x(6) < .005)
    {
      native.Fill(m, v);
      selected[ss.FindBin(m) - 1]->Fill(a, b, v);
    }
  }
  // Aggregated sparse cells represent counts, not independent weighted events.
  all.Sumw2(false);
  native.Sumw2(false);
  for (auto &h : planes)
    h->Sumw2(false);
  const auto common = FitFull2DMass(&all, 1., 1.039, 3, "");
  std::ofstream failures(dir + "/fit_failures.csv");
  failures << "stage,index_or_model\n";
  std::vector<bool> valid(nb, false);
  if (!common.ok)
    failures << "integrated_daughter,all\n";
  std::ofstream comp(dir + "/component_yields.csv");
  comp << "lo,hi,SS,SSerr,SB,BS,BB,selectedSS,selectedSSerr,selectedNonSS,selectedNonSSerr\n";
  int peak = ss.FindBin(2.690) - 1;
  Fit2DResult picture;
  for (int i = 0; i < nb; ++i)
  {
    if (!common.ok)
      continue;
    auto r = Fit2DMassOneMPairBin(planes[i].get(), common, 1., 1.039, 3, 1);
    if (!r.ok)
    {
      failures << "daughter_bin," << i + 1 << std::endl;
      continue;
    }
    if (i == peak)
      picture = r;
    Selected y;
    try
    {
      y = selectedYields(*planes[i], *selected[i], r);
    }
    catch (const std::runtime_error &)
    {
      failures << "component_extraction," << i + 1 << std::endl;
      continue;
    }
    valid[i] = true;
    require(std::abs(y.ss + y.other - selected[i]->Integral()) < 1.e-5, "selected-yield closure failed");
    ss.SetBinContent(i + 1, y.ss);
    ss.SetBinError(i + 1, std::sqrt(y.varSS));
    other.SetBinContent(i + 1, y.other);
    other.SetBinError(i + 1, std::sqrt(y.varOther));

    const double S = y.ss;
    const double B = y.other; // SB + BS + BB inside DeltaR < 0.005
    const double tot = S + B;
    if (tot > 0.0 && S > 0.0)
    {
      const double sig = S / std::sqrt(tot);
      const double pur = S / tot;
      const double spVal = sig * pur; // S^2 / (S + B)^(3/2)

      // Error propagation: dF/dS = S(S + 4B) / (2*(S+B)^(5/2)), dF/dB = -3*S^2 / (2*(S+B)^(5/2))
      const double denom = 2.0 * std::pow(tot, 2.5);
      const double dFdS = S * (S + 4.0 * B) / denom;
      const double dFdB = -3.0 * S * S / denom;
      const double varSP = dFdS * dFdS * y.varSS + dFdB * dFdB * y.varOther + 2.0 * dFdS * dFdB * y.covSSOther;

      hSigPur.SetBinContent(i + 1, spVal);
      hSigPur.SetBinError(i + 1, std::sqrt(std::max(0.0, varSP)));
      spCsv << ss.GetBinLowEdge(i + 1) << ',' << ss.GetBinLowEdge(i + 2) << ','
            << S << ',' << B << ',' << sig << ',' << pur << ','
            << spVal << ',' << std::sqrt(std::max(0.0, varSP)) << '\n';
    }

    comp << ss.GetBinLowEdge(i + 1) << ',' << ss.GetBinLowEdge(i + 2) << ',' << r.nSS << ',' << r.nSSErr << ',' << r.nSB << ',' << r.nBS << ',' << r.nBB << ',' << y.ss << ',' << std::sqrt(y.varSS) << ',' << y.other << ',' << std::sqrt(y.varOther) << '\n';
  }
  native.Write();
  ss.Write();
  other.Write();
  hSigPur.Write();
  planes[peak]->Write("example2D");

  // =========================================================================
  // Closure plot: Data vs (SS + non-SS) inside DeltaM < 5 MeV/c^2
  // Placed before c3 so ss and other still hold raw pair counts.
  // =========================================================================
  TH1D hDataSel("data_selected", "", nb, edges.data());
  TH1D hSumComp("ss_plus_nonSS", "", nb, edges.data());
  TH1D hDiff("closure_diff", "", nb, edges.data());
  TH1D hRatio("closure_ratio", "", nb, edges.data());

  for (int i = 0; i < nb; ++i)
  {
    const double dVal = selected[i]->Integral();
    const double dErr = std::sqrt(std::max(0.0, dVal));
    hDataSel.SetBinContent(i + 1, dVal);
    hDataSel.SetBinError(i + 1, dErr);

    if (!valid[i])
      continue;

    const double sVal = ss.GetBinContent(i + 1);
    const double oVal = other.GetBinContent(i + 1);
    const double sumVal = sVal + oVal;
    const double sumErr = std::hypot(ss.GetBinError(i + 1), other.GetBinError(i + 1));

    hSumComp.SetBinContent(i + 1, sumVal);
    hSumComp.SetBinError(i + 1, sumErr);

    hDiff.SetBinContent(i + 1, dVal - sumVal);
    hDiff.SetBinError(i + 1, dErr);

    if (dVal > 0.0)
    {
      hRatio.SetBinContent(i + 1, sumVal / dVal);
      hRatio.SetBinError(i + 1, sumErr / dVal);
    }
  }

  TCanvas cClosure("closure_sum", "", 850, 750);
  cClosure.Divide(1, 2, 0.0, 0.0);

  // Top pad: Data, SS, non-SS, and SS + non-SS
  cClosure.cd(1);
  gPad->SetPad(0.0, 0.30, 1.0, 1.0);
  gPad->SetMargin(0.15, 0.04, 0.0, 0.07);
  gPad->SetTicks(1, 1);

  hDataSel.GetXaxis()->SetRangeUser(2.420, 2.890);
  hDataSel.GetXaxis()->SetLabelSize(0.0);
  hDataSel.GetYaxis()->SetLabelSize(0.052);
  hDataSel.GetYaxis()->SetTitleSize(0.058);
  hDataSel.GetYaxis()->SetTitleOffset(1.20);
  hDataSel.GetYaxis()->CenterTitle(true);
  hDataSel.SetTitle(Form(";;Pairs / (%d MeV/#it{c}^{2})", rebinFactor));
  hDataSel.SetMinimum(0.0);
  hDataSel.SetMaximum(1.30 * hDataSel.GetMaximum());
  hDataSel.SetMarkerStyle(20);
  hDataSel.SetMarkerSize(0.85);
  hDataSel.SetMarkerColor(kBlack);
  hDataSel.SetLineColor(kBlack);
  hDataSel.Draw("E1");

  hSumComp.SetLineColor(kRed + 1);
  hSumComp.SetLineWidth(2);
  hSumComp.Draw("HIST SAME");

  auto hSSDraw = static_cast<TH1D *>(ss.Clone("ss_closure_draw"));
  auto hOtherDraw = static_cast<TH1D *>(other.Clone("other_closure_draw"));
  hSSDraw->SetMarkerStyle(24);
  hSSDraw->SetMarkerSize(0.75);
  hSSDraw->SetMarkerColor(kBlue + 1);
  hSSDraw->SetLineColor(kBlue + 1);
  hSSDraw->Draw("E1 SAME");

  hOtherDraw->SetMarkerStyle(25);
  hOtherDraw->SetMarkerSize(0.75);
  hOtherDraw->SetMarkerColor(kGreen + 2);
  hOtherDraw->SetLineColor(kGreen + 2);
  hOtherDraw->Draw("E1 SAME");
  hDataSel.Draw("E1 SAME");

  TString ptLabel = ptMax == 200. ? "#it{p}_{T}^{#phi#phi} > 9 GeV/#it{c}" : Form("9 < #it{p}_{T}^{#phi#phi} < %.0f GeV/#it{c}", ptMax);
  label(0.19, 0.85, "#bf{ALICE}", 0.055);
  label(0.19, 0.77, ptLabel, 0.044);
  label(0.19, 0.69, "#DeltaM < 5 MeV/#it{c}^{2}", 0.044);

  auto lClosure = legend(0.58, 0.60, 0.92, 0.88);
  lClosure->SetTextSize(0.042);
  lClosure->AddEntry(&hDataSel, "Data", "pe");
  lClosure->AddEntry(&hSumComp, "SS + non-SS", "l");
  lClosure->AddEntry(hSSDraw, "True #phi#phi (SS)", "pe");
  lClosure->AddEntry(hOtherDraw, "#phi B + BB (non-SS)", "pe");
  lClosure->Draw();

  // Bottom pad: Data - (SS + non-SS)
  cClosure.cd(2);
  gPad->SetPad(0.0, 0.0, 1.0, 0.30);
  gPad->SetMargin(0.15, 0.04, 0.32, 0.0);
  gPad->SetTicks(1, 1);

  hDiff.GetXaxis()->SetRangeUser(2.420, 2.890);
  hDiff.GetXaxis()->SetNdivisions(505);
  hDiff.GetXaxis()->SetLabelSize(0.115);
  hDiff.GetXaxis()->SetTitleSize(0.130);
  hDiff.GetXaxis()->SetTitleOffset(1.05);
  hDiff.GetXaxis()->CenterTitle(true);

  hDiff.GetYaxis()->SetNdivisions(505);
  hDiff.GetYaxis()->SetLabelSize(0.105);
  hDiff.GetYaxis()->SetTitleSize(0.115);
  hDiff.GetYaxis()->SetTitleOffset(0.52);
  hDiff.GetYaxis()->CenterTitle(true);

  hDiff.SetTitle(";#it{M}_{4K} (GeV/#it{c}^{2});Data #minus (SS+non-SS)");
  hDiff.SetMinimum(-1.0);
  hDiff.SetMaximum(1.0);
  hDiff.SetMarkerStyle(20);
  hDiff.SetMarkerSize(0.75);
  hDiff.SetMarkerColor(kBlack);
  hDiff.SetLineColor(kBlack);
  hDiff.Draw("E1");

  TLine lZero(2.420, 0.0, 2.890, 0.0);
  lZero.SetLineColor(kRed + 1);
  lZero.SetLineStyle(2);
  lZero.SetLineWidth(2);
  lZero.Draw("SAME");

  save(cClosure, out, dir, "Fig_closure_SS_plus_nonSS");

  out.cd();
  hDataSel.Write();
  hSumComp.Write();
  hDiff.Write();
  hRatio.Write();

  TGaxis::SetMaxDigits(3);
  gStyle->SetPalette(kRainbow);

  TCanvas c1("daughter", "", 950, 850);
  c1.Divide(2, 2, 0.001, 0.001);
  auto figPlane = &all;
  const auto &figFit = common;
  if (!figFit.ok)
    failures << "figure1,all" << std::endl;
  figPlane->Write("daughterCorrelation");

  const double labelSz = 0.052;
  const double titleSz = 0.058;

  // Legend placed inside top-right pad (pad 2)
  auto key = legend(0.66, 0.52, 0.92, 0.88);
  key->SetTextSize(0.044);

  c1.cd(2);
  // gPad->SetMargin(0.18, 0.04, 0.15, 0.08);
  gPad->SetPad(0.46, 0.50, 0.96, 0.999); // default right-column x1 is ~0.50; 0.46 shifts it 4% left
  gPad->SetMargin(0.18, 0.04, 0.15, 0.08);

  if (figFit.ok)
  {
    componentProjection(*figPlane, figFit, true, false, key);
    key->Draw();
    label(0.22, 0.82, "#bf{ALICE}", 0.062);
  }
  else
  {
    figPlane->ProjectionX()->Draw("E1");
  }

  c1.cd(3);
  gPad->SetMargin(0.18, 0.04, 0.16, 0.06);
  if (figFit.ok)
    componentProjection(*figPlane, figFit, false, true, nullptr);
  else
    figPlane->ProjectionY()->Draw("E1");

  c1.cd(4);
  gPad->SetMargin(0.18, 0.22, 0.16, 0.06);
  // Linear Z-axis (gPad->SetLogz() removed)

  auto h2Draw = (TH2D *)figPlane->DrawCopy("COLZ");
  h2Draw->SetTitle(";#it{m}_{1} (GeV/#it{c}^{2});#it{m}_{2} (GeV/#it{c}^{2})");

  // Consistent label/title sizes and centered titles on 2D X, Y, and Z axes
  h2Draw->GetXaxis()->SetLabelSize(labelSz);
  h2Draw->GetXaxis()->SetTitleSize(titleSz);
  h2Draw->GetXaxis()->SetTitleOffset(1.25);
  h2Draw->GetXaxis()->CenterTitle(true);
  h2Draw->GetXaxis()->SetNdivisions(505);

  h2Draw->GetYaxis()->SetLabelSize(labelSz);
  h2Draw->GetYaxis()->SetTitleSize(titleSz);
  h2Draw->GetYaxis()->SetTitleOffset(1.45);
  h2Draw->GetYaxis()->CenterTitle(true);
  h2Draw->GetYaxis()->SetNdivisions(505);

  double binWMeV = figPlane->GetXaxis()->GetBinWidth(1) * 1000.0;
  h2Draw->GetZaxis()->SetTitle(Form("Candidates / (%.0f MeV/#it{c}^{2})^{2}", binWMeV));
  h2Draw->GetZaxis()->SetLabelSize(labelSz);
  h2Draw->GetZaxis()->SetTitleSize(titleSz);
  h2Draw->GetZaxis()->SetTitleOffset(1.45);
  h2Draw->GetZaxis()->CenterTitle(true);

  // Commented out red reference circle:
  auto ring = new TEllipse(1.019461, 1.019461, .005, .005);
  ring->SetFillStyle(0);
  ring->SetLineColor(kRed + 1);
  ring->SetLineWidth(3);
  ring->Draw("same");
  // key->AddEntry(ring, "#DeltaR < 0.005 GeV/#it{c}^{2} (reference circle)", "l");

  c1.cd(1);
  // label(0.14, 0.78, "2.420 < #it{M}_{4K} < 2.900 GeV/#it{c}^{2}", 0.050);
  // label(0.14, 0.66, ptLabel, 0.050);
  // label(0.14, 0.54, "Before the #DeltaR cut", 0.048);
  // label(0.14, 0.36, "#DeltaR = #sqrt{(#it{m}_{1}-#it{M}_{#phi}^{PDG})^{2}+(#it{m}_{2}-#it{M}_{#phi}^{PDG})^{2}}", 0.046);
  // label(0.14, 0.22, "#it{M}_{#phi}^{PDG} = 1.019461 GeV/#it{c}^{2}", 0.046);

  save(c1, out, dir, "Fig1_daughter_masses");

  TGaxis::SetMaxDigits(3);

  TCanvas c3("composition", "", 1000, 950);
  c3.SetCanvasSize(1000, 950);
  c3.Divide(2, 2, 0.0, 0.0);

  // Pad 1: Top-left (True phi-phi spectrum)
  c3.cd(1);
  gPad->SetLeftMargin(0.18);
  gPad->SetRightMargin(0.005);
  gPad->SetTopMargin(0.02);
  gPad->SetBottomMargin(0.0);
  gPad->SetTicks(1, 1);

  // Pad 2: Top-right (phi B + BB spectrum)
  c3.cd(2);
  gPad->SetLeftMargin(0.005);
  gPad->SetRightMargin(0.18);
  gPad->SetTopMargin(0.02);
  gPad->SetBottomMargin(0.0);
  gPad->SetTicks(1, 1);

  // Pad 3: Bottom-left (True phi-phi residual)
  c3.cd(3);
  gPad->SetLeftMargin(0.18);
  gPad->SetRightMargin(0.005);
  gPad->SetTopMargin(0.0);
  gPad->SetBottomMargin(0.15);
  gPad->SetTicks(1, 1);

  // Pad 4: Bottom-right (phi B + BB residual)
  c3.cd(4);
  gPad->SetLeftMargin(0.005);
  gPad->SetRightMargin(0.18);
  gPad->SetTopMargin(0.0);
  gPad->SetBottomMargin(0.15);
  gPad->SetTicks(1, 1);

  const double labelSz3 = 0.052;
  const double titleSz3 = 0.058;

  int col = 0;
  for (auto h : {&ss, &other})
  {
    for (int i = 1; i <= nb; ++i)
    {
      double scale = rebinFactor / (h->GetBinWidth(i) * 1000.0);
      h->SetBinContent(i, h->GetBinContent(i) * scale);
      h->SetBinError(i, h->GetBinError(i) * scale);
    }
    ++col;
    const bool rightAxis = (col == 2);

    if (std::none_of(valid.begin(), valid.end(), [](bool v)
                     { return v; }))
    {
      c3.cd(col);
      label(0.22, 0.55, "Component fit unavailable", labelSz3);
      continue;
    }

    auto side = new TGraphErrors;
    for (int i = 1; i <= nb; ++i)
    {
      if (!valid[i - 1])
        continue;
      double x = h->GetBinCenter(i);
      if (h->GetBinLowEdge(i) < 2.75 - 1e-9 && h->GetBinLowEdge(i + 1) > 2.63 + 1e-9)
        continue;
      int k = side->GetN();
      side->SetPoint(k, x, h->GetBinContent(i));
      side->SetPointError(k, 0, h->GetBinError(i));
    }

    auto f = new TF1(Form("side_%d", col), [](double *x, double *p)
                     {
                       double t = (x[0] - 2.66) / 0.24;
                       return p[0] + p[1] * t + p[2] * (2 * t * t - 1) + p[3] * (4 * t * t * t - 3 * t); }, 2.42, 2.90, 4);
    TFitResultPtr fit(-1);
    if (side->GetN() > 4)
      fit = side->Fit(f, "ERMBSQN");
    f->SetNpx(5000);

    // ====================================================
    // TOP PANELS (Pad 1: left Y-axis, Pad 2: right Y-axis)
    // ====================================================
    c3.cd(col);
    h->GetXaxis()->SetRangeUser(2.420, 2.89);
    h->GetXaxis()->SetNdivisions(505);
    h->GetXaxis()->SetLabelSize(0.0); // Shared X-axis with bottom panel
    h->GetXaxis()->SetTitleSize(0.0);

    h->GetYaxis()->SetNdivisions(505);
    h->GetYaxis()->SetLabelSize(labelSz3);
    h->GetYaxis()->SetTitleSize(titleSz3);
    h->GetYaxis()->SetTitleOffset(rightAxis ? 1.45 : 1.40);
    h->GetYaxis()->CenterTitle(true);

    h->SetTitle(Form(";;Fitted pairs / (%d MeV/#it{c}^{2})", rebinFactor));
    if (rightAxis)
    {
      h->SetMarkerStyle(25);
      h->SetMarkerColor(kBlack);
      h->SetLineColor(kBlack);
    }
    else
    {
      h->SetMarkerStyle(24);
      h->SetMarkerColor(kBlue + 1);
      h->SetLineColor(kBlue + 1);
    }

    h->SetMarkerSize(0.85);
    // h->SetMinimum(0.01); // Small positive offset prevents 0 label collision at seam
    // h->SetMaximum(1.42 * h->GetMaximum());
    h->SetMinimum(0.6e3); // Small positive offset prevents 0 label collision at seam
    h->SetMaximum(3.8e3);

    if (rightAxis)
      h->Draw("E1 Y+");
    else
      h->Draw("E1");

    if (fit.Get())
      std::cout << "Sideband status " << int(fit) << " valid " << fit->IsValid() << " covariance " << fit->CovMatrixStatus() << std::endl;
    if (!fit.Get() || !fit->IsValid() || fit->CovMatrixStatus() != 3)
    {
      failures << "sideband," << col << std::endl;
      continue;
    }

    h->GetListOfFunctions()->Clear(); // Prevent h->Draw("SAME") from painting a full-range solid line over the dotted region

    auto makeSegment = [&](double x1, double x2, int nPts, Style_t lStyle, Width_t lWidth)
    {
      auto gr = new TGraph(nPts);
      for (int k = 0; k < nPts; ++k)
      {
        double x = x1 + (x2 - x1) * k / (nPts - 1);
        gr->SetPoint(k, x, f->Eval(x));
      }
      gr->SetLineColor(kRed);
      gr->SetLineStyle(lStyle);
      gr->SetLineWidth(lWidth);
      gr->Draw("L SAME");
      return gr;
    };

    // Solid line in fitted sidebands [2.42, 2.63] and [2.75, 2.90]
    auto gLeft = makeSegment(2.42, 2.63, 150, 1, 2);
    auto gRight = makeSegment(2.75, 2.90, 120, 1, 2);

    // Dotted line in excluded mass region [2.63, 2.75]
    auto extrap = makeSegment(2.63, 2.75, 80, 3, 3); // Style 3 = dotted (or 2 = dashed), Width 3 makes dots clearly visible

    // Reset f back to solid full-range for saving to results.root
    // f->SetLineColor(lineCol);
    f->SetLineStyle(1);
    f->SetRange(2.42, 2.90);

    if (col == 1)
    {
      label(0.25, 0.86, "#bf{ALICE}", 0.058);
      label(0.25, 0.78, ptLabel, 0.045);
      label(0.25, 0.70, "#DeltaM < 5 MeV/#it{c}^{2}", 0.045);
    }

    auto l = legend(col == 1 ? 0.58 : 0.08, rightAxis ? 0.64 : 0.80, col == 0.99 ? 0.96 : 0.74, 0.87);
    l->SetTextSize(0.045);
    l->SetMargin(0.18);
    l->AddEntry(h, col == 1 ? "True #phi#phi" : "#phi B + BB", "pe");
    if (rightAxis)
    {
      l->AddEntry(gLeft, "Continuum: Chebyshev-3", "l");
      l->AddEntry(extrap, "Interpolation", "l");
    }
    l->Draw();

    // =======================================================
    // BOTTOM PANELS (Pad 3: left Y-axis, Pad 4: right Y-axis)
    // =======================================================
    c3.cd(col + 2);
    auto residual = (TH1D *)h->Clone(Form("residual_%d", col));
    auto band = new TGraphErrors;
    double resMax = 0.0;
    for (int i = 1; i <= nb; ++i)
    {
      if (!valid[i - 1])
      {
        residual->SetBinContent(i, 0);
        residual->SetBinError(i, 0);
        continue;
      }
      double x = h->GetBinCenter(i), t = (x - 2.66) / 0.24;
      double var = 0;
      const double basis[] = {1, t, 2 * t * t - 1, 4 * t * t * t - 3 * t};
      for (int j = 0; j < 4; ++j)
        for (int k = 0; k < 4; ++k)
          var += basis[j] * fit->CovMatrix(j, k) * basis[k];
      double rVal = h->GetBinContent(i) - f->Eval(x);
      residual->SetBinContent(i, rVal);
      resMax = std::max(resMax, std::abs(rVal) + h->GetBinError(i));

      int pt = band->GetN();
      band->SetPoint(pt, x, 0);
      band->SetPointError(pt, h->GetBinWidth(i) / 2, std::sqrt(std::max(0.0, var)));
    }

    residual->GetXaxis()->SetRangeUser(2.420, 2.890);
    residual->GetXaxis()->SetNdivisions(505);
    residual->GetXaxis()->SetLabelSize(labelSz3);
    residual->GetXaxis()->SetTitleSize(titleSz3);
    residual->GetXaxis()->SetTitleOffset(1.10);
    residual->GetXaxis()->CenterTitle(true);

    residual->GetYaxis()->SetNdivisions(505);
    residual->GetYaxis()->SetLabelSize(labelSz3);
    residual->GetYaxis()->SetTitleSize(titleSz3);
    residual->GetYaxis()->SetTitleOffset(rightAxis ? 1.55 : 1.50);
    residual->GetYaxis()->CenterTitle(true);
    // residual->SetMinimum(-1.25 * resMax);
    // residual->SetMaximum(1.15 * resMax); // Leaves headroom below seam so top Y-label doesn't clip
    residual->SetMinimum(-350);
    residual->SetMaximum(430);

    residual->SetMarkerStyle(20);
    residual->SetMarkerSize(0.85);
    residual->SetTitle(";#it{M}_{4K} (GeV/#it{c}^{2});Pairs minus continuum");

    if (rightAxis)
    {
      residual->SetMarkerStyle(25);
      residual->SetMarkerColor(kBlack);
      residual->SetLineColor(kBlack);
    }
    else
    {
      residual->SetMarkerStyle(24);
      residual->SetMarkerColor(kBlue + 1);
      residual->SetLineColor(kBlue + 1);
    }

    if (rightAxis)
      residual->Draw("E1 Y+");
    else
      residual->Draw("E1");

    band->SetFillColor(kAzure - 9);
    band->Draw("2 SAME");

    auto zeroLine = new TLine(2.420, 0.0, 2.890, 0.0);
    zeroLine->SetLineColor(kGray + 2);
    zeroLine->SetLineStyle(2);
    zeroLine->Draw("SAME");

    residual->Draw(rightAxis ? "E1 Y+ SAME" : "E1 SAME");

    if (fitResidual == 1)
    {
      TF1 *fRes = nullptr;
      TFitResultPtr rFit(-1);

      if (!rightAxis) // Left panel: Voigtian fit
      {
        fRes = new TF1(Form("fRes_%d", col), [](double *x, double *p)
                       { return p[0] * TMath::Voigt(x[0] - p[1], p[2], p[3]); }, 2.420, 2.900, 4);
        fRes->SetParNames("Norm", "Mean", "Sigma", "Gamma");
        fRes->SetParameter(0, std::max(1.0, residual->GetMaximum() * 0.05));
        fRes->SetParameter(1, 2.690);
        fRes->SetParLimits(1, 2.630, 2.750);
        fRes->FixParameter(2, 0.0127); // Resolution fixed to 12.7 MeV
        fRes->SetParameter(3, 0.030);
        fRes->SetParLimits(3, 0.008, 0.080); // Width limited to 8 - 80 MeV
        fRes->SetLineColor(kGreen + 2);
        fRes->SetLineWidth(2);
        fRes->SetNpx(1000);

        rFit = residual->Fit(fRes, "RIEBMS");
        fRes->Draw("SAME");

        const int ndf = fRes->GetNDF();
        const double chi2ndf = (ndf > 0) ? (fRes->GetChisquare() / ndf) : 0.0;
        // label(0.22, 0.89, "Fit: Voigtian", 0.044);
        // label(0.22, 0.81, Form("#chi^{2}/NDF = %.2f / %d = %.2f", fRes->GetChisquare(), ndf, chi2ndf), 0.042);

        auto lRes = legend(0.20, 0.84, 0.70, 0.96);
        lRes->SetFillStyle(0);
        lRes->SetBorderSize(0);
        lRes->SetTextFont(42);
        lRes->SetTextSize(0.044);
        lRes->SetMargin(0.18);
        lRes->AddEntry(fRes, "Voigtian fit", "l");
        lRes->AddEntry((TObject *)nullptr, Form("#chi^{2}/NDF = %.2f / %d = %.2f", fRes->GetChisquare(), ndf, chi2ndf), "");
        lRes->Draw();
      }
      else // Right panel: pol1 fit
      {
        fRes = new TF1(Form("fRes_%d", col), "pol1", 2.420, 2.900);
        fRes->SetLineColor(kMagenta);
        fRes->SetLineWidth(2);
        fRes->SetNpx(1000);

        rFit = residual->Fit(fRes, "RQMS0");
        fRes->Draw("SAME");

        const int ndf = fRes->GetNDF();
        const double chi2ndf = (ndf > 0) ? (fRes->GetChisquare() / ndf) : 0.0;
        // label(0.06, 0.89, "Fit: pol1", 0.044);
        // label(0.06, 0.81, Form("#chi^{2}/NDF = %.2f / %d = %.2f", fRes->GetChisquare(), ndf, chi2ndf), 0.042);

        auto lRes = legend(0.04, 0.84, 0.54, 0.96);
        lRes->SetFillStyle(0);
        lRes->SetBorderSize(0);
        lRes->SetTextFont(42);
        lRes->SetTextSize(0.044);
        lRes->SetMargin(0.18);
        lRes->AddEntry(fRes, "pol1 fit", "l");
        lRes->AddEntry((TObject *)nullptr, Form("#chi^{2}/NDF = %.2f / %d = %.2f", fRes->GetChisquare(), ndf, chi2ndf), "");
        lRes->Draw();
      }

      if (fRes)
      {
        out.cd();
        fRes->Write();
      }
    }

    out.cd();
    residual->Write();
    band->Write(Form("interpolationBand%d", col));
    f->Write();
  }
  save(c3, out, dir, "Fig3_component_spectra");

  // =========================================================================
  // Additional 2-panel plot of Fig 3 without residuals
  // =========================================================================
  TCanvas c3_nores("composition_no_residuals", "", 1000, 520);
  c3_nores.SetCanvasSize(1000, 520);
  c3_nores.Divide(2, 1, 0.0, 0.0);

  // Pad 1: Left (True phi-phi spectrum)
  c3_nores.cd(1);
  gPad->SetLeftMargin(0.18);
  gPad->SetRightMargin(0.005);
  gPad->SetTopMargin(0.06);
  gPad->SetBottomMargin(0.15);
  gPad->SetTicks(1, 1);

  // Pad 2: Right (phi B + BB spectrum)
  c3_nores.cd(2);
  gPad->SetLeftMargin(0.005);
  gPad->SetRightMargin(0.18);
  gPad->SetTopMargin(0.06);
  gPad->SetBottomMargin(0.15);
  gPad->SetTicks(1, 1);

  int col2 = 0;
  for (auto hOrig : {&ss, &other})
  {
    ++col2;
    const bool rightAxis = (col2 == 2);
    c3_nores.cd(col2);

    if (std::none_of(valid.begin(), valid.end(), [](bool v)
                     { return v; }))
    {
      label(0.22, 0.55, "Component fit unavailable", labelSz3);
      continue;
    }

    auto h2p = (TH1D *)hOrig->Clone(Form("%s_nores", hOrig->GetName()));
    h2p->GetXaxis()->SetRangeUser(2.420, 2.890);
    h2p->GetXaxis()->SetNdivisions(505);
    h2p->GetXaxis()->SetLabelSize(labelSz3);
    h2p->GetXaxis()->SetTitleSize(titleSz3);
    h2p->GetXaxis()->SetTitleOffset(1.10);
    h2p->GetXaxis()->CenterTitle(true);

    h2p->GetYaxis()->SetNdivisions(505);
    h2p->GetYaxis()->SetLabelSize(labelSz3);
    h2p->GetYaxis()->SetTitleSize(titleSz3);
    h2p->GetYaxis()->SetTitleOffset(rightAxis ? 1.45 : 1.40);
    h2p->GetYaxis()->CenterTitle(true);

    h2p->SetTitle(Form(";#it{M}_{4K} (GeV/#it{c}^{2});Fitted pairs / (%d MeV/#it{c}^{2})", rebinFactor));
    h2p->SetMinimum(0.6e3);
    h2p->SetMaximum(3.8e3);

    if (rightAxis)
      h2p->Draw("E1 Y+");
    else
      h2p->Draw("E1");

    // Retrieve the fitted function saved in results.root for this column
    auto fSaved = (TF1 *)out.Get(Form("side_%d", col2));
    if (fSaved)
    {
      auto makeSegment2p = [&](double x1, double x2, int nPts, Style_t lStyle, Width_t lWidth)
      {
        auto gr = new TGraph(nPts);
        for (int k = 0; k < nPts; ++k)
        {
          double x = x1 + (x2 - x1) * k / (nPts - 1);
          gr->SetPoint(k, x, fSaved->Eval(x));
        }
        gr->SetLineColor(kRed);
        gr->SetLineStyle(lStyle);
        gr->SetLineWidth(lWidth);
        gr->Draw("L SAME");
        return gr;
      };

      auto gLeft2p = makeSegment2p(2.42, 2.63, 150, 1, 2);
      makeSegment2p(2.75, 2.90, 120, 1, 2);
      auto extrap2p = makeSegment2p(2.63, 2.75, 80, 3, 3);

      auto l2p = legend(col2 == 1 ? 0.58 : 0.08, rightAxis ? 0.62 : 0.78, 0.74, 0.86);
      l2p->SetTextSize(0.045);
      l2p->SetMargin(0.18);
      l2p->AddEntry(h2p, col2 == 1 ? "True #phi#phi" : "#phi B + BB", "pe");
      if (rightAxis)
      {
        l2p->AddEntry(gLeft2p, "Continuum: Chebyshev-3", "l");
        l2p->AddEntry(extrap2p, "Interpolation", "l");
      }
      l2p->Draw();
    }

    if (col2 == 1)
    {
      label(0.25, 0.84, "#bf{ALICE}", 0.058);
      label(0.25, 0.76, ptLabel, 0.045);
      label(0.25, 0.68, "#DeltaM < 5 MeV/#it{c}^{2}", 0.045);
    }
  }
  save(c3_nores, out, dir, "Fig3_component_spectra_no_residuals");

  // =========================================================================
  // 3-panel vertical plot:
  //   Top:    SS and non-SS (scaled by 1/1.6) with Chebyshev-3 continua
  //   Middle: SS residual + Voigtian fit (sigma fixed to 12.7 MeV/c^2)
  //   Bottom: non-SS residual (unfitted)
  // =========================================================================
  if (std::any_of(valid.begin(), valid.end(), [](bool v)
                  { return v; }))
  {
    const double nonSSScale = 1.0 / 1.6;

    TCanvas c3v("composition_3panel", "", 800, 820);
    double pad1Size = 0.0, pad2Size = 0.0, pad3Size = 0.0;
    canvas_style_3panel(&c3v, pad1Size, pad2Size, pad3Size);

    auto hSS3v = static_cast<TH1D *>(ss.Clone("ss_3panel"));
    auto hNonSS3v = static_cast<TH1D *>(other.Clone("other_3panel"));
    hNonSS3v->Scale(nonSSScale);

    auto fSideSS = dynamic_cast<TF1 *>(out.Get("side_1"));
    auto fSideNonSS = dynamic_cast<TF1 *>(out.Get("side_2"));
    auto hResSS = dynamic_cast<TH1D *>(out.Get("residual_1"));
    auto hResNonSS = dynamic_cast<TH1D *>(out.Get("residual_2"));
    auto bResSS = dynamic_cast<TGraphErrors *>(out.Get("interpolationBand1"));
    auto bResNonSS = dynamic_cast<TGraphErrors *>(out.Get("interpolationBand2"));

    // ----------------
    // Panel 1 (Top)
    // ----------------
    c3v.cd(1);

    hSS3v->GetXaxis()->SetRangeUser(2.420, 2.890);
    hSS3v->GetXaxis()->SetLabelSize(0.0);
    hSS3v->GetXaxis()->SetTitleSize(0.0);
    hSS3v->GetXaxis()->SetTickLength(0.03);

    hSS3v->GetYaxis()->SetNdivisions(505);
    hSS3v->GetYaxis()->SetTitle(Form("Fitted pairs / (%d MeV/#it{c}^{2})", rebinFactor));
    hSS3v->GetYaxis()->CenterTitle(true);
    hSS3v->GetYaxis()->SetTitleOffset(1.45 * pad1Size);
    hSS3v->GetYaxis()->SetTitleSize(0.038 / pad1Size);
    hSS3v->GetYaxis()->SetLabelSize(0.034 / pad1Size);
    hSS3v->GetYaxis()->SetTickLength(0.02);

    const double yMaxTop = std::max(hSS3v->GetMaximum(), hNonSS3v->GetMaximum());
    const double yMinTop = std::min(hSS3v->GetMinimum(), hNonSS3v->GetMinimum());
    hSS3v->SetMinimum(std::max(0.0, 0.80 * yMinTop));
    hSS3v->SetMaximum(1.05 * yMaxTop);

    hSS3v->SetMarkerStyle(24);
    hSS3v->SetMarkerSize(0.85);
    hSS3v->SetMarkerColor(kBlue + 1);
    hSS3v->SetLineColor(kBlue + 1);
    hSS3v->Draw("E1");

    hNonSS3v->SetMarkerStyle(25);
    hNonSS3v->SetMarkerSize(0.85);
    hNonSS3v->SetMarkerColor(kBlack);
    hNonSS3v->SetLineColor(kBlack);
    hNonSS3v->Draw("E1 SAME");

    auto drawScaledSeg = [&](TF1 *f, double x1, double x2, double scale, int nPts, Color_t col, Style_t lStyle, Width_t lWidth)
    {
      auto gr = new TGraph(nPts);
      for (int k = 0; k < nPts; ++k)
      {
        const double x = x1 + (x2 - x1) * k / (nPts - 1);
        gr->SetPoint(k, x, scale * f->Eval(x));
      }
      gr->SetLineColor(col);
      gr->SetLineStyle(lStyle);
      gr->SetLineWidth(lWidth);
      gr->Draw("L SAME");
      return gr;
    };

    TGraph *gContSolid = nullptr;
    TGraph *gContDotted = nullptr;
    if (fSideSS)
    {
      gContSolid = drawScaledSeg(fSideSS, 2.42, 2.63, 1.0, 150, kRed, 1, 2);
      drawScaledSeg(fSideSS, 2.75, 2.90, 1.0, 120, kRed, 1, 2);
      gContDotted = drawScaledSeg(fSideSS, 2.63, 2.75, 1.0, 80, kRed, 3, 3);
    }
    if (fSideNonSS)
    {
      drawScaledSeg(fSideNonSS, 2.42, 2.63, nonSSScale, 150, kRed, 1, 2);
      drawScaledSeg(fSideNonSS, 2.75, 2.90, nonSSScale, 120, kRed, 1, 2);
      drawScaledSeg(fSideNonSS, 2.63, 2.75, nonSSScale, 80, kRed, 3, 3);
    }

    hSS3v->Draw("E1 SAME");
    hNonSS3v->Draw("E1 SAME");

    label(0.18, 0.80, "#bf{ALICE}", 0.04 / pad1Size);
    label(0.18, 0.69, ptLabel, 0.033 / pad1Size);
    label(0.18, 0.58, "#DeltaM < 5 MeV/#it{c}^{2}", 0.033 / pad1Size);

    auto lTop3v = legend(0.52, 0.56, 0.91, 0.88);
    lTop3v->SetTextSize(0.030 / pad1Size);
    lTop3v->SetMargin(0.18);
    lTop3v->AddEntry(hSS3v, "True #phi#phi (SS)", "pe");
    lTop3v->AddEntry(hNonSS3v, "#phi B + BB (non-SS) / 1.6", "pe");
    if (gContSolid)
      lTop3v->AddEntry(gContSolid, "Continuum: Chebyshev-3", "l");
    if (gContDotted)
      lTop3v->AddEntry(gContDotted, "Interpolation", "l");
    lTop3v->Draw();

    // ----------------
    // Panel 2 (Middle): SS residual + Voigtian fit
    // ----------------
    c3v.cd(2);
    if (hResSS)
    {
      auto hR1 = static_cast<TH1D *>(hResSS->Clone("resSS_3panel"));
      hR1->GetXaxis()->SetRangeUser(2.420, 2.890);
      hR1->GetXaxis()->SetLabelSize(0.0);
      hR1->GetXaxis()->SetTitleSize(0.0);
      hR1->GetXaxis()->SetTickLength(0.05);

      hR1->GetYaxis()->SetNdivisions(505);
      hR1->GetYaxis()->SetTitle("SS #minus cont.");
      hR1->GetYaxis()->CenterTitle(true);
      hR1->GetYaxis()->SetTitleOffset(1.65 * pad2Size);
      hR1->GetYaxis()->SetTitleSize(0.035 / pad2Size);
      hR1->GetYaxis()->SetLabelSize(0.032 / pad2Size);
      hR1->GetYaxis()->SetTickLength(0.02);
      hR1->SetMinimum(-270);
      hR1->SetMaximum(510);
      hR1->SetMarkerStyle(24);
      hR1->SetMarkerSize(0.80);
      hR1->SetMarkerColor(kBlue + 1);
      hR1->SetLineColor(kBlue + 1);
      hR1->Draw("E1");

      if (bResSS)
      {
        auto b1 = static_cast<TGraphErrors *>(bResSS->Clone("bandSS_3panel"));
        b1->SetFillColor(kAzure - 9);
        b1->Draw("2 SAME");
      }

      auto zLine1 = new TLine(2.420, 0.0, 2.890, 0.0);
      zLine1->SetLineColor(kGray + 2);
      zLine1->SetLineStyle(2);
      zLine1->Draw("SAME");

      hR1->Draw("E1 SAME");

      auto fVoigt3v = new TF1("fVoigt_3panel", [](double *x, double *p)
                              { return p[0] * TMath::Voigt(x[0] - p[1], p[2], p[3]); }, 2.420, 2.900, 4);
      fVoigt3v->SetParNames("Norm", "Mean", "Sigma", "Gamma");
      fVoigt3v->SetParameter(0, std::max(1.0, hR1->GetMaximum() * 0.05));
      fVoigt3v->SetParameter(1, 2.690);
      fVoigt3v->SetParLimits(1, 2.630, 2.750);
      fVoigt3v->FixParameter(2, 0.0127); // Fixed resolution: 12.7 MeV/c^2
      fVoigt3v->SetParameter(3, 0.030);
      fVoigt3v->SetParLimits(3, 0.008, 0.080);
      fVoigt3v->SetLineColor(kGreen + 2);
      fVoigt3v->SetLineWidth(2);
      fVoigt3v->SetNpx(1000);

      hR1->Fit(fVoigt3v, "RIEBMSQ");
      fVoigt3v->Draw("SAME");

      const int ndf = fVoigt3v->GetNDF();
      const double chi2ndf = (ndf > 0) ? (fVoigt3v->GetChisquare() / ndf) : 0.0;
      const double mFit = fVoigt3v->GetParameter(1);
      const double mErr = fVoigt3v->GetParError(1);

      auto lMid3v = legend(0.18, 0.80, 0.44, 0.96);
      lMid3v->SetTextSize(0.027 / pad2Size);
      lMid3v->SetMargin(0.14);
      lMid3v->AddEntry(fVoigt3v, "Voigt", "l");
      // lMid3v->AddEntry((TObject *)nullptr, Form("#chi^{2}/NDF = %.2f / %d", fVoigt3v->GetChisquare(), ndf), "");
      // lMid3v->AddEntry((TObject *)nullptr, Form("#it{M} = %.4f #pm %.4f GeV/#it{c}^{2}", mFit, mErr), "");
      lMid3v->Draw();

      TLatex ltChiMass;
      ltChiMass.SetTextFont(42);
      ltChiMass.SetTextSize(0.027 / pad2Size);
      ltChiMass.SetTextAlign(11);
      ltChiMass.DrawLatexNDC(0.35, 0.86, Form("#chi^{2}/NDF = %.2f / %d", fVoigt3v->GetChisquare(), ndf));
      ltChiMass.DrawLatexNDC(0.35, 0.70, Form("#it{M} = %.4f #pm %.4f GeV/#it{c}^{2}", mFit, mErr));
    }

    // ----------------
    // Panel 3 (Bottom): non-SS residual (no fit)
    // ----------------
    c3v.cd(3);
    if (hResNonSS)
    {
      auto hR2 = static_cast<TH1D *>(hResNonSS->Clone("resNonSS_3panel"));
      hR2->GetXaxis()->SetRangeUser(2.420, 2.890);
      hR2->GetXaxis()->SetNdivisions(505);
      hR2->GetXaxis()->SetTitle("#it{M}_{4K} (GeV/#it{c}^{2})");
      hR2->GetXaxis()->CenterTitle(true);
      hR2->GetXaxis()->SetTitleSize(0.038 / pad3Size);
      hR2->GetXaxis()->SetLabelSize(0.035 / pad3Size);
      hR2->GetXaxis()->SetTitleOffset(1.05);
      hR2->GetXaxis()->SetTickLength(0.04);

      hR2->GetYaxis()->SetNdivisions(505);
      hR2->GetYaxis()->SetTitle("non-SS #minus cont.");
      hR2->GetYaxis()->CenterTitle(true);
      hR2->GetYaxis()->SetTitleOffset(1.65 * pad3Size);
      hR2->GetYaxis()->SetTitleSize(0.035 / pad3Size);
      hR2->GetYaxis()->SetLabelSize(0.032 / pad3Size);
      hR2->GetYaxis()->SetTickLength(0.02);
      hR2->SetMinimum(-350);
      hR2->SetMaximum(350);
      hR2->SetMarkerStyle(25);
      hR2->SetMarkerSize(0.80);
      hR2->SetMarkerColor(kBlack);
      hR2->SetLineColor(kBlack);
      hR2->Draw("E1");

      if (bResNonSS)
      {
        auto b2 = static_cast<TGraphErrors *>(bResNonSS->Clone("bandNonSS_3panel"));
        b2->SetFillColor(kAzure - 9);
        b2->Draw("2 SAME");
      }

      auto zLine2 = new TLine(2.420, 0.0, 2.890, 0.0);
      zLine2->SetLineColor(kGray + 2);
      zLine2->SetLineStyle(2);
      zLine2->Draw("SAME");

      hR2->Draw("E1 SAME");
    }

    save(c3v, out, dir, "Fig3_component_spectra_3panel");
  }

  TGaxis::SetMaxDigits(3);

  TCanvas c2("peak", "", 1150, 520);
  c2.Divide(2, 1, 0.001, 0.001);

  const double labelSz2 = 0.052;
  const double titleSz2 = 0.058;

  std::vector<TGraph *> graphs;
  std::vector<double> local;
  std::ofstream matched(dir + "/matched_local_scan.csv");
  matched << "model,mass,width,p_local,Z\n";

  TGraphAsymmErrors widthBand;
  double fixedWidth = 0, wlo = 0, whi = 0;
  for (const auto &v : choices)
  {
    auto e = massEdges(v.lo, v.hi, v.width);
    int n = e.size() - 1;
    auto h = new TH1D(Form("mass_%zu", local.size()), "", n, e.data());
    for (int i = 1; i <= 480; ++i)
    {
      auto x = native.GetBinCenter(i);
      if (x < h->GetXaxis()->GetXmin() || x >= h->GetXaxis()->GetXmax())
        continue;
      h->AddBinContent(h->FindBin(x), native.GetBinContent(i));
    }
    h->Sumw2(false);
    h->SetEntries(h->Integral());
    auto fit = DrawDirectPairMassFit(h, .005, .001 * v.lo, .001 * v.hi, 2.63, 2.75, .010, .050, v.model);
    if (!fit.ok)
      failures << "direct," << v.label << std::endl;
    out.cd();
    h->Write();
    if (fit.ok && fit.frame)
      fit.frame->Write(Form("directFrame_%zu", local.size()));
    if (local.empty() && (!fit.ok || !fit.frame))
    {
      c2.cd(1);
      gPad->SetMargin(0.16, 0.04, 0.15, 0.08);
      h->Draw("E1");
      label(.25, .84, "Fit unavailable");
    }
    if (local.empty() && fit.ok && fit.frame)
    {
      c2.cd(1);
      gPad->SetMargin(0.14, 0.04, 0.15, 0.08);

      // fit.frame->SetMinimum(0.82 * h->GetBinContent(h->GetNbinsX()) * 0.008 / h->GetBinWidth(h->GetNbinsX()));
      fit.frame->SetMinimum(2200.0); // 2.2e3
      fit.frame->SetMaximum(4900.0); // Capped at 4.9e3

      fit.frame->GetXaxis()->SetTitle("#it{M}_{4K} (GeV/#it{c}^{2})");
      fit.frame->GetXaxis()->SetLabelSize(labelSz2);
      fit.frame->GetXaxis()->SetTitleSize(titleSz2);
      fit.frame->GetXaxis()->SetTitleOffset(1.10);
      fit.frame->GetXaxis()->CenterTitle(true);
      fit.frame->GetXaxis()->SetNdivisions(505);

      fit.frame->GetYaxis()->SetTitle(Form("Candidates / (%d MeV/#it{c}^{2})", (rebinFactor)));
      fit.frame->GetYaxis()->SetLabelSize(labelSz2);
      fit.frame->GetYaxis()->SetTitleSize(titleSz2);
      fit.frame->GetYaxis()->SetTitleOffset(1.10);
      fit.frame->GetYaxis()->CenterTitle(true);
      fit.frame->GetYaxis()->SetNdivisions(508);

      fit.frame->Draw();

      // ALICE label moved slightly lower
      label(0.19, 0.79, "#bf{ALICE}", 0.058);
      label(0.19, 0.71, ptLabel, 0.045);

      auto l = legend(0.45, 0.62, 0.93, 0.86);
      l->SetTextSize(0.042);
      l->AddEntry(fit.frame->findObject("directDataFront"), "Data", "pe");
      l->AddEntry(fit.frame->findObject("directTotal"), "BW + bkg.", "l");
      l->AddEntry(fit.frame->findObject("directBkg"), "Continuum: Chebyshev-3", "l");
      l->Draw();
    }
    auto g = new TGraph;
    graphs.push_back(g);
    local.push_back(0);
    bool nominal = graphs.size() == 1 && fit.ok;
    if (nominal)
    {
      fixedWidth = fit.gamma;
      wlo = std::max(.010, fit.gamma - fit.gammaErr);
      whi = std::min(.050, fit.gamma + fit.gammaErr);
    }
    try
    {
      require(fixedWidth > 0, "nominal fitted width unavailable");
      localScan(*h, v.model, g, &matched, v.label, fixedWidth, nominal ? &widthBand : nullptr, wlo, whi);
    }
    catch (const std::runtime_error &)
    {
      g->Set(0);
      failures << "local_scan," << v.label << std::endl;
    }
    double plottedBest = 0;
    for (int j = 0; j < g->GetN(); ++j)
      plottedBest = std::max(plottedBest, ROOT::Math::normal_quantile_c(g->GetPointY(j), 1.));
    local.back() = plottedBest;
    out.cd();
    g->Write(Form("matchedLocal_%zu", local.size() - 1));
  }

  c2.cd(2);
  gPad->SetMargin(0.16, 0.10, 0.15, 0.08);
  gPad->SetLogy();
  double zhi = *std::max_element(local.begin(), local.end()) + .7;
  auto frame = gPad->DrawFrame(2.42, std::max(1.e-300, ROOT::Math::normal_cdf_c(std::max(zhi, 5.4))), 2.90, 1.);
  frame->SetTitle(";Test mass (GeV/#it{c}^{2});Local #it{p}_{0}");

  frame->GetXaxis()->SetLabelSize(labelSz2);
  frame->GetXaxis()->SetTitleSize(titleSz2);
  frame->GetXaxis()->SetTitleOffset(1.10);
  frame->GetXaxis()->CenterTitle(true);
  frame->GetXaxis()->SetNdivisions(508);

  frame->GetYaxis()->SetLabelSize(labelSz2);
  frame->GetYaxis()->SetTitleSize(titleSz2);
  frame->GetYaxis()->SetTitleOffset(1.35);
  frame->GetYaxis()->CenterTitle(true);

  for (int sigma = 1; sigma <= 5; ++sigma)
  {
    const double p0 = ROOT::Math::normal_cdf_c(double(sigma));
    auto guide = new TLine(2.42, p0, 2.90, p0);
    guide->SetLineColor(kGray + 1);
    guide->SetLineStyle(3);
    guide->Draw();
    TLatex tick;
    tick.SetTextFont(42);
    tick.SetTextSize(0.042);
    tick.SetTextAlign(12);
    tick.SetTextColor(kGray + 2);
    tick.DrawLatex(2.905, p0, Form("%d#sigma", sigma));
  }
  if (graphs.front()->GetN())
  {
    if (widthBand.GetN())
    {
      widthBand.SetFillColor(kAzure - 9);
      widthBand.Draw("3 SAME");
      out.cd();
      widthBand.Write("localWidthEnvelope");
      auto key = legend(0.18, 0.18, 0.78, 0.27);
      key->SetTextSize(labelSz2); // Same size as X and Y axis labels
      key->AddEntry(&widthBand, Form("Width scan: %.0f#minus%.0f MeV/#it{c}^{2}", 1000 * wlo, 1000 * whi), "f");
      key->Draw();
    }
    graphs.front()->SetLineColor(kBlue + 2);
    graphs.front()->SetLineWidth(2);
    graphs.front()->Draw("L SAME");
  }
  if (fixedWidth > 0)
    label(0.17, 0.935, Form("Nominal Chebyshev-3, #Gamma = %.1f MeV/#it{c}^{2}", 1000 * fixedWidth), labelSz2);

  save(c2, out, dir, "Fig2_spectrum_local");
  // Figure 4: Significance x Purity vs DeltaR cut and vs M_4K
  // TCanvas c4("sig_purity", "", 1150, 520);
  // c4.Divide(2, 1, 0.001, 0.001);

  TCanvas c4("sig_purity", "", 720, 720);

  // Panel 1: Significance x Purity as a function of circular selection radius DeltaR
  c4.cd(1);
  gPad->SetMargin(0.16, 0.04, 0.15, 0.08);
  auto gSigPurDR = new TGraph();
  if (common.ok)
  {
    const double m0 = 1.019461;
    const int nGrid = 200;
    const double mMin = 1.0, mMax = 1.039;
    const double dm = (mMax - mMin) / nGrid;
    const double dA = dm * dm;

    const int nRadii = 38;
    for (int ir = 1; ir <= nRadii; ++ir)
    {
      const double rCut = 0.0005 * ir; // 0.5 MeV to 19.0 MeV
      double intSS = 0.0, intBkg = 0.0;
      for (int ix = 0; ix < nGrid; ++ix)
      {
        const double m1 = mMin + (ix + 0.5) * dm;
        const double s1 = PhiSigPdf(m1, mMin, mMax, common);
        const double b1 = ChebPdf(m1, mMin, mMax, common.c1m1, common.c2m1, common.c3m1, common.chebOrder);
        for (int iy = 0; iy < nGrid; ++iy)
        {
          const double m2 = mMin + (iy + 0.5) * dm;
          if (std::hypot(m1 - m0, m2 - m0) >= rCut)
            continue;
          const double s2 = PhiSigPdf(m2, mMin, mMax, common);
          const double b2 = ChebPdf(m2, mMin, mMax, common.c1m2, common.c2m2, common.c3m2, common.chebOrder);

          intSS += common.nSS * s1 * s2 * dA;
          intBkg += (common.nSB * s1 * b2 + common.nBS * b1 * s2 + common.nBB * b1 * b2) * dA;
        }
      }
      if (intSS + intBkg > 0.0)
      {
        const double spDR = (intSS * intSS) / std::pow(intSS + intBkg, 1.5);
        gSigPurDR->SetPoint(gSigPurDR->GetN(), rCut * 1000.0, spDR); // radius in MeV/c^2
      }
    }
  }

  if (gSigPurDR->GetN() > 0)
  {
    double yMaxDR = 0.0;
    double xMaxDR = 0.0;
    for (int k = 0; k < gSigPurDR->GetN(); ++k)
    {
      if (gSigPurDR->GetPointY(k) > yMaxDR)
      {
        yMaxDR = gSigPurDR->GetPointY(k);
        xMaxDR = gSigPurDR->GetPointX(k);
      }
    }

    auto fDR = gPad->DrawFrame(0.0, 0.0, 19.5, 1.25 * yMaxDR);
    fDR->SetTitle(";#Delta#it{R} cut radius (MeV/#it{c}^{2});Significance #times Purity");
    fDR->GetXaxis()->SetLabelSize(labelSz2);
    fDR->GetXaxis()->SetTitleSize(titleSz2);
    fDR->GetXaxis()->SetTitleOffset(1.10);
    fDR->GetXaxis()->CenterTitle(true);
    fDR->GetXaxis()->SetNdivisions(505);

    fDR->GetYaxis()->SetLabelSize(labelSz2);
    fDR->GetYaxis()->SetTitleSize(titleSz2);
    fDR->GetYaxis()->SetTitleOffset(1.25);
    fDR->GetYaxis()->CenterTitle(true);
    fDR->GetYaxis()->SetNdivisions(505);

    gSigPurDR->SetLineColor(kBlue + 2);
    gSigPurDR->SetLineWidth(2);
    gSigPurDR->Draw("PL SAME");

    auto cutLine = new TLine(xMaxDR, 0.0, xMaxDR, 1.12 * yMaxDR);
    // auto cutLine = new TLine(5.0, 0.0, 5.0, 1.12 * yMaxDR);
    cutLine->SetLineColor(kRed + 1);
    cutLine->SetLineStyle(2);
    cutLine->SetLineWidth(2);
    cutLine->Draw("SAME");

    // label(0.20, 0.83, "#bf{ALICE}", 0.058);
    // label(0.20, 0.75, ptLabel, 0.045);
    label(0.20, 0.87, ptLabel, 0.04);

    auto legDR = legend(0.42, 0.22, 0.92, 0.36);
    legDR->SetTextSize(0.04);
    legDR->AddEntry(gSigPurDR, "#frac{S}{#sqrt{S+B}} #times #frac{S}{S+B}", "l");
    legDR->AddEntry(cutLine, Form("Max around #Delta#it{R} = %.1f MeV/#it{c}^{2}", xMaxDR), "l");
    legDR->Draw();

    out.cd();
    gSigPurDR->Write("sigPurVsDeltaR");
  }

  label(0.20, 0.79, "S = #phi_{1}#phi_{2}, B = #phi_{1}B_{2} + B_{1}#phi_{2} + B_{1}B_{2}", 0.04);

  // // Panel 2: Significance x Purity vs M_4K for selected pairs (DeltaR < 0.005 GeV/c^2)
  // c4.cd(2);
  // gPad->SetMargin(0.16, 0.04, 0.15, 0.08);
  // hSigPur.GetXaxis()->SetRangeUser(2.420, 2.900);
  // hSigPur.GetXaxis()->SetTitle("#it{M}_{4K} (GeV/#it{c}^{2})");
  // hSigPur.GetXaxis()->SetLabelSize(labelSz2);
  // hSigPur.GetXaxis()->SetTitleSize(titleSz2);
  // hSigPur.GetXaxis()->SetTitleOffset(1.10);
  // hSigPur.GetXaxis()->CenterTitle(true);
  // hSigPur.GetXaxis()->SetNdivisions(505);

  // hSigPur.GetYaxis()->SetTitle(Form("Significance #times Purity / (%d MeV/#it{c}^{2})", rebinFactor));
  // hSigPur.GetYaxis()->SetLabelSize(labelSz2);
  // hSigPur.GetYaxis()->SetTitleSize(titleSz2);
  // hSigPur.GetYaxis()->SetTitleOffset(1.25);
  // hSigPur.GetYaxis()->CenterTitle(true);
  // hSigPur.GetYaxis()->SetNdivisions(505);

  // hSigPur.SetMarkerStyle(20);
  // hSigPur.SetMarkerSize(0.85);
  // hSigPur.SetMarkerColor(kBlack);
  // hSigPur.SetLineColor(kBlack);
  // hSigPur.SetMinimum(0.0);
  // hSigPur.SetMaximum(1.30 * hSigPur.GetMaximum());
  // hSigPur.Draw("E1");

  // label(0.20, 0.83, "#Delta#it{R} < 0.005 GeV/#it{c}^{2}", 0.046);
  // label(0.20, 0.75, "S = #phi_{1}#phi_{2}, B = #phi_{1}B_{2} + B_{1}#phi_{2} + B_{1}B_{2}", 0.040);

  save(c4, out, dir, "Fig4_sig_x_purity");
  if (runClosure)
  {
    RunClosureAnd2DValidation(all, planes, common, edges, out, dir, nToys, seed);
  }
  out.Close();

  const auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  std::cout << "Elapsed time: " << elapsed << " seconds\n";
}
