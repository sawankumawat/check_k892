// ROOT 6 macro: daughter/composition figures plus bin-integrated Voigt width study.
// Usage: root -l -b -q 'DoublePhiSpectra.C+("AnalysisResults26_opti5_2003.root","paper_voigt",50.)'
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
#include <iomanip>
#include <string>
#include "TParameter.h"
#include "Math/Factory.h"
#include "Math/Functor.h"
#include "Math/Minimizer.h"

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

#include "RooStats/ModelConfig.h"
#include "RooStats/AsymptoticCalculator.h"
#include "RooStats/HypoTestResult.h"

#include "GlobalSignificance.h"

using namespace RooFit;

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

  void FillChebCoeffList(RooArgList &list,
                         std::vector<std::unique_ptr<RooRealVar>> &store,
                         const char *prefix,
                         int order)
  {
    const int ord = std::max(1, std::min(order, 3));
    for (int i = 1; i <= ord; ++i)
    {
      store.emplace_back(new RooRealVar(Form("%s_c%d", prefix, i),
                                        Form("%s_c%d", prefix, i), 0.0, -1.0, 1.0));
      list.add(*store.back());
    }
  }

  double ChebPdf(double x, double xmin, double xmax, double c1, double c2, double c3, int order);
  double BWPdf(double x, double xmin, double xmax, double mean, double gamma);

  Fit2DResult FitFull2DMass(TH2D *h2,
                            double phiMassMin,
                            double phiMassMax,
                            int chebOrder,
                            const char *outPrefix)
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

    RooRealVar mean("mean", "m_{#phi}", 1.01945, 1.0170, 1.0215);
    RooRealVar gamma("gamma", "#Gamma_{#phi}", gPhiBWGammaInit,
                     gPhiBWGammaMin, gPhiBWGammaMax);

    RooBreitWigner sig1("sig1", "BW(M1)", m1, mean, gamma);
    RooBreitWigner sig2("sig2", "BW(M2)", m2, mean, gamma);

    RooArgList coeffs1;
    RooArgList coeffs2;
    std::vector<std::unique_ptr<RooRealVar>> coeffStore1;
    std::vector<std::unique_ptr<RooRealVar>> coeffStore2;
    FillChebCoeffList(coeffs1, coeffStore1, "m1", res.chebOrder);
    FillChebCoeffList(coeffs2, coeffStore2, "m2", res.chebOrder);

    RooChebychev bkg1("bkg1", "B(M1)", m1, coeffs1);
    RooChebychev bkg2("bkg2", "B(M2)", m2, coeffs2);

    RooProdPdf pdfSS("pdfSS", "S(M1)S(M2)", RooArgSet(sig1, sig2));
    RooProdPdf pdfSB("pdfSB", "S(M1)B(M2)", RooArgSet(sig1, bkg2));
    RooProdPdf pdfBS("pdfBS", "B(M1)S(M2)", RooArgSet(bkg1, sig2));
    RooProdPdf pdfBB("pdfBB", "B(M1)B(M2)", RooArgSet(bkg1, bkg2));

    const double nTot = h2->Integral(1, h2->GetNbinsX(), 1, h2->GetNbinsY());

    RooRealVar nSS("nSS", "N_{SS}", 0.20 * nTot, 0.0, 2.0 * nTot);
    RooRealVar nSB("nSB", "N_{SB}", 0.25 * nTot, 0.0, 2.0 * nTot);
    RooRealVar nBS("nBS", "N_{BS}", 0.25 * nTot, 0.0, 2.0 * nTot);
    RooRealVar nBB("nBB", "N_{BB}", 0.30 * nTot, 0.0, 2.0 * nTot);

    RooAddPdf model2D("model2D", "SS+SB+BS+BB",
                      RooArgList(pdfSS, pdfSB, pdfBS, pdfBB),
                      RooArgList(nSS, nSB, nBS, nBB));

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
  double ChebRaw(double x, double xmin, double xmax,
                 double c1, double c2, double c3, int order)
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

  double ChebPdf(double x, double xmin, double xmax,
                 double c1, double c2, double c3, int order)
  {
    return ChebRaw(x, xmin, xmax, c1, c2, c3, order) /
           ChebNormIntegral(xmin, xmax, c2, order);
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
    return (std::atan((xmax - mean) / half) -
            std::atan((xmin - mean) / half)) /
           half;
  }

  double BWPdf(double x, double xmin, double xmax, double mean, double gamma)
  {
    const double integ = BWNormIntegral(xmin, xmax, mean, gamma);
    if (integ <= 0.0 || !std::isfinite(integ))
      return 0.0;
    return BWRaw(x, mean, gamma) / integ;
  }

  double PosteriorSSProbability(double m1,
                                double m2,
                                const Fit2DResult &fit)
  {
    if (!fit.ok)
      return -1.0;
    const double s1 = BWPdf(m1, fit.phiMassMin, fit.phiMassMax,
                            fit.mean, fit.gamma);
    const double s2 = BWPdf(m2, fit.phiMassMin, fit.phiMassMax,
                            fit.mean, fit.gamma);
    const double b1 = ChebPdf(m1, fit.phiMassMin, fit.phiMassMax,
                              fit.c1m1, fit.c2m1, fit.c3m1,
                              fit.chebOrder);
    const double b2 = ChebPdf(m2, fit.phiMassMin, fit.phiMassMax,
                              fit.c1m2, fit.c2m2, fit.c3m2,
                              fit.chebOrder);

    const double aSS = std::max(0.0, fit.nSS) * s1 * s2;
    const double total = aSS + std::max(0.0, fit.nSB) * s1 * b2 + std::max(0.0, fit.nBS) * b1 * s2 + std::max(0.0, fit.nBB) * b1 * b2;
    if (!(total > 0.0) || !std::isfinite(total))
      return -1.0;
    return std::max(0.0, std::min(1.0, aSS / total));
  }
  Fit2DResult Fit2DMassOneMPairBin(TH2D *h2,
                                   const Fit2DResult &globalFit,
                                   double phiMassMin,
                                   double phiMassMax,
                                   int chebOrder,
                                   int yieldMode,
                                   const char *savePrefix = "")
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

    RooRealVar mean("mean_bin", "m_{#phi}", globalFit.mean, 1.0170, 1.0215);
    RooRealVar gamma("gamma_bin", "#Gamma_{#phi}", globalFit.gamma,
                     gPhiBWGammaMin, gPhiBWGammaMax);
    if (fixShape)
    {
      mean.setConstant(true);
      gamma.setConstant(true);
    }

    RooBreitWigner sig1("sig1_bin", "BW(M1)", m1, mean, gamma);
    RooBreitWigner sig2("sig2_bin", "BW(M2)", m2, mean, gamma);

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

    RooProdPdf pdfSS("pdfSS_bin", "S(M1)S(M2)", RooArgSet(sig1, sig2));
    RooProdPdf pdfSB("pdfSB_bin", "S(M1)B(M2)", RooArgSet(sig1, bkg2));
    RooProdPdf pdfBS("pdfBS_bin", "B(M1)S(M2)", RooArgSet(bkg1, sig2));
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

    RooAddPdf model2D("model2D_bin", "SS+SB+BS+BB",
                      RooArgList(pdfSS, pdfSB, pdfBS, pdfBB),
                      RooArgList(nSS, nSB, nBS, nBB));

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
  AsymptoticPoint ComputeAsymptoticLocalP0(TH1D *hMass,
                                           double massHypothesis,
                                           double gammaFixed,
                                           double fitMin,
                                           double fitMax,
                                           int pointIndex,
                                           int directBkgModel)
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
    RooBreitWigner signal(Form("signal_%s", tag.Data()), "Breit-Wigner signal",
                          mass, mean, gamma);

    Continuum continuum(mass, directBkgModel, fitMin, fitMax);
    auto &background = continuum.pdf;
    RooRealVar nSig(Form("nSig_%s", tag.Data()), "N_{sig}",
                    0.02 * nTot, 0.0, 3.0 * nTot);
    RooRealVar nBkg(Form("nBkg_%s", tag.Data()), "N_{bkg}",
                    0.98 * nTot, 0.0, 3.0 * nTot);
    RooAddPdf model(Form("model_%s", tag.Data()),
                    Form("BW + %s", DirectBackgroundLabel(directBkgModel)),
                    RooArgList(signal, *background), RooArgList(nSig, nBkg));

    auto &msg = RooMsgService::instance();
    const auto oldLevel = msg.globalKillBelow();
    msg.setGlobalKillBelow(RooFit::ERROR);
    std::unique_ptr<RooFitResult> seedFit(
        model.fitTo(data, Save(true), Extended(true), Range("fitRange"),
                    Strategy(1), PrintLevel(-1), Warnings(false), Verbose(false)));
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

  DirectPairFitResult DrawDirectPairMassFit(TH1D *hMass,
                                            double dmCut,
                                            double fitMin,
                                            double fitMax,
                                            double meanMin,
                                            double meanMax,
                                            double gammaMin,
                                            double gammaMax,
                                            int directBkgModel)
  {
    DirectPairFitResult out;
    if (!hMass || hMass->Integral() <= 0.0)
      return out;

    RooRealVar mass("mass_direct", "M_{#phi#phi}", fitMin, fitMax, "GeV/c^{2}");
    mass.setRange("directRange", fitMin, fitMax);
    RooDataHist data("data_direct", "data_direct", RooArgList(mass), Import(*hMass, false));

    const double nTot = hMass->Integral(hMass->FindBin(fitMin + 1e-9),
                                        hMass->FindBin(fitMax - 1e-9));
    RooRealVar mean("mean_direct", "M_{X}", 0.5 * (meanMin + meanMax), meanMin, meanMax);
    RooRealVar gamma("gamma_direct", "#Gamma_{X}",
                     0.5 * (gammaMin + gammaMax), gammaMin, gammaMax);
    RooBreitWigner signal("signal_direct", "Breit-Wigner signal", mass, mean, gamma);

    Continuum continuum(mass, directBkgModel, fitMin, fitMax);
    auto &background = continuum.pdf;
    RooRealVar nSig("nSig_direct", "N_{sig}", 0.03 * nTot, 0.0, 2.0 * nTot);
    RooRealVar nBkg("nBkg_direct", "N_{bkg}", 0.97 * nTot, 0.0, 2.0 * nTot);
    RooAddPdf model("model_direct",
                    Form("BW + %s", DirectBackgroundLabel(directBkgModel)),
                    RooArgList(signal, *background), RooArgList(nSig, nBkg));

    // Integrate the line shape across bins, especially for the 12 MeV check.
    std::unique_ptr<RooFitResult> fit(model.fitTo(data, Save(true), Extended(true),
                                                  IntegrateBins(1e-4), Offset(true), Strategy(2), PrintLevel(-1)));

    out.status = fit ? fit->status() : -999;
    out.ok = fit && fit->status() == 0;
    out.nSig = nSig.getVal();
    out.nSigErr = nSig.getError();
    out.nBkg = nBkg.getVal();
    out.nBkgErr = nBkg.getError();
    out.mean = mean.getVal();
    out.meanErr = mean.getError();
    out.gamma = gamma.getVal();
    out.gammaErr = gamma.getError();

    if (out.ok)
    {
      const AsymptoticPoint local = ComputeAsymptoticLocalP0(
          hMass, out.mean, out.gamma, fitMin, fitMax, -1, directBkgModel);
      if (local.ok)
      {
        out.localP0 = local.p0;
        out.localZ = local.z;
      }
    }

    out.frame = mass.frame(Bins(hMass->GetNbinsX()));
    out.frame->createInternalPlotVarClone();
    data.plotOn(out.frame, Binning(mass.getBinning()), Name("directData"), MarkerStyle(20), MarkerSize(0.62));
    model.plotOn(out.frame, Name("directTotal"), LineColor(kRed + 1), LineWidth(3));
    model.plotOn(out.frame, Components(*background), Name("directBkg"),
                 LineColor(kBlue + 1), LineStyle(kDashed), LineWidth(3));
    model.plotOn(out.frame, Components(signal), Name("directSig"),
                 LineColor(kMagenta + 1), LineStyle(kDotted), LineWidth(3));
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
  const Choice choices[] = {{"Chebyshev-3", 2420, 2900, 8, 1}, {"Exp(pol3)", 2420, 2900, 8, 0}, {"Exp(pol4)", 2420, 2900, 8, 4}, {"Pol3", 2420, 2900, 8, 3}, {"6 MeV bins", 2420, 2900, 6, 1}, {"12 MeV bins", 2420, 2900, 12, 1}};
  constexpr double scanWidth = .030; // prespecified local test width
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

  void localScan(TH1D &h, int model, TGraph *localGraph, std::ostream *localCsv, const char *labelName)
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
        double val = prof.statistic(counts, {{.001 * m, .030}}, true);
        double prob = ROOT::Math::normal_cdf_c(val);
        localGraph->SetPoint(localGraph->GetN(), .001 * m, prob);
        if (localCsv)
          *localCsv << labelName << ',' << .001 * m << ",0.030," << prob << ',' << val << '\n';
      }
    }
  }

  // Posterior sum in the stored radial selection, using the local 2D fit.
  // Conditional statistical covariance uses the linear response of the fitted
  // yields to counts in the full plane, including overlap with selected entries.
  struct Selected
  {
    double ss = 0, other = 0, varSS = 0, varOther = 0;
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
        double s1 = BWPdf(x, 1., 1.039, r.mean, r.gamma), s2 = BWPdf(y, 1., 1.039, r.mean, r.gamma);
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
    for (auto &cell : cells)
    {
      double change = 0;
      for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
          change += gradient[a] * r.yieldCov[a][b] * cell.score[b];
      double rest = (cell.count - cell.selected) * change * change;
      result.varSS += rest + cell.selected * std::pow(cell.weight + change, 2);
      result.varOther += rest + cell.selected * std::pow(1 - cell.weight - change, 2);
    }
    return result;
  }

  void componentProjection(TH2D &plane, const Fit2DResult &r, bool first, bool sideways, TLegend *key)
  {
    auto h = first ? plane.ProjectionX("mass1") : plane.ProjectionY("mass2");
    std::vector<TGraph *> lines;
    for (int j = 0; j < 5; ++j)
      lines.push_back(new TGraph);
    auto pts = new TGraphErrors;
    double ymax = 1.24 * h->GetMaximum();
    auto frame = sideways ? gPad->DrawFrame(-ymax, 1., 0., 1.039) : gPad->DrawFrame(1., 0, 1.039, ymax);
    frame->GetXaxis()->SetTitle(sideways ? "" : "#it{m}_{1} (GeV/#it{c}^{2})");
    frame->GetYaxis()->SetTitle(sideways ? "#it{m}_{2} (GeV/#it{c}^{2})" : "Candidates / (1 MeV/#it{c}^{2})");
    if (sideways)
    {
      frame->GetXaxis()->SetLabelSize(0);
      frame->GetXaxis()->SetTitle("Candidates / (1 MeV/#it{c}^{2})  [#times 10^{3}]");
      frame->GetXaxis()->SetTitleOffset(1.35);
      TLatex tick;
      tick.SetTextAlign(23);
      tick.SetTextFont(42);
      tick.SetTextSize(.039);
      for (int count = 0; count <= ymax; count += 10000)
      {
        tick.DrawLatex(-count, .9994, Form("%d", count / 1000));
      }
    }
    int colors[] = {kBlue + 2, kRed + 1, kOrange + 7, kViolet + 1, kGreen + 2};
    for (int i = 1; i <= h->GetNbinsX(); ++i)
    {
      double x = h->GetBinCenter(i), dx = h->GetBinWidth(i), v = h->GetBinContent(i), e = h->GetBinError(i);
      double s = dx * BWPdf(x, 1., 1.039, r.mean, r.gamma);
      double b = dx * ChebPdf(x, 1., 1.039, first ? r.c1m1 : r.c1m2, first ? r.c2m1 : r.c2m2, first ? r.c3m1 : r.c3m2, 3);
      double y[] = {0, r.nSS * s, r.nSB * (first ? s : b), r.nBS * (first ? b : s), r.nBB * b};
      y[0] = y[1] + y[2] + y[3] + y[4];
      for (int j = 0; j < 5; ++j)
        lines[j]->SetPoint(i - 1, sideways ? -y[j] : x, sideways ? x : y[j]);
      pts->SetPoint(i - 1, sideways ? -v : x, sideways ? x : v);
      pts->SetPointError(i - 1, sideways ? e : 0, sideways ? 0 : e);
    }
    for (int j = 0; j < 5; ++j)
    {
      lines[j]->SetLineColor(colors[j]);
      lines[j]->SetLineWidth(2);
      lines[j]->SetLineStyle(j < 2 ? 1 : j);
      lines[j]->Draw("L SAME");
    }
    pts->SetMarkerStyle(20);
    pts->SetMarkerSize(.45);
    pts->Draw("P SAME");
    if (key)
    {
      key->AddEntry(pts, "Data", "pe");
      const char *names[] = {"Total fit", "#phi_{1} #phi_{2}", "#phi_{1} B_{2}", "B_{1} #phi_{2}", "B_{1} B_{2}"};
      for (int j = 0; j < 5; ++j)
        key->AddEntry(lines[j], names[j], "l");
    }
  }

  // Dedicated bin-integrated Voigt likelihood for the direct count spectrum.
  // Separate namespace to avoid altering the original daughter fits.
  namespace WidthStudy
  {
    constexpr double LO = 2.42, HI = 2.90, SIGMA = .0127, GMAX = 100.;
    constexpr double NANV = std::numeric_limits<double>::quiet_NaN(), bad = 1.e25;
    constexpr double Q90 = 1.642374415149816; // [Phi^{-1}(0.90)]^2, one-sided asymptotic
    struct Model
    {
      const char *name;
      const char *label;
      int degree;
      bool exponential;
    };
    using P = std::array<double, 7>;
    using Min = ROOT::Math::Minimizer;
    struct Bin
    {
      double n = 0, w = 0;
      std::array<double, 4> x{}, t{};
    };
    struct Objective
    {
      Model model;
      std::vector<Bin> bins;
      double scale = 1., total = 0.;
      mutable double lastM = NANV, lastG = NANV;
      mutable std::vector<double> shape;
      const std::array<double, 4> nodes{{-.8611363115940526, -.3399810435848563, .3399810435848563, .8611363115940526}};
      const std::array<double, 4> weights{{.1739274225687269, .3260725774312731, .3260725774312731, .1739274225687269}};
      Objective(const TH1D &h, Model m) : model(m)
      {
        total = h.Integral();
        scale = std::max(1., total / h.GetNbinsX());
        for (int i = 1; i <= h.GetNbinsX(); ++i)
        {
          Bin b;
          b.n = h.GetBinContent(i);
          b.w = h.GetBinWidth(i);
          for (int j = 0; j < 4; ++j)
          {
            b.x[j] = h.GetBinCenter(i) + .5 * b.w * nodes[j];
            b.t[j] = 2 * (b.x[j] - LO) / (HI - LO) - 1;
          }
          bins.push_back(b);
        }
        shape.resize(bins.size());
      }
      int npar() const { return 4 + model.degree; } // 3 signal + degree+1 background
      double poly(double t, const double *p) const
      {
        if (model.exponential)
          return p[3] + p[4] * t + p[5] * t * t + (model.degree == 3 ? p[6] * t * t * t : 0.);
        return p[3] + p[4] * t + p[5] * (2 * t * t - 1) + (model.degree == 3 ? p[6] * (4 * t * t * t - 3 * t) : 0.);
      }
      // For a Chebyshev continuum require nonnegative values everywhere in [-1,1],
      // testing both endpoints and all stationary points, not only bin centers.
      bool positive(const double *p) const
      {
        if (model.exponential)
          return true;
        if (poly(-1, p) < 0 || poly(1, p) < 0)
          return false;
        double a = model.degree == 3 ? 12 * p[6] : 0., b = 4 * p[5], c = p[4] - (model.degree == 3 ? 3 * p[6] : 0.);
        auto ok = [&](double t)
        { return t <= -1 || t >= 1 || poly(t, p) >= 0; };
        if (std::abs(a) < 1.e-12)
          return std::abs(b) < 1.e-12 || ok(-c / b);
        double d = b * b - 4 * a * c;
        if (d <= 0)
          return true;
        return ok((-b + std::sqrt(d)) / (2 * a)) && ok((-b - std::sqrt(d)) / (2 * a));
      }
      void signal(const double *p) const
      {
        if (p[1] == lastM && p[2] == lastG)
          return;
        lastM = p[1];
        lastG = p[2];
        for (size_t i = 0; i < bins.size(); ++i)
        {
          double v = 0;
          const auto &b = bins[i];
          for (int j = 0; j < 4; ++j)
            v += weights[j] * (p[2] == 0. ? TMath::Gaus(b.x[j] - p[1] * .001, 0., SIGMA, true) : TMath::Voigt(b.x[j] - p[1] * .001, SIGMA, p[2] * .001, 5));
          shape[i] = v * b.w;
        }
      }
      double background(size_t i, const double *p) const
      {
        double s = 0;
        for (int j = 0; j < 4; ++j)
        {
          double v = poly(bins[i].t[j], p);
          s += weights[j] * (model.exponential ? std::exp(v) : v);
        }
        return scale * s;
      }
      double operator()(const double *p) const
      {
        if (p[0] < 0 || p[2] < 0 || !positive(p))
          return bad;
        if (p[0] > 0)
          signal(p);
        double d = 0;
        for (size_t i = 0; i < bins.size(); ++i)
        {
          const double n = bins[i].n, mu = background(i, p) + (p[0] > 0 ? scale * p[0] * shape[i] : 0.);
          if (!(mu > 0) || !std::isfinite(mu))
            return bad;
          // Stable Poisson deviance, -2 log L up to a data-only constant.
          if (n > 0)
          {
            double r = (mu - n) / n;
            d += 2 * (std::abs(r) < .5 ? n * (r - std::log1p(r)) : mu - n + n * std::log(n / mu));
          }
          else
            d += 2 * mu;
        }
        return std::isfinite(d) ? d : bad;
      }
    };

    struct Fit
    {
      P p{};
      double d = NANV, edm = NANV;
      int status = -1, cov = -1;
      bool ok = false;
      std::unique_ptr<Min> min;
    };
    // Mode 0: free signal shape; 1: B-only; 2: fixed mass+width; 3: fixed width.
    // Mode 4: fixed signal area, free mass and width; 5: fixed area, mass, width.
    // fixedN is in units of the average bin count (same units as p[0]).
    Fit run(Objective &obj, ROOT::Math::Functor &fn, P seed, int mode = 0, double fixedM = 2690., double fixedG = 12., int strategy = 1, double fixedN = 0.)
    {
      Fit r;
      r.min.reset(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
      if (!r.min)
        return r;
      auto &m = *r.min;
      m.SetPrintLevel(0);
      m.SetMaxFunctionCalls(25000);
      m.SetMaxIterations(5000);
      m.SetTolerance(.001);
      m.SetStrategy(strategy);
      m.SetErrorDef(1.);
      m.SetFunction(fn);
      const double maxN = 10 * obj.total / obj.scale;
      if (mode == 1)
        m.SetFixedVariable(0, "N_over_scale", 0.);
      else if (mode == 4 || mode == 5)
        m.SetFixedVariable(0, "N_over_scale", fixedN);
      else
        m.SetLimitedVariable(0, "N_over_scale", std::max(0., std::min(seed[0], maxN)), .05, 0., maxN);
      if (mode == 1 || mode == 2 || mode == 5)
        m.SetFixedVariable(1, "Mass_MeV", fixedM);
      else
        m.SetLimitedVariable(1, "Mass_MeV", std::max(2630., std::min(seed[1], 2750.)), .25, 2630., 2750.);
      if (mode != 0 && mode != 4)
        m.SetFixedVariable(2, "Gamma_MeV", fixedG);
      else
        m.SetLimitedVariable(2, "Gamma_MeV", std::max(0., std::min(seed[2], GMAX)), .5, 0., GMAX);
      for (int j = 0; j <= obj.model.degree; ++j)
      {
        std::string name = "B" + std::to_string(j);
        m.SetVariable(3 + j, name, seed[3 + j], .01);
      }
      bool success = m.Minimize();
      r.status = m.Status();
      r.cov = m.CovMatrixStatus();
      r.edm = m.Edm();
      r.d = m.MinValue();
      if (m.X())
        std::copy(m.X(), m.X() + obj.npar(), r.p.begin());
      // Status 1 means covariance was forced positive; flag it but use the valid minimum.
      r.ok = success && (r.status == 0 || r.status == 1) && std::isfinite(r.d) && r.d < bad / 10;
      return r;
    }
    Fit retry(Objective &obj, ROOT::Math::Functor &fn, P seed, int mode = 0, double fm = 2690., double fg = 12., double fixedN = 0.)
    {
      auto r = run(obj, fn, seed, mode, fm, fg, 1, fixedN);
      if (!r.ok)
      {
        auto s = run(obj, fn, seed, mode, fm, fg, 2, fixedN);
        if (s.ok || !std::isfinite(r.d) || (std::isfinite(s.d) && s.d < r.d))
          r = std::move(s);
      }
      return r;
    }
    void consider(Fit &best, Fit trial)
    {
      if (trial.ok && (!best.ok || trial.d < best.d))
        best = std::move(trial);
    }
    struct Point
    {
      double g, d;
      int status;
      bool ok;
      P p;
    };
    std::vector<Point> scan(Objective &obj, ROOT::Math::Functor &fn, const Fit &best, bool fixedMass)
    {
      std::vector<double> grid;
      for (int i = 0; i <= int(GMAX); ++i)
        grid.push_back(i);
      grid.push_back(best.p[2]);
      std::sort(grid.begin(), grid.end());
      grid.erase(std::unique(grid.begin(), grid.end(), [](double a, double b)
                             { return std::abs(a - b) < 1e-7; }),
                 grid.end());
      std::vector<Point> result;
      for (double g : grid)
      {
        auto r = retry(obj, fn, best.p, fixedMass ? 2 : 3, best.p[1], g);
        if (!result.empty() && result.back().ok)
          consider(r, retry(obj, fn, result.back().p, fixedMass ? 2 : 3, best.p[1], g));
        result.push_back({g, r.d, r.status, r.ok, r.p});
      }
      return result;
    }
    bool validScan(const std::vector<Point> &points, const Fit &best)
    {
      for (const auto &p : points)
        if (!p.ok || p.d < best.d - .005)
          return false;
      return true;
    }
    // Uppermost crossing on the right of the fitted minimum; refuse to quote a
    // limit if a later allowed interval extends to the scan boundary or a fit failed.
    double upper(const std::vector<Point> &points, const Fit &best, double q)
    {
      if (!validScan(points, best) || points.empty() || points.back().d - best.d <= q)
        return NANV;
      double limit = NANV;
      for (size_t i = 1; i < points.size(); ++i)
      {
        const auto &a = points[i - 1];
        const auto &b = points[i];
        if (b.g <= best.p[2])
          continue;
        double qa = a.d - best.d, qb = b.d - best.d;
        if (qa <= q && qb > q)
          limit = a.g + (b.g - a.g) * (q - qa) / (qb - qa);
      }
      return limit;
    }
    TString formatErr(double value, double error, int digits = 2)
    {
      if (std::isfinite(error))
        return Form("%.*f #pm %.*f", digits, value, digits, error);
      return Form("%.*f (error unavailable)", digits, value);
    }
    struct Discovery
    {
      double q = NANV, z = NANV, p = NANV;
      bool ok = false;
    };
    // Fixed-shape, nonnegative-signal likelihood-ratio test. The fitted-shape
    // version is a conditional diagnostic, not a trials-corrected p-value.
    Discovery discovery(Objective &obj, ROOT::Math::Functor &fn, const Fit &null,
                        const Fit &best, double mass, double width)
    {
      Discovery out;
      if (!null.ok)
        return out;
      P seed = best.p;
      auto sb = retry(obj, fn, seed, 2, mass, width);
      seed = null.p;
      seed[0] = std::max(.05, best.p[0]);
      consider(sb, retry(obj, fn, seed, 2, mass, width));
      if (!sb.ok || sb.d > null.d + .005)
        return out;
      out.q = std::max(0., null.d - sb.d);
      out.z = std::sqrt(out.q);
      out.p = .5 * std::erfc(out.z / std::sqrt(2.));
      out.ok = true;
      return out;
    }
    // Signal-area likelihood diagnostic. Same objective, data and parameter bounds
    // as the width fit. N is the full Voigt area, not the in-range integral.
    // At N=0 the signal mass and width are unidentifiable; use the B-only fit.
    void yieldProfile(Objective &obj, ROOT::Math::Functor &fn, const Fit &best,
                      const Fit &null, double ey, TDirectory &sub, const TString &path)
    {
      const double nhat = obj.scale * best.p[0];
      const double nmax = std::min(10 * obj.total, std::max({2.5 * nhat, nhat + 4 * (std::isfinite(ey) ? ey : 0.), 1000.}));
      std::vector<double> grid;
      for (int i = 0; i <= 100; ++i)
        grid.push_back(nmax * i / 100.);
      grid.push_back(nhat);
      if (std::isfinite(ey))
        for (double n : {nhat - ey, nhat + ey})
          if (n > 0 && n < nmax)
            grid.push_back(n);
      std::sort(grid.begin(), grid.end());
      grid.erase(std::unique(grid.begin(), grid.end(), [](double a, double b)
                             { return std::abs(a - b) < 1.e-7; }),
                 grid.end());
      std::vector<Point> profile, conditional;
      for (double n : grid)
      {
        if (n == 0.)
        {
          profile.push_back({n, null.d, null.status, null.ok, null.p});
          conditional.push_back(profile.back());
          continue;
        }
        const double a = n / obj.scale;
        // Conditional curve is a useful control and also provides a starting point.
        auto c = retry(obj, fn, best.p, 5, best.p[1], best.p[2], a);
        if (!conditional.empty() && conditional.back().ok)
          consider(c, retry(obj, fn, conditional.back().p, 5, best.p[1], best.p[2], a));
        auto r = retry(obj, fn, best.p, 4, best.p[1], best.p[2], a);
        if (c.ok)
          consider(r, retry(obj, fn, c.p, 4, best.p[1], best.p[2], a));
        if (!profile.empty() && profile.back().ok && profile.back().g > 0.)
          consider(r, retry(obj, fn, profile.back().p, 4, best.p[1], best.p[2], a));
        // Alternate width seeds to reduce the chance of following a local minimum.
        for (double g : {0.1, 50.})
        {
          P seed = best.p;
          seed[2] = g;
          consider(r, retry(obj, fn, seed, 4, best.p[1], best.p[2], a));
        }
        profile.push_back({n, r.d, r.status, r.ok, r.p});
        conditional.push_back({n, c.d, c.status, c.ok, c.p});
      }
      const bool vp = validScan(profile, best), vc = validScan(conditional, best);
      bool orderingOK = true;
      for (size_t i = 0; i < grid.size(); ++i)
        if (profile[i].ok && conditional[i].ok && profile[i].d > conditional[i].d + .005)
          orderingOK = false;
      const bool valid = vp && vc && orderingOK && null.ok;
      const double q0 = null.ok && null.d >= best.d - .005 ? std::max(0., null.d - best.d) : NANV;
      const double zproxy = std::sqrt(q0);
      const double wald = std::isfinite(ey) && ey > 0 ? nhat / ey : NANV;
      sub.cd();
      TParameter<double>("yieldProfile_qAtZero", q0).Write();
      TParameter<double>("yieldProfile_sqrtQAtZero_uncalibrated", zproxy).Write();
      TParameter<double>("yieldProfile_Wald_N_over_HesseError", wald).Write();
      TParameter<int>("yieldProfileValid", valid).Write();
      TGraph gp, gc;
      gp.SetName("gYieldProfile");
      gc.SetName("gYieldFixedShape");
      std::ofstream csv((path + Form("/yield_scan_%s.csv", obj.model.name)).Data());
      csv << "scan,yield_full,delta_minus2logL,deviance,mass_MeV,gamma_MeV,status,valid\n"
          << std::setprecision(12);
      for (int j = 0; j < 2; ++j)
      {
        const auto &points = j ? conditional : profile;
        auto &graph = j ? gc : gp;
        for (const auto &p : points)
        {
          double q = p.ok ? p.d - best.d : NANV;
          csv << (j ? "fixed_shape" : "profile_shape") << ',' << p.g << ',' << q << ',' << p.d << ','
              << (p.g == 0 ? NANV : p.p[1]) << ',' << (p.g == 0 ? NANV : p.p[2]) << ',' << p.status << ',' << p.ok << '\n';
          if (p.ok && q >= -.005)
            graph.SetPoint(graph.GetN(), p.g, std::max(0., q));
        }
        graph.Write();
      }
      // Common reference minimum for both curves. An invalid scan is explicitly
      // flagged and drawn as points rather than interpolating failed fits.
      TCanvas c(Form("cYieldProfile_%s", obj.model.name), "Signal yield likelihood", 1050, 790);
      c.SetLeftMargin(.13);
      c.SetRightMargin(.04);
      c.SetBottomMargin(.13);
      c.SetTopMargin(.26);
      c.SetTicks(1, 1);
      double ymax = std::isfinite(q0) ? std::max(10., 1.22 * q0) : 40.;
      auto *frame = c.DrawFrame(0., 0., nmax, ymax);
      frame->SetTitle(";Signal yield #it{N}_{sig} (full Voigt area);-2#Delta ln #it{L}");
      frame->GetXaxis()->SetTitleSize(.045);
      frame->GetYaxis()->SetTitleSize(.045);
      frame->GetYaxis()->SetTitleOffset(1.30);
      gp.SetLineColor(kBlack);
      gp.SetMarkerColor(kBlack);
      gp.SetMarkerStyle(20);
      gp.SetMarkerSize(.65);
      gp.SetLineWidth(3);
      gc.SetLineColor(kBlue + 1);
      gc.SetMarkerColor(kBlue + 1);
      gc.SetMarkerStyle(24);
      gc.SetMarkerSize(.65);
      gc.SetLineWidth(2);
      gc.SetLineStyle(2);
      gc.Draw(valid ? "L SAME" : "P SAME");
      gp.Draw(valid ? "L SAME" : "P SAME");
      TLine one(0., 1., nmax, 1.);
      one.SetLineStyle(3);
      one.SetLineColor(kGray + 2);
      one.Draw();
      TGraph zero;
      if (std::isfinite(q0))
      {
        zero.SetPoint(0, 0., q0);
        zero.SetMarkerStyle(20);
        zero.SetMarkerColor(kRed + 1);
        zero.SetMarkerSize(1.2);
        zero.Draw("P SAME");
      }
      TLatex t;
      t.SetNDC();
      t.SetTextFont(42);
      t.SetTextSize(.034);
      t.DrawLatex(.13, .955, Form("#bf{%s}   |   #sigma = %.1f MeV/#it{c}^{2} (fixed)", obj.model.label, 1000 * SIGMA));
      t.DrawLatex(.13, .90, Form("#it{N}_{sig} = %s;   #it{N}_{sig}/#delta#it{N}_{sig} = %.2f", formatErr(nhat, ey, 0).Data(), wald));
      if (valid)
        t.DrawLatex(.13, .85, Form("q_{0} = %.2f;   #sqrt{q_{0}} = %.2f (uncalibrated)", q0, zproxy));
      else
        t.DrawLatex(.13, .85, "WARNING: scan/minimum consistency failed; inspect CSV.");
      auto *key = legend(.13, .755, .96, .825);
      key->SetNColumns(2);
      key->SetTextSize(.029);
      key->AddEntry(&gp, "Mass and width profiled", "l");
      key->AddEntry(&gc, "Mass and width fixed", "l");
      key->Draw();
      c.Modified();
      c.Update();
      c.SaveAs(path + Form("/Fig_YieldProfile_%s.pdf", obj.model.name));
      sub.cd();
      c.Write("cYieldProfile");
      std::cout << "\n"
                << obj.model.label << " signal-yield likelihood diagnostic:\n"
                << "  Nhat = " << nhat << " +/- " << ey << ", Nhat/HESSE error = " << wald << '\n'
                << "  D(null) = " << null.d << ", D(best) = " << best.d << ", q0 = " << q0 << '\n'
                << "  sqrt(q0) = " << zproxy << " (not a calibrated local/global Z with free mass/width)\n"
                << "  Scan valid = " << valid << ", profile <= conditional = " << orderingOK << '\n';
    }

    void output(TH1D &h, TFile &file, const TString &path, const TString &ptLabel, bool exponential)
    {
      Model model = exponential ? Model{"expPol3", "exp(pol3)", 3, true} : Model{"Chebyshev3", "Chebyshev-3", 3, false};
      if (h.Integral() <= 0)
        throw std::runtime_error("Empty Voigt input spectrum");
      Objective obj(h, model);
      ROOT::Math::Functor fn([&](const double *p)
                             { return obj(p); }, obj.npar());
      P seed{};
      seed[0] = .01 * obj.total / obj.scale;
      seed[1] = 2690.;
      seed[2] = 12.;
      seed[3] = exponential ? 0. : 1.;
      auto null = retry(obj, fn, seed, 1, 2690., 12.);
      if (null.ok)
        for (int j = 3; j < obj.npar(); ++j)
          seed[j] = null.p[j];
      Fit best;
      for (double g : {0.1, 12., 30., 65.})
      {
        seed[2] = g;
        consider(best, retry(obj, fn, seed));
      }
      if (!best.ok)
        throw std::runtime_error("Voigt free-width fit failed");
      auto prof = scan(obj, fn, best, false);
      for (int pass = 0; pass < 3; ++pass)
      {
        const Point *low = nullptr;
        for (const auto &p : prof)
          if (p.ok && (!low || p.d < low->d))
            low = &p;
        if (!low || low->d >= best.d - .005)
          break;
        double old = best.d;
        consider(best, retry(obj, fn, low->p));
        if (best.d >= old - .001)
          break;
        prof = scan(obj, fn, best, false);
      }
      auto conditional = scan(obj, fn, best, true);
      // Symmetric HESSE errors: D=-2 log L+constant, so ErrorDef=1.
      // Do not use a symmetric width error to construct the upper limit.
      bool hesseOK = best.min->Hesse();
      best.cov = best.min->CovMatrixStatus();
      const double *errors = best.min->Errors();
      bool errorsOK = hesseOK && best.cov >= 2 && errors;
      auto err = [&](int i)
      { return errorsOK && std::isfinite(errors[i]) && errors[i] > 0 ? errors[i] : NANV; };
      const double em = err(1), eg = err(2), ey = obj.scale * err(0), yield = obj.scale * best.p[0];
      const bool widthBoundary = best.p[2] < 1.e-3 || best.p[2] > GMAX - 1.e-3;
      const bool stable = validScan(prof, best);
      double ul = stable ? upper(prof, best, Q90) : NANV;
      double conditionalUL = stable ? upper(conditional, best, Q90) : NANV;
      // The null fit is shared by the two fixed-shape discovery tests.
      consider(null, retry(obj, fn, best.p, 1, 2690., 12.));
      const auto local = discovery(obj, fn, null, best, best.p[1], best.p[2]);
      const auto reference = discovery(obj, fn, null, best, 2690., 12.);
      const int ndf = h.GetNbinsX() - obj.npar();
      const double gof = ndf > 0 ? TMath::Prob(best.d, ndf) : NANV;
      file.cd();
      auto *sub = file.mkdir(Form("Voigt_%s", model.name));
      sub->cd();
      h.Write("hMassCounts");
      TParameter<double>("sigma_MeV", 1000 * SIGMA).Write();
      TParameter<double>("mass_MeV", best.p[1]).Write();
      TParameter<double>("gamma_MeV", best.p[2]).Write();
      TParameter<double>("mass_err_MeV", em).Write();
      TParameter<double>("gamma_err_MeV", eg).Write();
      TParameter<double>("mass_err_low_MeV", em).Write();
      TParameter<double>("mass_err_high_MeV", em).Write();
      TParameter<double>("gamma_err_low_MeV", eg).Write();
      TParameter<double>("gamma_err_high_MeV", eg).Write();
      TParameter<double>("upper90_profile_MeV", ul).Write();
      TParameter<double>("upper90_fixedMass_conditional_MeV", conditionalUL).Write();
      TParameter<double>("deviance", best.d).Write();
      TParameter<int>("ndf", h.GetNbinsX() - obj.npar()).Write();
      TParameter<int>("fitStatus", best.status).Write();
      TParameter<int>("covStatus", best.cov).Write();
      TParameter<int>("hesseOK", hesseOK).Write();
      TParameter<int>("hesseErrorsValid", errorsOK).Write();
      TParameter<int>("widthAtBoundary", widthBoundary).Write();
      TParameter<int>("profileValid", validScan(prof, best) && stable).Write();
      TParameter<int>("fixedMassScanValid", validScan(conditional, best) && stable).Write();
      TParameter<double>("signalFullVoigtArea", yield).Write();
      TParameter<double>("signalFullVoigtAreaErr", ey).Write();
      TParameter<double>("localZ_fittedShape_conditional", local.z).Write();
      TParameter<double>("localP0_fittedShape_conditional", local.p).Write();
      TParameter<double>("localQ0_fittedShape_conditional", local.q).Write();
      TParameter<double>("localZ_fixed2690_width12", reference.z).Write();
      TParameter<double>("localP0_fixed2690_width12", reference.p).Write();
      TParameter<double>("gofP_asymptotic", gof).Write();
      if (errorsOK)
      {
        TMatrixDSym cov(obj.npar());
        for (int i = 0; i < obj.npar(); ++i)
          for (int j = 0; j < obj.npar(); ++j)
            cov(i, j) = best.min->CovMatrix(i, j) * (i == 0 ? obj.scale : 1.) * (j == 0 ? obj.scale : 1.);
        cov.Write("covariance_yield_mass_width_background");
      }
      std::ofstream summary((path + Form("/fit_summary_%s.csv", model.name)).Data());
      summary << "mass_MeV,mass_err_MeV,gamma_MeV,gamma_err_MeV,sigma_MeV,yield_full,yield_err,localZ_conditional,localP0_conditional,localZ_fixed2690_width12,localP0_fixed2690_width12,deviance,ndf,gofP_asymptotic,upper90_MeV,upper90_fixedMass_MeV,fitStatus,covStatus,hesseOK,widthAtBoundary\n";
      summary << std::setprecision(12) << best.p[1] << ',' << em << ',' << best.p[2] << ',' << eg << ',' << 1000 * SIGMA << ',' << yield << ',' << ey << ',' << local.z << ',' << local.p << ',' << reference.z << ',' << reference.p << ',' << best.d << ',' << ndf << ',' << gof << ',' << ul << ',' << conditionalUL << ',' << best.status << ',' << best.cov << ',' << hesseOK << ',' << widthBoundary << '\n';
      TParameter<double>("q90_one_sided", Q90).Write();
      for (int j = 0; j < obj.npar(); ++j)
        TParameter<double>(Form("fitPar%d", j), best.p[j]).Write();
      std::ofstream csv((path + Form("/width_scan_%s.csv", model.name)).Data());
      csv << "scan,gamma_MeV,mass_MeV,signal_full_area,deviance,delta_deviance,status,valid\n";
      csv << std::setprecision(12);
      TGraph gp, gc;
      gp.SetName("gWidthProfile");
      gc.SetName("gWidthFixedMass");
      for (int j = 0; j < 2; ++j)
      {
        const auto &points = j ? conditional : prof;
        auto &graph = j ? gc : gp;
        for (const auto &p : points)
        {
          double q = p.ok ? p.d - best.d : NANV;
          csv << (j ? "fixed_mass" : "profile_mass") << ',' << p.g << ',' << p.p[1] << ',' << p.p[0] * obj.scale << ',' << p.d << ',' << q << ',' << p.status << ',' << p.ok << '\n';
          if (p.ok && q >= -.005)
            graph.SetPoint(graph.GetN(), p.g, std::max(0., q));
        }
        graph.Write();
      }
      // Smooth curves represent expected counts per nominal bin width; the actual
      // likelihood above integrates the model within each bin.
      TGraph total, bkg;
      total.SetName("gVoigtPlusBackground");
      bkg.SetName("gBackground");
      const double bw = h.GetBinWidth(1);
      for (int i = 0; i <= 1200; ++i)
      {
        double x = LO + (HI - LO) * i / 1200., t = 2 * (x - LO) / (HI - LO) - 1.;
        double b = obj.scale * obj.poly(t, best.p.data());
        if (exponential)
          b = obj.scale * std::exp(obj.poly(t, best.p.data()));
        double s = obj.scale * best.p[0] * bw * (best.p[2] == 0. ? TMath::Gaus(x - best.p[1] * .001, 0., SIGMA, true) : TMath::Voigt(x - best.p[1] * .001, SIGMA, best.p[2] * .001, 5));
        total.SetPoint(i, x, b + s);
        bkg.SetPoint(i, x, b);
      }
      total.SetLineColor(kRed + 1);
      total.SetLineWidth(3);
      bkg.SetLineColor(kBlue + 1);
      bkg.SetLineStyle(2);
      bkg.SetLineWidth(3);
      total.Write();
      bkg.Write();
      // Four non-overlapping pads: independent header and plotting areas on
      // each half. Identical plot geometry and axis limits for both backgrounds.
      TCanvas c(Form("cVoigtWidth_%s", model.name), "", 1600, 900);
      auto makePad = [&](const char *name, double x0, double y0, double x1, double y1)
      {
        c.cd();
        auto *pad = new TPad(Form("%s_%s", name, model.name), "", x0, y0, x1, y1);
        pad->SetBorderMode(0);
        pad->SetFillColor(kWhite);
        pad->Draw();
        return pad;
      };
      auto textpx = [](double x, double y, const char *text, double size = 19)
      {
        TLatex t;
        t.SetNDC();
        t.SetTextFont(43);
        t.SetTextSize(size);
        t.DrawLatex(x, y, text);
      };
      auto *leftHeader = makePad("leftHeader", 0., .70, .50, .99);
      auto *rightHeader = makePad("rightHeader", .50, .70, 1., .99);
      auto *leftPlot = makePad("leftPlot", 0., .055, .50, .70);
      auto *rightPlot = makePad("rightPlot", .50, .055, 1., .70);
      auto setPlot = [](TPad *pad)
      {
        pad->cd();
        pad->SetLeftMargin(.15);
        pad->SetRightMargin(.055);
        pad->SetTopMargin(.025);
        pad->SetBottomMargin(.15);
        pad->SetTicks(1, 1);
      };
      setPlot(leftPlot);
      h.SetTitle(Form(";#it{M}_{4K} (GeV/#it{c}^{2});Candidates / (%.0f MeV/#it{c}^{2})", 1000 * bw));
      h.GetXaxis()->SetTitleSize(.043);
      h.GetYaxis()->SetTitleSize(.043);
      h.GetXaxis()->SetLabelSize(.035);
      h.GetYaxis()->SetLabelSize(.035);
      h.GetYaxis()->SetTitleOffset(1.55);
      h.SetMarkerStyle(24);
      h.SetMarkerSize(.8);
      h.SetLineColor(kBlack);
      h.SetMinimum(2000.);
      h.SetMaximum(5000.);
      h.Draw("E1");
      total.Draw("L SAME");
      bkg.Draw("L SAME");
      h.Draw("E1 SAME");
      leftHeader->cd();
      textpx(.15, .91, "#bf{ALICE}", 25);
      textpx(.32, .91, ptLabel, 19);
      textpx(.72, .91, "#DeltaR < 5 MeV/#it{c}^{2}", 19);
      textpx(.15, .73, Form("#it{M} = %s MeV/#it{c}^{2}", formatErr(best.p[1], em).Data()));
      textpx(.15, .57, Form("#Gamma = %s MeV/#it{c}^{2}", formatErr(best.p[2], eg).Data()));
      textpx(.15, .41, "#sigma = 12.7 MeV/#it{c}^{2} (fixed)");
      textpx(.57, .73, Form("#it{N}_{sig} = %s", formatErr(yield, ey, 0).Data()));
      if (local.ok)
      {
        textpx(.57, .57, Form("Local #it{Z} (cond.) = %.2f#sigma", local.z));
        textpx(.57, .41, Form("#it{p}_{0} (cond.) = %.3g", local.p));
      }
      else
        textpx(.57, .57, "Local Z unavailable");
      textpx(.15, .25, Form("#chi^{2}_{Poisson}/NDF = %.1f/%d", best.d, ndf));
      textpx(.57, .25, Form("Fit #it{p}-value = %.3g", gof));
      auto l = legend(.15, .01, .95, .17);
      l->SetNColumns(3);
      l->SetTextFont(43);
      l->SetTextSize(18);
      l->AddEntry(&h, "Data", "pe");
      l->AddEntry(&total, "Voigt + bkg.", "l");
      l->AddEntry(&bkg, model.label, "l");
      l->Draw();
      // Only the fixed-mass scan is drawn. The full profile and its upper limit
      // are retained in ROOT/CSV/terminal for the statistically preferred result.
      setPlot(rightPlot);
      auto frame = gPad->DrawFrame(0., 0., GMAX, 10.);
      frame->SetTitle(";Intrinsic width #Gamma (MeV/#it{c}^{2});-2#Delta ln #it{L}");
      frame->GetXaxis()->SetTitleSize(.043);
      frame->GetYaxis()->SetTitleSize(.043);
      frame->GetXaxis()->SetLabelSize(.035);
      frame->GetYaxis()->SetLabelSize(.035);
      frame->GetYaxis()->SetTitleOffset(1.55);
      gc.SetLineColor(kBlack);
      gc.SetLineWidth(3);
      gc.SetLineStyle(1);
      gc.Draw("L SAME");
      auto threshold = new TLine(0., Q90, GMAX, Q90);
      threshold->SetLineColor(kRed + 1);
      threshold->SetLineStyle(2);
      threshold->SetLineWidth(2);
      threshold->Draw();
      if (std::isfinite(conditionalUL))
      {
        auto vertical = new TLine(conditionalUL, 0., conditionalUL, Q90);
        vertical->SetLineColor(kRed + 1);
        vertical->SetLineStyle(2);
        vertical->SetLineWidth(2);
        vertical->Draw();
      }
      rightHeader->cd();
      textpx(.15, .91, "Intrinsic-width likelihood scan", 25);
      auto k = legend(.15, .51, .95, .82);
      k->SetTextFont(43);
      k->SetTextSize(20);
      k->AddEntry(&gc, Form("Mass fixed at %.2f MeV/#it{c}^{2}", best.p[1]), "l");
      k->AddEntry(threshold, "90% CL (one-sided, asymptotic)", "l");
      k->Draw();
      if (std::isfinite(conditionalUL))
        textpx(.15, .35, Form("#Gamma < %.1f MeV/#it{c}^{2} (90%% CL, conditional)", conditionalUL), 24);
      else
        textpx(.15, .35, "No reliable conditional upper limit within scan", 20);
      textpx(.15, .17, "Signal yield and background refitted at each width.", 18);
      if (!validScan(conditional, best) || !stable)
        textpx(.15, .04, "Check convergence / reference minimum.", 17);
      c.cd();
      c.Modified();
      c.Update();
      c.SaveAs(path + Form("/Fig2_Voigt_width_%s.pdf", model.name));
      sub->cd();
      c.Write("cVoigtWidth");
      std::cout << "\n"
                << model.label << " Voigt fit (symmetric HESSE errors)\n"
                << "Mass = " << best.p[1] << " +/- " << em << " MeV/c^2\n"
                << "Width = " << best.p[2] << " +/- " << eg << " MeV/c^2\n"
                << "Resolution = " << 1000 * SIGMA << " MeV/c^2 (fixed)\n"
                << "Signal yield (full Voigt area) = " << yield << " +/- " << ey << "\n"
                << "Conditional local Z = " << local.z << ", p0 = " << local.p << " (at fitted shape)\n"
                << "Fixed reference (2690 MeV mass, 12 MeV width): Z = " << reference.z << ", p0 = " << reference.p << "\n"
                << "D/NDF = " << best.d << "/" << ndf << ", approximate GOF p = " << gof << "\n"
                << "90% upper limit (mass profiled) = " << ul << " MeV, fixed mass = " << conditionalUL << " MeV\n"
                << "fit status = " << best.status << ", HESSE success = " << hesseOK << ", covariance status = " << best.cov << "\n";
      if (widthBoundary || !errorsOK)
        std::cout << "WARNING: symmetric width error may not describe the physical interval. Use the profile.\n";

      yieldProfile(obj, fn, best, null, ey, *sub, path);

      auto toyRes = GlobalSig::ComputeToyGlobal<Objective, Fit>(
          h, model, null, best, /*nToys=*/1, /*seed=*/42, sub, path);

      auto gvRes = GlobalSig::ComputeGrossVitells<Objective, Fit>(
          h, model, null, /*refWidth_MeV=*/12.0, /*c0=*/0.5, /*nToysGV=*/1, /*seed=*/12345, sub, path);

      file.cd();
    }
  } // namespace WidthStudy

} // namespace

std::vector<double> massEdges(int lo, int hi, int width)
{
  std::vector<double> e;
  for (int m = lo; m < hi; m += width)
    e.push_back(.001 * m);
  e.push_back(.001 * hi);
  return e;
}
void DoublePhiSpectraLikelihood(const char *input = "/home/sawan/alice/practice/OutputDoublePhi/New/processopti5/AnalysisResults_opti5_PID2003.root", const char *output = "paper_voigt6", double ptMax = 50., bool runLegacyBWLocal = false, bool widthOnly = true)
{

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
  auto edges = massEdges(2420, 2900, 8);
  int nb = edges.size() - 1;
  TH1D native("native", "", 480, 2.42, 2.90), ss("twoPhi", "", nb, edges.data()), other("background", "", nb, edges.data());
  TH2D all("all", "", 39, 1., 1.039, 39, 1., 1.039);
  std::vector<std::unique_ptr<TH2D>> planes;
  for (int i = 0; i < nb; ++i)
    planes.emplace_back(static_cast<TH2D *>(all.Clone(Form("plane_%02d", i))));
  std::vector<std::unique_ptr<TH2D>> selected;
  for (int i = 0; i < nb; ++i)
    selected.emplace_back(static_cast<TH2D *>(all.Clone(Form("selected_%02d", i))));
  auto figPlane = std::unique_ptr<TH2D>(static_cast<TH2D *>(all.Clone("daughterCorrelation")));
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
    if (!widthOnly)
    {
      planes[ss.FindBin(m) - 1]->Fill(a, b, v);
      all.Fill(a, b, v);
      if (m >= 2.5)
        figPlane->Fill(a, b, v);
    }
    if (x(6) >= 0 && x(6) < .005)
    {
      native.Fill(m, v);
      if (!widthOnly)
        selected[ss.FindBin(m) - 1]->Fill(a, b, v);
    }
  }
  // Aggregated sparse cells represent counts, not independent weighted events.
  all.Sumw2(false);
  native.Sumw2(false);
  for (auto &h : planes)
    h->Sumw2(false);
  TString ptLabel = ptMax == 200. ? "#it{p}_{T}^{#phi#phi} > 9 GeV/#it{c}" : Form("9 < #it{p}_{T}^{#phi#phi} < %.0f GeV/#it{c}", ptMax);
  // Nominal 8 MeV count spectrum, exactly matching the original direct selection.
  TH1D hVoigt("hVoigtInput", "", nb, edges.data());
  for (int i = 1; i <= native.GetNbinsX(); ++i)
    hVoigt.AddBinContent(hVoigt.FindBin(native.GetBinCenter(i)), native.GetBinContent(i));
  hVoigt.Sumw2(false);
  hVoigt.SetEntries(hVoigt.Integral());
  WidthStudy::output(hVoigt, out, dir, ptLabel, false); // Chebyshev
  WidthStudy::output(hVoigt, out, dir, ptLabel, true); // expol
  if (widthOnly)
  {
    out.Close();
    return;
  }
  const auto common = FitFull2DMass(&all, 1., 1.039, 3, "");
  require(common.ok, "mass-integrated daughter fit failed");
  std::ofstream comp(dir + "/component_yields.csv");
  comp << "lo,hi,SS,SSerr,SB,BS,BB,selectedSS,selectedSSerr,selectedNonSS,selectedNonSSerr\n";
  int peak = ss.FindBin(2.690) - 1;
  Fit2DResult picture;
  for (int i = 0; i < nb; ++i)
  {
    auto r = Fit2DMassOneMPairBin(planes[i].get(), common, 1., 1.039, 3, 1);
    require(r.ok, Form("2D fit failed in bin %d", i + 1));
    if (i == peak)
      picture = r;
    auto y = selectedYields(*planes[i], *selected[i], r);
    require(std::abs(y.ss + y.other - selected[i]->Integral()) < 1.e-5, "selected-yield closure failed");
    ss.SetBinContent(i + 1, y.ss);
    ss.SetBinError(i + 1, std::sqrt(y.varSS));
    other.SetBinContent(i + 1, y.other);
    other.SetBinError(i + 1, std::sqrt(y.varOther));
    comp << ss.GetBinLowEdge(i + 1) << ',' << ss.GetBinLowEdge(i + 2) << ',' << r.nSS << ',' << r.nSSErr << ',' << r.nSB << ',' << r.nBS << ',' << r.nBB << ',' << y.ss << ',' << std::sqrt(y.varSS) << ',' << y.other << ',' << std::sqrt(y.varOther) << '\n';
  }
  native.Write();
  ss.Write();
  other.Write();
  planes[peak]->Write("example2D");
  TCanvas c1("daughter", "", 900, 800);
  c1.Divide(2, 2, .001, .001);
  figPlane->Sumw2(false);
  auto figFit = FitFull2DMass(figPlane.get(), 1., 1.039, 3, "");
  require(figFit.ok, "Figure 1 fit failed");
  figPlane->Write();
  auto key = legend(.14, .24, .93, .68);
  c1.cd(2);
  componentProjection(*figPlane, figFit, true, false, key);
  c1.cd(3);
  gPad->SetBottomMargin(.17);
  componentProjection(*figPlane, figFit, false, true, nullptr);
  c1.cd(4);
  gPad->SetRightMargin(.17);
  figPlane->SetTitle(";#it{m}_{1} (GeV/#it{c}^{2});#it{m}_{2} (GeV/#it{c}^{2})");
  figPlane->DrawCopy("COLZ");
  auto ring = new TEllipse(1.019461, 1.019461, .005, .005);
  ring->SetFillStyle(0);
  ring->SetLineColor(kRed + 1);
  ring->SetLineWidth(3);
  ring->Draw("same");
  key->AddEntry(ring, "#DeltaR < 0.005 GeV/#it{c}^{2} (reference circle)", "l");
  c1.cd(1);
  key->Draw();
  label(.14, .92, "#bf{ALICE}", .062);
  label(.14, .84, "2.500 < #it{M}_{4K} < 2.900 GeV/#it{c}^{2}");
  label(.14, .76, ptLabel);
  label(.14, .70, "Before the #DeltaR cut", .037);
  label(.14, .16, "#DeltaR = #sqrt{(m_{1}-M_{#phi}^{PDG})^{2}+(m_{2}-M_{#phi}^{PDG})^{2}}", .047);
  label(.14, .07, "M_{#phi}^{PDG} = 1.019461 GeV/#it{c}^{2}", .037);
  save(c1, out, dir, "Fig1_daughter_masses");

  TCanvas c3("composition", "", 1050, 620);
  c3.Divide(2, 2, .001, .001);
  int col = 0;
  for (auto h : {&ss, &other})
  {
    for (int i = 1; i <= nb; ++i)
    {
      double scale = .008 / h->GetBinWidth(i);
      h->SetBinContent(i, h->GetBinContent(i) * scale);
      h->SetBinError(i, h->GetBinError(i) * scale);
    }
    ++col;
    auto side = new TGraphErrors;
    for (int i = 1; i <= nb; ++i)
    {
      double x = h->GetBinCenter(i);
      if (h->GetBinLowEdge(i) < 2.73 - 1e-9 && h->GetBinLowEdge(i + 1) > 2.65 + 1e-9)
        continue;
      int k = side->GetN();
      side->SetPoint(k, x, h->GetBinContent(i));
      side->SetPointError(k, 0, h->GetBinError(i));
    }
    auto f = new TF1(Form("side_%d", col), "[0]+[1]*((x-2.69)/0.21)+[2]*((x-2.69)/0.21)^2+[3]*((x-2.69)/0.21)^3", 2.42, 2.90);
    auto fit = side->Fit(f, "QSNR");
    require(int(fit) == 0, "sideband continuum fit failed");
    c3.cd(col);
    h->SetTitle(";#it{M}_{4K} (GeV/#it{c}^{2});Fitted pairs / (8 MeV/#it{c}^{2})");
    h->SetMarkerStyle(20);
    h->SetMarkerSize(.65);
    h->SetMaximum(1.35 * h->GetMaximum());
    h->Draw("E1");
    f->SetLineColor(kBlue + 2);
    f->SetRange(2.42, 2.65);
    f->DrawCopy("same");
    f->SetRange(2.73, 2.90);
    f->DrawCopy("same");
    f->SetRange(2.65, 2.73);
    f->SetLineStyle(3);
    auto extrap = f->DrawCopy("same");
    f->SetLineStyle(1);
    f->SetRange(2.42, 2.90);
    if (col == 1)
    {
      label(.18, .83, "#bf{ALICE}", .055);
      label(.18, .75, ptLabel, .04);
    }
    auto l = legend(.56, .73, .92, .87);
    l->AddEntry(h, col == 1 ? "True #phi#phi" : "#phi B + BB", "pe");
    l->AddEntry(f, "Continuum: Pol3", "l");
    l->AddEntry(extrap, "Interpolation", "l");
    l->Draw();
    c3.cd(col + 2);
    auto residual = (TH1D *)h->Clone(Form("residual_%d", col));
    auto band = new TGraphErrors;
    for (int i = 1; i <= nb; ++i)
    {
      double x = h->GetBinCenter(i), t = (x - 2.69) / .21;
      double var = 0;
      for (int j = 0; j < 4; ++j)
        for (int k = 0; k < 4; ++k)
          var += std::pow(t, j + k) * fit->CovMatrix(j, k);
      residual->SetBinContent(i, h->GetBinContent(i) - f->Eval(x));
      band->SetPoint(i - 1, x, 0);
      band->SetPointError(i - 1, h->GetBinWidth(i) / 2, std::sqrt(std::max(0., var)));
    }
    residual->SetMaximum(-1111);
    residual->SetTitle(";#it{M}_{4K} (GeV/#it{c}^{2});Pairs minus continuum");
    residual->Draw("E1");
    band->SetFillColor(kAzure - 9);
    band->Draw("2 SAME");
    residual->Draw("E1 SAME");
    out.cd();
    residual->Write();
    band->Write(Form("interpolationBand%d", col));
    f->Write();
  }
  save(c3, out, dir, "Fig3_component_spectra");
  // The previous local p0 scan uses an unsmeared BW; retain only as an explicitly
  // optional legacy diagnostic, never identify it with the Voigt significance.
  if (runLegacyBWLocal)
  {
    TCanvas c2("peak", "", 1150, 510);
    c2.Divide(2, 1, .001, .001);
    std::vector<TGraph *> graphs;
    std::vector<double> local;
    std::ofstream matched(dir + "/matched_local_scan.csv");
    matched << "model,mass,width,p_local,Z\n";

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
      require(fit.ok, TString("direct fit failed: ") + v.label);
      out.cd();
      h->Write();
      fit.frame->Write(Form("directFrame_%zu", local.size()));
      if (local.empty())
      {
        c2.cd(1);
        fit.frame->SetMinimum(.82 * h->GetBinContent(h->GetNbinsX()) * .008 / h->GetBinWidth(h->GetNbinsX()));
        fit.frame->SetMaximum(1.40 * h->GetMaximum());
        fit.frame->GetXaxis()->SetTitle("#it{M}_{4K} (GeV/#it{c}^{2})");
        fit.frame->GetYaxis()->SetTitle("Candidates / (8 MeV/#it{c}^{2})");
        fit.frame->Draw();
        label(.18, .84, "#bf{ALICE}", .055);
        label(.18, .77, ptLabel, .040);
        auto l = legend(.43, .62, .93, .86);
        l->SetTextSize(.032);
        l->AddEntry(fit.frame->findObject("directData"), "Data", "pe");
        l->AddEntry(fit.frame->findObject("directTotal"), "BW + bkg.", "l");
        l->AddEntry(fit.frame->findObject("directBkg"), "Continuum: Chebyshev-3", "l");
        l->Draw();
      }
      auto g = new TGraph;
      graphs.push_back(g);
      local.push_back(0);
      localScan(*h, v.model, g, &matched, v.label);
      double plottedBest = 0;
      for (int j = 0; j < g->GetN(); ++j)
        plottedBest = std::max(plottedBest, ROOT::Math::normal_quantile_c(g->GetPointY(j), 1.));
      local.back() = plottedBest;
      out.cd();
      g->Write(Form("matchedLocal_%zu", local.size() - 1));
    }
    c2.cd(2);
    gPad->SetLogy();
    double zhi = *std::max_element(local.begin(), local.end()) + .7;
    auto frame = gPad->DrawFrame(2.42, std::max(1.e-300, ROOT::Math::normal_cdf_c(zhi)), 2.90, 1.);
    frame->SetTitle(";Test mass (GeV/#it{c}^{2});Local #it{p}_{0}");
    auto l = legend(.18, .16, .91, .39);
    l->SetNColumns(1);
    int colors[] = {kBlue + 2, kOrange + 7, kTeal + 3, kViolet + 1, kRed + 1, kGray + 2, kMagenta + 1};
    for (int j = 0; j < 4; ++j)
    {
      graphs[j]->SetLineColor(colors[j]);
      graphs[j]->SetLineStyle(j + 1);
      graphs[j]->SetLineWidth(2);
      graphs[j]->Draw("L SAME");
      l->AddEntry(graphs[j], choices[j].label, "l");
    }
    l->Draw();
    save(c2, out, dir, "LegacyBW_spectrum_local");
  }
  out.Close();
}
