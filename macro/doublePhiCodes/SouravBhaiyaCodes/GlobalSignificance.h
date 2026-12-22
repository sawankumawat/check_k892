#ifndef GLOBAL_SIGNIFICANCE_H
#define GLOBAL_SIGNIFICANCE_H

#include <vector>
#include <array>
#include <cmath>
#include <random>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <type_traits>
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TParameter.h"
#include "TString.h"
#include "Math/Functor.h"
#include "Math/Factory.h"
#include "Math/Minimizer.h"
#include "Math/QuantFuncMathCore.h"
#include "Math/ProbFuncMathCore.h"

namespace GlobalSig
{
  struct ToyResult
  {
    double q0_obs = 0.0;
    double z_uncalibrated = 0.0;
    int nToysRun = 0;
    int nExceed = 0;
    double p_global = 1.0;
    double p_global_err = 0.0;
    double p_global_95upper = 1.0;
    double z_global = 0.0;
    double z_global_95lower = 0.0;
  };

  struct GVResult
  {
    double refWidth_MeV = 12.0;
    double c0 = 0.5;
    double q0_obs_fixedWidth = 0.0;
    double p_local = 1.0;
    double z_local = 0.0;
    double meanUpcrossings = 0.0;
    double meanUpcrossingsErr = 0.0;
    double trialsFactor = 1.0;
    double p_global = 1.0;
    double z_global = 0.0;
  };

  template <typename ObjectiveT, typename ParT>
  std::vector<double> GetBackgroundExpectation(const ObjectiveT &obj, const ParT &nullPar)
  {
    std::vector<double> bkg(obj.bins.size(), 0.0);
    for (size_t i = 0; i < obj.bins.size(); ++i)
      bkg[i] = obj.background(i, nullPar.data());
    return bkg;
  }

  template <typename ObjectiveT, typename ParT>
  double FitGlobalQ0(ObjectiveT &obj,
                     ROOT::Math::Functor &fn,
                     const ParT &nullSeed,
                     int strategy = 1)
  {
    ParT seed0 = nullSeed;
    seed0[0] = 0.0;
    std::unique_ptr<ROOT::Math::Minimizer> m0(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    m0->SetPrintLevel(0);
    m0->SetMaxFunctionCalls(25000);
    m0->SetMaxIterations(5000);
    m0->SetTolerance(0.001);
    m0->SetStrategy(strategy);
    m0->SetErrorDef(1.0);
    m0->SetFunction(fn);
    m0->SetFixedVariable(0, "N_over_scale", 0.0);
    m0->SetFixedVariable(1, "Mass_MeV", 2690.0);
    m0->SetFixedVariable(2, "Gamma_MeV", 12.0);
    for (int j = 0; j <= obj.model.degree; ++j)
      m0->SetVariable(3 + j, "B" + std::to_string(j), seed0[3 + j], 0.01);
    if (!m0->Minimize())
      return -1.0;
    const double dNull = m0->MinValue();
    ParT bestNull = seed0;
    if (m0->X())
      std::copy(m0->X(), m0->X() + obj.npar(), bestNull.begin());

    double dBest = dNull;
    const double maxN = 10.0 * obj.total / obj.scale;
    const std::array<double, 7> massSeeds{{2640., 2658., 2675., 2690., 2705., 2722., 2740.}};
    const std::array<double, 3> widthSeeds{{0.5, 12.0, 40.0}};

    for (double mInit : massSeeds)
    {
      for (double gInit : widthSeeds)
      {
        std::unique_ptr<ROOT::Math::Minimizer> m1(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
        m1->SetPrintLevel(0);
        m1->SetMaxFunctionCalls(25000);
        m1->SetMaxIterations(5000);
        m1->SetTolerance(0.001);
        m1->SetStrategy(strategy);
        m1->SetErrorDef(1.0);
        m1->SetFunction(fn);

        m1->SetLimitedVariable(0, "N_over_scale", 0.01 * obj.total / obj.scale, 0.05, 0.0, maxN);
        m1->SetLimitedVariable(1, "Mass_MeV", mInit, 0.5, 2630.0, 2750.0);
        m1->SetLimitedVariable(2, "Gamma_MeV", gInit, 0.5, 0.0, 100.0);
        for (int j = 0; j <= obj.model.degree; ++j)
          m1->SetVariable(3 + j, "B" + std::to_string(j), bestNull[3 + j], 0.01);

        if (m1->Minimize() && (m1->Status() == 0 || m1->Status() == 1))
        {
          if (std::isfinite(m1->MinValue()) && m1->MinValue() < dBest)
            dBest = m1->MinValue();
        }
      }
    }
    return std::max(0.0, dNull - dBest);
  }

  // =========================================================================
  // METHOD 1: Direct Toy Monte Carlo Calibration + Plot
  // =========================================================================
  template <typename ObjectiveT, typename FitT, typename ModelT>
  ToyResult ComputeToyGlobal(const TH1D &hData,
                             const ModelT &model,
                             const FitT &obsNull,
                             const FitT &obsBest,
                             int nToys = 2000,
                             unsigned int seed = 42,
                             TDirectory *outDir = nullptr,
                             const TString &outPath = "")
  {
    ToyResult res;
    res.q0_obs = std::max(0.0, obsNull.d - obsBest.d);
    res.z_uncalibrated = std::sqrt(res.q0_obs);

    ObjectiveT baseObj(hData, model);
    const auto bkgMeans = GetBackgroundExpectation(baseObj, obsNull.p);

    std::mt19937_64 rng(seed);
    std::vector<double> toyQ0;
    toyQ0.reserve(nToys);

    TH1D hToy("hToyTmp", "", hData.GetNbinsX(),
              hData.GetXaxis()->GetXmin(), hData.GetXaxis()->GetXmax());

    std::cout << "\n[GlobalSig] Running " << nToys << " direct toys for " << model.label
              << " (q0_obs = " << res.q0_obs << ")...\n";

    for (int t = 0; t < nToys; ++t)
    {
      if ((t + 1) % 250 == 0)
        std::cout << "  Toy " << (t + 1) << " / " << nToys << "\n";

      for (size_t i = 0; i < bkgMeans.size(); ++i)
      {
        std::poisson_distribution<int> pois(std::max(0.0, bkgMeans[i]));
        hToy.SetBinContent(i + 1, pois(rng));
      }

      ObjectiveT toyObj(hToy, model);
      ROOT::Math::Functor toyFn([&](const double *p)
                                { return toyObj(p); }, toyObj.npar());
      double q = FitGlobalQ0(toyObj, toyFn, obsNull.p, 1);
      if (q < 0.0)
        continue;

      toyQ0.push_back(q);
      if (q >= res.q0_obs)
        res.nExceed++;
    }

    res.nToysRun = static_cast<int>(toyQ0.size());
    if (res.nToysRun > 0)
    {
      res.p_global = static_cast<double>(res.nExceed) / res.nToysRun;
      res.p_global_err = std::sqrt(res.p_global * (1.0 - res.p_global) / res.nToysRun);
      res.p_global_95upper = ROOT::Math::beta_quantile(0.95, res.nExceed + 1.0, res.nToysRun - res.nExceed);
      res.z_global_95lower = ROOT::Math::normal_quantile_c(res.p_global_95upper, 1.0);
      res.z_global = (res.nExceed > 0) ? ROOT::Math::normal_quantile_c(res.p_global, 1.0)
                                       : res.z_global_95lower;
    }

    if (!outPath.IsNull())
    {
      std::ofstream csv((outPath + Form("/toys_q0_%s.csv", model.name)).Data());
      csv << "toy_index,q0\n"
          << std::setprecision(10);
      for (size_t i = 0; i < toyQ0.size(); ++i)
        csv << i << ',' << toyQ0[i] << '\n';
    }

    const double xMax = std::max(38.0, 1.12 * res.q0_obs);
    const int nBinsQ = 80;
    TH1D hQ0(Form("hToyQ0Dist_%s", model.name),
             ";Test statistic #it{q}_{0} = -2#Delta ln #it{L};Probability density",
             nBinsQ, 0.0, xMax);
    for (double q : toyQ0)
      hQ0.Fill(q);
    if (hQ0.Integral() > 0)
      hQ0.Scale(1.0 / (hQ0.Integral() * hQ0.GetBinWidth(1)));

    TCanvas c(Form("cToyQ0_%s", model.name), "Toy q0 distribution", 1000, 750);
    c.SetLeftMargin(0.13);
    c.SetRightMargin(0.04);
    c.SetBottomMargin(0.13);
    c.SetTopMargin(0.22);
    c.SetLogy();
    c.SetTicks(1, 1);

    hQ0.SetLineColor(kBlack);
    hQ0.SetFillColorAlpha(kAzure - 9, 0.45);
    hQ0.SetLineWidth(2);
    hQ0.SetMinimum(std::max(1e-5, 0.2 / std::max(1, res.nToysRun)));
    hQ0.SetMaximum(5.0);
    hQ0.GetXaxis()->SetTitleSize(0.044);
    hQ0.GetYaxis()->SetTitleSize(0.044);
    hQ0.Draw("HIST");

    // Reference asymptotic 0.5 * chi2(ndf=1) density: 1 / (2 * sqrt(2 * pi * x)) * exp(-x / 2)
    TF1 fChi2(Form("fAsympChi2_%s", model.name), "0.5 * ROOT::Math::chisquared_pdf(x, 1)", 0.05, xMax);
    fChi2.SetLineColor(kBlue + 1);
    fChi2.SetLineStyle(2);
    fChi2.SetLineWidth(2);
    fChi2.Draw("SAME");

    TLine obsLine(res.q0_obs, hQ0.GetMinimum(), res.q0_obs, 0.8);
    obsLine.SetLineColor(kRed + 1);
    obsLine.SetLineWidth(3);
    obsLine.Draw();

    TLatex lat;
    lat.SetNDC();
    lat.SetTextFont(42);
    lat.SetTextSize(0.034);
    lat.DrawLatex(0.13, 0.94, Form("#bf{%s}   |   Toy Monte Carlo Calibration (%d toys)", model.label, res.nToysRun));
    lat.DrawLatex(0.13, 0.885, Form("Observed #it{q}_{0} = %.2f  (#sqrt{#it{q}_{0}} = %.2f uncalibrated);   Toys #geq #it{q}_{0}: %d", res.q0_obs, res.z_uncalibrated, res.nExceed));
    if (res.nExceed > 0)
      lat.DrawLatex(0.13, 0.83, Form("#it{p}_{global} = %.4f #pm %.4f   #Rightarrow   #it{Z}_{global} = %.2f#sigma", res.p_global, res.p_global_err, res.z_global));
    else
      lat.DrawLatex(0.13, 0.83, Form("#it{p}_{global} < %.4f (95%% CL)   #Rightarrow   #it{Z}_{global} > %.2f#sigma", res.p_global_95upper, res.z_global_95lower));

    TLegend leg(0.46, 0.62, 0.94, 0.76);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextFont(42);
    leg.SetTextSize(0.031);
    leg.AddEntry(&hQ0, "Toys (mass & width free)", "f");
    leg.AddEntry(&fChi2, "Asymptotic #frac{1}{2}#chi^{2}_{1} (fixed shape)", "l");
    leg.AddEntry(&obsLine, Form("Observed #it{q}_{0} = %.2f", res.q0_obs), "l");
    leg.Draw();

    c.Modified();
    c.Update();
    if (!outPath.IsNull())
      c.SaveAs(outPath + Form("/Fig_ToyQ0_%s.png", model.name));

    if (outDir)
    {
      outDir->cd();
      hQ0.Write("hToyQ0Dist");
      c.Write("cToyQ0");
      TParameter<double>("toy_q0_obs", res.q0_obs).Write();
      TParameter<int>("toy_nRun", res.nToysRun).Write();
      TParameter<int>("toy_nExceed", res.nExceed).Write();
      TParameter<double>("toy_pGlobal", res.p_global).Write();
      TParameter<double>("toy_pGlobal_95upper", res.p_global_95upper).Write();
      TParameter<double>("toy_zGlobal_95lower", res.z_global_95lower).Write();
    }

    std::cout << "[GlobalSig - Toys] " << model.label << ":\n"
              << "  Toys completed = " << res.nToysRun << ", Exceeding q0_obs (" << res.q0_obs << ") = " << res.nExceed << "\n"
              << "  p_global < " << res.p_global_95upper << " (95% CL)  ==>  Z_global > " << res.z_global_95lower << " sigma\n";
    return res;
  }

  // =========================================================================
  // METHOD 2: Gross-Vitells Upcrossings Method + Plot
  // =========================================================================
  template <typename ObjectiveT, typename FitT, typename ModelT>
  GVResult ComputeGrossVitells(const TH1D &hData,
                               const ModelT &model,
                               const FitT &obsNull,
                               double refWidth_MeV = 12.0,
                               double c0 = 0.5,
                               int nToysGV = 300,
                               unsigned int seed = 12345,
                               TDirectory *outDir = nullptr,
                               const TString &outPath = "")
  {
    using ParT = typename std::decay<decltype(obsNull.p)>::type;

    GVResult res;
    res.refWidth_MeV = refWidth_MeV;
    res.c0 = c0;

    std::vector<double> massGrid;
    for (double m = 2630.0; m <= 2750.0 + 1e-6; m += 2.0)
      massGrid.push_back(m);

    auto scanMassProfile = [&](const TH1D &h, const ParT &seedNull) -> std::vector<double>
    {
      ObjectiveT obj(h, model);
      ROOT::Math::Functor fn([&](const double *p)
                             { return obj(p); }, obj.npar());
      const double maxN = 10.0 * obj.total / obj.scale;

      std::unique_ptr<ROOT::Math::Minimizer> m0(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
      m0->SetPrintLevel(0);
      m0->SetStrategy(1);
      m0->SetTolerance(0.001);
      m0->SetErrorDef(1.0);
      m0->SetFunction(fn);
      m0->SetFixedVariable(0, "N_over_scale", 0.0);
      m0->SetFixedVariable(1, "Mass_MeV", 2690.0);
      m0->SetFixedVariable(2, "Gamma_MeV", refWidth_MeV);
      for (int j = 0; j <= obj.model.degree; ++j)
        m0->SetVariable(3 + j, "B" + std::to_string(j), seedNull[3 + j], 0.01);
      if (!m0->Minimize())
        return {};
      const double dNull = m0->MinValue();
      ParT nullFit = seedNull;
      if (m0->X())
        std::copy(m0->X(), m0->X() + obj.npar(), nullFit.begin());

      std::vector<double> qCurve;
      qCurve.reserve(massGrid.size());
      for (double mTest : massGrid)
      {
        std::unique_ptr<ROOT::Math::Minimizer> m1(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
        m1->SetPrintLevel(0);
        m1->SetStrategy(1);
        m1->SetTolerance(0.001);
        m1->SetErrorDef(1.0);
        m1->SetFunction(fn);
        m1->SetLimitedVariable(0, "N_over_scale", 0.01 * obj.total / obj.scale, 0.05, 0.0, maxN);
        m1->SetFixedVariable(1, "Mass_MeV", mTest);
        m1->SetFixedVariable(2, "Gamma_MeV", refWidth_MeV);
        for (int j = 0; j <= obj.model.degree; ++j)
          m1->SetVariable(3 + j, "B" + std::to_string(j), nullFit[3 + j], 0.01);

        double q = 0.0;
        if (m1->Minimize() && (m1->Status() == 0 || m1->Status() == 1))
          q = std::max(0.0, dNull - m1->MinValue());
        qCurve.push_back(q);
      }
      return qCurve;
    };

    const auto obsCurve = scanMassProfile(hData, obsNull.p);
    if (obsCurve.empty())
      return res;
    res.q0_obs_fixedWidth = *std::max_element(obsCurve.begin(), obsCurve.end());
    res.z_local = std::sqrt(res.q0_obs_fixedWidth);
    res.p_local = 0.5 * std::erfc(res.z_local / std::sqrt(2.0));

    ObjectiveT baseObj(hData, model);
    const auto bkgMeans = GetBackgroundExpectation(baseObj, obsNull.p);
    std::mt19937_64 rng(seed);
    TH1D hToy("hToyGV", "", hData.GetNbinsX(),
              hData.GetXaxis()->GetXmin(), hData.GetXaxis()->GetXmax());

    double sumUp = 0.0, sumUp2 = 0.0;
    int validToys = 0;

    std::cout << "\n[GlobalSig] Running " << nToysGV << " Gross-Vitells toys (width = "
              << refWidth_MeV << " MeV, c0 = " << c0 << ")...\n";

    for (int t = 0; t < nToysGV; ++t)
    {
      for (size_t i = 0; i < bkgMeans.size(); ++i)
      {
        std::poisson_distribution<int> pois(std::max(0.0, bkgMeans[i]));
        hToy.SetBinContent(i + 1, pois(rng));
      }
      const auto qCurve = scanMassProfile(hToy, obsNull.p);
      if (qCurve.size() != massGrid.size())
        continue;

      int upcrossings = 0;
      for (size_t k = 1; k < qCurve.size(); ++k)
      {
        if (qCurve[k - 1] < c0 && qCurve[k] >= c0)
          upcrossings++;
      }
      sumUp += upcrossings;
      sumUp2 += upcrossings * upcrossings;
      validToys++;
    }

    if (validToys > 0)
    {
      res.meanUpcrossings = sumUp / validToys;
      double var = std::max(0.0, (sumUp2 / validToys) - res.meanUpcrossings * res.meanUpcrossings);
      res.meanUpcrossingsErr = std::sqrt(var / validToys);

      double extra = res.meanUpcrossings * std::exp(-0.5 * (res.q0_obs_fixedWidth - c0));
      res.p_global = std::min(1.0, res.p_local + extra);
      res.z_global = ROOT::Math::normal_quantile_c(res.p_global, 1.0);
      res.trialsFactor = (res.p_local > 0.0) ? (res.p_global / res.p_local) : 1.0;
    }

    TGraph gObsScan;
    gObsScan.SetName("gObsMassScan_GV");
    for (size_t k = 0; k < massGrid.size(); ++k)
      gObsScan.SetPoint(k, massGrid[k], obsCurve[k]);

    TCanvas c(Form("cGrossVitells_%s", model.name), "Gross-Vitells scan", 1000, 750);
    c.SetLeftMargin(0.13);
    c.SetRightMargin(0.04);
    c.SetBottomMargin(0.13);
    c.SetTopMargin(0.22);
    c.SetTicks(1, 1);

    const double yMax = std::max(6.0, 1.25 * res.q0_obs_fixedWidth);
    auto *frame = c.DrawFrame(2630.0, 0.0, 2750.0, yMax);
    frame->SetTitle(";Test mass #it{M} (MeV/#it{c}^{2});Local test statistic #it{q}_{0}(#it{M})");
    frame->GetXaxis()->SetTitleSize(0.044);
    frame->GetYaxis()->SetTitleSize(0.044);

    gObsScan.SetLineColor(kBlack);
    gObsScan.SetLineWidth(3);
    gObsScan.Draw("L SAME");

    TLine refLine(2630.0, c0, 2750.0, c0);
    refLine.SetLineColor(kBlue + 1);
    refLine.SetLineStyle(2);
    refLine.SetLineWidth(2);
    refLine.Draw();

    TLatex lat;
    lat.SetNDC();
    lat.SetTextFont(42);
    lat.SetTextSize(0.034);
    lat.DrawLatex(0.13, 0.94, Form("#bf{%s}   |   Gross-Vitells Scan (#Gamma = %.0f MeV/#it{c}^{2} fixed)", model.label, refWidth_MeV));
    lat.DrawLatex(0.13, 0.885, Form("Max #it{q}_{0} = %.2f  #Rightarrow  #it{Z}_{local} = %.2f#sigma  (#it{p}_{local} = %.3g)", res.q0_obs_fixedWidth, res.z_local, res.p_local));
    lat.DrawLatex(0.13, 0.83, Form("#LT#it{N}(#it{c}_{0}=%.1f)#GT = %.2f #pm %.2f   |   Trials factor = %.2f   #Rightarrow   #it{Z}_{global} #geq %.2f#sigma", c0, res.meanUpcrossings, res.meanUpcrossingsErr, res.trialsFactor, res.z_global));

    TLegend leg(0.55, 0.65, 0.94, 0.77);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextFont(42);
    leg.SetTextSize(0.031);
    leg.AddEntry(&gObsScan, "Observed #it{q}_{0}(#it{M})", "l");
    leg.AddEntry(&refLine, Form("Upcrossing threshold #it{c}_{0} = %.1f", c0), "l");
    leg.Draw();

    c.Modified();
    c.Update();
    if (!outPath.IsNull())
      c.SaveAs(outPath + Form("/Fig_GrossVitellsScan_%s.png", model.name));

    if (outDir)
    {
      outDir->cd();
      gObsScan.Write("gObsMassScan_GV");
      c.Write("cGrossVitells");
      TParameter<double>("gv_refWidth_MeV", res.refWidth_MeV).Write();
      TParameter<double>("gv_q0_obs", res.q0_obs_fixedWidth).Write();
      TParameter<double>("gv_zLocal", res.z_local).Write();
      TParameter<double>("gv_pLocal", res.p_local).Write();
      TParameter<double>("gv_meanUpcrossings", res.meanUpcrossings).Write();
      TParameter<double>("gv_trialsFactor", res.trialsFactor).Write();
      TParameter<double>("gv_pGlobal", res.p_global).Write();
      TParameter<double>("gv_zGlobal", res.z_global).Write();
    }

    std::cout << "[GlobalSig - Gross-Vitells] " << model.label << " (Gamma = " << refWidth_MeV << " MeV):\n"
              << "  q0_obs = " << res.q0_obs_fixedWidth << "  ==>  Z_local = " << res.z_local << " sigma (p_local = " << res.p_local << ")\n"
              << "  <N(c0=" << c0 << ")> = " << res.meanUpcrossings << " +/- " << res.meanUpcrossingsErr
              << "  ==>  Trials factor = " << res.trialsFactor << "\n"
              << "  p_global <= " << res.p_global << "  ==>  Z_global >= " << res.z_global << " sigma\n";
    return res;
  }
} // namespace GlobalSig

#endif