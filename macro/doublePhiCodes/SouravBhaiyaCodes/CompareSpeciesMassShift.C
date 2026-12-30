// ROOT C++ macro; first input 2026, second input 2025.
// root -l -b -q 'CompareSpeciesMassShift.C("AnalysisResults26.root","AnalysisResults25.root","Comparison25_26")'
// Input histograms: massshiftspeciesdep/hMassVsSVsPt_<species>, axes M, S, pT.
// Exact pT bins: 6-8, 8-10, 10-12, 12-30 GeV/c.
// Same direct mass fits and fit-model variations as DifferentialSpecies.C.
// Q = mass(PDG) minus immediate daughter masses(PDG); all six species are used.
// No O2Physics modification.
#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <THnSparse.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <TLine.h>
#include <TLatex.h>
#include <TMath.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>
#include <TDirectory.h>
#include <TPad.h>
#include <TGraphAsymmErrors.h>
#include <Math/MinimizerOptions.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace MassShiftQ
{
  constexpr double kPhi = 1019.46;
  constexpr double kKaon = 493.677;
  constexpr double kPion = 139.57039;
  constexpr double kLambda = 1115.683;
  constexpr double kPdgGammaPhi = 4.249;
  constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
  struct Species
  {
    const char *name;
    const char *label;
    double mass, q, halfWindow, sigmaSeed, maxShift;
    int color, marker;
  };
  const std::array<Species, 6> species{{{"Phi", "#phi", kPhi, kPhi - 2 * kKaon, 22., 1.5, 8., kBlue + 1, 20},
                                        {"K0Short", "K^{0}_{S}", 497.611, 497.611 - 2 * kPion, 22., 4., 12., kBlack, 21},
                                        {"Lambda", "#Lambda", kLambda, kLambda - 938.272088 - kPion, 11., 1.5, 5., kRed + 1, 22},
                                        {"Xi", "#Xi", 1321.71, 1321.71 - kLambda - kPion, 13., 2., 6., kGreen + 2, 33},
                                        {"Omega", "#Omega", 1672.45, 1672.45 - kLambda - kKaon, 15., 2.3, 7., kOrange + 7, 23},
                                        {"D0", "D^{0}", 1864.84, 1864.84 - kKaon - kPion, 90., 12., 30., kMagenta + 1, 34}}};
  // The fit storage order is unchanged; presentation is sorted by the Q value.
  const std::array<size_t, 6> qOrder{{0, 2, 4, 3, 1, 5}};
  struct Peak
  {
    double mean{kNan}, error{kNan}, modelError{kNan}, totalError{kNan}, sigma{kNan}, ampSignif{kNan}, dev{kNan}, prob{kNan};
    int status{-1}, cov{-1}, ndf{-1}, nVariations{0};
    bool converged{false}, good{false};
    std::unique_ptr<TF1> model, signal, background;
  };
  struct QFit
  {
    double a{kNan}, err{kNan}, b{0.}, berr{0.}, covAB{0.}, chi2{kNan}, p{kNan};
    int n{0}, ndf{-1};
    bool ok{false};
  };

  std::unique_ptr<TH1D> project(THnSparse &sparse, const Species &sp, double lo, double hi, const TString &key)
  {
    // Sum over all regular S bins. Restrict to native pT bin edges, no partial-bin weighting.
    for (int i = 0; i < 3; ++i)
    {
      auto *ax = sparse.GetAxis(i);
      ax->SetRange(1, ax->GetNbins());
    }
    auto *ax = sparse.GetAxis(2);
    ax->SetRange(ax->FindFixBin(lo + 1.e-8), ax->FindFixBin(hi - 1.e-8));
    std::unique_ptr<TH1D> raw(sparse.Projection(0, "E"));
    raw->SetDirectory(nullptr);
    for (int i = 0; i < 3; ++i)
      sparse.GetAxis(i)->SetRange(0, 0);
    std::vector<double> edges;
    for (int i = 1; i <= raw->GetNbinsX() + 1; ++i)
      edges.push_back(1000. * raw->GetXaxis()->GetBinLowEdge(i) - sp.mass);
    auto h = std::make_unique<TH1D>(key.Data(), "", raw->GetNbinsX(), edges.data());
    h->SetDirectory(nullptr);
    h->Sumw2();
    for (int i = 1; i <= h->GetNbinsX(); ++i)
    {
      h->SetBinContent(i, raw->GetBinContent(i));
      h->SetBinError(i, raw->GetBinError(i));
    }
    h->SetEntries(raw->GetEntries());
    h->GetXaxis()->SetTitle("M-M_{PDG} (MeV/#it{c}^{2})");
    h->GetYaxis()->SetTitle("Counts / mass bin");
    h->SetMarkerStyle(20);
    h->SetMarkerSize(.6);
    return h;
  }

  Peak fitPeakModel(TH1D &h, const Species &sp, const TString &key, double windowScale = 1., int bgOrder = 3, bool forceSingle = false)
  {
    Peak result;
    const double window = windowScale * sp.halfWindow;
    const int low = std::max(1, h.FindFixBin(-window + 1.e-8)), high = std::min(h.GetNbinsX(), h.FindFixBin(window - 1.e-8));
    const double count = h.Integral(low, high);
    if (count < 20.)
      return result;
    const std::string name = sp.name;
    const bool phi = name == "Phi", d0 = name == "D0";
    const bool dg = !forceSingle && (name == "K0Short" || name == "Lambda" || name == "Xi" || name == "Omega") && count > 3000.;
    const int ib = dg ? 5 : 3; // first background parameter
    const TString t = TString::Format("(x/%.12g)", window);
    TString signal;
    if (phi)
      signal = TString::Format("[0]*TMath::Voigt(x-[1],abs([2]),%.12g)", kPdgGammaPhi);
    else if (dg)
      signal = "[0]*((1-[3])*TMath::Gaus(x,[1],abs([2]),true)+[3]*TMath::Gaus(x,[1],abs([2])*[4],true))";
    else
      signal = "[0]*TMath::Gaus(x,[1],abs([2]),true)";
    TString bg;
    const int order = phi ? bgOrder - 1 : bgOrder;
    const bool positivePolynomial = !phi && !d0;
    if (positivePolynomial)
    {
      // Bernstein basis is an ordinary polynomial of the requested degree.
      // Nonnegative coefficients keep the background nonnegative in the fit window.
      const TString u = TString::Format("((x+%.12g)/%.12g)", window, 2. * window);
      for (int j = 0; j <= order; ++j)
      {
        if (j > 0)
          bg += "+";
        const double choose = TMath::Binomial(order, j);
        bg += TString::Format("[%d]*%.12g*pow(%s,%d)*pow(1-%s,%d)", ib + j, choose, u.Data(), j, u.Data(), order - j);
      }
    }
    else
    {
      bg = TString::Format("[%d]+[%d]*%s", ib, ib + 1, t.Data());
      for (int j = 2; j <= order; ++j)
      {
        TString term;
        if (!d0)
          term = TString::Format("pow(%s,%d)", t.Data(), j);
        else if (j == 2)
          term = TString::Format("(2*pow(%s,2)-1)", t.Data());
        else if (j == 3)
          term = TString::Format("(4*pow(%s,3)-3*%s)", t.Data(), t.Data());
        else
          term = TString::Format("(8*pow(%s,4)-8*pow(%s,2)+1)", t.Data(), t.Data());
        bg += TString::Format("+[%d]*%s", ib + j, term.Data());
      }
      if (phi)
        bg = "exp(" + bg + ")";
    }
    const double bw = h.GetXaxis()->GetBinWidth(std::max(1, low));
    double side = 0., ns = 0., core = 0., nc = 0.;
    for (int i = low; i <= high; ++i)
    {
      double x = h.GetBinCenter(i);
      if (std::abs(x) > .7 * window)
      {
        side += h.GetBinContent(i);
        ns += 1.;
      }
      if (std::abs(x) < std::min(.5 * window, 3. * sp.sigmaSeed + 3.))
      {
        core += h.GetBinContent(i);
        nc += 1.;
      }
    }
    const double b0 = std::max(.03, ns > 0. ? side / ns : 1.);
    const double y0 = std::max(5., core - b0 * nc);
    const double maxb = std::max(100., 10. * h.GetMaximum());
    // Retry failed minimizations with different mass starting values, not different models.
    for (int attempt = 0; attempt < 3; ++attempt)
    {
      auto f = std::make_unique<TF1>(TString::Format("%s_try%d", key.Data(), attempt), signal + "+" + bg, -window, window);
      f->SetNpx(500);
      f->SetParameter(0, y0 * bw);
      f->SetParLimits(0, 0., std::max(100., 3. * count * bw));
      f->SetParameter(1, attempt == 0 ? 0. : (attempt == 1 ? .25 : -.25) * sp.maxShift);
      f->SetParLimits(1, -sp.maxShift, sp.maxShift);
      f->SetParameter(2, sp.sigmaSeed);
      if (dg)
      {
        f->SetParameter(3, .2);
        f->SetParLimits(3, 0., .8);
        f->SetParameter(4, 2.);
        f->SetParLimits(4, 1.15, 5.);
      }
      f->SetParameter(ib, phi ? std::log(b0) : b0);
      f->SetParLimits(ib, phi ? -15. : 0., phi ? std::log(maxb) : maxb);
      for (int p = ib + 1; p < f->GetNpar(); ++p)
      {
        f->SetParameter(p, positivePolynomial ? b0 : 0.);
        f->SetParLimits(p, positivePolynomial ? 0. : (phi ? -12. : -maxb), phi ? 12. : maxb);
      }
      const TFitResultPtr r = h.Fit(f.get(), "LQRSN0");
      Peak trial;
      trial.status = static_cast<int>(r);
      if (!r.Get())
        continue;
      trial.cov = r->CovMatrixStatus();
      trial.mean = f->GetParameter(1);
      trial.error = f->GetParError(1);
      trial.sigma = std::abs(f->GetParameter(2));
      trial.ampSignif = f->GetParError(0) > 0. ? f->GetParameter(0) / f->GetParError(0) : 0.;
      trial.dev = 0.;
      int n = 0;
      bool positive = true;
      for (int i = low; i <= high; ++i)
      {
        const double x = h.GetBinCenter(i);
        if (std::abs(x) > window)
          continue;
        const double mu = f->Eval(x), y = h.GetBinContent(i);
        ++n;
        if (!(mu > 0.) || !std::isfinite(mu))
        {
          positive = false;
          break;
        }
        trial.dev += 2. * (mu - y + (y > 0. ? y * std::log(y / mu) : 0.));
      }
      trial.ndf = n - f->GetNpar();
      trial.prob = positive && trial.ndf > 0 ? TMath::Prob(trial.dev, trial.ndf) : 0.;
      trial.converged = positive && f->GetParameter(0) > 0. &&
                        std::isfinite(trial.error) && trial.error > 0. && std::abs(trial.mean) < .98 * sp.maxShift &&
                        std::isfinite(trial.sigma) && trial.sigma > 0.;
      trial.good = trial.converged;
      f->SetLineColor(kRed + 1);
      trial.model = std::move(f);
      if (!result.model || (trial.converged && !result.converged) ||
          (trial.converged == result.converged && positive && trial.dev < result.dev))
        result = std::move(trial);
      if (result.converged)
        break;
    }
    if (result.model)
    {
      result.model->SetName(key);
      result.signal = std::make_unique<TF1>(key + "_signal", signal, -window, window);
      result.background = std::make_unique<TF1>(key + "_background", bg, -window, window);
      result.signal->SetParameters(result.model->GetParameters());
      result.background->SetParameters(result.model->GetParameters());
      result.signal->SetNpx(500);
      result.background->SetNpx(500);
      result.signal->SetLineColor(kGreen + 2);
      result.signal->SetLineStyle(7);
      result.background->SetLineColor(kBlue + 1);
      result.background->SetLineStyle(2);
    }
    return result;
  }

  Peak fitPeak(TH1D &h, const Species &sp, const TString &key, std::ostream *variations = nullptr)
  {
    Peak f = fitPeakModel(h, sp, key);
    if (!f.converged)
      return f;
    const std::string name = sp.name;
    double maxDeviation = 0.;
    // Window / background dependence is a separate uncertainty on the peak.
    const std::array<double, 3> scales{{0.8, 1.0, 1.15}};
    for (size_t v = 0; v < scales.size(); ++v)
    {
      const int order = v == 1 ? (name == "Phi" || name == "D0" ? 4 : 2) : 3;
      const bool forceSingle = false;
      auto alt = fitPeakModel(h, sp, TString::Format("%s_sys%zu", key.Data(), v), scales[v], order, forceSingle);
      if (variations)
        (*variations) << sp.name << "," << scales[v] << "," << order << "," << f.mean << "," << alt.mean << "," << alt.error << "," << alt.converged << "," << alt.status << "\n";
      if (!alt.converged)
        continue;
      ++f.nVariations;
      maxDeviation = std::max(maxDeviation, std::abs(alt.mean - f.mean));
    }
    f.modelError = maxDeviation;
    const double scale = f.ndf > 0 ? std::sqrt(std::max(1., f.dev / f.ndf)) : 1.;
    f.totalError = std::hypot(f.error * scale, f.modelError);
    // Fit p values and statuses are recorded for reference, not used as cuts.
    f.good = std::isfinite(f.totalError) && f.totalError > 0.;
    return f;
  }

  double predictParent(const QFit &q, double qRec)
  {
    // Mrec-Mtrue=B+A*(Mtrue-Mthreshold).
    return q.ok && std::abs(1. + q.a) > 1.e-8 ? (q.b + q.a * qRec) / (1. + q.a) : kNan;
  }
  double predictParentError(const QFit &q, double qRec)
  {
    if (!q.ok || std::abs(1. + q.a) <= 1.e-8)
      return kNan;
    const double db = 1. / (1. + q.a), da = (qRec - q.b) / std::pow(1. + q.a, 2);
    return std::sqrt(std::max(0., db * db * q.berr * q.berr + da * da * q.err * q.err + 2. * da * db * q.covAB));
  }
  double predictAtQ(const QFit &q, double x) { return q.ok ? q.b + q.a * x : kNan; }
  double predictAtQError(const QFit &q, double x)
  {
    return q.ok ? std::sqrt(std::max(0., q.berr * q.berr + x * x * q.err * q.err + 2. * x * q.covAB)) : kNan;
  }

  void stylePoint(TGraphErrors &g, const Species &sp, bool filled)
  {
    g.SetMarkerColor(sp.color);
    g.SetLineColor(sp.color);
    g.SetMarkerStyle(filled ? sp.marker : 24);
    g.SetMarkerSize(1.1);
  }

} // namespace MassShiftQ

#include <TGraph.h>

// Display the fitted signal and background without refitting or changing the mass axis in the fit.
void DrawInvariantMassComponents(const TH1D &residual, const MassShiftQ::Species &sp,
                                 const MassShiftQ::Peak &p, double lo, double hi, const char *year)
{
  gPad->SetLeftMargin(.15);
  gPad->SetBottomMargin(.14);
  gPad->SetRightMargin(.04);
  gPad->SetTopMargin(.05);
  const int n = residual.GetNbinsX();
  std::vector<double> edges;
  for (int j = 1; j <= n + 1; ++j)
    edges.push_back((residual.GetXaxis()->GetBinLowEdge(j) + sp.mass) / 1000.);
  TH1D data(TString::Format("hDisplay_%s", sp.name), "", n, edges.data());
  data.SetDirectory(nullptr);
  data.Sumw2();
  for (int j = 1; j <= n; ++j)
  {
    data.SetBinContent(j, residual.GetBinContent(j));
    data.SetBinError(j, residual.GetBinError(j));
  }
  data.SetMarkerStyle(20);
  data.SetMarkerSize(.75);
  data.SetLineColor(kBlack);
  const double xmin = (sp.mass + p.model->GetXmin()) / 1000., xmax = (sp.mass + p.model->GetXmax()) / 1000.;
  data.GetXaxis()->SetRangeUser(xmin, xmax);
  data.GetXaxis()->SetTitle("Invariant mass (GeV/#it{c}^{2})");
  data.GetYaxis()->SetTitle(TString::Format("Counts / %.2g MeV/#it{c}^{2}", residual.GetBinWidth(1)));
  data.SetMinimum(0.);
  data.SetMaximum(1.58 * std::max(1., data.GetMaximum()));
  auto *shown = data.DrawCopy("E");
  auto drawComponent = [&](const TF1 &fun, int color, int style)
  {
    TGraph curve(601);
    for (int j = 0; j <= 600; ++j)
    {
      const double x = xmin + (xmax - xmin) * j / 600.;
      curve.SetPoint(j, x, fun.Eval(1000. * x - sp.mass));
    }
    curve.SetLineColor(color);
    curve.SetLineStyle(style);
    curve.SetLineWidth(2);
    return curve.DrawClone("L SAME");
  };
  auto *background = drawComponent(*p.background, kBlue + 1, 2);
  auto *signal = drawComponent(*p.signal, kGreen + 2, 7);
  auto *total = drawComponent(*p.model, kRed + 1, 1);
  shown->Draw("E SAME");
  TLegend legend(.61, .68, .95, .91);
  legend.SetBorderSize(0);
  legend.SetFillStyle(0);
  legend.SetTextSize(.032);
  legend.AddEntry(shown, "Data", "pe");
  legend.AddEntry(total, "Signal + background", "l");
  legend.AddEntry(signal, "Signal", "l");
  legend.AddEntry(background, "Background", "l");
  legend.DrawClone();
  TLatex t;
  t.SetNDC();
  t.SetTextSize(.032);
  t.DrawLatex(.18, .895, TString::Format("%s (%s), %.0f < p_{T} < %.0f GeV/#it{c}", sp.label, year, lo, hi));
  t.SetTextSize(.032);
  t.DrawLatex(.18, .85, TString::Format("M = %.6f #pm %.6f GeV/#it{c}^{2}", (sp.mass + p.mean) / 1000., p.error / 1000.));
  t.DrawLatex(.18, .80, TString::Format("#Delta M = %.3f #pm %.3f MeV/#it{c}^{2}", p.mean, p.totalError));
  gPad->RedrawAxis();
}

namespace PeriodComparison
{
  using namespace MassShiftQ;
  constexpr int nBins = 4;
  constexpr std::array<double, nBins + 1> edges{{6., 8., 10., 12., 30.}};
  constexpr std::array<const char *, 2> years{{"2026", "2025"}};
  constexpr std::array<int, 2> colors{{kBlue + 1, kRed + 1}};

  struct Bin
  {
    std::array<std::unique_ptr<TH1D>, 6> mass;
    std::array<Peak, 6> peak;
    QFit q;
    double prediction{kNan}, uncertainty{kNan};
  };
  using Period = std::array<Bin, nBins>;

  QFit fitAllSix(const Bin &bin)
  {
    QFit q;
    double sw = 0., sx = 0., sy = 0.;
    for (size_t i = 0; i < species.size(); ++i)
    {
      const auto &p = bin.peak[i];
      if (!p.good || !std::isfinite(p.mean) || !std::isfinite(p.totalError) || !(p.totalError > 0.))
        return q;
      const double w = 1. / (p.totalError * p.totalError);
      sw += w;
      sx += w * species[i].q;
      sy += w * p.mean;
    }
    if (!(sw > 0.))
      return q;
    const double xm = sx / sw, ym = sy / sw;
    double sxx = 0., sxy = 0.;
    for (size_t i = 0; i < species.size(); ++i)
    {
      const auto &p = bin.peak[i];
      const double w = 1. / (p.totalError * p.totalError), dx = species[i].q - xm;
      sxx += w * dx * dx;
      sxy += w * dx * (p.mean - ym);
    }
    if (!(sxx > 0.))
      return q;
    q.a = sxy / sxx;
    q.b = ym - q.a * xm;
    q.err = 1. / std::sqrt(sxx);
    q.berr = std::sqrt(1. / sw + xm * xm / sxx);
    q.covAB = -xm / sxx;
    q.n = 6;
    q.ndf = 4;
    q.ok = std::isfinite(q.a) && std::isfinite(q.b) && std::abs(1. + q.a) > 1.e-8;
    q.chi2 = 0.;
    for (size_t i = 0; i < species.size(); ++i)
    {
      const auto &p = bin.peak[i];
      q.chi2 += std::pow((p.mean - q.a * species[i].q - q.b) / p.totalError, 2);
    }
    return q;
  }

  bool validInputs(TFile &f, const char *year)
  {
    for (const auto &sp : species)
    {
      auto *h = dynamic_cast<THnSparse *>(f.Get(TString::Format("massshiftspeciesdep/hMassVsSVsPt_%s", sp.name)));
      if (!h || h->GetNdimensions() != 3 || h->GetEntries() <= 0.)
      {
        std::cerr << year << ": missing/empty/wrong-dimensional histogram massshiftspeciesdep/hMassVsSVsPt_" << sp.name << "\n";
        return false;
      }
      const auto *ax = h->GetAxis(2);
      for (size_t i = 0; i < edges.size(); ++i)
      {
        const int b = ax->FindFixBin(edges[i] + 1.e-8);
        if (std::abs(ax->GetBinLowEdge(b) - edges[i]) > 1.e-6)
        {
          std::cerr << year << ": pT edge " << edges[i] << " is unavailable for " << sp.name << ". No partial-bin interpolation performed.\n";
          return false;
        }
      }
    }
    return true;
  }

  void saveCanvas(TCanvas &c, const TString &file)
  {
    c.SaveAs(file + ".png");
    c.SaveAs(file + ".pdf");
  }

  void setPeriodStyle(TGraphErrors &g, int r, int marker = 20)
  {
    g.SetMarkerStyle(marker);
    g.SetMarkerColor(colors[r]);
    g.SetLineColor(colors[r]);
    g.SetLineWidth(2);
    g.SetMarkerSize(1.3);
  }

  void drawPtComparison(const std::array<Period, 2> &data, int speciesId, const TString &out, TFile &result)
  {
    // speciesId=-1 selects the double-phi prediction.
    const bool parent = speciesId < 0;
    const TString key = parent ? "DoublePhi" : species[speciesId].name;
    const TString label = parent ? "#phi#phi" : species[speciesId].label;
    std::array<TGraphErrors, 2> graph;
    double ymin = 0., ymax = 0.;
    for (int r = 0; r < 2; ++r)
    {
      for (int i = 0; i < nBins; ++i)
      {
        const auto &b = data[r][i];
        const double y = parent ? b.prediction : b.peak[speciesId].mean;
        const double e = parent ? b.uncertainty : b.peak[speciesId].totalError;
        if (!std::isfinite(y) || !std::isfinite(e) || !(e > 0.) ||
            (parent ? !b.q.ok : !b.peak[speciesId].good))
          continue;
        const int k = graph[r].GetN();
        graph[r].SetPoint(k, .5 * (edges[i] + edges[i + 1]), y);
        graph[r].SetPointError(k, .5 * (edges[i + 1] - edges[i]), e);
        ymin = std::min(ymin, y - e);
        ymax = std::max(ymax, y + e);
      }
      setPeriodStyle(graph[r], r, r == 0 ? 20 : 24);
      result.cd();
      graph[r].Write(TString::Format("g%s_%s", key.Data(), years[r]));
    }
    const double span = std::max(.1, ymax - ymin);
    TCanvas c(TString::Format("cPt%s", key.Data()), "Period comparison", 950, 680);
    c.SetLeftMargin(.15);
    c.SetBottomMargin(.13);
    c.SetRightMargin(.05);
    c.SetTopMargin(.06);
    auto *f = c.DrawFrame(edges.front(), ymin - .09 * span, edges.back(), ymax + .38 * span);
    f->SetTitle(TString::Format(";p_{T} (GeV/#it{c});#Delta M_{%s} (MeV/#it{c}^{2})", label.Data()));
    TLine boundaries;
    boundaries.SetLineColor(kGray + 1);
    boundaries.SetLineStyle(3);
    for (int i = 1; i < nBins; ++i)
      boundaries.DrawLine(edges[i], ymin - .09 * span, edges[i], ymax + .06 * span);
    // Offset only the displayed markers (not the stored coordinates) for clarity.
    std::array<TGraphErrors, 2> shown = graph;
    for (int r = 0; r < 2; ++r)
    {
      for (int k = 0; k < shown[r].GetN(); ++k)
      {
        shown[r].SetPoint(k, shown[r].GetPointX(k) + (r == 0 ? -.12 : .12), shown[r].GetPointY(k));
        shown[r].SetPointError(k, 0., shown[r].GetErrorY(k));
      }
      shown[r].Draw("P SAME");
    }
    TLegend legend(.17, .76, .43, .91);
    legend.SetFillStyle(0);
    legend.SetBorderSize(0);
    legend.SetTextSize(.043);
    for (int r = 0; r < 2; ++r)
      legend.AddEntry(&shown[r], years[r], "pe");
    legend.Draw();
    TLatex t;
    t.SetNDC();
    t.SetTextSize(.042);
    if (parent)
      t.DrawLatex(.47, .87, "#phi#phi: six-species Q calibration");
    else
      t.DrawLatex(.47, .87, TString::Format("%s, Q = %.1f MeV/#it{c}^{2}", label.Data(), species[speciesId].q));
    if (parent)
      saveCanvas(c, out + "/08_DoublePhi_prediction_vs_pt");
    else
    {
      const int number = static_cast<int>(std::find(qOrder.begin(), qOrder.end(), static_cast<size_t>(speciesId)) - qOrder.begin()) + 1;
      saveCanvas(c, out + TString::Format("/%02d_%s_deltaM_vs_pt", number, key.Data()));
    }
  }

  void drawQComparison(const std::array<Period, 2> &data, const std::array<double, 2> &parentMass, const TString &out, TFile &result)
  {
    TCanvas c("cQComparison", "Q fit comparison", 1450, 1050);
    c.Divide(2, 2);
    std::array<TGraph, 6> keys;
    for (int i = 0; i < nBins; ++i)
    {
      c.cd(i + 1);
      gPad->SetLeftMargin(.15);
      gPad->SetBottomMargin(.13);
      gPad->SetRightMargin(.05);
      gPad->SetTopMargin(.06);
      gPad->SetLogy(0);
      double ymin = 0., ymax = 0.;
      for (int r = 0; r < 2; ++r)
      {
        const auto &b = data[r][i];
        for (const auto &p : b.peak)
          if (p.good)
          {
            ymin = std::min(ymin, p.mean - p.totalError);
            ymax = std::max(ymax, p.mean + p.totalError);
          }
        if (b.q.ok)
        {
          ymin = std::min({ymin, b.prediction - b.uncertainty, b.q.b, b.q.a * 1350. + b.q.b});
          ymax = std::max({ymax, b.prediction + b.uncertainty, b.q.b, b.q.a * 1350. + b.q.b});
        }
      }
      const double span = std::max(.1, ymax - ymin);
      auto *f = gPad->DrawFrame(0., ymin - .12 * span, 1350., ymax + .78 * span);
      f->SetTitle(";Q (MeV/#it{c}^{2});#Delta M (MeV/#it{c}^{2})");
      TLegend legend(.18, .62, .65, .85);
      legend.SetFillStyle(0);
      legend.SetBorderSize(0);
      legend.SetTextSize(.038);
      for (int r = 0; r < 2; ++r)
      {
        const auto &b = data[r][i];
        if (b.q.ok)
        {
          TF1 line(TString::Format("fQ_%s_pt%d", years[r], i), "[0]+[1]*x", 0., 1350.);
          line.SetParameters(b.q.b, b.q.a);
          line.SetParError(0, b.q.berr);
          line.SetParError(1, b.q.err);
          line.SetLineColor(colors[r]);
          line.SetLineStyle(r == 0 ? 1 : 2);
          line.SetLineWidth(2);
          auto *shown = line.DrawCopy("SAME");
          result.cd();
          line.Write();
          legend.AddEntry(shown, TString::Format("%s: #chi^{2}/NDF = %.2f/%d", years[r], b.q.chi2, b.q.ndf), "l");
          legend.AddEntry(static_cast<TObject *>(nullptr), TString::Format("#Delta M_{#phi#phi} = %.2f #pm %.2f MeV/#it{c}^{2}", b.prediction, b.uncertainty), "");
        }
        else
          legend.AddEntry(static_cast<TObject *>(nullptr), TString::Format("%s: six-species fit unavailable", years[r]), "");
        for (size_t j : qOrder)
        {
          const auto &p = b.peak[j];
          if (!p.good)
            continue;
          TGraphErrors g(1);
          g.SetPoint(0, species[j].q, p.mean);
          g.SetPointError(0, 0., p.totalError);
          const std::array<int, 6> openMarkers{{24, 25, 26, 27, 32, 28}};
          setPeriodStyle(g, r, r == 0 ? species[j].marker : openMarkers[j]);
          // Year is represented by colour; fixed marker shapes identify species.
          g.DrawClone("P SAME");
          result.cd();
          g.Write(TString::Format("gQ_%s_%s_pt%d", species[j].name, years[r], i));
        }
        if (b.q.ok)
        {
          const double qr = 1000. * parentMass[r] - 4. * kKaon;
          TGraphErrors star(1);
          star.SetPoint(0, qr - b.prediction, b.prediction);
          star.SetPointError(0, 0., b.uncertainty);
          setPeriodStyle(star, r, r == 0 ? 29 : 30);
          star.SetMarkerSize(1.7);
          star.DrawClone("P SAME");
        }
      }
      legend.DrawClone();
      TLatex tx;
      tx.SetNDC();
      tx.SetTextSize(.04);
      tx.DrawLatex(.19, .88, TString::Format("%.0f < p_{T} < %.0f GeV/#it{c}", edges[i], edges[i + 1]));
      // A compact shared particle-symbol key, on the first panel only.
      if (i == 0)
      {
        TLegend speciesKey(.63, .69, .94, .91);
        speciesKey.SetNColumns(2);
        speciesKey.SetFillStyle(0);
        speciesKey.SetBorderSize(0);
        speciesKey.SetTextSize(.035);
        for (size_t j : qOrder)
        {
          keys[j].SetMarkerStyle(species[j].marker);
          keys[j].SetMarkerColor(kBlack);
          speciesKey.AddEntry(&keys[j], species[j].label, "p");
        }
        speciesKey.DrawClone();
      }
    }
    saveCanvas(c, out + "/07_deltaM_vs_Q_comparison");
  }
} // namespace PeriodComparison

void CompareSpeciesMassShift(const char *input26 = "AnalysisResults_26agac_thin_small.root",
                             const char *input25 = "AnalysisResults_25ai_skimmed.root",
                             const char *output = "Comparison25_26",
                             double parentMass26 = 2.690, double parentMass25 = 2.690)
{
  using namespace PeriodComparison;
  if (!(parentMass26 > 2. * kPhi / 1000.) || !(parentMass25 > 2. * kPhi / 1000.))
  {
    std::cerr << "Parent mass must exceed two phi PDG masses\n";
    return;
  }
  const std::array<double, 2> parentMass{{parentMass26, parentMass25}};
  if (std::string(input26) == input25)
    std::cerr << "Warning: the two input paths are identical; results are a technical self-comparison only.\n";
  std::array<std::unique_ptr<TFile>, 2> input{{std::unique_ptr<TFile>(TFile::Open(input26, "READ")), std::unique_ptr<TFile>(TFile::Open(input25, "READ"))}};
  for (int r = 0; r < 2; ++r)
  {
    if (!input[r] || input[r]->IsZombie())
    {
      std::cerr << "Cannot open " << years[r] << " input\n";
      return;
    }
    if (!validInputs(*input[r], years[r]))
      return;
  }
  TH1::AddDirectory(kFALSE);
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);
  ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(20000);
  ROOT::Math::MinimizerOptions::SetDefaultMaxIterations(2000);
  gSystem->mkdir(output, true);
  const TString out = output;
  TFile result(out + "/Comparison25_26.root", "RECREATE");
  if (result.IsZombie())
    return;
  std::array<Period, 2> data;
  std::ofstream massCSV(std::string(output) + "/mass_shifts.csv"), predCSV(std::string(output) + "/doublephi_predictions.csv");
  massCSV << std::setprecision(10) << "year,species,ptlow,pthigh,Q_MeV,peak_MeV,shift_MeV,stat_MeV,model_MeV,total_MeV,valid\n";
  predCSV << std::setprecision(10) << "year,ptlow,pthigh,A,B_MeV,Aerror,Berror_MeV,covAB,chi2,ndf,parent_mass_GeV,shift_MeV,error_MeV,valid\n";
  // Each particle folder contains exactly two four-panel mass-fit canvases (one per year).
  for (size_t j : qOrder)
  {
    const auto &sp = species[j];
    const TString folder = out + "/" + sp.name;
    gSystem->mkdir(folder, true);
    for (int r = 0; r < 2; ++r)
    {
      std::ofstream variations(std::string(folder.Data()) + "/fit_variations_" + years[r] + ".csv");
      variations << std::setprecision(10) << "ptlow,pthigh,species,window_scale,background_order,nominal_shift_MeV,variation_shift_MeV,variation_stat_MeV,identifiable,status\n";
      auto *h = dynamic_cast<THnSparse *>(input[r]->Get(TString::Format("massshiftspeciesdep/hMassVsSVsPt_%s", sp.name)));
      TCanvas c(TString::Format("cMass%s%s", sp.name, years[r]), "Invariant mass fits", 1450, 1000);
      c.Divide(2, 2);
      for (int i = 0; i < nBins; ++i)
      {
        auto &b = data[r][i];
        const TString key = TString::Format("%s_%s_pt%.0f_%.0f", sp.name, years[r], edges[i], edges[i + 1]);
        b.mass[j] = project(*h, sp, edges[i], edges[i + 1], "hMass_" + key);
        std::ostringstream variationRows;
        variationRows << std::setprecision(10);
        b.peak[j] = fitPeak(*b.mass[j], sp, "fMass_" + key, &variationRows);
        std::istringstream variationInput(variationRows.str());
        std::string variationLine;
        while (std::getline(variationInput, variationLine))
          variations << edges[i] << "," << edges[i + 1] << "," << variationLine << "\n";
        const auto &p = b.peak[j];
        result.cd();
        b.mass[j]->Write();
        if (p.model)
          p.model->Write();
        if (p.signal)
          p.signal->Write();
        if (p.background)
          p.background->Write();
        massCSV << years[r] << "," << sp.name << "," << edges[i] << "," << edges[i + 1] << "," << sp.q << "," << sp.mass + p.mean << "," << p.mean << "," << p.error << "," << p.modelError << "," << p.totalError << "," << p.good << "\n";
        c.cd(i + 1);
        if (p.model && p.signal && p.background)
        {
          DrawInvariantMassComponents(*b.mass[j], sp, p, edges[i], edges[i + 1], years[r]);
          if (!p.good)
          {
            TLatex note;
            note.SetNDC();
            note.SetTextColor(kRed + 1);
            note.SetTextSize(.033);
            note.DrawLatex(.18, .72, "Peak not identifiable");
          }
        }
        else
        {
          gPad->SetLeftMargin(.15);
          gPad->SetBottomMargin(.13);
          b.mass[j]->DrawCopy("E");
          TLatex tx;
          tx.SetNDC();
          tx.SetTextSize(.04);
          tx.DrawLatex(.18, .85, TString::Format("%s %s: %.0f < p_{T} < %.0f", sp.label, years[r], edges[i], edges[i + 1]));
          tx.DrawLatex(.18, .78, "No identifiable fit");
        }
        std::cout << years[r] << " " << sp.name << " " << edges[i] << "-" << edges[i + 1] << ": " << p.mean << " +/- " << p.totalError << " MeV\n";
      }
      saveCanvas(c, folder + TString::Format("/InvMassFits_%s", years[r]));
    }
  }
  for (int r = 0; r < 2; ++r)
  {
    const double qr = 1000. * parentMass[r] - 4. * kKaon;
    for (int i = 0; i < nBins; ++i)
    {
      auto &b = data[r][i];
      b.q = fitAllSix(b);
      if (b.q.ok)
      {
        b.prediction = predictParent(b.q, qr);
        b.uncertainty = predictParentError(b.q, qr);
      }
      else
        std::cerr << years[r] << " " << edges[i] << "-" << edges[i + 1] << ": no valid six-species Q fit\n";
      predCSV << years[r] << "," << edges[i] << "," << edges[i + 1] << "," << b.q.a << "," << b.q.b << "," << b.q.err << "," << b.q.berr << "," << b.q.covAB << "," << b.q.chi2 << "," << b.q.ndf << "," << parentMass[r] << "," << b.prediction << "," << b.uncertainty << "," << b.q.ok << "\n";
      std::cout << years[r] << " " << edges[i] << "-" << edges[i + 1] << ": Q chi2/NDF=" << b.q.chi2 << "/" << b.q.ndf << ", doublephi shift=" << b.prediction << " +/- " << b.uncertainty << " MeV\n";
    }
  }
  for (size_t j : qOrder)
    drawPtComparison(data, static_cast<int>(j), out, result);
  drawQComparison(data, parentMass, out, result);
  drawPtComparison(data, -1, out, result);
  result.Close();
  std::cout << "Saved eight comparison figures and six species folders in " << output << "\n";
}
