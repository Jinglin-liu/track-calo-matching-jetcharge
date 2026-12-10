#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>
#include <TPad.h>
#include <TParameter.h>
#include <TStyle.h>
#include <TSystem.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

namespace VertexQARedraw
{
  constexpr int red = kRed + 1, blue = kBlue + 1;
  constexpr std::array<const char*, 4> obs{"z", "dz", "absdz", "ntracks"};
  constexpr std::array<double, 4> lo{-12., -40., 0., -.5}, hi{12., 40., 40., 100.5};

  template<class H = TH1D>
  H& get(TFile& file, const std::string& name)
  {
    auto* h = dynamic_cast<H*>(file.Get(name.c_str()));
    if (!h) throw std::runtime_error("Missing histogram: " + name);
    return *h;
  }

  void style(TH1D& h, int color, int line)
  {
    h.SetLineColor(color); h.SetLineWidth(2); h.SetLineStyle(line);
  }
  void cuts(double limit, bool symmetric, double ymax)
  {
    TLine line;
    line.SetLineColor(kGray + 2); line.SetLineStyle(3);
    line.DrawLine(limit, 0., limit, ymax);
    if (symmetric) line.DrawLine(-limit, 0., -limit, ymax);
  }

  void overlay(TH1D& a, TH1D& b, std::size_t i)
  {
    for (auto* h : {&a, &b})
    {
      h->GetXaxis()->SetRangeUser(lo[i], hi[i]);
      h->SetMaximum(-1111);
    }
    style(a, red, 7); style(b, blue, 2);
    const double ymax = 1.25 * std::max({1., a.GetMaximum(), b.GetMaximum()});
    a.SetMaximum(ymax);
    a.Draw("HIST"); b.Draw("HIST SAME");
    TLegend legend(.48, .74, .89, .89);
    legend.SetBorderSize(0);
    legend.AddEntry(&a, "Highest occupancy", "l");
    legend.AddEntry(&b, "Closest to MBD", "l"); legend.DrawClone();
    if (i < 3) cuts(i == 0 ? 10. : 6., i != 2, ymax);
  }

  void draw2D(TH2D& h, double xmin, double xmax, double ymin, double ymax,
              bool diagonal = false)
  {
    h.GetXaxis()->SetRangeUser(xmin, xmax); h.GetYaxis()->SetRangeUser(ymin, ymax);
    gPad->SetRightMargin(.16); gPad->SetLogz();
    h.SetMinimum(.5); h.SetMaximum(std::max(1., h.GetMaximum()));
    h.Draw("COLZ");
    if (diagonal)
    {
      TLine l;
      l.SetLineStyle(2); l.SetLineWidth(2); l.SetLineColor(kGray + 2);
      l.DrawLine(std::max(xmin, ymin), std::max(xmin, ymin),
                 std::min(xmax, ymax), std::min(xmax, ymax));
    }
  }

  void choices(TFile& f, const std::string& s, const std::string& path)
  {
    TCanvas c(("choices_" + s).c_str(), "Z-first choices before distance rejection", 1500, 1000);
    c.Divide(3, 2);
    for (std::size_t i = 0; i < obs.size(); ++i)
    {
      c.cd(i + 1);
      overlay(get(f, std::string("high_") + obs[i] + "_" + s),
              get(f, std::string("close_") + obs[i] + "_" + s), i);
    }
    c.cd(5); draw2D(get<TH2D>(f, "compare_dz_" + s), 0, 40, 0, 40, true);
    c.cd(6); draw2D(get<TH2D>(f, "compare_n_" + s), -.5, 100.5, -.5, 100.5, true);
    c.SaveAs(path.c_str());
  }

  // Marginal binomial errors for unit-area shapes from disjoint single/multi
  // event sets. Undefined reference-zero bins are omitted.
  TGraphErrors ratio(const TH1D& ref, const TH1D& h, int color, int marker)
  {
    TGraphErrors g;
    g.SetMarkerColor(color); g.SetLineColor(color);
    g.SetMarkerStyle(marker); g.SetMarkerSize(.55);
    const double nr = ref.Integral(0, ref.GetNbinsX() + 1);
    const double ns = h.Integral(0, h.GetNbinsX() + 1);
    if (nr <= 0. || ns <= 0.) return g;
    for (int i = 1; i <= ref.GetNbinsX(); ++i)
    {
      const double p = ref.GetBinContent(i) / nr, q = h.GetBinContent(i) / ns;
      if (p <= 0.) continue;
      const double var = q * (1. - q) / ns / (p * p)
                       + q * q * p * (1. - p) / nr / std::pow(p, 4);
      const int k = g.GetN();
      g.SetPoint(k, ref.GetBinCenter(i), q / p);
      g.SetPointError(k, 0., std::sqrt(std::max(0., var)));
    }
    return g;
  }

  void shapePanel(TFile& f, const std::string& key, std::size_t i)
  {
    const std::string suffix = std::string("_") + obs[i];
    auto& ref = get(f, "shape_" + key + "_ref" + suffix);
    auto& a = get(f, "shape_" + key + "_a" + suffix);
    auto& b = get(f, "shape_" + key + "_b" + suffix);
    const std::array<TH1D*, 3> original{&ref, &a, &b};
    const std::array<int, 3> colors{kBlack, red, blue}, lines{1, 7, 2};
    const std::array<const char*, 3> labels{"Single vertex", "Multi: highest occupancy", "Multi: closest to MBD"};
    auto* parent = gPad;
    auto* top = new TPad(("top_" + key + suffix).c_str(), "", 0., .32, 1., 1.);
    auto* bottom = new TPad(("bottom_" + key + suffix).c_str(), "", 0., 0., 1., .32);
    top->SetBottomMargin(.025); top->SetLeftMargin(.14); top->SetRightMargin(.04);
    bottom->SetTopMargin(.02); bottom->SetBottomMargin(.32); bottom->SetLeftMargin(.14); bottom->SetRightMargin(.04);
    top->Draw(); bottom->Draw(); top->cd();

    std::array<std::unique_ptr<TH1D>, 3> normalized;
    double ymax = 0.;
    for (std::size_t j = 0; j < original.size(); ++j)
    {
      normalized[j].reset(static_cast<TH1D*>(original[j]->Clone()));
      auto& h = *normalized[j]; h.SetDirectory(nullptr);
      const double sum = h.Integral(0, h.GetNbinsX() + 1);
      if (sum > 0.) h.Scale(1. / sum);
      h.SetMaximum(-1111); h.GetXaxis()->SetRangeUser(lo[i], hi[i]);
      h.GetXaxis()->SetLabelSize(0.); h.GetXaxis()->SetTitle("");
      h.GetYaxis()->SetTitle("Fraction of events");
      h.GetYaxis()->SetTitleOffset(1.35);
      style(h, colors[j], lines[j]);
      ymax = std::max(ymax, h.GetMaximum());
    }
    TLegend legend(.49, .68, .95, .94);
    legend.SetBorderSize(0); legend.SetTextSize(.035);
    for (std::size_t j = 0; j < normalized.size(); ++j)
    {
      normalized[j]->SetMaximum(std::max(1.e-6, 1.35 * ymax));
      auto* drawn = normalized[j]->DrawCopy(j ? "HIST SAME" : "HIST");
      const std::string label = std::string(labels[j]) + " (N=" +
                                std::to_string(static_cast<long long>(original[j]->GetEntries())) + ")";
      legend.AddEntry(drawn, label.c_str(), "l");
    }
    legend.DrawClone();

    bottom->cd();
    auto ra = ratio(ref, a, red, 20), rb = ratio(ref, b, blue, 24);
    double ratioMax = 1.6;
    for (auto* g : {&ra, &rb})
      for (int j = 0; j < g->GetN(); ++j)
      {
        double x = 0., y = 0.; g->GetPoint(j, x, y);
        if (x >= lo[i] && x <= hi[i]) ratioMax = std::max(ratioMax, y + g->GetErrorY(j));
      }
    auto* frame = bottom->DrawFrame(lo[i], 0., hi[i], 1.05 * ratioMax);
    frame->GetXaxis()->SetTitle(ref.GetXaxis()->GetTitle());
    frame->GetXaxis()->SetTitleSize(.12); frame->GetXaxis()->SetLabelSize(.10);
    frame->GetYaxis()->SetTitle("Multi / single");
    frame->GetYaxis()->SetTitleSize(.095); frame->GetYaxis()->SetTitleOffset(.65);
    frame->GetYaxis()->SetLabelSize(.085); frame->GetYaxis()->SetNdivisions(505);
    TLine line; line.SetLineStyle(3); line.DrawLine(lo[i], 1., hi[i], 1.);
    if (ra.GetN()) ra.DrawClone("P SAME");
    if (rb.GetN()) rb.DrawClone("P SAME");
    parent->cd();
  }

  void shapes(TFile& f, const std::string& key, const char* title, const std::string& path)
  {
    TCanvas c(("shapes_" + key).c_str(), title, 1500, 1100);
    c.Divide(2, 2);
    for (std::size_t i = 0; i < obs.size(); ++i) { c.cd(i + 1); shapePanel(f, key, i); }
    c.SaveAs(path.c_str());
  }

  void metric(TFile& f, const std::string& name, const char* title)
  {
    auto& h = get(f, name);
    h.SetTitle(title);
    h.SetMinimum(0.);
    h.SetMaximum(std::max(.01, 1.28 * h.GetMaximum()));
    h.SetFillColor(kAzure - 9);
    h.GetXaxis()->LabelsOption("v");
    gPad->SetBottomMargin(.22);
    h.Draw("HIST TEXT0");
    TLatex note; note.SetTextSize(.033);
    note.DrawLatexNDC(.12, .93, "Undefined values omitted (-1 in file)");
  }

  TGraph scanGraph(const TH1D& h, int color, int line, int marker)
  {
    TGraph g;
    g.SetLineColor(color); g.SetLineStyle(line); g.SetLineWidth(2);
    g.SetMarkerColor(color); g.SetMarkerStyle(marker); g.SetMarkerSize(.8);
    for (int i = 1; i <= h.GetNbinsX(); ++i)
      if (h.GetBinContent(i) >= 0.)
        g.SetPoint(g.GetN(), std::stod(h.GetXaxis()->GetBinLabel(i)), h.GetBinContent(i));
    return g;
  }

  void scan(TFile& f, bool multi)
  {
    auto a = scanGraph(get(f, multi ? "scan_multi_a" : "scan_all_a"), red, 7, 20);
    auto b = scanGraph(get(f, multi ? "scan_multi_b" : "scan_all_b"), blue, 2, 24);
    auto r = scanGraph(get(f, "scan_ref"), kBlack, 1, 21);
    auto* frame = gPad->DrawFrame(0., 0., 20.5, 1.08);
    frame->SetTitle(multi ? "Multi-vertex and single reference;Maximum |#Deltaz| [cm];Efficiency"
                         : "All eligible nonempty winners;Maximum |#Deltaz| [cm];Efficiency");
    TLegend legend(.45, .16, .89, .39);
    legend.SetBorderSize(0);
    if (a.GetN()) legend.AddEntry(a.DrawClone("LP SAME"), "Highest occupancy", "lp");
    if (b.GetN()) legend.AddEntry(b.DrawClone("LP SAME"), "Closest to MBD", "lp");
    if (multi && r.GetN()) legend.AddEntry(r.DrawClone("LP SAME"), "Single vertex", "lp");
    TLine l; l.SetLineStyle(3); l.DrawLine(6., 0., 6., 1.08);
    legend.DrawClone();
  }
}

void redrawVertexSelectionQA(const char* input, const char* outDir = "redraw")
{
  using namespace VertexQARedraw;
  try
  {
    gStyle->SetOptStat(0); gStyle->SetPaintTextFormat(".3g");
    TH1::AddDirectory(false);
    TFile f(input, "READ");
    auto* version = dynamic_cast<TParameter<int>*>(f.Get("zfirst_study_version"));
    if (f.IsZombie() || f.TestBit(TFile::kRecovered) || !version || version->GetVal() != 1)
      throw std::runtime_error("Expected complete z-first histogram file (not legacy v2 histograms)");
    const std::string dir = outDir;
    gSystem->mkdir(dir.c_str(), true);

    TCanvas overview("overview", "Vertex multiplicities", 1500, 1000);
    overview.Divide(3, 2);
    const std::array<const char*, 5> names{"mbd_z", "finite_mbd", "before_z", "eligible", "within6"};
    for (std::size_t i = 0; i < names.size(); ++i)
    {
      overview.cd(i + 1); get(f, names[i]).Draw("HIST");
    }
    overview.cd(6); draw2D(get<TH2D>(f, "compare_counts"), -.5, 20.5, -.5, 20.5, true);
    overview.SaveAs((dir + "/01_vertex_multiplicities.png").c_str());
    choices(f, "all", dir + "/02_choices_all.png");
    choices(f, "multi", dir + "/03_choices_multi.png");

    TCanvas agreement("agreement", "Agreement and distance acceptance", 1200, 900);
    agreement.Divide(2, 2);
    const std::array<const char*, 4> names2{"category", "acceptance", "acceptance_multi", "ties"};
    for (std::size_t i = 0; i < names2.size(); ++i)
    {
      agreement.cd(i + 1);
      auto& h = get(f, names2[i]); h.SetMaximum(1.2 * std::max(1., h.GetMaximum()));
      h.Draw("HIST TEXT0");
    }
    agreement.SaveAs((dir + "/04_agreement_acceptance.png").c_str());
    TCanvas full("full", "Full acceptance", 1200, 500);
    full.Divide(2, 1);
    full.cd(1); get(f, "full_acceptance").Draw("HIST TEXT0");
    full.cd(2); get(f, "full_acceptance_multi").Draw("HIST TEXT0");
    full.SaveAs((dir + "/05_full_acceptance.png").c_str());

    shapes(f, "pre", "Common nonempty winners before distance cut", dir + "/06_shapes_no_dz_cut.png");
    shapes(f, "independent_6", "Independent 6 cm accepted samples", dir + "/07_shapes_dz6.png");
    shapes(f, "common_6", "Common 6 cm accepted sample", dir + "/07b_shapes_dz6_common.png");

    TCanvas stats("shape_stats", "Shape agreement statistics", 1500, 1000);
    stats.Divide(3, 2);
    const std::array<const char*, 3> sets{"pre", "independent_6", "common_6"};
    const std::array<const char*, 3> titles{"Before distance cut (common)", "6 cm (independent)", "6 cm (common)"};
    for (std::size_t j = 0; j < sets.size(); ++j)
    {
      stats.cd(j + 1); metric(f, std::string("chi2_") + sets[j], titles[j]);
      stats.cd(j + 4); metric(f, std::string("tv_") + sets[j], titles[j]);
    }
    stats.SaveAs((dir + "/08_shape_agreement.png").c_str());

    TCanvas efficiency("efficiency", "Independent distance cut scan", 1400, 600);
    efficiency.Divide(2, 1);
    efficiency.cd(1); scan(f, false);
    efficiency.cd(2); scan(f, true);
    efficiency.SaveAs((dir + "/09_delta_z_scan.png").c_str());
    std::cout << "Redrawn QA plots in " << dir << '\n';
  }
  catch (const std::exception& e)
  {
    std::cerr << "redrawVertexSelectionQA: " << e.what() << '\n';
    gSystem->Exit(1);
  }
}
