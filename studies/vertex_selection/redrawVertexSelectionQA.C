#include <TArrow.h>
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
#include <iomanip>
#include <limits>
#include <sstream>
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

  // Common layout for divided canvases; leave space for y titles, tick
  // labels and the logarithmic color palette independently.
  void formatPad(bool logY = false, bool is2D = false)
  {
    gPad->SetLeftMargin(.17);
    gPad->SetRightMargin(is2D ? .18 : .05);
    gPad->SetBottomMargin(.14);
    gPad->SetTopMargin(.10);
    gPad->SetLogy(logY);
    gPad->SetLogz(is2D);
    gPad->SetTicks(1, 1);
  }

  void formatAxes(TH1& h)
  {
    for (auto* axis : {h.GetXaxis(), h.GetYaxis()})
    {
      axis->SetTitleSize(.043);
      axis->SetLabelSize(.034);
      axis->CenterTitle();
    }
    h.GetXaxis()->SetTitleOffset(1.20);
    h.GetYaxis()->SetTitleOffset(1.38);
  }

  double positiveMinimum(const TH1D& h)
  {
    double result = std::numeric_limits<double>::infinity();
    for (int i = h.GetXaxis()->GetFirst(); i <= h.GetXaxis()->GetLast(); ++i)
    {
      const double y = h.GetBinContent(i);
      if (y > 0. && y < result) result = y;
    }
    return result;
  }

  void drawCount(TH1D& h, bool logY)
  {
    formatAxes(h);
    h.SetMaximum(); h.SetMinimum();
    const double peak = h.GetMaximum();
    // Empty samples should still produce a valid (linear) empty frame.
    logY = logY && peak > 0.;
    formatPad(logY);
    h.SetMinimum(logY ? .5 : 0.);
    h.SetMaximum(logY ? 3. * peak : 1.2 * std::max(1., peak));
    h.Draw("HIST");
  }

  void style(TH1D& h, int color, int line)
  {
    h.SetLineColor(color); h.SetLineWidth(2); h.SetLineStyle(line);
  }
  void cuts(double limit, bool symmetric, double ymin, double ymax)
  {
    TLine line;
    line.SetLineColor(kGray + 2); line.SetLineStyle(3);
    line.DrawLine(limit, ymin, limit, ymax);
    if (symmetric) line.DrawLine(-limit, ymin, -limit, ymax);
  }

  void overlay(TH1D& a, TH1D& b, std::size_t i)
  {
    for (auto* h : {&a, &b})
    {
      h->GetXaxis()->SetRangeUser(lo[i], hi[i]);
      h->SetMaximum(); h->SetMinimum();
      formatAxes(*h);
    }
    style(a, red, 7); style(b, blue, 2);
    const double peak = std::max(a.GetMaximum(), b.GetMaximum());
    const bool logY = i != 0 && peak > 0.;
    formatPad(logY);
    const double ymin = logY ? .5 : 0.;
    const double ymax = (logY ? 4. : 1.25) * std::max(1., peak);
    a.SetMinimum(ymin); a.SetMaximum(ymax);
    a.Draw("HIST"); b.Draw("HIST SAME");
    TLegend legend(.47, .75, .94, .89);
    legend.SetFillStyle(0);
    legend.SetTextSize(.034);
    legend.SetBorderSize(0);
    legend.AddEntry(&a, "Highest occupancy", "l");
    legend.AddEntry(&b, "Closest to MBD", "l"); legend.DrawClone();
    if (i < 3) cuts(i == 0 ? 10. : 6., i != 2, ymin, ymax);
  }

  void draw2D(TH2D& h, double xmin, double xmax, double ymin, double ymax,
              bool diagonal = false)
  {
    h.GetXaxis()->SetRangeUser(xmin, xmax); h.GetYaxis()->SetRangeUser(ymin, ymax);
    formatPad(false, true);
    formatAxes(h);
    h.GetZaxis()->SetLabelSize(.032);
    h.SetMaximum();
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

  // Mark off-scale central values without changing the ratio or its error.
  // Use the same color as the method; keep arrowheads just inside the frame.
  void offScaleArrows(const TGraphErrors& a, const TGraphErrors& b,
                      const TH1D& ref, double xmin, double xmax, double upper)
  {
    const auto draw = [&](const TGraphErrors& g, const TGraphErrors& other,
                          double offset)
    {
      TArrow arrow;
      arrow.SetLineColor(g.GetLineColor());
      arrow.SetFillColor(g.GetLineColor());
      arrow.SetLineWidth(1);
      arrow.SetAngle(30);
      for (int j = 0; j < g.GetN(); ++j)
      {
        double x = 0., y = 0.;
        g.GetPoint(j, x, y);
        if (!std::isfinite(y) || y <= upper || x <= xmin || x >= xmax) continue;

        // If both methods are off scale in the same bin, separate their
        // arrows slightly within that bin so neither color is hidden.
        double position = x;
        for (int k = 0; k < other.GetN(); ++k)
        {
          double ox = 0., oy = 0.;
          other.GetPoint(k, ox, oy);
          if (ox == x && oy > upper)
          {
            position += offset * ref.GetXaxis()->GetBinWidth(ref.GetXaxis()->FindFixBin(x));
            break;
          }
        }
        arrow.DrawArrow(position, .88 * upper, position, .98 * upper, .012, "|>");
      }
    };
    draw(a, b, -.20);
    draw(b, a,  .20);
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
    // Matching left/right margins align the shape and ratio x axes.
    top->Draw(); bottom->Draw(); top->cd();
    formatPad();
    top->SetBottomMargin(.025); top->SetTopMargin(.065);
    bottom->SetLeftMargin(.17); bottom->SetRightMargin(.05);
    bottom->SetTopMargin(.025); bottom->SetBottomMargin(.35);
    bottom->SetLogy(false); bottom->SetLogz(false); bottom->SetTicks(1, 1);

    std::array<std::unique_ptr<TH1D>, 3> normalized;
    double ymax = 0., ymin = std::numeric_limits<double>::infinity();
    for (std::size_t j = 0; j < original.size(); ++j)
    {
      normalized[j].reset(static_cast<TH1D*>(original[j]->Clone()));
      auto& h = *normalized[j]; h.SetDirectory(nullptr);
      const double sum = h.Integral(0, h.GetNbinsX() + 1);
      if (sum > 0.) h.Scale(1. / sum);
      h.SetMaximum(); h.SetMinimum();
      h.GetXaxis()->SetRangeUser(lo[i], hi[i]);
      formatAxes(h);
      h.GetXaxis()->SetLabelSize(0.); h.GetXaxis()->SetTitle("");
      h.GetYaxis()->SetTitle("Fraction of events");
      h.GetYaxis()->SetTitleOffset(1.25);
      style(h, colors[j], lines[j]);
      ymax = std::max(ymax, h.GetMaximum());
      ymin = std::min(ymin, positiveMinimum(h));
    }
    // Keep z linear; reveal tails of dz and occupancy on a log scale.
    // Determine the floor across all three visible normalized histograms.
    const bool logY = i != 0 && ymax > 0. && std::isfinite(ymin);
    top->SetLogy(logY);
    const double plotMin = logY ? .5 * ymin : 0.;
    const double plotMax = logY ? 5. * ymax : std::max(1.e-6, 1.35 * ymax);
    TLegend legend(.49, .70, .94, .93);
    legend.SetFillStyle(0);
    legend.SetBorderSize(0); legend.SetTextSize(.035);
    for (std::size_t j = 0; j < normalized.size(); ++j)
    {
      normalized[j]->SetMinimum(plotMin);
      normalized[j]->SetMaximum(plotMax);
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
    // Fixed ratio range for page 06 dz panels and pages 07/07b occupancy.
    const bool fixedRatioRange =
        (key == "pre" && (i == 1 || i == 2 || i == 3)) ||
        ((key == "independent_6" || key == "common_6") && i == 3);
    const double ratioUpper = fixedRatioRange ? 6. : 1.05 * ratioMax;
    auto* frame = bottom->DrawFrame(lo[i], 0., hi[i], ratioUpper);
    frame->GetXaxis()->SetTitle(ref.GetXaxis()->GetTitle());
    frame->GetXaxis()->CenterTitle(); frame->GetYaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleSize(.105); frame->GetXaxis()->SetLabelSize(.085);
    frame->GetXaxis()->SetTitleOffset(1.05);
    frame->GetYaxis()->SetTitle("Multi / single");
    frame->GetYaxis()->SetTitleSize(.09); frame->GetYaxis()->SetTitleOffset(.68);
    frame->GetYaxis()->SetLabelSize(.08); frame->GetYaxis()->SetNdivisions(505);
    TLine line; line.SetLineStyle(3); line.DrawLine(lo[i], 1., hi[i], 1.);
    if (ra.GetN()) ra.DrawClone("P SAME");
    if (rb.GetN()) rb.DrawClone("P SAME");
    if (fixedRatioRange) offScaleArrows(ra, rb, ref, lo[i], hi[i], ratioUpper);
    parent->cd();
  }

  void shapes(TFile& f, const std::string& key, const char* title, const std::string& path)
  {
    TCanvas c(("shapes_" + key).c_str(), title, 1500, 1100);
    // Canvas window titles are not visible in saved PNGs. Reserve an
    // explicit banner so independent/common samples are clearly identified.
    c.cd();
    TLatex heading;
    heading.SetTextAlign(22); heading.SetTextSize(.025);
    heading.DrawLatexNDC(.5, .977, title);
    auto* body = new TPad(("body_" + key).c_str(), "", 0., 0., 1., .95);
    body->Draw(); body->Divide(2, 2);
    for (std::size_t i = 0; i < obs.size(); ++i)
    {
      body->cd(i + 1); shapePanel(f, key, i);
    }
    c.SaveAs(path.c_str());
  }

  void metric(TFile& f, const std::string& name, const char* title)
  {
    const auto& source = get(f, name);
    // Draw from a copy: invalid sentinels must not appear as negative
    // bars or as a numeric zero. The saved histogram is unchanged.
    std::unique_ptr<TH1D> h(static_cast<TH1D*>(source.Clone()));
    h->SetDirectory(nullptr);
    h->SetTitle(title);
    for (int i = 1; i <= h->GetNbinsX(); ++i)
      if (!std::isfinite(source.GetBinContent(i)) || source.GetBinContent(i) < 0.)
        h->SetBinContent(i, 0.);
    h->SetMinimum(0.); h->SetMaximum();
    const double ymax = std::max(.01, 1.28 * h->GetMaximum());
    h->SetMaximum(ymax);
    h->SetFillColor(kAzure - 9);
    formatPad();
    formatAxes(*h);
    h->GetXaxis()->LabelsOption("v");
    gPad->SetBottomMargin(.23);
    h->DrawCopy("HIST");
    TLatex note;
    note.SetTextSize(.029); note.SetTextAlign(21);
    for (int i = 1; i <= h->GetNbinsX(); ++i)
    {
      const double v = source.GetBinContent(i);
      const bool valid = std::isfinite(v) && v >= 0.;
      std::ostringstream label;
      if (valid) label << std::setprecision(3) << v;
      else label << "N/A";
      note.DrawLatex(h->GetBinCenter(i), (valid ? v : 0.) + .025 * ymax,
                     label.str().c_str());
    }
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
    formatPad();
    auto* frame = gPad->DrawFrame(0., 0., 20.5, 1.08);
    frame->SetTitle(multi ? "Multi-vertex and single reference;Maximum |#Deltaz| [cm];Efficiency"
                         : "All eligible nonempty winners;Maximum |#Deltaz| [cm];Efficiency");
    formatAxes(*frame);
    TLegend legend(.45, .16, .89, .39);
    legend.SetFillStyle(0);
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
    gStyle->SetTitleFontSize(.044);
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
      overview.cd(i + 1); drawCount(get(f, names[i]), i != 0);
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
      auto& h = get(f, names2[i]);
      formatPad(); formatAxes(h);
      h.GetXaxis()->SetLabelSize(.033);
      h.SetMinimum(0.); h.SetMaximum(1.25 * std::max(1., h.GetMaximum()));
      h.Draw("HIST TEXT0");
    }
    agreement.SaveAs((dir + "/04_agreement_acceptance.png").c_str());
    TCanvas full("full", "Full acceptance", 1200, 500);
    full.Divide(2, 1);
    const std::array<const char*, 2> fullNames{"full_acceptance", "full_acceptance_multi"};
    for (std::size_t i = 0; i < fullNames.size(); ++i)
    {
      full.cd(i + 1); formatPad();
      auto& h = get(f, fullNames[i]); formatAxes(h);
      h.GetXaxis()->SetLabelSize(.030);
      h.SetMinimum(0.); h.SetMaximum(1.25 * std::max(1., h.GetMaximum()));
      h.Draw("HIST TEXT0");
    }
    full.SaveAs((dir + "/05_full_acceptance.png").c_str());

    shapes(f, "pre", "No #Deltaz cut: same multi-vertex events, both winners nonempty",
           dir + "/06_shapes_no_dz_cut.png");
    shapes(f, "independent_6", "|#Deltaz| #leq 6 cm: each method passes independently",
           dir + "/07_shapes_dz6.png");
    shapes(f, "common_6", "|#Deltaz| #leq 6 cm: both methods pass on the same events",
           dir + "/07b_shapes_dz6_common.png");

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
