#include "VertexSelectionQAReader.h"
#include "VertexSelectionStudy.h"
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TTree.h>
#include <array>
#include <fstream>
#include <iomanip>
#include <map>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{
  using VertexQAStudy::Row;
  using VertexSelectionStudy::passesDistance;
  constexpr std::array<const char*, 4> obs{"z", "dz", "absdz", "ntracks"};
  constexpr std::array<const char*, 4> axis{"z_{trk} [cm]", "#Deltaz [cm]",
                                          "|#Deltaz| [cm]", "Raw vertex tracks"};
  constexpr std::array<double, 10> limits{0., 2., 3., 4., 5., 6., 8., 10., 15., 20.};
  constexpr std::size_t at6 = 5;
  constexpr std::array<const char*, 3> samples{"ref", "a", "b"};
  constexpr std::array<const char*, 5> scanNames{"ref", "all_a", "all_b", "multi_a", "multi_b"};

  struct Book
  {
    std::map<std::string, std::unique_ptr<TH1>> hist;
    TH1D& h(const std::string& name, const std::string& title,
            int bins, double lo, double hi)
    {
      auto p = std::make_unique<TH1D>(name.c_str(), title.c_str(), bins, lo, hi);
      auto* ptr = p.get();
      if (!hist.emplace(name, std::move(p)).second) throw std::runtime_error(name);
      return *ptr;
    }
    TH2D& h2(const std::string& name, const std::string& title,
             int nx, double xl, double xh, int ny, double yl, double yh)
    {
      auto p = std::make_unique<TH2D>(name.c_str(), title.c_str(), nx, xl, xh, ny, yl, yh);
      auto* ptr = p.get();
      if (!hist.emplace(name, std::move(p)).second) throw std::runtime_error(name);
      return *ptr;
    }
    TH1D& observable(const std::string& name, std::size_t i)
    {
      const std::string title = std::string(";") + axis[i] + ";Events";
      switch (i)
      {
        case 0: return h(name, title, 200, -50, 50);
        case 1: return h(name, title, 240, -60, 60);
        case 2: return h(name, title, 120, 0, 60);
        default: return h(name, title, 201, -.5, 200.5);
      }
    }
  };

  using Values = std::array<double, 4>;
  Values values(Row& r, int i)
  {
    return {(*r.vertex_z)[i], (*r.vertex_delta_z)[i],
            (*r.vertex_abs_delta_z)[i], static_cast<double>((*r.vertex_ntracks)[i])};
  }

  using Hists = std::array<TH1D*, 4>;
  Hists bookObservables(Book& b, const std::string& prefix, const std::string& suffix = "")
  {
    Hists h{};
    for (std::size_t i = 0; i < obs.size(); ++i)
      h[i] = &b.observable(prefix + obs[i] + suffix, i);
    return h;
  }
  void fill(const Hists& h, const Values& x)
  {
    for (std::size_t i = 0; i < h.size(); ++i) h[i]->Fill(x[i]);
  }

  struct ChoicePlots
  {
    Hists a, b;
    TH2D& dz;
    TH2D& n;
    ChoicePlots(Book& book, const std::string& s)
      : a(bookObservables(book, "high_", "_" + s)),
        b(bookObservables(book, "close_", "_" + s)),
        dz(book.h2("compare_dz_" + s, ";Closest |#Deltaz| [cm];Busiest |#Deltaz| [cm]",
                   120, 0, 60, 120, 0, 60)),
        n(book.h2("compare_n_" + s, ";Closest tracks;Busiest tracks",
                  201, -.5, 200.5, 201, -.5, 200.5)) {}
    void add(const Values& x, const Values& y)
    {
      fill(a, x); fill(b, y); dz.Fill(y[2], x[2]); n.Fill(y[3], x[3]);
    }
  };

  struct Shapes
  {
    std::string key;
    std::array<Hists, 3> h;
    Shapes(Book& book, std::string s) : key(std::move(s))
    {
      for (std::size_t j = 0; j < samples.size(); ++j)
        h[j] = bookObservables(book, "shape_" + key + "_" + samples[j] + "_");
    }
    void add(int sample, const Values& x) { fill(h[sample], x); }
  };
  void label(TH1D& h, std::initializer_list<const char*> labels)
  {
    int i = 1;
    for (const auto* s : labels) h.GetXaxis()->SetBinLabel(i++, s);
  }
  std::string cutKey(const char* mode, double d)
  {
    return std::string(mode) + "_" + std::to_string(static_cast<int>(d));
  }

  struct Counts
  {
    long long eligible = 0, multi = 0, single = 0, none = 0;
    long long agree = 0, agreeMulti = 0, occTie = 0, dzTie = 0;
    long long noOccTieMulti = 0, agreeNoOccTieMulti = 0, closestMaxMulti = 0;
    long long zeroA = 0, zeroB = 0, both6 = 0, onlyA6 = 0, onlyB6 = 0, neither6 = 0;
    long long bothFull = 0, onlyAFull = 0, onlyBFull = 0, neitherFull = 0;
  };
  struct Scan
  {
    // ref (single), A/B all, A/B multi. Denominators: nonempty winners.
    std::array<long long, 5> before{};
    std::array<std::array<long long, 5>, limits.size()> after{};
    void add(int sample, double dz)
    {
      ++before[sample];
      for (std::size_t k = 0; k < limits.size(); ++k)
        if (passesDistance(dz, limits[k])) ++after[k][sample];
    }
  };

  VertexSelectionStudy::Counts bins(const TH1D& h)
  {
    VertexSelectionStudy::Counts v;
    for (int i = 0; i <= h.GetNbinsX() + 1; ++i) v.push_back(h.GetBinContent(i));
    return v;
  }
  double total(const VertexSelectionStudy::Counts& v)
  {
    return std::accumulate(v.begin(), v.end(), 0.);
  }

  struct Metric
  {
    std::string sampleSet, observable, method;
    double threshold = -1., chi2 = -1., reduced = -1., p = -1., tv = -1.;
    double nRef = 0., nSelected = 0., meanRef = 0., meanSelected = 0.;
    double rmsRef = 0., rmsSelected = 0., underRef = 0., overRef = 0.;
    double underSelected = 0., overSelected = 0.;
    int ndf = 0, igood = -1, valid = 0, pooledBins = 0;
  };
  void writeMetrics(const Shapes& s, double threshold, Metric& m, TTree& tree,
                    std::ostream& csv, TH1D& chi, TH1D& tv)
  {
    for (std::size_t i = 0; i < obs.size(); ++i)
    {
      const auto ref = bins(*s.h[0][i]), a = bins(*s.h[1][i]), b = bins(*s.h[2][i]);
      const auto groups = VertexSelectionStudy::pool(ref, a, b);
      for (int j = 1; j <= 2; ++j)
      {
        m = {};
        m.sampleSet = s.key; m.observable = obs[i]; m.method = j == 1 ? "A" : "B";
        m.threshold = threshold;
        const auto& selected = j == 1 ? a : b;
        const auto& hr = *s.h[0][i]; const auto& hs = *s.h[j][i];
        m.nRef = total(ref); m.nSelected = total(selected);
        m.meanRef = hr.GetMean(); m.meanSelected = hs.GetMean();
        m.rmsRef = hr.GetRMS(); m.rmsSelected = hs.GetRMS();
        m.underRef = ref.front(); m.overRef = ref.back();
        m.underSelected = selected.front(); m.overSelected = selected.back();
        m.pooledBins = static_cast<int>(groups.size());
        if (m.nRef > 0. && m.nSelected > 0.)
        {
          m.tv = 0.;
          for (std::size_t k = 0; k < ref.size(); ++k)
            m.tv += .5 * std::abs(ref[k] / m.nRef - selected[k] / m.nSelected);
        }
        if (groups.size() >= 2)
        {
          TH1D r("pooled_ref", "", m.pooledBins, 0, m.pooledBins);
          TH1D v("pooled_selected", "", m.pooledBins, 0, m.pooledBins);
          for (int k = 0; k < m.pooledBins; ++k)
          {
            r.SetBinContent(k + 1, groups[k].ref);
            v.SetBinContent(k + 1, j == 1 ? groups[k].a : groups[k].b);
          }
          r.SetEntries(m.nRef); v.SetEntries(m.nSelected);
          m.p = r.Chi2TestX(&v, m.chi2, m.ndf, m.igood, "UU");
          // igood is a ROOT observed-count warning; pooling checks expected
          // counts independently. Preserve the warning instead of hiding it.
          if (m.ndf > 0 && std::isfinite(m.chi2) && m.chi2 >= 0. &&
              std::isfinite(m.p) && m.p >= 0. && m.p <= 1.)
          {
            m.reduced = m.chi2 / m.ndf;
            m.valid = 1;
          }
        }
        tree.Fill();
        csv << m.sampleSet << ',' << m.threshold << ',' << m.observable << ',' << m.method
            << ',' << m.nRef << ',' << m.nSelected << ',' << m.chi2 << ',' << m.ndf
            << ',' << m.reduced << ',' << m.p << ',' << m.igood << ',' << m.valid
            << ',' << m.pooledBins << ',' << m.tv << ',' << m.meanRef << ',' << m.meanSelected
            << ',' << m.rmsRef << ',' << m.rmsSelected << ',' << m.underRef << ',' << m.overRef
            << ',' << m.underSelected << ',' << m.overSelected << '\n';
        const int bin = static_cast<int>(2 * i) + j;
        const std::string name = std::string(obs[i]) + " " + m.method;
        chi.GetXaxis()->SetBinLabel(bin, name.c_str());
        tv.GetXaxis()->SetBinLabel(bin, name.c_str());
        chi.SetBinContent(bin, m.reduced); tv.SetBinContent(bin, m.tv);
      }
    }
  }

  void fraction(std::ostream& out, const char* name, long long n, long long d)
  {
    out << name << ": " << n << '/' << d;
    if (d) out << " (" << 100. * n / d << "%)";
    else out << " (undefined)";
    out << '\n';
  }
}

// Histogram production only. Use redrawVertexSelectionQA.C for visualization.
void plotVertexSelectionQA(const char* input, const char* outDir = "plots_zfirst")
{
  try
  {
    TH1::AddDirectory(false);
    TH1::StatOverflows(true);
    const std::string dir = outDir;
    gSystem->mkdir(dir.c_str(), true);
    const std::string outputName = dir + "/vertex_selection_histograms.root";
    if (!gSystem->AccessPathName(outputName.c_str()))
      throw std::runtime_error("Histogram output exists; use a new directory: " + dir);

    Book book;
    auto& mbdZ = book.h("mbd_z", "First finite crossing-0 MBD;z [cm];Events", 200, -50, 50);
    auto& finiteMbd = book.h("finite_mbd", ";Finite MBD vertices;Events", 11, -.5, 10.5);
    auto& beforeZ = book.h("before_z", "MBD accepted;Finite crossing-0 vertices before z cut;Events", 21, -.5, 20.5);
    auto& eligible = book.h("eligible", "MBD accepted;Crossing-0 vertices with |z| #leq 10 cm;Events", 21, -.5, 20.5);
    auto& within6 = book.h("within6", "MBD accepted;Eligible vertices within 6 cm;Events", 21, -.5, 20.5);
    auto& compareCount = book.h2("compare_counts", ";Before z cut;After z cut", 21, -.5, 20.5, 21, -.5, 20.5);
    auto& category = book.h("category", "MBD accepted;;Events", 4, -.5, 3.5);
    label(category, {"0 vertices", "1 vertex", "#geq2, same", "#geq2, different"});
    auto& acceptance = book.h("acceptance", "Distance only, #geq1 candidate;;Events", 4, -.5, 3.5);
    auto& acceptanceMulti = book.h("acceptance_multi", "Distance only, #geq2 candidates;;Events", 4, -.5, 3.5);
    for (auto* h : {&acceptance, &acceptanceMulti})
      label(*h, {"Neither", "Closest only", "Busiest only", "Both"});
    auto& ties = book.h("ties", "MBD accepted, #geq1 candidate;;Events", 2, -.5, 1.5);
    label(ties, {"Occupancy tie", "Distance tie"});
    auto& full = book.h("full_acceptance", "All eligible events;;Events", 4, -.5, 3.5);
    auto& fullMulti = book.h("full_acceptance_multi", "Multi-vertex events;;Events", 4, -.5, 3.5);
    for (auto* h : {&full, &fullMulti})
      label(*h, {"A: no #Deltaz cut", "B: no #Deltaz cut", "A: #leq6 cm", "B: #leq6 cm"});
    ChoicePlots all(book, "all"), multi(book, "multi");

    Shapes pre(book, "pre"), independentPre(book, "independent_pre");
    std::vector<Shapes> independent, common;
    for (double d : limits)
    {
      independent.emplace_back(book, cutKey("independent", d));
      common.emplace_back(book, cutKey("common", d));
    }
    std::array<TH2D*, 3> correlations{};
    for (std::size_t j = 0; j < samples.size(); ++j)
      correlations[j] = &book.h2(std::string("shape_corr_") + samples[j],
          ";|#Deltaz| [cm];Raw vertex tracks", 120, 0, 60, 201, -.5, 200.5);

    Counts c;
    Scan scan;
    const auto legacy = VertexQAStudy::read(input, [&](Row& r)
    {
      finiteMbd.Fill(*r.n_finite_mbd_vertices);
      if (*r.has_valid_mbd) mbdZ.Fill(*r.mbd_z);
      if (!*r.mbd_z_pass) return;
      const auto choice = VertexSelectionStudy::choose(*r.vertex_z, *r.vertex_ntracks, *r.mbd_z);
      const int n = choice.eligible;
      beforeZ.Fill(*r.n_eligible_vertices); eligible.Fill(n); within6.Fill(choice.within6);
      compareCount.Fill(*r.n_eligible_vertices, n);
      const bool same = choice.highest == choice.closest;
      category.Fill(n < 2 ? n : (same ? 2 : 3));
      if (!n) { ++c.none; return; }
      ++c.eligible;
      if (n == 1) ++c.single;
      else ++c.multi;
      c.agree += same; c.agreeMulti += n >= 2 && same;
      c.occTie += choice.highestTies > 1; c.dzTie += choice.closestTies > 1;
      if (choice.highestTies > 1) ties.Fill(0);
      if (choice.closestTies > 1) ties.Fill(1);
      const auto a = values(r, choice.highest), b = values(r, choice.closest);
      if (std::abs(a[0]) > 10. || std::abs(b[0]) > 10. ||
          a[2] > 20. || b[2] > 20. || a[3] < b[3] || a[2] < b[2])
        throw std::runtime_error("z-first ranking invariant");
      if (n >= 2)
      {
        c.noOccTieMulti += choice.highestTies == 1;
        c.agreeNoOccTieMulti += choice.highestTies == 1 && same;
        c.closestMaxMulti += a[3] == b[3];
      }
      const bool a6 = passesDistance(a[2], 6.), b6 = passesDistance(b[2], 6.);
      const bool an = a[3] > 0., bn = b[3] > 0.;
      const bool af = an && a6, bf = bn && b6;
      c.both6 += a6 && b6; c.onlyA6 += a6 && !b6;
      c.onlyB6 += !a6 && b6; c.neither6 += !a6 && !b6;
      c.bothFull += af && bf; c.onlyAFull += af && !bf;
      c.onlyBFull += !af && bf; c.neitherFull += !af && !bf;
      c.zeroA += !an; c.zeroB += !bn;
      const int outcome = 2 * a6 + b6;
      acceptance.Fill(outcome);
      if (n >= 2) acceptanceMulti.Fill(outcome);
      const bool passes[]{an, bn, af, bf};
      for (int j = 0; j < 4; ++j)
        if (passes[j]) { full.Fill(j); if (n >= 2) fullMulti.Fill(j); }

      all.add(a, b);
      if (an) scan.add(1, a[2]);
      if (bn) scan.add(2, b[2]);
      if (n == 1)
      {
        if (!an) return;
        pre.add(0, a); independentPre.add(0, a);
        correlations[0]->Fill(a[2], a[3]); scan.add(0, a[2]);
        for (std::size_t k = 0; k < limits.size(); ++k)
          if (passesDistance(a[2], limits[k]))
          {
            independent[k].add(0, a); common[k].add(0, a);
          }
        return;
      }
      multi.add(a, b);
      if (an) { independentPre.add(1, a); scan.add(3, a[2]); }
      if (bn) { independentPre.add(2, b); scan.add(4, b[2]); }
      if (an && bn)
      {
        pre.add(1, a); pre.add(2, b);
        correlations[1]->Fill(a[2], a[3]); correlations[2]->Fill(b[2], b[3]);
      }
      for (std::size_t k = 0; k < limits.size(); ++k)
      {
        const bool ap = an && passesDistance(a[2], limits[k]);
        const bool bp = bn && passesDistance(b[2], limits[k]);
        if (ap) independent[k].add(1, a);
        if (bp) independent[k].add(2, b);
        if (ap && bp) { common[k].add(1, a); common[k].add(2, b); }
      }
    });

    std::ofstream validation(dir + "/validation_summary.txt");
    if (!validation) throw std::runtime_error("Cannot write validation summary");
    legacy.print(std::cout); legacy.print(validation);
    validation.close();
    if (!legacy.ok()) throw std::runtime_error("Legacy v2 validation failed");
    if (c.none + c.single + c.multi != legacy.mbdAccepted ||
        c.single + c.multi != c.eligible || c.onlyA6 != 0 ||
        c.both6 + c.onlyB6 + c.neither6 != c.eligible ||
        scan.after.back() != scan.before ||
        pre.h[1][0]->GetEntries() != pre.h[2][0]->GetEntries())
      throw std::runtime_error("Derived study count invariant failed");

    std::ofstream report(dir + "/selection_summary.txt");
    if (!report) throw std::runtime_error("Cannot write selection summary");
    report << std::setprecision(10)
           << "Z-first A/B study, inclusive z <= 10 cm, diagnostic |dz| <= 6 cm\n"
           << "Original QA files: " << legacy.files << "\nQA entries: " << legacy.entries
           << "\nMBD accepted: " << legacy.mbdAccepted
           << "\nBefore z cut, eligible events: " << legacy.eligible
           << "\nBefore z cut, multi: " << legacy.multi << '\n';
    fraction(report, "No eligible vertex", c.none, legacy.mbdAccepted);
    fraction(report, "Single eligible vertex", c.single, legacy.mbdAccepted);
    fraction(report, "Multi eligible vertices", c.multi, legacy.mbdAccepted);
    fraction(report, "Multi fraction among eligible", c.multi, c.eligible);
    fraction(report, "A/B agreement, all", c.agree, c.eligible);
    fraction(report, "A/B agreement, multi", c.agreeMulti, c.multi);
    fraction(report, "A/B agreement, multi without occupancy ties", c.agreeNoOccTieMulti, c.noOccTieMulti);
    fraction(report, "Closest has maximum occupancy, multi", c.closestMaxMulti, c.multi);
    fraction(report, "Occupancy ties", c.occTie, c.eligible);
    fraction(report, "Distance ties", c.dzTie, c.eligible);
    report << "Selected zero occupancy A/B: " << c.zeroA << '/' << c.zeroB
           << "\nDistance only at 6 cm: both=" << c.both6 << " A only=" << c.onlyA6
           << " B only=" << c.onlyB6 << " neither=" << c.neither6
           << "\nFull acceptance at 6 cm: both=" << c.bothFull << " A only=" << c.onlyAFull
           << " B only=" << c.onlyBFull << " neither=" << c.neitherFull << '\n';
    for (int j = 0; j < 4; ++j)
    {
      const std::string name = full.GetXaxis()->GetBinLabel(j + 1);
      fraction(report, (name + ", all").c_str(), full.GetBinContent(j + 1), c.eligible);
      fraction(report, (name + ", multi").c_str(), fullMulti.GetBinContent(j + 1), c.multi);
      fraction(report, (name + ", MBD accepted").c_str(), full.GetBinContent(j + 1), legacy.mbdAccepted);
    }
    report << "Primary shape counts ref/A/B: " << pre.h[0][0]->GetEntries() << '/'
           << pre.h[1][0]->GetEntries() << '/' << pre.h[2][0]->GetEntries()
           << "\n6 cm independent shape counts ref/A/B: "
           << independent[at6].h[0][0]->GetEntries() << '/' << independent[at6].h[1][0]->GetEntries()
           << '/' << independent[at6].h[2][0]->GetEntries()
           << "\n6 cm common shape counts ref/A/B: "
           << common[at6].h[0][0]->GetEntries() << '/' << common[at6].h[1][0]->GetEntries()
           << '/' << common[at6].h[2][0]->GetEntries() << "\nStatus: PASS\n";
    report.close();

    std::ofstream csv(dir + "/shape_comparison.csv"), scanCsv(dir + "/delta_z_scan.csv");
    std::ofstream coverage(dir + "/histogram_coverage.csv");
    if (!csv || !scanCsv || !coverage) throw std::runtime_error("Cannot write CSV reports");
    csv << std::setprecision(15)
        << "sample_set,threshold_cm,observable,method,n_ref,n_selected,chi2,ndf,chi2_ndf,p_value,igood,valid,pooled_bins,tv,mean_ref,mean_selected,rms_ref,rms_selected,under_ref,over_ref,under_selected,over_selected\n";
    scanCsv << std::setprecision(15) << "threshold_cm,sample,before,after,efficiency\n";
    coverage << "histogram,entries,in_regular_bins,outside_regular_bins\n";

    TFile output(outputName.c_str(), "CREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot create " + outputName);
    Metric m;
    TTree metrics("shape_metrics", "Unweighted shape comparisons including flow bins");
    metrics.SetDirectory(nullptr);
#define M(field) metrics.Branch(#field, &m.field)
    M(sampleSet); M(observable); M(method); M(threshold); M(chi2); M(ndf); M(reduced);
    M(p); M(igood); M(valid); M(pooledBins); M(tv); M(nRef); M(nSelected); M(meanRef);
    M(meanSelected); M(rmsRef); M(rmsSelected); M(underRef); M(overRef);
    M(underSelected); M(overSelected);
#undef M
    auto summaryMetrics = [&](const Shapes& s, double d)
    {
      auto& chi = book.h("chi2_" + s.key, ";Observable / method;#chi^{2}/NDF", 8, -.5, 7.5);
      auto& tv = book.h("tv_" + s.key, ";Observable / method;Total variation distance", 8, -.5, 7.5);
      writeMetrics(s, d, m, metrics, csv, chi, tv);
    };
    summaryMetrics(pre, -1.);
    summaryMetrics(independentPre, -1.);
    for (std::size_t k = 0; k < limits.size(); ++k)
    {
      summaryMetrics(independent[k], limits[k]);
      summaryMetrics(common[k], limits[k]);
    }
    if (metrics.Write() <= 0) throw std::runtime_error("Failed writing metrics");

    for (std::size_t j = 0; j < scanNames.size(); ++j)
    {
      auto& h = book.h(std::string("scan_") + scanNames[j],
          ";Maximum |#Deltaz| [cm] (tested thresholds);Efficiency", limits.size(), -.5, limits.size() - .5);
      for (std::size_t k = 0; k < limits.size(); ++k)
      {
        h.GetXaxis()->SetBinLabel(k + 1, std::to_string(static_cast<int>(limits[k])).c_str());
        const double eff = scan.before[j] ? double(scan.after[k][j]) / scan.before[j] : -1.;
        h.SetBinContent(k + 1, eff);
        scanCsv << limits[k] << ',' << scanNames[j] << ',' << scan.before[j] << ','
                << scan.after[k][j] << ',' << eff << '\n';
      }
    }
    for (const auto& [name, h] : book.hist)
    {
      const auto* h2 = dynamic_cast<const TH2D*>(h.get());
      const double regular = h2 ? h2->Integral() : h->Integral();
      if (name.rfind("chi2_", 0) != 0 && name.rfind("tv_", 0) != 0 && name.rfind("scan_", 0) != 0)
        coverage << name << ',' << h->GetEntries() << ',' << regular << ','
                 << h->GetEntries() - regular << '\n';
      if (h->Write() <= 0) throw std::runtime_error("Failed writing " + name);
    }
    csv.close(); scanCsv.close(); coverage.close();
    if (!csv || !scanCsv || !coverage || !report || !validation)
      throw std::runtime_error("Report write error");
    // Write completion marker last; redraw refuses incomplete/legacy files.
    if (TParameter<int>("zfirst_study_version", 1).Write() <= 0)
      throw std::runtime_error("Failed writing completion marker");
    output.Close();
    if (output.TestBit(TFile::kWriteError)) throw std::runtime_error("ROOT output write error");
    std::cout << "Z-first study saved: " << outputName
              << "\nRun redrawVertexSelectionQA.C to generate figures.\n";
  }
  catch (const std::exception& e)
  {
    std::cerr << "plotVertexSelectionQA: " << e.what() << '\n';
    gSystem->Exit(1);
  }
}
