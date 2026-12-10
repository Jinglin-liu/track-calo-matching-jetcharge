#ifndef STUDIES_VERTEXSELECTIONQAREADER_H
#define STUDIES_VERTEXSELECTIONQAREADER_H

#include <TChain.h>
#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <cstdint>
#include <iostream>
#include <limits>
#include <memory>
#include <glob.h>
#include <string>
#include <vector>

namespace VertexQAStudy
{
  // Shared I/O and independent checks used by both plotting and validation.
  // Use a fresh directory/glob for each production and group; do not mix
  // outputs from repeated campaigns.
  struct Row
  {
    explicit Row(TTreeReader& r) : reader(r) {}
    TTreeReader& reader;

#define VALUE(type, name) TTreeReaderValue<type> name{reader, #name}
    VALUE(int, vertex_qa_version);
    VALUE(int, tpc_conditions_available);
    VALUE(int, tpc_gain_ok);
    VALUE(int, tpc_field_ok);
    VALUE(std::vector<unsigned int>, finite_mbd_key);
    VALUE(std::vector<double>, finite_mbd_z);
    VALUE(std::vector<int>, finite_mbd_crossing);
    VALUE(int, run);
    VALUE(int, event);
    VALUE(double, mbd_z);
    VALUE(int, mbd_crossing);
    VALUE(int, n_finite_mbd_vertices);
    VALUE(int, n_crossing0_mbd_vertices);
    VALUE(int, has_valid_mbd);
    VALUE(int, mbd_z_pass);
    VALUE(int, n_tracking_vertices);
    VALUE(int, n_crossing0_vertices);
    VALUE(int, n_eligible_vertices);
    VALUE(int, n_vertices_within_6cm);
    VALUE(int, highest_occupancy_index);
    VALUE(int, closest_mbd_index);
    VALUE(int, busiest_near_mbd_index);
    VALUE(int, n_highest_ties);
    VALUE(int, n_closest_ties);
    VALUE(int, same_vertex);
    VALUE(int, highest_occupancy_pass_6cm);
    VALUE(int, closest_mbd_pass_6cm);
    VALUE(int, highest_occupancy_accept);
    VALUE(int, closest_mbd_accept);
    VALUE(int, busiest_near_mbd_accept);
    VALUE(std::vector<unsigned int>, vertex_key);
    VALUE(std::vector<unsigned int>, vertex_id);
    VALUE(std::vector<unsigned int>, vertex_ntracks);
    VALUE(std::vector<double>, vertex_z);
    VALUE(std::vector<double>, vertex_delta_z);
    VALUE(std::vector<double>, vertex_abs_delta_z);
    VALUE(std::vector<int>, vertex_within_6cm);
#undef VALUE

    bool ready()
    {
      // Next() sets up the proxies. Check before dereferencing a branch.
#define OK(name) (name.GetSetupStatus() >= 0)
      return OK(vertex_qa_version) && OK(tpc_conditions_available) &&
          OK(tpc_gain_ok) && OK(tpc_field_ok) &&
          OK(finite_mbd_key) && OK(finite_mbd_z) && OK(finite_mbd_crossing) &&
          OK(highest_occupancy_accept) && OK(closest_mbd_accept) &&
          OK(busiest_near_mbd_accept) && OK(run) && OK(event) && OK(mbd_z) && OK(mbd_crossing) &&
          OK(n_finite_mbd_vertices) && OK(n_crossing0_mbd_vertices) &&
          OK(has_valid_mbd) && OK(mbd_z_pass) && OK(n_tracking_vertices) &&
          OK(n_crossing0_vertices) && OK(n_eligible_vertices) &&
          OK(n_vertices_within_6cm) && OK(highest_occupancy_index) &&
          OK(closest_mbd_index) && OK(busiest_near_mbd_index) &&
          OK(n_highest_ties) && OK(n_closest_ties) && OK(same_vertex) &&
          OK(highest_occupancy_pass_6cm) && OK(closest_mbd_pass_6cm) &&
          OK(vertex_key) && OK(vertex_id) && OK(vertex_ntracks) &&
          OK(vertex_z) && OK(vertex_delta_z) && OK(vertex_abs_delta_z) &&
          OK(vertex_within_6cm);
#undef OK
    }

    std::string validate()
    {
      const int n = *n_eligible_vertices;
      if (*vertex_qa_version != 2) return "unsupported QA schema";
      if (*tpc_conditions_available != 0 && *tpc_conditions_available != 1)
        return "TPC conditions flag";
      if (*tpc_conditions_available ?
          (*tpc_gain_ok != 1 || *tpc_field_ok != 1) :
          (*tpc_gain_ok != -1 || *tpc_field_ok != -1))
        return "TPC conditions veto/sentinels";
      if (*run < 0 || *event < 0) return "missing event identifier";
      const double mbd = *mbd_z;
      const auto nm = finite_mbd_z->size();
      if (finite_mbd_key->size() != nm || finite_mbd_crossing->size() != nm ||
          *n_finite_mbd_vertices != static_cast<int>(nm))
        return "MBD candidate vector sizes";
      int first = -1, n0 = 0;
      for (std::size_t i = 0; i < nm; ++i)
      {
        if (!std::isfinite((*finite_mbd_z)[i]) ||
            (i && (*finite_mbd_key)[i] <= (*finite_mbd_key)[i-1]))
          return "finite MBD candidates/order";
        if ((*finite_mbd_crossing)[i] != 0) continue;
        ++n0;
        if (first < 0) first = static_cast<int>(i);
      }
      const bool valid = first >= 0;
      const bool pass = valid && std::abs((*finite_mbd_z)[first]) <= 10.;
      if (*n_crossing0_mbd_vertices != n0 ||
          *has_valid_mbd != static_cast<int>(valid) || *mbd_z_pass != static_cast<int>(pass) ||
          (valid ? (mbd != (*finite_mbd_z)[first] || *mbd_crossing != 0)
                 : (!std::isnan(mbd) || *mbd_crossing != -1)))
        return "first crossing-0 MBD reference/flags";
      if (n < 0 || n != *n_crossing0_vertices || n > *n_tracking_vertices)
        return "tracking counts";
      const auto size = static_cast<std::size_t>(n);
      if (vertex_key->size() != size || vertex_id->size() != size ||
          vertex_ntracks->size() != size || vertex_z->size() != size ||
          vertex_delta_z->size() != size || vertex_abs_delta_z->size() != size ||
          vertex_within_6cm->size() != size)
        return "candidate vector sizes";

      int n6 = 0;
      for (int i = 0; i < n; ++i)
      {
        const double z = (*vertex_z)[i], dz = z - mbd;
        if (!std::isfinite(z)) return "candidate z eligibility";
        if (i > 0 && (*vertex_key)[i] <= (*vertex_key)[i - 1])
          return "candidate map-key ordering";
        if (valid)
        {
          if (std::abs((*vertex_delta_z)[i] - dz) > 1e-9 ||
              std::abs((*vertex_abs_delta_z)[i] - std::abs(dz)) > 1e-9 ||
              !std::isfinite((*vertex_delta_z)[i]) ||
              !std::isfinite((*vertex_abs_delta_z)[i]) ||
              (*vertex_within_6cm)[i] != (std::abs(dz) <= 6.))
            return "candidate MBD distance";
        }
        else if (!std::isnan((*vertex_delta_z)[i]) ||
                 !std::isnan((*vertex_abs_delta_z)[i]) ||
                 (*vertex_within_6cm)[i] != -1)
          return "missing MBD sentinels";
        if (pass && std::abs(dz) <= 6.) ++n6;
      }

      int highest = -1, closest = -1, near = -1;
      int highestTies = 0, closestTies = 0;
      auto distance = [&](int i) { return std::abs((*vertex_z)[i] - mbd); };
      auto earlier = [&](int a, int b)
      {
        if ((*vertex_z)[a] != (*vertex_z)[b]) return (*vertex_z)[a] < (*vertex_z)[b];
        return a < b;
      };
      // Independent score comparison with explicit secondary tie rules.
      if (pass && n > 0)
      {
        std::vector<int> order(size);
        std::iota(order.begin(), order.end(), 0);
        highest = *std::min_element(order.begin(), order.end(), [&](int a, int b)
        {
          if ((*vertex_ntracks)[a] != (*vertex_ntracks)[b])
            return (*vertex_ntracks)[a] > (*vertex_ntracks)[b];
          return earlier(a,b);
        });
        closest = *std::min_element(order.begin(), order.end(), [&](int a, int b)
        {
          if (distance(a) != distance(b)) return distance(a) < distance(b);
          return earlier(a,b);
        });
        near = closest;
        for (int i = 0; i < n; ++i)
        {
          highestTies += ((*vertex_ntracks)[i] == (*vertex_ntracks)[highest]);
          closestTies += (distance(i) == distance(closest));
          if (distance(i) <= 6. &&
              ((*vertex_ntracks)[i] > (*vertex_ntracks)[near] ||
               ((*vertex_ntracks)[i] == (*vertex_ntracks)[near] && near != closest && earlier(i,near))))
            near = i;
        }
      }
      auto accept = [&](int i, bool requireDistance)
      {
        if (i < 0) return -1;
        return static_cast<int>((*vertex_ntracks)[i] > 0 &&
            std::abs((*vertex_z)[i]) <= 10. && (!requireDistance || distance(i) <= 6.));
      };
      if (*highest_occupancy_index != highest || *closest_mbd_index != closest ||
          *busiest_near_mbd_index != near ||
          *n_vertices_within_6cm != (pass ? n6 : -1) ||
          *n_highest_ties != highestTies || *n_closest_ties != closestTies)
        return "choice/ranking/ties";
      if (*same_vertex != (highest >= 0 ? (highest == closest ? 1 : 0) : -1) ||
          *highest_occupancy_pass_6cm != (highest >= 0 ? (*vertex_within_6cm)[highest] : -1) ||
          *closest_mbd_pass_6cm != (closest >= 0 ? (*vertex_within_6cm)[closest] : -1) ||
          *highest_occupancy_accept != accept(highest,false) ||
          *closest_mbd_accept != accept(closest,true) ||
          *busiest_near_mbd_accept != accept(near,true))
        return "choice acceptance flags";
      return "";
    }
  };

  struct Summary
  {
    long long entries = 0, failures = 0, expected = 0;
    long long mbdValid = 0, mbdAccepted = 0, multipleMbd = 0, noCrossing0Mbd = 0;
    long long tpcUnavailable = 0, multipleCrossing0Mbd = 0, equalZ = 0;
    long long highAccept = 0, closeAccept = 0, nearAccept = 0, highAccept6 = 0;
    long long highAcceptMulti = 0, closeAcceptMulti = 0, nearAcceptMulti = 0;
    long long nearAgree = 0, nearAgreeMulti = 0, nearOnly = 0, closeOnlyNear = 0;
    long long aOnly = 0, bOnly = 0, bothAB = 0, bothBC = 0, sameBC = 0;
    long long multiNoOccupancyTie = 0, multiNoOccupancyTieAgree = 0, multiClosestMaxOccupancy = 0;
    long long highZero = 0, closeZero = 0, nearZero = 0;
    long long highOutsideZ = 0, closeOutsideZ = 0, nearOutsideZ = 0;
    long long eligible = 0, multi = 0, agree = 0, agreeMulti = 0;
    long long highestTies = 0, closestTies = 0, highPass = 0, closePass = 0;
    long long highPassMulti = 0, closePassMulti = 0;
    long long bothPass = 0, closeOnly = 0, highOnly = 0, neitherPass = 0;
    long long busiestWithin6Differs = 0;
    int files = 0;
    bool ioError = false;

    void fill(Row& r)
    {
      mbdValid += *r.has_valid_mbd;
      multipleMbd += *r.n_finite_mbd_vertices > 1;
      multipleCrossing0Mbd += *r.n_crossing0_mbd_vertices > 1;
      noCrossing0Mbd += *r.n_finite_mbd_vertices > 0 && !*r.has_valid_mbd;
      tpcUnavailable += !*r.tpc_conditions_available;
      if (!*r.mbd_z_pass) return;
      ++mbdAccepted;
      if (*r.n_eligible_vertices == 0) return;
      ++eligible;
      const bool multiple = *r.n_eligible_vertices >= 2;
      multi += multiple;
      agree += *r.same_vertex;
      agreeMulti += multiple && *r.same_vertex;
      highestTies += *r.n_highest_ties > 1;
      closestTies += *r.n_closest_ties > 1;
      const bool high = *r.highest_occupancy_pass_6cm == 1;
      const bool close = *r.closest_mbd_pass_6cm == 1;
      highPass += high;
      closePass += close;
      highPassMulti += multiple && high;
      closePassMulti += multiple && close;
      bothPass += high && close;
      closeOnly += !high && close;
      highOnly += high && !close;
      neitherPass += !high && !close;
      const bool a = *r.highest_occupancy_accept == 1;
      const bool b = *r.closest_mbd_accept == 1;
      const bool c = *r.busiest_near_mbd_accept == 1;
      highAccept += a; closeAccept += b; nearAccept += c;
      aOnly += a && !b; bOnly += b && !a; bothAB += a && b;
      bothBC += b && c;
      highAccept6 += a && high;
      highAcceptMulti += multiple && a;
      closeAcceptMulti += multiple && b;
      nearAcceptMulti += multiple && c;
      const bool sameNear = *r.busiest_near_mbd_index == *r.closest_mbd_index;
      nearAgree += sameNear;
      sameBC += b && c && sameNear;
      nearAgreeMulti += multiple && sameNear;
      nearOnly += c && !b;
      closeOnlyNear += b && !c;
      busiestWithin6Differs += !sameNear;
      const int h = *r.highest_occupancy_index, k = *r.closest_mbd_index, j = *r.busiest_near_mbd_index;
      if (multiple)
      {
        multiNoOccupancyTie += *r.n_highest_ties == 1;
        multiNoOccupancyTieAgree += *r.n_highest_ties == 1 && *r.same_vertex;
        multiClosestMaxOccupancy += (*r.vertex_ntracks)[h] == (*r.vertex_ntracks)[k];
      }
      highZero += (*r.vertex_ntracks)[h] == 0;
      closeZero += (*r.vertex_ntracks)[k] == 0;
      nearZero += (*r.vertex_ntracks)[j] == 0;
      highOutsideZ += std::abs((*r.vertex_z)[h]) > 10.;
      closeOutsideZ += std::abs((*r.vertex_z)[k]) > 10.;
      nearOutsideZ += std::abs((*r.vertex_z)[j]) > 10.;
      auto zs = *r.vertex_z;
      std::sort(zs.begin(), zs.end());
      equalZ += std::adjacent_find(zs.begin(), zs.end()) != zs.end();
    }

    bool ok() const
    {
      return !ioError && files > 0 && entries > 0 && entries == expected &&
          failures == 0 && highOnly == 0;
    }

    void print(std::ostream& out) const
    {
      auto fraction = [&](const char* label, long long num, long long den)
      {
        out << label << ": " << num << "/" << den;
        if (den) out << " (" << 100. * num / den << "%)";
        else out << " (undefined)";
        out << '\n';
      };
      out << "Input files: " << files << "\nExpected entries: " << expected
          << "\nRead entries: " << entries << "\nValidation failures: " << failures
          << "\nI/O or schema error: " << ioError << '\n';
      out << "TPC conditions unavailable among QA rows: " << tpcUnavailable
          << "\nEvents with finite crossing-0 MBD reference: " << mbdValid
          << "\nMultiple finite MBD vertices: " << multipleMbd
          << "\nMultiple finite crossing-0 MBD vertices: " << multipleCrossing0Mbd
          << "\nFinite MBD but no crossing-0 reference: " << noCrossing0Mbd
          << "\nMBD |z| <= 10 cm events: " << mbdAccepted
          << "\nMBD accepted, 0 eligible vertices: " << mbdAccepted - eligible
          << "\nMBD accepted, exactly 1 eligible vertex: " << eligible - multi
          << "\nMBD accepted, >=2 eligible vertices: " << multi << '\n';
      fraction("Agreement, all events with >=1 eligible vertex", agree, eligible);
      fraction("Agreement, events with >=2 eligible vertices", agreeMulti, multi);
      fraction("Highest-occupancy exact ties", highestTies, eligible);
      fraction("Closest-MBD exact ties", closestTies, eligible);
      fraction("Highest occupancy passes |dz| <= 6, all eligible", highPass, eligible);
      fraction("Closest MBD passes |dz| <= 6, all eligible", closePass, eligible);
      fraction("Highest occupancy passes |dz| <= 6, multi", highPassMulti, multi);
      fraction("Closest MBD passes |dz| <= 6, multi", closePassMulti, multi);
      out << "Distance-only outcomes (before occupancy and z cuts):\nBoth pass: " << bothPass << "\nClosest only passes: " << closeOnly
          << "\nHighest only passes (must be 0): " << highOnly
          << "\nNeither passes: " << neitherPass
          << "\nBusiest-near-MBD differs from closest: " << busiestWithin6Differs
          << "\nEvents with equal tracking z (secondary map-order rule): " << equalZ << '\n';
      fraction("C vs B agreement, all", nearAgree, eligible);
      fraction("C vs B agreement, multi", nearAgreeMulti, multi);
      fraction("A vs B agreement, multi without highest-occupancy ties",
               multiNoOccupancyTieAgree, multiNoOccupancyTie);
      fraction("Closest has maximum raw occupancy (tie-independent), multi",
               multiClosestMaxOccupancy, multi);
      fraction("C vs B agreement on common fully accepted events", sameBC, bothBC);
      fraction("A accepts (nonempty, |z|<=10; no distance cut)", highAccept, eligible);
      fraction("A accepts with additional |dz|<=6 (symmetric diagnostic)", highAccept6, eligible);
      fraction("B accepts (nonempty, |z|<=10, |dz|<=6)", closeAccept, eligible);
      fraction("C accepts (nonempty, |z|<=10, |dz|<=6)", nearAccept, eligible);
      fraction("A accepts, multi", highAcceptMulti, multi);
      fraction("B accepts, multi", closeAcceptMulti, multi);
      fraction("C accepts, multi", nearAcceptMulti, multi);
      fraction("A accepts / MBD-accepted events", highAccept, mbdAccepted);
      fraction("B accepts / MBD-accepted events", closeAccept, mbdAccepted);
      fraction("C accepts / MBD-accepted events", nearAccept, mbdAccepted);
      out << "Full acceptance A/B: both=" << bothAB << " A only=" << aOnly
          << " B only=" << bOnly << " neither=" << eligible - bothAB - aOnly - bOnly << '\n';
      out << "C only accepts vs B: " << nearOnly
          << "\nB only accepts vs C: " << closeOnlyNear
          << "\nSelected zero occupancy A/B/C: " << highZero << '/' << closeZero << '/' << nearZero
          << "\nSelected outside tracking z A/B/C: " << highOutsideZ << '/' << closeOutsideZ << '/' << nearOutsideZ
          << "\nStatus: " << (ok() ? "PASS" : "FAIL") << '\n';
    }
  };

  template<class Callback>
  Summary read(const char* input, Callback callback)
  {
    Summary result;
    TChain chain("VertexSelectionQATree");
    // Expand local SDCC paths explicitly. TChain wildcard expansion alone
    // may skip an unreadable or wrong-tree file without an obvious failure.
    glob_t matches{};
    if (glob(input, 0, nullptr, &matches) != 0)
    {
      globfree(&matches);
      result.ioError = true;
      std::cerr << "No matching QA files: " << input << '\n';
      return result;
    }
    std::vector<std::string> files;
    for (std::size_t i = 0; i < matches.gl_pathc; ++i)
      files.emplace_back(matches.gl_pathv[i]);
    globfree(&matches);

    for (const auto& path : files)
    {
      std::unique_ptr<TFile> file(TFile::Open(path.c_str(), "READ"));
      auto* tree = file && !file->IsZombie()
          ? dynamic_cast<TTree*>(file->Get("VertexSelectionQATree")) : nullptr;
      if (!tree || !tree->GetBranch("vertex_qa_version") ||
          !tree->GetBranch("busiest_near_mbd_accept") || !tree->GetBranch("tpc_gain_ok"))
      {
        std::cerr << "Missing/unreadable or pre-v2 QA tree (regenerate in fresh directory): " << path << '\n';
        result.ioError = true;
        return result;
      }
      ++result.files;
      const auto entries = tree->GetEntries();
      result.expected += entries;
      file.reset();

      // Empty trees are legitimate per-job outcomes, but need not be chained.
      if (entries > 0 && chain.Add(path.c_str(), entries) != 1)
      {
        std::cerr << "Could not add QA file: " << path << '\n';
        result.ioError = true;
        return result;
      }
    }
    if (result.files <= 0 || result.expected <= 0 ||
        chain.GetEntries() != result.expected)
    {
      result.ioError = true;
      std::cerr << "No QA entries or incomplete chain for input: " << input << '\n';
      return result;
    }

    TTreeReader reader(&chain);
    Row row(reader);
    while (reader.Next())
    {
      ++result.entries;
      if (!row.ready())
      {
        result.ioError = true;
        std::cerr << "QA branch setup failed\n";
        break;
      }
      const auto error = row.validate();
      if (!error.empty())
      {
        if (++result.failures <= 10)
          std::cerr << "QA error at run/event " << *row.run << '/' << *row.event
                    << ": " << error << '\n';
        continue;
      }
      result.fill(row);
      callback(row);
    }
    if (result.entries != result.expected) result.ioError = true;
    return result;
  }
}

#endif
