#ifndef STUDIES_VERTEXSELECTIONQAREADER_H
#define STUDIES_VERTEXSELECTIONQAREADER_H

#include <TChain.h>
#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include <cmath>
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
    VALUE(int, highest_within_6cm_index);
    VALUE(int, n_highest_ties);
    VALUE(int, n_closest_ties);
    VALUE(int, same_vertex);
    VALUE(int, highest_occupancy_pass_6cm);
    VALUE(int, closest_mbd_pass_6cm);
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
      return OK(run) && OK(event) && OK(mbd_z) && OK(mbd_crossing) &&
          OK(n_finite_mbd_vertices) && OK(n_crossing0_mbd_vertices) &&
          OK(has_valid_mbd) && OK(mbd_z_pass) && OK(n_tracking_vertices) &&
          OK(n_crossing0_vertices) && OK(n_eligible_vertices) &&
          OK(n_vertices_within_6cm) && OK(highest_occupancy_index) &&
          OK(closest_mbd_index) && OK(highest_within_6cm_index) &&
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
      const int valid = *n_finite_mbd_vertices == 1;
      const double mbd = *mbd_z;
      const bool pass = valid && std::isfinite(mbd) && std::abs(mbd) < 10.;
      if (*run < 0 || *event < 0) return "missing event identifier";
      if (*n_finite_mbd_vertices < 0 || *n_crossing0_mbd_vertices < 0 ||
          *n_crossing0_mbd_vertices > *n_finite_mbd_vertices ||
          *has_valid_mbd != valid || *mbd_z_pass != static_cast<int>(pass) ||
          (valid ? !std::isfinite(mbd) : !std::isnan(mbd)))
        return "MBD flags";
      if (valid && *n_crossing0_mbd_vertices != (*mbd_crossing == 0))
        return "MBD crossing count";
      if (n < 0 || n > *n_crossing0_vertices ||
          *n_crossing0_vertices > *n_tracking_vertices)
        return "tracking counts";
      const auto size = static_cast<std::size_t>(n);
      if (vertex_key->size() != size || vertex_id->size() != size ||
          vertex_ntracks->size() != size || vertex_z->size() != size ||
          vertex_delta_z->size() != size || vertex_abs_delta_z->size() != size ||
          vertex_within_6cm->size() != size)
        return "candidate vector sizes";

      int highest = -1, closest = -1, within = -1;
      int n6 = 0, highestTies = 0, closestTies = 0;
      for (int i = 0; i < n; ++i)
      {
        const double z = (*vertex_z)[i];
        const double dz = z - mbd;
        if (!std::isfinite(z) || std::abs(z) >= 10.)
          return "candidate z eligibility";
        if (i > 0 && (*vertex_key)[i] <= (*vertex_key)[i - 1])
          return "candidate map-key ordering";
        if (valid)
        {
          if (std::abs((*vertex_delta_z)[i] - dz) > 1e-9 ||
              std::abs((*vertex_abs_delta_z)[i] - std::abs(dz)) > 1e-9 ||
              !std::isfinite((*vertex_delta_z)[i]) ||
              !std::isfinite((*vertex_abs_delta_z)[i]) ||
              (*vertex_within_6cm)[i] != (std::abs(dz) < 6.))
            return "candidate MBD distance";
        }
        else if (!std::isnan((*vertex_delta_z)[i]) ||
                 !std::isnan((*vertex_abs_delta_z)[i]) ||
                 (*vertex_within_6cm)[i] != -1)
          return "missing MBD sentinels";
        if (!pass) continue;

        // Independently reconstruct the expected choices from the saved arrays.
        if (highest < 0 || (*vertex_ntracks)[i] > (*vertex_ntracks)[highest])
          highest = i;
        if (closest < 0 || std::abs(dz) < std::abs((*vertex_z)[closest] - mbd))
          closest = i;
        if (std::abs(dz) < 6.)
        {
          ++n6;
          if (within < 0 || (*vertex_ntracks)[i] > (*vertex_ntracks)[within])
            within = i;
        }
      }
      if (highest >= 0)
        for (int i = 0; i < n; ++i)
        {
          highestTies += ((*vertex_ntracks)[i] == (*vertex_ntracks)[highest]);
          closestTies += (std::abs((*vertex_z)[i] - mbd) ==
                          std::abs((*vertex_z)[closest] - mbd));
        }

      if (*highest_occupancy_index != highest || *closest_mbd_index != closest ||
          *highest_within_6cm_index != within ||
          *n_vertices_within_6cm != (pass ? n6 : -1) ||
          *n_highest_ties != highestTies || *n_closest_ties != closestTies)
        return "choice/ranking/ties";
      if (*same_vertex != (highest >= 0 ? (highest == closest ? 1 : 0) : -1) ||
          *highest_occupancy_pass_6cm != (highest >= 0 ? (*vertex_within_6cm)[highest] : -1) ||
          *closest_mbd_pass_6cm != (closest >= 0 ? (*vertex_within_6cm)[closest] : -1))
        return "choice acceptance flags";
      return "";
    }
  };

  struct Summary
  {
    long long entries = 0, failures = 0, expected = 0;
    long long mbdValid = 0, mbdAccepted = 0, ambiguousMbd = 0, nonzeroCrossing = 0;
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
      ambiguousMbd += *r.n_finite_mbd_vertices > 1;
      nonzeroCrossing += *r.has_valid_mbd && *r.mbd_crossing != 0;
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
      busiestWithin6Differs += *r.highest_within_6cm_index >= 0 &&
          *r.highest_within_6cm_index != *r.closest_mbd_index;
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
      out << "Unique finite MBD vertices: " << mbdValid
          << "\nAmbiguous finite MBD vertices: " << ambiguousMbd
          << "\nUnique finite MBD with crossing != 0: " << nonzeroCrossing
          << "\nMBD |z| < 10 cm events: " << mbdAccepted
          << "\nMBD accepted, 0 eligible vertices: " << mbdAccepted - eligible
          << "\nMBD accepted, exactly 1 eligible vertex: " << eligible - multi
          << "\nMBD accepted, >=2 eligible vertices: " << multi << '\n';
      fraction("Agreement, all events with >=1 eligible vertex", agree, eligible);
      fraction("Agreement, events with >=2 eligible vertices", agreeMulti, multi);
      fraction("Highest-occupancy exact ties", highestTies, eligible);
      fraction("Closest-MBD exact ties", closestTies, eligible);
      fraction("Highest occupancy passes |dz| < 6, all eligible", highPass, eligible);
      fraction("Closest MBD passes |dz| < 6, all eligible", closePass, eligible);
      fraction("Highest occupancy passes |dz| < 6, multi", highPassMulti, multi);
      fraction("Closest MBD passes |dz| < 6, multi", closePassMulti, multi);
      out << "Both pass: " << bothPass << "\nClosest only passes: " << closeOnly
          << "\nHighest only passes (must be 0): " << highOnly
          << "\nNeither passes: " << neitherPass
          << "\nBusiest within 6 cm differs from closest: " << busiestWithin6Differs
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
      if (!tree)
      {
        std::cerr << "Missing/unreadable QA tree: " << path << '\n';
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
