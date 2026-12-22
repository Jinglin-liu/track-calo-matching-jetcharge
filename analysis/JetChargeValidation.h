#pragma once
#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "JetChargeAnalysisConfig.h"
namespace Run25QA {
struct Validation {
  TTreeReader& reader;
  std::string cfg;
  Long64_t rows=0;
  Validation(TTreeReader& r,const std::string& config):reader(r),cfg(config) {}
  TTreeReaderValue<float> mbd_vertex_z{reader,"mbd_vertex_z"};
  TTreeReaderValue<float> track_vertex_z{reader,"track_vertex_z"};
  TTreeReaderValue<float> jet_vertex_z{reader,"jet_vertex_z"};
  TTreeReaderValue<bool> jet_vertex_direct{reader,"jet_vertex_direct"};
  TTreeReaderValue<float> jet_charge_kappa{reader,"jet_charge_kappa"};
  TTreeReaderValue<float> track_jet_match_r{reader,"track_jet_match_r"};
  TTreeReaderValue<int> require_vertex_membership_nominal{reader,"require_vertex_membership_nominal"};
  TTreeReaderValue<int> run{reader,"run"};
  TTreeReaderValue<int> event{reader,"event"};
  TTreeReaderValue<std::vector<float>> track_pt{reader,"track_pt"};
  TTreeReaderValue<std::vector<float>> track_eta{reader,"track_eta"};
  TTreeReaderValue<std::vector<float>> track_phi{reader,"track_phi"};
  TTreeReaderValue<std::vector<int>> track_charge{reader,"track_charge"};
  TTreeReaderValue<std::vector<int>> track_pass_c0{reader,"track_pass_c0"};
  TTreeReaderValue<std::vector<int>> track_pass_t1{reader,"track_pass_t1"};
  TTreeReaderValue<std::vector<int>> track_in_selected_vertex{reader,"track_in_selected_vertex"};
  TTreeReaderValue<std::vector<float>> track_dca_xy{reader,"track_dca_xy"};
  TTreeReaderValue<std::vector<float>> track_dca_z{reader,"track_dca_z"};
  TTreeReaderValue<std::vector<float>> track_quality{reader,"track_quality"};
  TTreeReaderValue<std::vector<int>> track_nmvtx{reader,"track_nmvtx"};
  TTreeReaderValue<std::vector<int>> track_nintt{reader,"track_nintt"};
  TTreeReaderValue<std::vector<int>> track_ntpc{reader,"track_ntpc"};
  TTreeReaderValue<std::vector<int>> track_crossing{reader,"track_crossing"};
  TTreeReaderValue<std::vector<float>> jet_pt{reader,"jet_pt"};
  TTreeReaderValue<std::vector<float>> jet_eta{reader,"jet_eta"};
  TTreeReaderValue<std::vector<float>> jet_phi{reader,"jet_phi"};
  TTreeReaderValue<std::vector<int>> jet_pass_analysis{reader,"jet_pass_analysis"};
  TTreeReaderValue<std::vector<float>> jet_emcal_frac{reader,"jet_emcal_frac"};
  TTreeReaderValue<std::vector<float>> jet_ihcal_frac{reader,"jet_ihcal_frac"};
  TTreeReaderValue<std::vector<float>> jet_ohcal_frac{reader,"jet_ohcal_frac"};
  TTreeReaderValue<std::vector<float>> jet_charge_nominal{reader,"jet_charge_nominal"};
  TTreeReaderValue<std::vector<unsigned>> jet_track_offset{reader,"jet_track_offset"};
  TTreeReaderValue<std::vector<unsigned>> jet_track_index{reader,"jet_track_index"};
  TTreeReaderValue<std::vector<float>> jet_track_delta_r{reader,"jet_track_delta_r"};
  TTreeReaderValue<int> n_eligible_track_vertices{reader,"n_eligible_track_vertices"};
  TTreeReaderValue<std::vector<int>> jet_n_matched_tracks{reader,"jet_n_matched_tracks"};
  static bool schema(TTree* tree) {
    for (const char* key : {"mbd_vertex_z",
        "track_vertex_z",
        "jet_vertex_z",
        "jet_vertex_direct",
        "jet_charge_kappa",
        "track_jet_match_r",
        "require_vertex_membership_nominal",
        "run",
        "event",
        "track_pt",
        "track_eta",
        "track_phi",
        "track_charge",
        "track_pass_c0",
        "track_pass_t1",
        "track_in_selected_vertex",
        "track_dca_xy",
        "track_dca_z",
        "track_quality",
        "track_nmvtx",
        "track_nintt",
        "track_ntpc",
        "track_crossing",
        "jet_pt",
        "jet_eta",
        "jet_phi",
        "jet_pass_analysis",
        "jet_emcal_frac",
        "jet_ihcal_frac",
        "jet_ohcal_frac",
        "jet_charge_nominal",
        "jet_track_offset",
        "jet_track_index",
        "jet_track_delta_r",
        "n_eligible_track_vertices",
        "jet_n_matched_tracks"}) {
      if (!tree->GetBranch(key)) { std::cerr<<"Missing "<<key<<std::endl; return false; }
    }
    return true;
  }
  int check(const char* path) {
  const bool c0 = cfg.find("C0=1") != std::string::npos;
  const bool t1 = cfg.find("T1=1") != std::string::npos;
  const bool fractions = cfg.find("fractions=1") != std::string::npos;
  const auto limit = cfg.find("dzMax=");
  if (limit == std::string::npos || (t1 && !c0)) return 1;
  const float dz = std::stof(cfg.substr(limit+6));
    ++rows;
    auto fail = [&](const char* why) {
      std::cerr << path << " row " << rows << " " << why << std::endl;
      return 1;
    };
    if (*n_eligible_track_vertices<1 || !std::isfinite(*jet_charge_kappa) || *jet_charge_kappa<0 ||
        !std::isfinite(*track_jet_match_r) || *track_jet_match_r<=0 ||
        (c0 && *require_vertex_membership_nominal!=1)) return fail("invalid configuration");
    if (*run<=0 || *event<0 || !(std::abs(*mbd_vertex_z)<=10) ||
        !(std::abs(*track_vertex_z)<=10) ||
        (dz>=0 && std::abs(double(*track_vertex_z)-*mbd_vertex_z)>dz+tolerance) ||
        !*jet_vertex_direct || !(std::abs(*jet_vertex_z-*mbd_vertex_z)<1e-4))
      return fail("event or vertex mismatch");
    if (jet_n_matched_tracks->size()!=jet_pt->size()) return fail("count length");
    const auto n=jet_pt->size(), m=track_pt->size();
    for (auto size : {track_eta->size(),track_phi->size(),track_charge->size(),
         track_pass_c0->size(),track_pass_t1->size(),track_in_selected_vertex->size(),
         track_dca_xy->size(),track_dca_z->size(),track_quality->size(),track_crossing->size(),
         track_nmvtx->size(),track_nintt->size(),track_ntpc->size()})
      if (size!=m) return fail("track lengths");
    for (auto size : {jet_eta->size(),jet_phi->size(),jet_pass_analysis->size(),
         jet_charge_nominal->size(),jet_emcal_frac->size(),jet_ihcal_frac->size(),jet_ohcal_frac->size()})
      if (size!=n) return fail("jet lengths");
    if (jet_track_offset->size()!=n+1 || jet_track_offset->front()!=0 ||
        jet_track_offset->back()!=jet_track_index->size() ||
        !std::is_sorted(jet_track_offset->begin(),jet_track_offset->end()) ||
        jet_track_index->size()!=jet_track_delta_r->size()) return fail("offsets");
    std::vector<int> owner(m,-1);
    for (size_t j=0;j<n;++j)
    {
      const float em=jet_emcal_frac->at(j), ih=jet_ihcal_frac->at(j), oh=jet_ohcal_frac->at(j);
      bool pass=jet_pt->at(j)>=10 && std::abs(jet_eta->at(j))<=.7f &&
        (!fractions || (em>.1f && em<.9f && std::isfinite(ih) && ih<.5f && oh>.1f && oh<.9f));
      if (pass!=jet_pass_analysis->at(j)) return fail("jet selection");
      if (jet_track_offset->at(j+1)-jet_track_offset->at(j)!=unsigned(jet_n_matched_tracks->at(j)))
        return fail("match count");
      double sum=0;
      for (auto k=jet_track_offset->at(j);k<jet_track_offset->at(j+1);++k)
      {
        auto i=jet_track_index->at(k);
        if (!pass || i>=m || owner[i]!=-1) return fail("invalid match");
        owner[i]=int(j);
        const double dr=std::hypot(track_eta->at(i)-jet_eta->at(j),
          std::remainder(track_phi->at(i)-jet_phi->at(j),2*std::acos(-1.)));
        if (!(std::abs(dr-jet_track_delta_r->at(k))<tolerance)) return fail("delta R");
        if (!*require_vertex_membership_nominal || track_in_selected_vertex->at(i)==1)
          sum+=track_charge->at(i)*std::pow(double(track_pt->at(i)),*jet_charge_kappa);
      }
      const double q=sum/std::pow(double(jet_pt->at(j)),*jet_charge_kappa);
      if (!(std::abs(q-jet_charge_nominal->at(j))<tolerance*(1+std::abs(q)))) return fail("charge");
    }
    for (size_t i=0;i<m;++i)
    {
      bool pass=track_in_selected_vertex->at(i)==1 && track_crossing->at(i)==0 &&
        std::abs(track_dca_xy->at(i))<=.5f && std::abs(track_dca_z->at(i))<=.2f &&
        track_nintt->at(i)>=1 && track_nmvtx->at(i)>=2 && track_ntpc->at(i)>=25 &&
        track_quality->at(i)<10 && track_pt->at(i)>.5f;
      const int kept=track_pass_t1->at(i);
      if (track_pass_c0->at(i)!=(c0 ? int(pass) : -1) ||
          (t1 ? (kept<0 || kept>int(pass)) : kept!=-1)) return fail("track selection");
      int best=-1;
      double distance=*track_jet_match_r;
      if ((!c0 || pass) && (!t1 || kept))
        for (size_t j=0;j<n;++j) if (jet_pass_analysis->at(j))
        {
          double d=std::hypot(track_eta->at(i)-jet_eta->at(j),
            std::remainder(track_phi->at(i)-jet_phi->at(j),2*std::acos(-1.)));
          if (d<distance) { best=int(j); distance=d; }
        }
      if (owner[i]!=best) return fail("nearest jet assignment");
    }
    return 0;
  }
};
}
