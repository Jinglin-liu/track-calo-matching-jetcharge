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

// One production file per call, including valid zero-entry segments.
int validateJetChargeTree(const char* path)
{
  TFile file(path);
  auto* tree = dynamic_cast<TTree*>(file.Get("JetChargeTree"));
  auto* settings = file.Get("JetChargeSelection");
  if (!tree || !settings || file.TestBit(TFile::kRecovered)) return 1;
  const std::string cfg = settings->GetTitle();
  const bool c0 = cfg.find("C0=1") != std::string::npos;
  const bool t1 = cfg.find("T1=1") != std::string::npos;
  const bool fractions = cfg.find("fractions=1") != std::string::npos;
  const auto limit = cfg.find("dzMax=");
  if (limit == std::string::npos || (t1 && !c0)) return 1;
  const float dz = std::stof(cfg.substr(limit+6));
  TTreeReader reader(tree);
#define FIELD(type,name) if (!tree->GetBranch(#name)) return 1; TTreeReaderValue<type> name(reader,#name)
#define V(type,name) FIELD(std::vector<type>,name)
  FIELD(float,mbd_vertex_z); FIELD(float,track_vertex_z); FIELD(float,jet_vertex_z);
  FIELD(bool,jet_vertex_direct); FIELD(float,jet_charge_kappa); FIELD(float,track_jet_match_r);
  FIELD(int,require_vertex_membership_nominal);
  FIELD(int,run); FIELD(int,event);
  V(float,track_pt); V(float,track_eta); V(float,track_phi); V(int,track_charge);
  V(int,track_pass_c0); V(int,track_pass_t1); V(int,track_in_selected_vertex);
  V(float,track_dca_xy); V(float,track_dca_z); V(float,track_quality);
  V(int,track_nmvtx); V(int,track_nintt); V(int,track_ntpc); V(int,track_crossing);
  V(float,jet_pt); V(float,jet_eta); V(float,jet_phi); V(int,jet_pass_analysis);
  V(float,jet_emcal_frac); V(float,jet_ihcal_frac); V(float,jet_ohcal_frac);
  V(float,jet_charge_nominal); V(unsigned,jet_track_offset); V(unsigned,jet_track_index);
  V(float,jet_track_delta_r);
#undef FIELD
#undef V
  Long64_t rows=0;
  while (reader.Next())
  {
    ++rows;
    auto fail = [&](const char* why) {
      std::cerr << path << " row " << rows << " " << why << std::endl;
      return 1;
    };
    if (*run<=0 || *event<0 || !(std::abs(*mbd_vertex_z)<=10) ||
        !(std::abs(*track_vertex_z)<=10) ||
        (dz>=0 && std::abs(double(*track_vertex_z)-*mbd_vertex_z)>dz+1e-5) ||
        !*jet_vertex_direct || !(std::abs(*jet_vertex_z-*mbd_vertex_z)<1e-4))
      return fail("event or vertex mismatch");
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
      double sum=0;
      for (auto k=jet_track_offset->at(j);k<jet_track_offset->at(j+1);++k)
      {
        auto i=jet_track_index->at(k);
        if (!pass || i>=m || owner[i]!=-1) return fail("invalid match");
        owner[i]=int(j);
        const double dr=std::hypot(track_eta->at(i)-jet_eta->at(j),
          std::remainder(track_phi->at(i)-jet_phi->at(j),2*std::acos(-1.)));
        if (!(std::abs(dr-jet_track_delta_r->at(k))<1e-5)) return fail("delta R");
        if (!*require_vertex_membership_nominal || track_in_selected_vertex->at(i)==1)
          sum+=track_charge->at(i)*std::pow(double(track_pt->at(i)),*jet_charge_kappa);
      }
      const double q=sum/std::pow(double(jet_pt->at(j)),*jet_charge_kappa);
      if (!(std::abs(q-jet_charge_nominal->at(j))<1e-5*(1+std::abs(q)))) return fail("charge");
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
  }
  if (rows!=tree->GetEntries()) return 1;
  std::cout << "PASS " << rows << " entries " << cfg << std::endl;
  return 0;
}
