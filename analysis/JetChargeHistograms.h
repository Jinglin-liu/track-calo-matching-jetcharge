#pragma once
#include "JetChargeValidation.h"
#include "JetChargeObservables.h"
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <map>
#include <memory>
#include <set>

namespace Run25QA {
using Registry=std::map<std::string,std::unique_ptr<TH1>>;
struct Histograms {
  Registry h;
  std::set<std::pair<int,int>> ids;
  void book(std::string name,std::string axis,int bins,double lo,double hi) {
    h[name]=std::make_unique<TH1D>(name.c_str(),(name+";"+axis+";Entries").c_str(),bins,lo,hi);
    h[name]->SetDirectory(nullptr);
  }
  static std::string label(size_t k) { return "Q"+std::to_string(int(std::round(10*kappa[k]))); }
  Histograms() {
    for(auto n:{"MBD","Tracking"}) book(n,"Vertex z [cm]",100,-10.01,10.01);
    book("DeltaZ","Tracking - MBD z [cm]",200,-20,20);
    book("Vertices","Candidates in z window",20,-.5,19.5);
    for(std::string s:{"Saved","Selected"}) {
      book(s+"Tracks","Tracks per event",150,-.5,149.5);
      book(s+"DcaXY","DCA xy [cm]",160,-2,2);
      book(s+"DcaZ","DCA z [cm]",160,-1,1);
      book(s+"Quality","Track quality",150,0,30);
      for(auto n:{"MVTX","INTT","TPC"}) book(s+n,"Clusters",65,-.5,64.5);
      book(s+"JetPt","Raw jet p_{T} [GeV/c]",100,0,100);
      for(auto n:{"EM","IH","OH"}) book(s+n,"Energy fraction",120,-.1,1.1);
    }
    book("Cutflow","Cumulative cuts",10,0,10);
    int bin=1;
    for(auto n:{"Saved","Member","DCA","INTT","MVTX","TPC","Quality","pT","Nominal","Matched"})
      h.at("Cutflow")->GetXaxis()->SetBinLabel(bin++,n);
    for(auto n:{"Positive","Negative"}) book(n,"Track p_{T} [GeV/c]",100,0,20);
    book("ChargedFraction","Sum track p_{T} / raw jet p_{T}",150,0,3);
    book("LeadingFraction","Max track p_{T} / raw jet p_{T}",150,0,3);
    for(auto n:{"DeltaPhi","DeltaEta"}) book(n,"Track - jet",100,-.5,.5);
    for(auto n:{"AllJets","ZeroTracks","OneOrMore","TwoOrMore"})
      book(n,"Raw jet p_{T} [GeV/c]",50,0,100);
    for(size_t k=0;k<kappa.size();++k) {
      auto q=label(k);
      for(auto s:{"All","Matched","TwoPlus","Baseline","Single","Multi"})
        book(q+s,"Jet charge, #kappa = "+std::to_string(kappa[k]).substr(0,3),200,-5,5);
      for(size_t b=1;b<edges.size();++b)
        book(q+"Pt"+std::to_string(b),"Jet charge",200,-5,5);
      for(auto s:{"Count","Sum","Sum2"}) {
        auto name=q+s;
        h[name]=std::make_unique<TH1D>(name.c_str(),";Raw jet p_{T} [GeV/c];Moment",edges.size()-1,edges.data());
        h[name]->SetDirectory(nullptr);
      }
      auto name=q+"VsN";
      h[name]=std::make_unique<TH2D>(name.c_str(),";Matched tracks;Jet charge",41,-.5,40.5,120,-3,3);
      h[name]->SetDirectory(nullptr);
    }
  }
  bool fill(Validation& v,double minPt,double maxEta) {
    if (!ids.emplace(*v.run,*v.event).second) return false;
    auto add=[&](std::string n,double x){ h.at(n)->Fill(x); };
    add("MBD",*v.mbd_vertex_z);
    add("Tracking",*v.track_vertex_z);
    add("DeltaZ",*v.track_vertex_z-*v.mbd_vertex_z);
    add("Vertices",*v.n_eligible_track_vertices);
    const auto n=v.jet_pt->size();
    std::vector<Moments> baseline(n);
    int kept=0;
    for(size_t i=0;i<v.track_pt->size();++i) {
      const auto pt=v.track_pt->at(i);
      const auto xy=v.track_dca_xy->at(i), z=v.track_dca_z->at(i);
      auto track=[&](std::string s) {
        if(std::isfinite(xy)) add(s+"DcaXY",xy);
        if(std::isfinite(z)) add(s+"DcaZ",z);
        add(s+"Quality",v.track_quality->at(i));
        add(s+"INTT",v.track_nintt->at(i));
        add(s+"MVTX",v.track_nmvtx->at(i));
        add(s+"TPC",v.track_ntpc->at(i));
      };
      track("Saved");
      int j=nearest(v.track_eta->at(i),v.track_phi->at(i),*v.jet_eta,*v.jet_phi,
                    *v.jet_pass_analysis,*v.track_jet_match_r);
      const int sign=v.track_charge->at(i);
      if(j>=0) baseline[j].add(pt,sign,v.jet_pt->at(j));
      int step=0;
      for(bool ok:{true,v.track_in_selected_vertex->at(i)==1,
          std::abs(xy)<=.5f && std::abs(z)<=.2f,v.track_nintt->at(i)>=1,
          v.track_nmvtx->at(i)>=2,v.track_ntpc->at(i)>=25,v.track_quality->at(i)<10,pt>.5f}) {
        if(!ok) break;
        add("Cutflow",step++ + .5);
      }
      if(v.track_pass_c0->at(i)==0 || v.track_pass_t1->at(i)==0 ||
         (*v.require_vertex_membership_nominal && v.track_in_selected_vertex->at(i)!=1)) continue;
      ++kept;
      track("Selected");
      add("Cutflow",8.5);
      if(j>=0) add("Cutflow",9.5);
      if(sign) add(sign>0?"Positive":"Negative",pt);
    }
    add("SavedTracks",v.track_pt->size());
    add("SelectedTracks",kept);
    for(size_t j=0;j<n;++j) {
      const double pt=v.jet_pt->at(j);
      auto jet=[&](std::string s) {
        add(s+"JetPt",pt);
        add(s+"EM",v.jet_emcal_frac->at(j));
        add(s+"IH",v.jet_ihcal_frac->at(j));
        add(s+"OH",v.jet_ohcal_frac->at(j));
      };
      jet("Saved");
      if(!v.jet_pass_analysis->at(j) || pt<minPt || std::abs(v.jet_eta->at(j))>float(maxEta)) continue;
      jet("Selected");
      Moments m;
      for(auto a=v.jet_track_offset->at(j);a<v.jet_track_offset->at(j+1);++a) {
        auto i=v.jet_track_index->at(a);
        if(*v.require_vertex_membership_nominal && v.track_in_selected_vertex->at(i)!=1) continue;
        m.add(v.track_pt->at(i),v.track_charge->at(i),pt);
        add("DeltaEta",v.track_eta->at(i)-v.jet_eta->at(j));
        add("DeltaPhi",std::remainder(v.track_phi->at(i)-v.jet_phi->at(j),2*std::acos(-1.)));
      }
      add("AllJets",pt);
      add(m.count?"OneOrMore":"ZeroTracks",pt);
      if(m.count>=2) add("TwoOrMore",pt);
      add("ChargedFraction",m.fraction);
      add("LeadingFraction",m.leading);
      for(size_t k=0;k<kappa.size();++k) {
        auto q=label(k);
        double x=m.q[k];
        add(q+"All",x);
        add(q+"Baseline",baseline[j].q[k]);
        add(q+(*v.n_eligible_track_vertices==1?"Single":"Multi"),x);
        if(m.count) add(q+"Matched",x);
        if(m.count>=2) add(q+"TwoPlus",x);
        static_cast<TH2D*>(h.at(q+"VsN").get())->Fill(m.count,x);
        int b=h.at(q+"Count")->Fill(pt);
        h.at(q+"Sum")->Fill(pt,x);
        h.at(q+"Sum2")->Fill(pt,x*x);
        if(b>0 && b<int(edges.size())) add(q+"Pt"+std::to_string(b),x);
      }
    }
    return true;
  }
};
}
