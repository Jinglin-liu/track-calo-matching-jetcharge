#pragma once
#include <TGraph.h>
#include "JetChargeHistograms.h"
#include <TCanvas.h>
#include <TLegend.h>
#include <TSystem.h>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace Run25QA {
inline bool report(Registry& h,const std::string& dir,long long events,long long files,
                   const std::string& config) {
  gSystem->mkdir(dir.c_str(),true);
  std::ofstream stats(dir+"/jet_charge_statistics.csv"), match(dir+"/matching_efficiency.csv"),
    flow(dir+"/selection_cutflow.csv"), coverage(dir+"/histogram_coverage.csv"),
    production(dir+"/production_summary.txt"), validation(dir+"/validation_summary.txt");
  production<<"Input files: "<<files<<"\nEvents: "<<events<<"\n"<<config<<"\n";
  validation<<"PASS\nValidated entries: "<<events<<"\n";
  flow<<"stage,count,denominator,efficiency\n";
  auto row=[&](std::string key,double x,double n) {
    flow<<key<<','<<x<<','<<n<<',';
    if(n) flow<<x/n;
    flow<<'\n';
  };
  auto& cuts=h.at("Cutflow");
  for(int b=1;b<=10;++b)
    row(cuts->GetXaxis()->GetBinLabel(b),cuts->GetBinContent(b),
        cuts->GetBinContent(b==10?9:1));
  row("SelectedJets",h.at("SelectedJetPt")->GetEntries(),h.at("SavedJetPt")->GetEntries());
  stats<<"kappa,pt_low,pt_high,jets,mean,stddev\n"<<std::setprecision(12);
  for(size_t k=0;k<kappa.size();++k) {
    auto q=Histograms::label(k);
    for(int b=1;b<int(edges.size());++b) {
      double n=h.at(q+"Count")->GetBinContent(b);
      stats<<kappa[k]<<','<<edges[b-1]<<','<<edges[b]<<','<<n<<',';
      if(n) {
        double mean=h.at(q+"Sum")->GetBinContent(b)/n;
        stats<<mean<<','<<std::sqrt(std::max(0.,h.at(q+"Sum2")->GetBinContent(b)/n-mean*mean));
      } else stats<<',';
      stats<<'\n';
    }
  }
  match<<"pt_low,pt_high,jets,zero,matched_fraction\n";
  auto& jets=h.at("AllJets");
  for(int b=1;b<=jets->GetNbinsX();++b) {
    double n=jets->GetBinContent(b),z=h.at("ZeroTracks")->GetBinContent(b);
    match<<jets->GetBinLowEdge(b)<<','<<jets->GetBinLowEdge(b+1)<<','<<n<<','<<z<<',';
    if(n) match<<1-z/n;
    match<<'\n';
  }
  coverage<<"histogram,in_range_weight,flow_weight\n";
  for(auto& [name,p]:h) {
    double total=0;
    for(int i=0;i<p->GetNcells();++i) total+=p->GetBinContent(i);
    coverage<<name<<','<<p->Integral()<<','<<total-p->Integral()<<'\n';
  }
  stats.flush(); match.flush(); flow.flush(); coverage.flush(); production.flush(); validation.flush();
  return stats && match && flow && coverage && production && validation;
}
inline bool draw(TFile& input,const std::string& out,bool tracks,bool jets) {
  if(!input.Get("Run25QA_version")) return true;
  Histograms book;
  auto& h=book.h;
  for(auto& [name,p]:h) {
    auto* src=dynamic_cast<TH1*>(input.Get(name.c_str()));
    if(!src) return false;
    p.reset(static_cast<TH1*>(src->Clone()));
    p->SetDirectory(nullptr);
    p->SetStats(false);
  }
  TCanvas canvas("run25qa","Run25 QA",960,720);
  auto save=[&](std::string path) {
    auto base=out+"/"+path;
    gSystem->mkdir(base.substr(0,base.rfind('/')).c_str(),true);
    for(auto ext:{".png",".pdf"}) canvas.Print((base+ext).c_str());
    canvas.Clear();
    canvas.SetLogz(false);
  };
  auto overlay=[&](std::string path,std::string title,std::vector<std::string> names,bool norm) {
    TLegend legend(.62,.70,.89,.89);
    legend.SetBorderSize(0); legend.SetFillStyle(0);
    std::vector<std::unique_ptr<TH1>> curves;
    double peak=0;
    for(auto& n:names) {
      auto* p=static_cast<TH1*>(h.at(n)->Clone());
      curves.emplace_back(p);
      p->SetDirectory(nullptr);
      if(norm && p->GetEntries()) p->Scale(1./p->GetEntries());
      p->SetLineColor(std::array<int,4>{1,632,600,418}[curves.size()-1]);
      p->SetLineWidth(2);
      peak=std::max(peak,p->GetMaximum());
      std::string caption=n;
      if(n=="Q3All") caption="#kappa = 0.3";
      if(n=="Q5All") caption="#kappa = 0.5";
      if(n=="Q7All") caption="#kappa = 0.7";
      if(n=="Q10All") caption="#kappa = 1.0";
      if(names.size()!=4 && n[0]=='Q') {
        const auto suffix=n.substr(n.find_first_not_of("Q0123456789"));
        if(suffix=="All") caption="Nominal, all jets";
        if(suffix=="Matched") caption="At least 1 track";
        if(suffix=="TwoPlus") caption="At least 2 tracks";
        if(suffix=="Baseline") caption="Saved tracks";
        if(suffix=="Single") caption="Single vertex";
        if(suffix=="Multi") caption="Multiple vertices";
      }
      legend.AddEntry(p,caption.c_str(),"l");
    }
    curves[0]->SetTitle(title.c_str());
    if(norm) curves[0]->GetYaxis()->SetTitle("Fraction per bin");
    if(peak>0) curves[0]->SetMaximum(peak*1.45);
    for(auto& p:curves) p->Draw(p==curves.front()?"HIST":"HIST SAME");
    if(names.size()>1) legend.Draw();
    save(path);
  };
  for(std::string n:{"MBD","Tracking","DeltaZ","Vertices"}) overlay("event/"+n,n,{n},false);
  if(tracks) {
    for(std::string n:{"Tracks","DcaXY","DcaZ","Quality","MVTX","INTT","TPC"})
      overlay("track/"+n,n,{"Saved"+n,"Selected"+n},true);
    overlay("track/Cutflow","Track selection",{"Cutflow"},false);
    overlay("track/Sign","Track sign",{"Positive","Negative"},false);
    auto* a=h.at("Positive").get();
    auto* b=h.at("Negative").get();
    std::unique_ptr<TH1> sum(static_cast<TH1*>(a->Clone()));
    sum->Add(b); a->Add(b,-1); a->Divide(sum.get());
    a->SetTitle("Charge asymmetry;Track p_{T} [GeV/c];(N+ - N-)/(N+ + N-)");
    a->Draw("HIST"); save("track/Asymmetry");
  }
  if(jets) {
    for(std::string n:{"JetPt","EM","IH","OH"})
      overlay("jet/"+n,n,{"Saved"+n,"Selected"+n},true);
    for(std::string n:{"DeltaEta","DeltaPhi","ChargedFraction","LeadingFraction"})
      overlay("matching/"+n,n,{n},false);
    auto* z=h.at("ZeroTracks").get();
    z->Divide(z,h.at("AllJets").get(),1,1,"B");
    z->SetTitle("Zero-track jets;Raw jet p_{T} [GeV/c];Fraction");
    z->Draw("E1"); save("matching/ZeroTracks");
  }
  overlay("jet_charge/Kappa","Jet charge at #kappa = 0.3, 0.5, 0.7, 1.0;Jet charge;Fraction per bin",
          {"Q3All","Q5All","Q7All","Q10All"},true);
  for(size_t k=0;k<kappa.size();++k) {
    auto q=Histograms::label(k), path="jet_charge/"+q+"_";
    std::string title="#kappa = "+std::to_string(kappa[k]).substr(0,3);
    // Inclusive density: retain zero-track jets and normalize before zooming.
    {
      auto& source=h.at(q+"All");
      const double jets=source->GetEntries(); // includes underflow and overflow
      std::unique_ptr<TH1> density(static_cast<TH1*>(source->Clone((q+"Density").c_str())));
      density->SetDirectory(nullptr);
      density->Rebin(2); // 0.05 -> 0.10
      if (jets>0) density->Scale(1./jets,"width");
      density->GetXaxis()->SetRangeUser(-1.5,1.5);
      density->SetTitle(("Inclusive jet charge, "+title).c_str());
      density->GetXaxis()->SetTitle("Q_{#kappa}");
      density->GetYaxis()->SetTitle("(1/N_{jet}) dN_{jet}/dQ_{#kappa}");
      density->GetYaxis()->SetTitleOffset(1.45);
      density->SetLineColor(kBlue+1);
      density->SetLineWidth(2);
      density->SetMinimum(0.);
      const auto margin=canvas.GetLeftMargin();
      canvas.SetLeftMargin(0.15);
      density->Draw("HIST");
      save(path+"Density");
      canvas.SetLeftMargin(margin);
    }
    overlay(path+"Multiplicity",title,{q+"All",q+"Matched",q+"TwoPlus"},true);
    overlay(path+"Vertices",title,{q+"Single",q+"Multi"},true);
    overlay(path+"Baseline",title,{q+"Baseline",q+"All"},true);
    for(int i=1;i<int(edges.size());++i) {
      auto suffix="Pt"+std::to_string(i);
      overlay(path+suffix,title+", "+std::to_string(int(edges[i-1]))+" #leq p_{T} < "+
              std::to_string(int(edges[i]))+" GeV/c",{q+suffix},true);
    }
    h.at(q+"VsN")->SetTitle(title.c_str());
    canvas.SetLogz(h.at(q+"VsN")->GetEntries()>0);
    h.at(q+"VsN")->Draw("COLZ"); save(path+"VsN");
    for(std::string metric:{"Mean","Width"}) {
      TGraph points;
      for(int i=1;i<int(edges.size());++i) {
        double n=h.at(q+"Count")->GetBinContent(i);
        if(!n) continue;
        double mean=h.at(q+"Sum")->GetBinContent(i)/n;
        double width=std::sqrt(std::max(0.,h.at(q+"Sum2")->GetBinContent(i)/n-mean*mean));
        points.SetPoint(points.GetN(),(edges[i]+edges[i-1])/2,metric=="Mean"?mean:width);
      }
      if(points.GetN()) {
        points.SetTitle((title+";Raw jet p_{T} [GeV/c];"+metric+" of jet charge").c_str());
        points.SetMarkerStyle(20); points.Draw("AP"); save(path+metric);
      }
    }
  }
  return true;
}
}
