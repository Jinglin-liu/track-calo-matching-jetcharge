#include "VertexSelectionQAReader.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <fstream>
#include <string>

namespace
{
  // Both methods use identical event denominators. Plot separately for all
  // eligible events and the more informative multi-vertex subset.
  struct ChoicePlots
  {
    TH1D highZ, closeZ, highDz, closeDz, highAbs, closeAbs, highN, closeN;
    TH2D compareDz, compareN;
    explicit ChoicePlots(const std::string& suffix)
      : highZ(("high_z_" + suffix).c_str(), ";z_{trk} [cm];Events", 200, -50, 50),
        closeZ(("close_z_" + suffix).c_str(), ";z_{trk} [cm];Events", 200, -50, 50),
        highDz(("high_dz_" + suffix).c_str(), ";z_{trk}-z_{MBD} [cm];Events", 240, -60, 60),
        closeDz(("close_dz_" + suffix).c_str(), ";z_{trk}-z_{MBD} [cm];Events", 240, -60, 60),
        highAbs(("high_absdz_" + suffix).c_str(), ";|z_{trk}-z_{MBD}| [cm];Events", 120, 0, 60),
        closeAbs(("close_absdz_" + suffix).c_str(), ";|z_{trk}-z_{MBD}| [cm];Events", 120, 0, 60),
        highN(("high_ntracks_" + suffix).c_str(), ";Raw vertex tracks;Events", 201, -.5, 200.5),
        closeN(("close_ntracks_" + suffix).c_str(), ";Raw vertex tracks;Events", 201, -.5, 200.5),
        compareDz(("compare_dz_" + suffix).c_str(), ";Closest |#Deltaz| [cm];Busiest |#Deltaz| [cm]", 120, 0, 60, 120, 0, 60),
        compareN(("compare_n_" + suffix).c_str(), ";Closest tracks;Busiest tracks", 201, -.5, 200.5, 201, -.5, 200.5)
    {
    }

    void fill(VertexQAStudy::Row& r, bool near = false)
    {
      const int h = near ? *r.busiest_near_mbd_index : *r.highest_occupancy_index;
      const int c = *r.closest_mbd_index;
      highZ.Fill((*r.vertex_z)[h]); closeZ.Fill((*r.vertex_z)[c]);
      highDz.Fill((*r.vertex_delta_z)[h]); closeDz.Fill((*r.vertex_delta_z)[c]);
      highAbs.Fill((*r.vertex_abs_delta_z)[h]); closeAbs.Fill((*r.vertex_abs_delta_z)[c]);
      highN.Fill((*r.vertex_ntracks)[h]); closeN.Fill((*r.vertex_ntracks)[c]);
      compareDz.Fill((*r.vertex_abs_delta_z)[c], (*r.vertex_abs_delta_z)[h]);
      compareN.Fill((*r.vertex_ntracks)[c], (*r.vertex_ntracks)[h]);
    }

    void write()
    {
      highZ.Write(); closeZ.Write(); highDz.Write(); closeDz.Write();
      highAbs.Write(); closeAbs.Write(); highN.Write(); closeN.Write();
      compareDz.Write(); compareN.Write();
    }
  };

  void overlay(TH1D& high, TH1D& close, bool signedDz = false, bool absDz = false,
               const char* highLabel = "Highest occupancy", bool zCut = false)
  {
    high.SetLineColor(kRed + 1); high.SetLineWidth(2);
    close.SetLineColor(kBlue + 1); close.SetLineWidth(2);
    // Keep the red curve visible when the two histograms overlap.
    close.SetLineStyle(2);
    high.SetMaximum(1.25 * std::max({1., high.GetMaximum(), close.GetMaximum()}));
    high.Draw("HIST"); close.Draw("HIST SAME");
    TLegend legend(.53, .72, .89, .88);
    legend.SetBorderSize(0);
    legend.AddEntry(&high, highLabel, "l");
    legend.AddEntry(&close, "Closest to MBD", "l");
    legend.DrawClone();
    if (zCut || signedDz || absDz)
    {
      TLine cut;
      cut.SetLineStyle(2);
      const double limit = zCut ? 10. : 6.;
      cut.DrawLine(limit, 0., limit, high.GetMaximum());
      if (zCut || signedDz) cut.DrawLine(-limit, 0., -limit, high.GetMaximum());
    }
  }

  void drawChoices(ChoicePlots& p, const std::string& path,
                   const char* highLabel = "Highest occupancy")
  {
    TCanvas c("choice_canvas", "Vertex choice", 1500, 1000);
    c.Divide(3, 2);
    c.cd(1); overlay(p.highZ, p.closeZ, false, false, highLabel, true);
    c.cd(2); overlay(p.highDz, p.closeDz, true, false, highLabel);
    c.cd(3); overlay(p.highAbs, p.closeAbs, false, true, highLabel);
    c.cd(4); overlay(p.highN, p.closeN, false, false, highLabel);
    p.compareDz.GetYaxis()->SetTitle((std::string(highLabel) + " |#Deltaz| [cm]").c_str());
    p.compareN.GetYaxis()->SetTitle((std::string(highLabel) + " tracks").c_str());
    c.cd(5); p.compareDz.Draw("COLZ");
    c.cd(6); p.compareN.Draw("COLZ");
    c.SaveAs(path.c_str());
  }
}

void plotVertexSelectionQA(const char* input, const char* outDir = "plots")
{
  gStyle->SetOptStat(0);
  // Keep histogram ownership separate from input files opened by TChain.
  TH1::AddDirectory(false);
  const std::string dir = outDir;
  gSystem->mkdir(dir.c_str(), true);

  TH1D mbdZ("mbd_z", "First finite crossing-0 MBD;z [cm];Events", 200, -50, 50);
  TH1D finiteMbd("finite_mbd", ";Finite MBD vertices;Events", 11, -.5, 10.5);
  TH1D eligible("eligible", "MBD accepted;Finite crossing-0 tracking vertices;Events", 21, -.5, 20.5);
  TH1D within6("within6", "MBD accepted;Crossing-0 vertices within 6 cm;Events", 21, -.5, 20.5);
  TH1D category("category", "MBD accepted;;Events", 4, -.5, 3.5);
  category.GetXaxis()->SetBinLabel(1, "0 vertices");
  category.GetXaxis()->SetBinLabel(2, "1 vertex");
  category.GetXaxis()->SetBinLabel(3, "#geq2, same");
  category.GetXaxis()->SetBinLabel(4, "#geq2, different");
  TH1D acceptance("acceptance", "Distance only, #geq1 candidate;;Events", 4, -.5, 3.5);
  TH1D acceptanceMulti("acceptance_multi", "Distance only, #geq2 candidates;;Events", 4, -.5, 3.5);
  for (auto* h : {&acceptance, &acceptanceMulti})
  {
    h->GetXaxis()->SetBinLabel(1, "Neither");
    h->GetXaxis()->SetBinLabel(2, "Closest only");
    h->GetXaxis()->SetBinLabel(3, "Busiest only");
    h->GetXaxis()->SetBinLabel(4, "Both");
  }
  TH1D ties("ties", "MBD accepted, #geq1 candidate;;Events", 2, -.5, 1.5);
  ties.GetXaxis()->SetBinLabel(1, "Occupancy tie");
  ties.GetXaxis()->SetBinLabel(2, "Distance tie");
  TH1D fullAcceptance("full_acceptance", "Full vertex acceptance, #geq1 candidate;;Events", 3, -.5, 2.5);
  TH1D fullAcceptanceMulti("full_acceptance_multi", "Full vertex acceptance, #geq2 candidates;;Events", 3, -.5, 2.5);
  for (auto* h : {&fullAcceptance, &fullAcceptanceMulti})
  {
    h->GetXaxis()->SetBinLabel(1, "A: busiest");
    h->GetXaxis()->SetBinLabel(2, "B: closest");
    h->GetXaxis()->SetBinLabel(3, "C: busiest near MBD");
  }
  ChoicePlots all("all"), multi("multi"), nearAll("near_all"), nearMulti("near_multi");

  const auto summary = VertexQAStudy::read(input, [&](VertexQAStudy::Row& r)
  {
    finiteMbd.Fill(*r.n_finite_mbd_vertices);
    if (*r.has_valid_mbd) mbdZ.Fill(*r.mbd_z);
    if (!*r.mbd_z_pass) return;
    const int n = *r.n_eligible_vertices;
    eligible.Fill(n);
    within6.Fill(*r.n_vertices_within_6cm);
    category.Fill(n < 2 ? n : (*r.same_vertex ? 2 : 3));
    if (n == 0) return;
    const int outcome = 2 * *r.highest_occupancy_pass_6cm + *r.closest_mbd_pass_6cm;
    acceptance.Fill(outcome);
    if (*r.n_highest_ties > 1) ties.Fill(0);
    if (*r.n_closest_ties > 1) ties.Fill(1);
    const int pass[] = {*r.highest_occupancy_accept, *r.closest_mbd_accept,
                        *r.busiest_near_mbd_accept};
    for (int i = 0; i < 3; ++i)
      if (pass[i] == 1)
      {
        fullAcceptance.Fill(i);
        if (n >= 2) fullAcceptanceMulti.Fill(i);
      }
    all.fill(r);
    nearAll.fill(r, true);
    if (n >= 2)
    {
      acceptanceMulti.Fill(outcome);
      multi.fill(r);
      nearMulti.fill(r, true);
    }
  });

  summary.print(std::cout);
  std::ofstream report(dir + "/validation_summary.txt");
  if (!report)
  {
    std::cerr << "Could not write summary\n";
    gSystem->Exit(1);
    return;
  }
  summary.print(report);
  // Numeric statistics include every event, even outside the plot axes.
  for (auto* group : {&all, &multi, &nearAll, &nearMulti})
  {
    for (auto* h : {&group->highZ, &group->closeZ, &group->highDz, &group->closeDz,
                    &group->highAbs, &group->closeAbs, &group->highN, &group->closeN})
      report << h->GetName() << " under/overflow: " << h->GetBinContent(0)
             << '/' << h->GetBinContent(h->GetNbinsX() + 1) << '\n';
    for (auto* h : {&group->compareDz, &group->compareN})
      report << h->GetName() << " outside displayed axes: "
             << h->GetEntries() - h->Integral() << '\n';
  }
  report.close();
  // Do not produce apparently valid distributions from a corrupt input chain.
  if (!summary.ok())
  {
    gSystem->Exit(1);
    return;
  }

  TCanvas c("vertex_overview", "Vertex QA overview", 1200, 900);
  c.Divide(2, 2);
  c.cd(1); mbdZ.Draw("HIST");
  c.cd(2); finiteMbd.Draw("HIST");
  c.cd(3); eligible.Draw("HIST");
  c.cd(4); within6.Draw("HIST");
  c.SaveAs((dir + "/01_vertex_multiplicities.png").c_str());
  drawChoices(all, dir + "/02_choices_all.png");
  drawChoices(multi, dir + "/03_choices_multi.png");
  c.cd(1); category.Draw("HIST TEXT0");
  c.cd(2); acceptance.Draw("HIST TEXT0");
  c.cd(3); acceptanceMulti.Draw("HIST TEXT0");
  c.cd(4); ties.Draw("HIST TEXT0");
  c.SaveAs((dir + "/04_agreement_acceptance.png").c_str());
  TCanvas full("full_vertex_acceptance", "Full vertex acceptance", 1200, 500);
  full.Divide(2, 1);
  full.cd(1); fullAcceptance.Draw("HIST TEXT0");
  full.cd(2); fullAcceptanceMulti.Draw("HIST TEXT0");
  full.SaveAs((dir + "/05_full_acceptance.png").c_str());
  drawChoices(nearAll, dir + "/06_busiest_near_mbd_all.png", "Busiest near MBD");
  drawChoices(nearMulti, dir + "/07_busiest_near_mbd_multi.png", "Busiest near MBD");

  TFile output((dir + "/vertex_selection_histograms.root").c_str(), "RECREATE");
  if (output.IsZombie())
  {
    std::cerr << "Could not write histogram file\n";
    gSystem->Exit(1);
    return;
  }
  for (auto* h : {&mbdZ, &finiteMbd, &eligible, &within6, &category,
                  &acceptance, &acceptanceMulti, &ties, &fullAcceptance, &fullAcceptanceMulti})
    h->Write();
  all.write(); multi.write(); nearAll.write(); nearMulti.write();
  output.Close();
}
