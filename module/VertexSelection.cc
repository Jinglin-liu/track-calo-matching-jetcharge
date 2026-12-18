#include "VertexSelection.h"
#include "VertexSelectionQACandidates.h"
#include <fun4all/Fun4AllReturnCodes.h>
#include <globalvertex/MbdVertex.h>
#include <globalvertex/MbdVertexMap.h>
#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>
#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

VertexSelection::VertexSelection(const std::string& name) : SubsysReco(name) {}

int VertexSelection::process_event(PHCompositeNode* topNode)
{
  ++m_input;
  m_passed=false;
  m_mbdZ=m_trackZ=m_deltaZ=std::numeric_limits<float>::quiet_NaN();
  m_vertexId=std::numeric_limits<unsigned int>::max();
  m_eligible=0;
  const auto* mbd=findNode::getClass<MbdVertexMap>(topNode,"MbdVertexMap");
  const auto* trk=findNode::getClass<SvtxVertexMap>(topNode,"SvtxVertexMap");
  if (!mbd || !trk) {
    std::cerr << Name() << ": missing MbdVertexMap or SvtxVertexMap\n";
    return Fun4AllReturnCodes::ABORTRUN;
  }
  const MbdVertex* chosenMbd=nullptr;
  int nCrossing0Mbd=0;
  for (const auto& [id,v] : *mbd) {
    if (!v || v->get_beam_crossing()!=0 || !std::isfinite(v->get_z())) continue;
    ++nCrossing0Mbd;
    if (!chosenMbd) chosenMbd=v;
  }
  if (nCrossing0Mbd>1) ++m_multiMbd;
  if (!chosenMbd) return Fun4AllReturnCodes::ABORTEVENT;
  m_mbdZ=chosenMbd->get_z();
  if (std::abs(m_mbdZ)>10.f) return Fun4AllReturnCodes::ABORTEVENT;
  ++m_mbdPass;

  std::vector<const SvtxVertex*> vertices;
  std::vector<VertexSelectionQAUtils::Candidate> candidates;
  for (const auto& [id,v] : *trk) {
    if (!v || v->get_beam_crossing()!=0 || !std::isfinite(v->get_z())) continue;
    if (std::abs(v->get_z())>10.f) continue;
    vertices.push_back(v);
    candidates.push_back({v->get_z(), static_cast<unsigned int>(v->size_tracks())});
  }
  m_eligible=static_cast<int>(candidates.size());
  // Rank only inside the inclusive tracking window.
  const auto choices=VertexSelectionQAUtils::choose(candidates,m_mbdZ);
  const int winner=m_highest ? choices.highest : choices.closest;
  if (winner<0 || candidates[winner].ntracks==0)
    return Fun4AllReturnCodes::ABORTEVENT;
  const auto* best=vertices[winner];
  ++m_trackPass;
  m_trackZ=best->get_z();
  m_deltaZ=static_cast<float>(std::abs(candidates[winner].z-m_mbdZ));
  m_vertexId=best->get_id();
  if (m_limit>=0 && std::abs(candidates[winner].z-m_mbdZ)>m_limit)
    return Fun4AllReturnCodes::ABORTEVENT;
  ++m_pass;
  m_passed=true;
  return Fun4AllReturnCodes::EVENT_OK;
}
int VertexSelection::End(PHCompositeNode*)
{
  std::cout << Name() << " cutflow: input_after_trigger=" << m_input
            << " mbd_|z|<=10=" << m_mbdPass
            << " selected_crossing0_nonempty=" << m_trackPass
            << " accepted=" << m_pass
            << " multiple_finite_crossing0_MBD=" << m_multiMbd << '\n';
  return Fun4AllReturnCodes::EVENT_OK;
}
