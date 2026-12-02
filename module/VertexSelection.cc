#include "VertexSelection.h"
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
  for (const auto& [id,v] : *mbd) {
    if (!v || !std::isfinite(v->get_z())) continue;
    if (chosenMbd) {
      ++m_multiMbd;
      if (m_multiMbd<=3) std::cerr << Name() << ": ambiguous multiple MBD vertices\n";
      return Fun4AllReturnCodes::ABORTEVENT;
    }
    chosenMbd=v;
  }
  if (!chosenMbd) return Fun4AllReturnCodes::ABORTEVENT;
  m_mbdZ=chosenMbd->get_z();
  if (std::abs(m_mbdZ)>=10.f) return Fun4AllReturnCodes::ABORTEVENT;
  ++m_mbdPass;

  const SvtxVertex* best=nullptr;
  double bestDz=std::numeric_limits<double>::infinity();
  for (const auto& [id,v] : *trk) {
    if (!v || v->get_beam_crossing()!=0) continue;
    const double z=v->get_z();
    if (!std::isfinite(z) || std::abs(z)>=10.) continue;
    ++m_eligible;
    const double dz=std::abs(z-static_cast<double>(m_mbdZ));
    if (dz<bestDz) { best=v; bestDz=dz; }
  }
  if (!best) return Fun4AllReturnCodes::ABORTEVENT;
  ++m_trackPass;
  m_trackZ=best->get_z();
  m_deltaZ=static_cast<float>(bestDz);
  m_vertexId=best->get_id();
  if (bestDz>=6.) return Fun4AllReturnCodes::ABORTEVENT;
  ++m_pass;
  m_passed=true;
  return Fun4AllReturnCodes::EVENT_OK;
}
int VertexSelection::End(PHCompositeNode*)
{
  std::cout << Name() << " cutflow: input_after_trigger=" << m_input
            << " mbd_|z|<10=" << m_mbdPass
            << " crossing0_track_|z|<10=" << m_trackPass
            << " |dz|<6=" << m_pass
            << " multiple_MBD=" << m_multiMbd << '\n';
  return Fun4AllReturnCodes::EVENT_OK;
}
