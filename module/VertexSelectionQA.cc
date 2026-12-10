#include "VertexSelectionQA.h"
#include "VertexSelectionQACandidates.h"

#include <ffaobjects/EventHeader.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <globalvertex/MbdVertex.h>
#include <globalvertex/MbdVertexMap.h>
#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>
#include <phool/getClass.h>

#include <TFile.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

VertexSelectionQA::VertexSelectionQA(const std::string& name)
  : SubsysReco(name)
{
}

int VertexSelectionQA::Init(PHCompositeNode*)
{
  m_output = TFile::Open(m_outputName.c_str(), "RECREATE");
  if (!m_output || m_output->IsZombie())
  {
    std::cerr << Name() << ": cannot create " << m_outputName << '\n';
    delete m_output;
    m_output = nullptr;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  m_output->cd();
  m_tree = new TTree("VertexSelectionQATree", "Tracking vertex candidates before event rejection");

#define BRANCH(name, member) m_tree->Branch(name, &member)
  BRANCH("run", m_run);
  BRANCH("event", m_event);
  BRANCH("event_index", m_eventIndex);
  BRANCH("mbd_z", m_mbdZ);
  BRANCH("mbd_crossing", m_mbdCrossing);
  BRANCH("n_finite_mbd_vertices", m_nFiniteMbd);
  BRANCH("n_crossing0_mbd_vertices", m_nCrossing0Mbd);
  BRANCH("has_valid_mbd", m_hasValidMbd);
  BRANCH("mbd_z_pass", m_mbdZPass);
  BRANCH("n_tracking_vertices", m_nTrackingVertices);
  BRANCH("n_crossing0_vertices", m_nCrossing0Vertices);
  BRANCH("n_eligible_vertices", m_nEligible);
  BRANCH("n_vertices_within_6cm", m_nWithin6);
  BRANCH("highest_occupancy_index", m_highestIndex);
  BRANCH("closest_mbd_index", m_closestIndex);
  BRANCH("highest_within_6cm_index", m_highestWithin6Index);
  BRANCH("n_highest_ties", m_nHighestTies);
  BRANCH("n_closest_ties", m_nClosestTies);
  BRANCH("same_vertex", m_sameVertex);
  BRANCH("highest_occupancy_pass_6cm", m_highestPass6);
  BRANCH("closest_mbd_pass_6cm", m_closestPass6);
  BRANCH("vertex_key", m_vertexKey);
  BRANCH("vertex_id", m_vertexId);
  BRANCH("vertex_z", m_vertexZ);
  BRANCH("vertex_ntracks", m_vertexNTracks);
  BRANCH("vertex_delta_z", m_vertexDeltaZ);
  BRANCH("vertex_abs_delta_z", m_vertexAbsDeltaZ);
  BRANCH("vertex_within_6cm", m_vertexWithin6);
#undef BRANCH
  return Fun4AllReturnCodes::EVENT_OK;
}

void VertexSelectionQA::resetEvent()
{
  m_run = m_event = -1;
  m_nFiniteMbd = m_nCrossing0Mbd = 0;
  m_mbdCrossing = -1;
  m_hasValidMbd = m_mbdZPass = 0;
  m_mbdZ = std::numeric_limits<double>::quiet_NaN();
  m_nTrackingVertices = m_nCrossing0Vertices = m_nEligible = 0;
  m_nWithin6 = -1;
  m_highestIndex = m_closestIndex = m_highestWithin6Index = -1;
  m_nHighestTies = m_nClosestTies = 0;
  m_sameVertex = m_highestPass6 = m_closestPass6 = -1;
  m_vertexKey.clear();
  m_vertexId.clear();
  m_vertexZ.clear();
  m_vertexNTracks.clear();
  m_vertexDeltaZ.clear();
  m_vertexAbsDeltaZ.clear();
  m_vertexWithin6.clear();
}

int VertexSelectionQA::process_event(PHCompositeNode* topNode)
{
  resetEvent();
  const auto* mbd = findNode::getClass<MbdVertexMap>(topNode, "MbdVertexMap");
  const auto* tracking = findNode::getClass<SvtxVertexMap>(topNode, "SvtxVertexMap");
  const auto* header = findNode::getClass<EventHeader>(topNode, "EventHeader");
  if (!mbd || !tracking || !header)
  {
    // Missing required nodes indicate an input/configuration problem, not a
    // failed physics cut. Never silently drop otherwise valid study entries.
    std::cerr << Name() << ": missing MbdVertexMap, SvtxVertexMap or EventHeader\n";
    return Fun4AllReturnCodes::ABORTRUN;
  }
  m_run = header->get_RunNumber();
  m_event = header->get_EvtSequence();
  m_eventIndex = m_entries;

  // Match the existing VertexSelection MBD definition: exactly one finite
  // vertex, then |z| < 10. Also save crossing information for a collaborator
  // cross-check; do not introduce a new MBD-crossing cut here.
  const MbdVertex* singleMbd = nullptr;
  for (const auto& [key, v] : *mbd)
  {
    if (!v || !std::isfinite(v->get_z())) continue;
    ++m_nFiniteMbd;
    if (v->get_beam_crossing() == 0) ++m_nCrossing0Mbd;
    singleMbd = v;
  }
  if (m_nFiniteMbd == 1)
  {
    m_hasValidMbd = 1;
    m_mbdZ = singleMbd->get_z();
    m_mbdCrossing = singleMbd->get_beam_crossing();
    m_mbdZPass = std::abs(m_mbdZ) < 10.;
  }

  std::vector<VertexSelectionQAUtils::Candidate> candidates;
  for (const auto& [key, v] : *tracking)
  {
    if (!v) continue;
    ++m_nTrackingVertices;
    if (v->get_beam_crossing() != 0 || !std::isfinite(v->get_z())) continue;
    ++m_nCrossing0Vertices;
    if (std::abs(v->get_z()) >= 10.) continue;

    // Record the entire eligible set even when the event fails MBD selection.
    // Occupancy is raw vertex-list size, not the jet-charge accepted-track count.
    const double z = v->get_z();
    const auto ntracks = static_cast<unsigned int>(v->size_tracks());
    candidates.push_back({z, ntracks});
    m_vertexKey.push_back(key);
    m_vertexId.push_back(v->get_id());
    m_vertexZ.push_back(z);
    m_vertexNTracks.push_back(ntracks);
    const double dz = m_hasValidMbd ? z - m_mbdZ
        : std::numeric_limits<double>::quiet_NaN();
    m_vertexDeltaZ.push_back(dz);
    m_vertexAbsDeltaZ.push_back(std::abs(dz));
    m_vertexWithin6.push_back(m_hasValidMbd ? (std::abs(dz) < 6. ? 1 : 0) : -1);
  }
  m_nEligible = static_cast<int>(candidates.size());

  if (m_mbdZPass)
  {
    // Ranking uses the full eligible set, not the subset surviving |dz| < 6.
    const auto choices = VertexSelectionQAUtils::choose(candidates, m_mbdZ);
    m_highestIndex = choices.highest;
    m_closestIndex = choices.closest;
    m_highestWithin6Index = choices.highestWithin6;
    m_nWithin6 = choices.nWithin6;
    m_nHighestTies = choices.nHighestTies;
    m_nClosestTies = choices.nClosestTies;
    if (m_highestIndex >= 0)
    {
      m_sameVertex = m_highestIndex == m_closestIndex;
      m_highestPass6 = m_vertexWithin6[m_highestIndex];
      m_closestPass6 = m_vertexWithin6[m_closestIndex];
    }
  }

  // Fill even for zero candidates or failed MBD cuts; normal quality outcomes
  // NEVER reject events. The downstream production selection is unchanged.
  if (m_tree->Fill() < 0)
  {
    std::cerr << Name() << ": failed writing QA entry\n";
    return Fun4AllReturnCodes::ABORTRUN;
  }
  ++m_entries;
  return Fun4AllReturnCodes::EVENT_OK;
}

int VertexSelectionQA::End(PHCompositeNode*)
{
  if (m_output)
  {
    m_output->cd();
    m_tree->Write();
    m_output->Close();
    delete m_output;
    m_output = nullptr;
    m_tree = nullptr;
  }
  std::cout << Name() << ": wrote " << m_entries << " entries to " << m_outputName << '\n';
  return Fun4AllReturnCodes::EVENT_OK;
}
