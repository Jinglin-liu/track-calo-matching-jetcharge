#include "VertexSelectionQA.h"
#include "VertexSelectionQACandidates.h"

#include <ffaobjects/EventHeader.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <globalvertex/MbdVertex.h>
#include <globalvertex/MbdVertexMap.h>
#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>
#include <phool/getClass.h>
#include <tpcconditions/TpcConditions.h>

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
  BRANCH("vertex_qa_version", m_schemaVersion);
  BRANCH("tpc_conditions_available", m_tpcConditionsAvailable);
  BRANCH("tpc_gain_ok", m_tpcGainOK);
  BRANCH("tpc_field_ok", m_tpcFieldOK);
  BRANCH("finite_mbd_key", m_finiteMbdKey);
  BRANCH("finite_mbd_z", m_finiteMbdZ);
  BRANCH("finite_mbd_crossing", m_finiteMbdCrossing);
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
  BRANCH("busiest_near_mbd_index", m_busiestNearMbdIndex);
  BRANCH("n_highest_ties", m_nHighestTies);
  BRANCH("n_closest_ties", m_nClosestTies);
  BRANCH("same_vertex", m_sameVertex);
  BRANCH("highest_occupancy_pass_6cm", m_highestPass6);
  BRANCH("closest_mbd_pass_6cm", m_closestPass6);
  BRANCH("highest_occupancy_accept", m_highestAccept);
  BRANCH("closest_mbd_accept", m_closestAccept);
  BRANCH("busiest_near_mbd_accept", m_busiestNearAccept);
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
  m_tpcConditionsAvailable = 0;
  m_tpcGainOK = m_tpcFieldOK = -1;
  m_nFiniteMbd = m_nCrossing0Mbd = 0;
  m_finiteMbdKey.clear();
  m_finiteMbdZ.clear();
  m_finiteMbdCrossing.clear();
  m_mbdCrossing = -1;
  m_hasValidMbd = m_mbdZPass = 0;
  m_mbdZ = std::numeric_limits<double>::quiet_NaN();
  m_nTrackingVertices = m_nCrossing0Vertices = m_nEligible = 0;
  m_nWithin6 = -1;
  m_highestIndex = m_closestIndex = m_busiestNearMbdIndex = -1;
  m_nHighestTies = m_nClosestTies = 0;
  m_sameVertex = m_highestPass6 = m_closestPass6 = -1;
  m_highestAccept = m_closestAccept = m_busiestNearAccept = -1;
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

  // Bad GainOK/FieldOK events are vetoed upstream. Missing conditions
  // are allowed by TpcConditionsReco; record availability for cross-checks.
  const auto* conditions = findNode::getClass<TpcConditions>(topNode, "TpcConditions");
  m_tpcConditionsAvailable = conditions && conditions->get_ConditionsAvailable();
  if (m_tpcConditionsAvailable)
  {
    m_tpcGainOK = conditions->get_GainOK();
    m_tpcFieldOK = conditions->get_FieldOK();
  }

  // First finite crossing-0 MBD reference, then inclusive z cut.
  // Save all finite MBD candidates to audit that choice offline.
  for (const auto& [key, v] : *mbd)
  {
    if (!v || !std::isfinite(v->get_z())) continue;
    ++m_nFiniteMbd;
    m_finiteMbdKey.push_back(key);
    m_finiteMbdZ.push_back(v->get_z());
    m_finiteMbdCrossing.push_back(v->get_beam_crossing());
    if (v->get_beam_crossing() != 0) continue;
    ++m_nCrossing0Mbd;
    if (m_hasValidMbd) continue;
    m_hasValidMbd = 1;
    m_mbdZ = v->get_z();
    m_mbdCrossing = 0;
    m_mbdZPass = std::abs(m_mbdZ) <= 10.;
  }

  std::vector<VertexSelectionQAUtils::Candidate> candidates;
  for (const auto& [key, v] : *tracking)
  {
    if (!v) continue;
    ++m_nTrackingVertices;
    if (v->get_beam_crossing() != 0 || !std::isfinite(v->get_z())) continue;
    ++m_nCrossing0Vertices;

    // Save all finite crossing-0 candidates, including outside the z window.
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
    m_vertexWithin6.push_back(m_hasValidMbd ? (std::abs(dz) <= 6. ? 1 : 0) : -1);
  }
  m_nEligible = static_cast<int>(candidates.size());

  if (m_mbdZPass)
  {
    // Rank first; apply winner occupancy, z and method-specific distance cuts.
    const auto choices = VertexSelectionQAUtils::choose(candidates, m_mbdZ);
    m_highestIndex = choices.highest;
    m_closestIndex = choices.closest;
    m_busiestNearMbdIndex = choices.busiestNearMbd;
    m_nWithin6 = choices.nWithin6;
    m_nHighestTies = choices.nHighestTies;
    m_nClosestTies = choices.nClosestTies;
    if (m_highestIndex >= 0)
    {
      m_sameVertex = m_highestIndex == m_closestIndex;
      m_highestPass6 = m_vertexWithin6[m_highestIndex];
      m_closestPass6 = m_vertexWithin6[m_closestIndex];
      m_highestAccept = VertexSelectionQAUtils::accepts(candidates[m_highestIndex], m_mbdZ, false);
      m_closestAccept = VertexSelectionQAUtils::accepts(candidates[m_closestIndex], m_mbdZ, true);
      m_busiestNearAccept = VertexSelectionQAUtils::accepts(candidates[m_busiestNearMbdIndex], m_mbdZ, true);
    }
  }

  // Fill even for zero candidates or failed MBD cuts; normal quality outcomes
  // NEVER reject events. The downstream module applies the shared v2 rules.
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
