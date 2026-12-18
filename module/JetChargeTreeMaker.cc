#include "JetChargeTreeMaker.h"
#include "TrackVertexMembership.h"
#include "ChargeCuts.h"
#include <globalvertex/SvtxVertex.h>
#include <trackbase_historic/TrackAnalysisUtils.h>
#include <trackbase_historic/TrackSeedContainer.h>
#include <TNamed.h>
#include <sstream>
#include "TriggerSelection.h"
#include "VertexSelection.h"

#include <calobase/RawTowerDefs.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <ffaobjects/EventHeader.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>
#include <globalvertex/SvtxVertexMap.h>
#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>
#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack_v5.h>
#include <trackbase_historic/TrackSeed.h>

#include <TFile.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <typeinfo>
#include <vector>

namespace
{
  struct ClusterCounts
  {
    int mvtx = 0;
    int intt = 0;
    int tpc = 0;
    int tpot = 0;
  };

  // Legacy track representations retain pointers to their fitted seeds.
  ClusterCounts countSeedClusters(const SvtxTrack* track)
  {
    ClusterCounts counts;
    for (const auto* seed : {track->get_silicon_seed(), track->get_tpc_seed()})
    {
      if (!seed) continue;
      for (auto it = seed->begin_cluster_keys(); it != seed->end_cluster_keys(); ++it)
      {
        switch (TrkrDefs::getTrkrId(*it))
        {
        case TrkrDefs::mvtxId:       ++counts.mvtx; break;
        case TrkrDefs::inttId:       ++counts.intt; break;
        case TrkrDefs::tpcId:        ++counts.tpc; break;
        case TrkrDefs::micromegasId: ++counts.tpot; break;
        default: break;
        }
      }
    }
    return counts;
  }

  // ana581 slim tracks store the counts, while older tracks expose seed keys.
  ClusterCounts getClusterCounts(const SvtxTrack* track)
  {
    if (const auto* v5 = dynamic_cast<const SvtxTrack_v5*>(track))
    {
      return {static_cast<int>(v5->get_nmvtx_clusters()),
              static_cast<int>(v5->get_nintt_clusters()),
              static_cast<int>(v5->get_ntpc_clusters()),
              static_cast<int>(v5->get_ntpot_clusters())};
    }
    return countSeedClusters(track);
  }
}

JetChargeTreeMaker::JetChargeTreeMaker(const std::string& name)
  : SubsysReco(name)
{
}

int JetChargeTreeMaker::Init(PHCompositeNode*)
{
  m_output = TFile::Open(m_outputName.c_str(), "RECREATE");
  if (!m_output || m_output->IsZombie())
  {
    std::cerr << Name() << ": failed to create " << m_outputName << '\n';
    delete m_output;
    m_output = nullptr;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  m_output->cd();
  std::ostringstream config;
  config << "C0=" << m_c0 << " T1=" << m_t1 << " fractions=" << m_fractions
         << " rawPtMin=10 etaMax=0.7 savePt=" << m_jetPtMin
         << " subtracted=" << m_useSubtractedTowers << " matchR=" << m_trackJetMatchR
         << " membership=" << m_requireVertexMembership << " kappa=" << m_jetChargeKappa;
  if (m_vertexSelection)
    config << " method=" << (m_vertexSelection->highest() ? "HighestOccupancy" : "ClosestMBD")
           << " dzMax=" << m_vertexSelection->limit() << " zMax=10";
  TNamed("JetChargeSelection", config.str().c_str()).Write();
  m_tree = new TTree("JetChargeTree",
                     "One event per entry: reconstructed tracks and calorimeter jets");

#define BRANCH(name, member) m_tree->Branch(name, &member)
  BRANCH("track_dca_xy", m_xy);
  BRANCH("track_dca_z", m_dz);
  BRANCH("track_si_seed_id", m_seedIds);
  BRANCH("track_pass_c0", m_passC0);
  BRANCH("track_pass_t1", m_passT1);
  BRANCH("jet_pass_analysis", m_passJet);
  BRANCH("jet_vertex_direct", m_directZ);
  BRANCH("run", m_run);
  BRANCH("event", m_event);
  BRANCH("event_index", m_entryIndex);
  BRANCH("vertex_z", m_vertexZ);
  BRANCH("mbd_vertex_z",m_mbdZ);
  BRANCH("track_vertex_z",m_selectedTrackVertexZ);
  BRANCH("vertex_delta_z",m_deltaZ);
  BRANCH("jet_vertex_z",m_jetVertexZ);
  BRANCH("selected_vertex_id",m_selectedVertexId);
  BRANCH("selected_vertex_ntracks",m_selectedVertexNTracks);
  BRANCH("n_selected_vertex_tracks_passing_cuts",m_nSelectedVertexTracksPassingCuts);
  BRANCH("n_eligible_track_vertices",m_nEligible);
  BRANCH("trigger_bit",m_triggerBit);
  BRANCH("jet_charge_kappa", m_treeJetChargeKappa);
  BRANCH("track_jet_match_r", m_treeTrackJetMatchR);
  // 0: all matched tracks; 1: only selected-vertex members.
  BRANCH("require_vertex_membership_nominal", m_treeRequireVertexMembership);
  BRANCH("n_tracks", m_nTracks);
  BRANCH("n_jets", m_nJets);
  BRANCH("track_id", m_trackId);
  BRANCH("track_charge", m_trackCharge);
  BRANCH("track_crossing", m_trackCrossing);
  BRANCH("track_vertex_id", m_trackVertexId);
  BRANCH("track_in_selected_vertex", m_trackInSelectedVertex);
  BRANCH("track_ndf", m_trackNdf);
  BRANCH("track_nmvtx", m_trackNMvtx);
  BRANCH("track_nintt", m_trackNIntt);
  BRANCH("track_ntpc", m_trackNTpc);
  BRANCH("track_ntpot", m_trackNTpot);
  BRANCH("track_px", m_trackPx);
  BRANCH("track_py", m_trackPy);
  BRANCH("track_pz", m_trackPz);
  BRANCH("track_pt", m_trackPt);
  BRANCH("track_eta", m_trackEta);
  BRANCH("track_phi", m_trackPhi);
  BRANCH("track_x", m_trackX);
  BRANCH("track_y", m_trackY);
  BRANCH("track_z", m_trackZ);
  BRANCH("track_quality", m_trackQuality);
  BRANCH("track_chi2", m_trackChi2);
  BRANCH("track_dca2d", m_trackDca2d);
  BRANCH("track_dca2d_error", m_trackDca2dError);
  BRANCH("track_dca3d_xy", m_trackDca3dXY);
  BRANCH("track_dca3d_z", m_trackDca3dZ);
  BRANCH("jet_id", m_jetId);
  BRANCH("jet_px", m_jetPx);
  BRANCH("jet_py", m_jetPy);
  BRANCH("jet_pz", m_jetPz);
  BRANCH("jet_e", m_jetE);
  BRANCH("jet_pt", m_jetPt);
  BRANCH("jet_et", m_jetEt);
  BRANCH("jet_eta", m_jetEta);
  BRANCH("jet_phi", m_jetPhi);
  BRANCH("jet_mass", m_jetMass);
  BRANCH("jet_emcal_frac", m_jetEmcalFrac);
  BRANCH("jet_ihcal_frac", m_jetIhcalFrac);
  BRANCH("jet_ohcal_frac", m_jetOhcalFrac);
  // Retain all-track quantities for backward-compatible comparisons.
  BRANCH("jet_charge", m_jetCharge);
  BRANCH("jet_charge_numerator", m_jetChargeNumerator);
  BRANCH("jet_n_matched_tracks", m_jetNMatchedTracks);
  // Same jet axes and matching; vertex-only tracks contribute to this variant.
  BRANCH("jet_charge_vertex", m_jetChargeVertex);
  BRANCH("jet_charge_numerator_vertex", m_jetChargeNumeratorVertex);
  BRANCH("jet_n_matched_tracks_vertex", m_jetNMatchedTracksVertex);
  BRANCH("jet_charge_nominal", m_jetChargeNominal);
  BRANCH("jet_matched_track_pt_sum", m_jetMatchedTrackPtSum);
  BRANCH("jet_track_offset", m_jetTrackOffset);
  BRANCH("jet_track_index", m_jetTrackIndex);
  BRANCH("jet_track_delta_r", m_jetTrackDeltaR);
  BRANCH("jet_component_offset", m_jetComponentOffset);
  BRANCH("jet_component_source", m_jetComponentSource);
  BRANCH("jet_component_id", m_jetComponentId);
  BRANCH("jet_component_energy", m_jetComponentEnergy);
  BRANCH("jet_component_eta", m_jetComponentEta);
  BRANCH("jet_component_phi", m_jetComponentPhi);
  BRANCH("jet_component_ieta", m_jetComponentIEta);
  BRANCH("jet_component_iphi", m_jetComponentIPhi);
#undef BRANCH
  return Fun4AllReturnCodes::EVENT_OK;
}

void JetChargeTreeMaker::resetBranches()
{
  m_run = -1;
  m_event = -1;
  m_vertexZ = std::numeric_limits<float>::quiet_NaN();
  m_mbdZ=m_selectedTrackVertexZ=m_deltaZ=m_jetVertexZ=std::numeric_limits<float>::quiet_NaN();
  m_selectedVertexId=std::numeric_limits<unsigned int>::max();
  m_selectedVertexNTracks=-1;
  m_nSelectedVertexTracksPassingCuts=0;
  m_nEligible=0; m_triggerBit=-1;
  m_nTracks = 0;
  m_nJets = 0;
#define CLEAR(member) member.clear()
  CLEAR(m_xy); CLEAR(m_dz); CLEAR(m_seedIds);
  CLEAR(m_passC0); CLEAR(m_passT1); CLEAR(m_passJet);
  CLEAR(m_trackId); CLEAR(m_trackCharge); CLEAR(m_trackCrossing);
  CLEAR(m_trackVertexId); CLEAR(m_trackInSelectedVertex); CLEAR(m_trackNdf);
  CLEAR(m_trackNMvtx); CLEAR(m_trackNIntt); CLEAR(m_trackNTpc); CLEAR(m_trackNTpot);
  CLEAR(m_trackPx); CLEAR(m_trackPy); CLEAR(m_trackPz);
  CLEAR(m_trackPt); CLEAR(m_trackEta); CLEAR(m_trackPhi);
  CLEAR(m_trackX); CLEAR(m_trackY); CLEAR(m_trackZ);
  CLEAR(m_trackQuality); CLEAR(m_trackChi2);
  CLEAR(m_trackDca2d); CLEAR(m_trackDca2dError);
  CLEAR(m_trackDca3dXY); CLEAR(m_trackDca3dZ);
  CLEAR(m_jetId); CLEAR(m_jetPx); CLEAR(m_jetPy); CLEAR(m_jetPz);
  CLEAR(m_jetE); CLEAR(m_jetPt); CLEAR(m_jetEt);
  CLEAR(m_jetEta); CLEAR(m_jetPhi); CLEAR(m_jetMass);
  CLEAR(m_jetEmcalFrac); CLEAR(m_jetIhcalFrac); CLEAR(m_jetOhcalFrac);
  CLEAR(m_jetCharge); CLEAR(m_jetChargeNumerator);
  CLEAR(m_jetNMatchedTracks); CLEAR(m_jetMatchedTrackPtSum);
  CLEAR(m_jetChargeVertex); CLEAR(m_jetChargeNumeratorVertex);
  CLEAR(m_jetNMatchedTracksVertex); CLEAR(m_jetChargeNominal);
  CLEAR(m_jetTrackOffset); CLEAR(m_jetTrackIndex); CLEAR(m_jetTrackDeltaR);
  CLEAR(m_jetComponentOffset); CLEAR(m_jetComponentSource); CLEAR(m_jetComponentId);
  CLEAR(m_jetComponentEnergy); CLEAR(m_jetComponentEta); CLEAR(m_jetComponentPhi);
  CLEAR(m_jetComponentIEta); CLEAR(m_jetComponentIPhi);
#undef CLEAR
}

int JetChargeTreeMaker::process_event(PHCompositeNode* topNode)
{
  resetBranches();
  if (m_vertexSelection && !m_vertexSelection->passed())
    return Fun4AllReturnCodes::ABORTEVENT;
  m_entryIndex = m_eventIndex++;
  m_treeJetChargeKappa = m_jetChargeKappa;
  m_treeTrackJetMatchR = m_trackJetMatchR;
  m_treeRequireVertexMembership = m_requireVertexMembership ? 1 : 0;
  if (!std::isfinite(m_jetChargeKappa) || m_jetChargeKappa < 0.f ||
      !std::isfinite(m_trackJetMatchR) || m_trackJetMatchR <= 0.f)
  {
    std::cerr << Name() << ": invalid kappa or matching radius" << '\n';
    return Fun4AllReturnCodes::ABORTRUN;
  }

  auto* silicon = m_t1 ? findNode::getClass<TrackSeedContainer>(
      topNode, "SiliconTrackSeedContainer") : nullptr;
  if ((m_t1 && (!m_c0 || !silicon)) || (m_c0 && (!m_vertexSelection || !m_requireVertexMembership)))
  {
    std::cerr << Name() << ": missing silicon seeds or incompatible C0/T1 configuration\n";
    return Fun4AllReturnCodes::ABORTRUN;
  }
  std::vector<ChargeCuts::Keys> keys;
  const auto* tracks = findNode::getClass<SvtxTrackMap>(topNode, m_trackNode);
  auto* jets = findNode::getClass<JetContainer>(topNode, m_jetNode);
  if (!tracks || !jets)
  {
    std::cerr << Name() << ": missing required input "
              << (!tracks ? m_trackNode : m_jetNode) << '\n';
    return Fun4AllReturnCodes::ABORTRUN;
  }

  const auto* header = findNode::getClass<EventHeader>(topNode, "EventHeader");
  if (header)
  {
    m_run = header->get_RunNumber();
    m_event = header->get_EvtSequence();
  }

  if (m_vertexSelection) {
    m_mbdZ=m_vertexSelection->mbdZ();
    m_selectedTrackVertexZ=m_vertexSelection->trackZ();
    m_deltaZ=m_vertexSelection->deltaZ();
    m_selectedVertexId=m_vertexSelection->vertexId();
    m_nEligible=m_vertexSelection->eligibleTrackingVertices();
    m_vertexZ=m_selectedTrackVertexZ;
  } else {
    const auto* vertices=findNode::getClass<GlobalVertexMap>(topNode,"GlobalVertexMap");
    if (vertices && !vertices->empty() && vertices->begin()->second)
      m_vertexZ=vertices->begin()->second->get_z();
  }
  if (m_triggerSelection) m_triggerBit=m_triggerSelection->triggerBit();

  // Use the selected SvtxVertex track list, not track->get_vertex_id()
  // (which GlobalVertexReco may have overwritten). This is QA only:
  // no additional track cuts are applied here.
  const auto* svtxVertices = findNode::getClass<SvtxVertexMap>(topNode, "SvtxVertexMap");
  const auto* selectedVertex = (svtxVertices && m_vertexSelection)
      ? svtxVertices->get(m_selectedVertexId) : nullptr;
  const TrackVertexMembership membership(selectedVertex);
  if (m_vertexSelection && !membership.available())
  {
    std::cerr << Name() << ": selected SvtxVertex " << m_selectedVertexId
              << " not found in SvtxVertexMap\n";
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (selectedVertex)
    m_selectedVertexNTracks = static_cast<int>(selectedVertex->size_tracks());

  // Diagnostic only: compare old seed-derived TPC counts with the counts
  // stored in slim SvtxTrack_v5 objects. Do not modify any physics cuts.
  // Limit this to the first five selected events in each job to bound log size.
  // Disabled by default.
  if (false && Verbosity() > 0 && m_entryIndex < 5)
  {
    std::size_t nPresent = 0;
    std::size_t nV5 = 0;
    std::size_t nTpcSeedPresent = 0;
    std::size_t nPtPass = 0;
    std::size_t nQualityPass = 0;
    std::size_t nCrossingPass = 0;
    std::size_t nSeedTpcPass = 0;
    std::size_t nV5StoredTpcPass = 0;
    std::size_t printed = 0;

    for (const auto& [key, track] : *tracks)
    {
      if (!track) continue;
      ++nPresent;

      const auto* slim = dynamic_cast<const SvtxTrack_v5*>(track);
      if (slim) ++nV5;
      if (track->get_tpc_seed()) ++nTpcSeedPresent;
      const int ntpcFromSeeds = countSeedClusters(track).tpc;
      const int ntpcStored = slim ? getClusterCounts(track).tpc : -1;

      if (printed < 5)
      {
        std::cout << Name() << " track diagnostic: event=" << m_event
                  << " track=" << key
                  << " class=" << (slim ? "SvtxTrack_v5" : typeid(*track).name())
                  << " pt=" << track->get_pt()
                  << " quality=" << track->get_quality()
                  << " crossing=" << track->get_crossing()
                  << " tpc_seed_present=" << (track->get_tpc_seed() != nullptr)
                  << " silicon_seed_present=" << (track->get_silicon_seed() != nullptr)
                  << " ntpc_from_seeds=" << ntpcFromSeeds
                  << " ntpc_from_v5=" << ntpcStored << '\n';
        ++printed;
      }

      if (!std::isfinite(track->get_pt()) || track->get_pt() < m_trackPtMin) continue;
      ++nPtPass;
      if (!std::isfinite(track->get_quality()) || track->get_quality() > m_trackQualityMax) continue;
      ++nQualityPass;
      if (m_requireCrossingZero && track->get_crossing() != 0) continue;
      ++nCrossingPass;
      if (ntpcFromSeeds >= m_minTpcClusters) ++nSeedTpcPass;
      if (slim && ntpcStored >= m_minTpcClusters) ++nV5StoredTpcPass;
    }

    std::cout << Name() << " track diagnostic cutflow: run/event="
              << m_run << '/' << m_event
              << " map_size=" << tracks->size()
              << " nonnull=" << nPresent
              << " v5=" << nV5
              << " with_tpc_seed=" << nTpcSeedPresent
              << " pt=" << nPtPass
              << " quality=" << nQualityPass
              << " crossing=" << nCrossingPass
              << " seed_ntpc_ge_" << m_minTpcClusters << '=' << nSeedTpcPass
              << " v5_stored_ntpc_ge_" << m_minTpcClusters << '=' << nV5StoredTpcPass
              << '\n';
  }

  for (const auto& [key, track] : *tracks)
  {
    if (!track || !std::isfinite(track->get_pt()) ||
        track->get_pt() < m_trackPtMin ||
        !std::isfinite(track->get_quality()) ||
        track->get_quality() > m_trackQualityMax ||
        (m_requireCrossingZero && track->get_crossing() != 0)) continue;

    const auto counts = getClusterCounts(track);
    if (counts.tpc < m_minTpcClusters) continue;

    float xy = NAN, dz = NAN;
    int pass = -1;
    if (m_c0)
    {
      Acts::Vector3 pos(selectedVertex->get_x(), selectedVertex->get_y(), selectedVertex->get_z());
      const auto dca = TrackAnalysisUtils::get_dca(track, pos);
      xy = dca.first.first;
      dz = dca.second.first;
      pass = ChargeCuts::c0(membership.contains(key), track->get_crossing(), xy, dz,
                            counts.intt, counts.mvtx, counts.tpc, track->get_quality(), track->get_pt());
    }
    m_xy.push_back(xy);
    m_dz.push_back(dz);
    m_passC0.push_back(pass);
    m_seedIds.push_back(m_t1 ? track->get_silicon_seed_id() : ~0u);
    if (m_t1)
    {
      keys.emplace_back();
      if (pass == 1)
      {
        const unsigned id = m_seedIds.back();
        auto* seed = id < silicon->size() ? silicon->get(id) : nullptr;
        if (!seed || seed->begin_cluster_keys() == seed->end_cluster_keys())
        {
          std::cerr << Name() << ": missing silicon keys for track " << key << '\n';
          return Fun4AllReturnCodes::ABORTRUN;
        }
        auto& k = keys.back();
        k.assign(seed->begin_cluster_keys(), seed->end_cluster_keys());
        std::sort(k.begin(), k.end());
        k.erase(std::unique(k.begin(), k.end()), k.end());
      }
    }
    m_trackId.push_back(key);
    m_trackCharge.push_back(track->get_charge());
    m_trackCrossing.push_back(track->get_crossing());
    m_trackVertexId.push_back(track->get_vertex_id());
    const int inSelectedVertex = membership.available()
        ? static_cast<int>(membership.contains(key)) : -1;
    m_trackInSelectedVertex.push_back(inSelectedVertex);
    if (inSelectedVertex == 1) ++m_nSelectedVertexTracksPassingCuts;
    m_trackNdf.push_back(static_cast<int>(track->get_ndf()));
    m_trackNMvtx.push_back(counts.mvtx);
    m_trackNIntt.push_back(counts.intt);
    m_trackNTpc.push_back(counts.tpc);
    m_trackNTpot.push_back(counts.tpot);
    m_trackPx.push_back(track->get_px());
    m_trackPy.push_back(track->get_py());
    m_trackPz.push_back(track->get_pz());
    m_trackPt.push_back(track->get_pt());
    m_trackEta.push_back(track->get_eta());
    m_trackPhi.push_back(track->get_phi());
    m_trackX.push_back(track->get_x());
    m_trackY.push_back(track->get_y());
    m_trackZ.push_back(track->get_z());
    m_trackQuality.push_back(track->get_quality());
    m_trackChi2.push_back(track->get_chisq());
    m_trackDca2d.push_back(track->get_dca2d());
    m_trackDca2dError.push_back(track->get_dca2d_error());
    m_trackDca3dXY.push_back(track->get_dca3d_xy());
    m_trackDca3dZ.push_back(track->get_dca3d_z());
  }

  if (m_t1) m_passT1 = ChargeCuts::clean(m_passC0, m_seedIds, keys, m_trackQuality);
  else m_passT1.assign(m_trackPt.size(), -1);

  // The same tower collections that were used to construct the calorimeter
  // jets provide constituent energies and detector indices.
  const std::string suffix = m_useSubtractedTowers ? "_SUB1" : "";
  auto* cemc = findNode::getClass<TowerInfoContainer>(
      topNode, "TOWERINFO_CALIB_CEMC_RETOWER" + suffix);
  auto* ihcal = findNode::getClass<TowerInfoContainer>(
      topNode, "TOWERINFO_CALIB_HCALIN" + suffix);
  auto* ohcal = findNode::getClass<TowerInfoContainer>(
      topNode, "TOWERINFO_CALIB_HCALOUT" + suffix);
  if (!cemc || !ihcal || !ohcal)
  {
    std::cerr << Name() << ": missing calibrated/retowered tower collections" << '\n';
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // Match the geometry and vertex correction applied by sPHENIX TowerJetInput.
  // Retowered CEMC has IHCal angular segmentation but uses the EMCal radius.
  auto* geomEM = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_CEMC");
  auto* geomIH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
  auto* geomOH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALOUT");
  if (!geomEM || !geomIH || !geomOH)
  {
    std::cerr << Name() << ": missing calorimeter geometry for jet constituents\n";
    return Fun4AllReturnCodes::ABORTRUN;
  }
  const auto emKey = RawTowerDefs::encode_towerid(
      RawTowerDefs::CalorimeterId::CEMC, 0, 0);
  auto* emRefGeom = geomEM->get_tower_geometry(emKey);
  if (!emRefGeom)
  {
    std::cerr << Name() << ": missing EMCal reference geometry\n";
    return Fun4AllReturnCodes::ABORTRUN;
  }
  const double emRadius = emRefGeom->get_center_radius();

  // JetReco stores the vertex actually used by TowerJetInput. Fall back to
  // GlobalVertexMap (or z=0) for older jet-container implementations.
  double jetVertexZ = jets->get_vertex_z();
  m_directZ = std::isfinite(jetVertexZ);
  if (!m_directZ)
  {
    jetVertexZ = (std::isfinite(m_vertexZ) && std::abs(m_vertexZ) <= 1000.f)
        ? static_cast<double>(m_vertexZ) : 0.0;
  }

  m_jetVertexZ=static_cast<float>(jetVertexZ);
  m_jetComponentOffset.push_back(0);
  for (auto* jet : *jets)
  {
    if (!jet || !std::isfinite(jet->get_pt()) ||
        jet->get_pt() < m_jetPtMin) continue;

    m_jetId.push_back(jet->get_id());
    m_jetPx.push_back(jet->get_px());
    m_jetPy.push_back(jet->get_py());
    m_jetPz.push_back(jet->get_pz());
    m_jetE.push_back(jet->get_e());
    m_jetPt.push_back(jet->get_pt());
    m_jetEt.push_back(jet->get_et());
    m_jetEta.push_back(jet->get_eta());
    m_jetPhi.push_back(jet->get_phi());
    m_jetMass.push_back(jet->get_mass());
    double em=0, ih=0, oh=0;

    for (const auto& component : jet->get_comp_vec())
    {
      m_jetComponentSource.push_back(static_cast<int>(component.first));
      m_jetComponentId.push_back(component.second);
      TowerInfoContainer* towers = nullptr;
      switch (component.first)
      {
        case Jet::CEMC_TOWERINFO_RETOWER:
          if (!m_useSubtractedTowers) towers = cemc;
          break;
        case Jet::HCALIN_TOWERINFO:
          if (!m_useSubtractedTowers) towers = ihcal;
          break;
        case Jet::HCALOUT_TOWER:
        case Jet::HCALOUT_TOWERINFO:
          if (!m_useSubtractedTowers) towers = ohcal;
          break;
        case Jet::CEMC_TOWERINFO_SUB1:
          if (m_useSubtractedTowers) towers = cemc;
          break;
        case Jet::HCALIN_TOWERINFO_SUB1:
          if (m_useSubtractedTowers) towers = ihcal;
          break;
        case Jet::HCALOUT_TOWERINFO_SUB1:
          if (m_useSubtractedTowers) towers = ohcal;
          break;
        default: break;
      }
      float energy = std::numeric_limits<float>::quiet_NaN();
      float eta = std::numeric_limits<float>::quiet_NaN();
      float phi = std::numeric_limits<float>::quiet_NaN();
      int ieta = -1;
      int iphi = -1;
      if (towers)
      {
        const unsigned int channel = component.second;
        if (channel < towers->size())
        {
          auto* tower = towers->get_tower_at_channel(channel);
          if (tower) energy = tower->get_energy();
          const auto key = towers->encode_key(channel);
          ieta = towers->getTowerEtaBin(key);
          iphi = towers->getTowerPhiBin(key);

          const bool isRetoweredEM =
              component.first == Jet::CEMC_TOWERINFO_RETOWER ||
              component.first == Jet::CEMC_TOWERINFO_SUB1;
          const bool isOH =
              component.first == Jet::HCALOUT_TOWERINFO ||
              component.first == Jet::HCALOUT_TOWERINFO_SUB1;
          // Retowered EMCal is indexed in IHCal tower geometry.
          auto* geometry = isOH ? geomOH : geomIH;
          const auto caloId = isOH
              ? RawTowerDefs::CalorimeterId::HCALOUT
              : RawTowerDefs::CalorimeterId::HCALIN;
          const auto geomKey = RawTowerDefs::encode_towerid(
              caloId, ieta, iphi);
          auto* towerGeom = geometry->get_tower_geometry(geomKey);
          if (towerGeom)
          {
            const double r = isRetoweredEM
                ? emRadius : towerGeom->get_center_radius();
            if (std::isfinite(r) && r > 0.)
            {
              const double z0 = std::sinh(towerGeom->get_eta()) * r;
              eta = static_cast<float>(
                  std::asinh((z0 - jetVertexZ) / r));
              phi = static_cast<float>(
                  std::atan2(towerGeom->get_center_y(),
                             towerGeom->get_center_x()));
            }
          }
        }
      }
      if (towers && towers == cemc) em += energy;
      if (towers && towers == ihcal) ih += energy;
      if (towers && towers == ohcal) oh += energy;
      m_jetComponentEnergy.push_back(energy);
      m_jetComponentEta.push_back(eta);
      m_jetComponentPhi.push_back(phi);
      m_jetComponentIEta.push_back(ieta);
      m_jetComponentIPhi.push_back(iphi);
    }
    const double e = jet->get_e();
    m_jetEmcalFrac.push_back(e != 0 ? em/e : NAN);
    m_jetIhcalFrac.push_back(e != 0 ? ih/e : NAN);
    m_jetOhcalFrac.push_back(e != 0 ? oh/e : NAN);
    m_passJet.push_back(ChargeCuts::jet(jet->get_pt(), jet->get_eta(), m_jetEmcalFrac.back(),
                                       m_jetIhcalFrac.back(), m_jetOhcalFrac.back(), m_fractions));
    m_jetComponentOffset.push_back(
        static_cast<unsigned int>(m_jetComponentId.size()));
  }

  // Exclusive nearest-axis assignment. Consider only jets retained above.
  // Every track can be assigned to at most one jet, within matching R.
  // Exact DeltaR ties resolve to the earlier jet in the stored jet arrays.
  const std::size_t nJets = m_jetId.size();
  std::vector<std::vector<unsigned int>> matchedIndices(nJets);
  std::vector<std::vector<float>> matchedDeltaR(nJets);
  const double twoPi = 2. * std::acos(-1.);
  for (std::size_t i = 0; i < m_trackPt.size(); ++i)
  {
    if ((m_c0 && !m_passC0[i]) || (m_t1 && !m_passT1[i])) continue;
    if (!std::isfinite(m_trackPt[i]) || m_trackPt[i] <= 0. ||
        !std::isfinite(m_trackEta[i]) || !std::isfinite(m_trackPhi[i]))
      continue;

    std::size_t bestJet = nJets;  // sentinel: no jet within R
    double bestDeltaR = m_trackJetMatchR;
    for (std::size_t j = 0; j < nJets; ++j)
    {
      if (!m_passJet[j]) continue;
      if (!std::isfinite(m_jetEta[j]) || !std::isfinite(m_jetPhi[j]))
        continue;
      const double dEta = m_trackEta[i] - m_jetEta[j];
      const double dPhi = std::remainder(m_trackPhi[i] - m_jetPhi[j], twoPi);
      const double deltaR = std::hypot(dEta, dPhi);
      if (deltaR < bestDeltaR)
      {
        bestDeltaR = deltaR;
        bestJet = j;
      }
    }
    if (bestJet == nJets) continue;
    matchedIndices[bestJet].push_back(static_cast<unsigned int>(i));
    matchedDeltaR[bestJet].push_back(static_cast<float>(bestDeltaR));
  }

  // Both charges reuse the exclusive nearest-axis matching above; the legacy
  // jet-to-track arrays remain unchanged. Missing vertex information is
  // represented as NaN, not as a physical zero-charge jet.
  const bool hasSelectedVertex = membership.available();
  const float nan = std::numeric_limits<float>::quiet_NaN();
  m_jetTrackOffset.push_back(0);
  for (std::size_t j = 0; j < nJets; ++j)
  {
    double numerator = 0.;
    double vertexNumerator = 0.;
    double ptSum = 0.;
    int nVertexMatched = 0;
    for (std::size_t k = 0; k < matchedIndices[j].size(); ++k)
    {
      const unsigned int i = matchedIndices[j][k];
      m_jetTrackIndex.push_back(i);
      m_jetTrackDeltaR.push_back(matchedDeltaR[j][k]);
      // Compute once, then include it in the vertex-only numerator only
      // when this accepted track belongs to the selected SvtxVertex.
      const double contribution =
          m_trackCharge[i] * std::pow(m_trackPt[i], m_jetChargeKappa);
      numerator += contribution;
      ptSum += m_trackPt[i];
      if (hasSelectedVertex && m_trackInSelectedVertex[i] == 1)
      {
        vertexNumerator += contribution;
        ++nVertexMatched;
      }
    }
    m_jetTrackOffset.push_back(static_cast<unsigned int>(m_jetTrackIndex.size()));
    m_jetNMatchedTracks.push_back(static_cast<int>(matchedIndices[j].size()));
    m_jetMatchedTrackPtSum.push_back(static_cast<float>(ptSum));
    m_jetChargeNumerator.push_back(static_cast<float>(numerator));
    const double jetPt = m_jetPt[j];
    const double denominator = (std::isfinite(jetPt) && jetPt > 0.)
        ? std::pow(jetPt, m_jetChargeKappa) : 0.;
    const float allCharge = denominator > 0.
        ? static_cast<float>(numerator / denominator) : nan;
    const float vertexCharge = (hasSelectedVertex && denominator > 0.)
        ? static_cast<float>(vertexNumerator / denominator) : nan;
    m_jetCharge.push_back(allCharge);
    m_jetChargeVertex.push_back(vertexCharge);

    // Valid vertex + no matched members => Q_vertex=0; no vertex => NaN.
    m_jetChargeNumeratorVertex.push_back(
        hasSelectedVertex ? static_cast<float>(vertexNumerator) : nan);
    m_jetNMatchedTracksVertex.push_back(hasSelectedVertex ? nVertexMatched : -1);

    // Only the nominal alias follows the configurable membership switch.
    m_jetChargeNominal.push_back(
        m_requireVertexMembership ? vertexCharge : allCharge);
  }

  m_nTracks = static_cast<int>(m_trackId.size());
  m_nJets = static_cast<int>(m_jetId.size());
  m_tree->Fill(); // include events with zero accepted tracks or zero jets

  if (Verbosity() > 0 && m_entryIndex % 100 == 0)
    std::cout << Name() << ": entry " << m_entryIndex
              << " run/event " << m_run << '/' << m_event
              << " tracks " << m_nTracks << " jets " << m_nJets << '\n';

  return Fun4AllReturnCodes::EVENT_OK;
}

int JetChargeTreeMaker::End(PHCompositeNode*)
{
  if (m_output)
  {
    m_output->cd();
    if (m_tree) m_tree->Write();
    m_output->Close();
    delete m_output;
    m_output = nullptr;
    m_tree = nullptr;
  }
  std::cout << Name() << ": saved " << m_eventIndex
            << " event entries to " << m_outputName << '\n';
  return Fun4AllReturnCodes::EVENT_OK;
}
