#ifndef JETCHARGETREEMAKER_H
#define JETCHARGETREEMAKER_H

#include <fun4all/SubsysReco.h>

#include <cstdint>
#include <limits>
#include <string>
#include <vector>

class PHCompositeNode;
class TriggerSelection;
class VertexSelection;
class TFile;
class TTree;

/**
 * One TTree entry per Fun4All event, with full selected-track and
 * anti-kT calorimeter-jet arrays. Axis-based DeltaR track matching and jet charge are calculated;
 * no EMCal cluster match is required for a track.
 *
 * Track and jet vectors in an entry originate from the same Fun4All topNode.
 * This does NOT independently establish synchronization of different input
 * DST streams; verify event synchronization upstream.
 */
class JetChargeTreeMaker : public SubsysReco
{
 public:
  explicit JetChargeTreeMaker(const std::string& name = "JetChargeTreeMaker");
  ~JetChargeTreeMaker() override = default;

  int Init(PHCompositeNode* topNode) override;
  int process_event(PHCompositeNode* topNode) override;
  int End(PHCompositeNode* topNode) override;

  void setOutputFile(const std::string& name) { m_outputName = name; }
  void setTriggerSelection(const TriggerSelection* s) { m_triggerSelection=s; }
  void setVertexSelection(const VertexSelection* s) { m_vertexSelection=s; }
  void setTrackNode(const std::string& name) { m_trackNode = name; }
  void setJetNode(const std::string& name) { m_jetNode = name; }
  void setUseSubtractedTowers(bool value) { m_useSubtractedTowers = value; }
  void setTrackPtMin(float value) { m_trackPtMin = value; }
  void setTrackQualityMax(float value) { m_trackQualityMax = value; }
  void setMinTpcClusters(int value) { m_minTpcClusters = value; }
  void requireCrossingZero(bool value) { m_requireCrossingZero = value; }
  void setJetPtMin(float value) { m_jetPtMin = value; }
  void setJetChargeKappa(float value) { m_jetChargeKappa = value; }
  void setTrackJetMatchR(float value) { m_trackJetMatchR = value; }
  // This selects only the nominal alias; both charge definitions are saved.
  void setRequireVertexMembership(bool value) { m_requireVertexMembership = value; }

  void setCuts(bool c0, bool t1, bool fractions)
  { m_c0=c0; m_t1=t1; m_fractions=fractions; }
 private:
  bool m_c0=false, m_t1=false, m_fractions=true, m_directZ=false;
  std::vector<float> m_xy, m_dz;
  std::vector<unsigned> m_seedIds;
  std::vector<int> m_passC0, m_passT1, m_passJet;
  void resetBranches();

  std::string m_outputName = "jet_charge_inputs.root";
  std::string m_trackNode = "SvtxTrackMap";
  std::string m_jetNode = "AntiKt_unsubtracted_r04";
  bool m_useSubtractedTowers = false;
  float m_trackPtMin = 0.2f;
  float m_trackQualityMax = 300.f;
  int m_minTpcClusters = 22;
  bool m_requireCrossingZero = true;
  bool m_requireVertexMembership = false; // standalone class: legacy default
  float m_jetPtMin = 0.f;
  float m_jetChargeKappa = 1.f;
  float m_trackJetMatchR = 0.4f;
  const TriggerSelection* m_triggerSelection=nullptr;
  const VertexSelection* m_vertexSelection=nullptr;
  TFile* m_output = nullptr;
  TTree* m_tree = nullptr;
  std::uint64_t m_eventIndex = 0; // starts at zero; job-local

  int m_run = -1, m_event = -1;
  std::uint64_t m_entryIndex = 0;
  float m_vertexZ = std::numeric_limits<float>::quiet_NaN();
  float m_mbdZ=std::numeric_limits<float>::quiet_NaN();
  float m_selectedTrackVertexZ=std::numeric_limits<float>::quiet_NaN();
  float m_deltaZ=std::numeric_limits<float>::quiet_NaN();
  float m_jetVertexZ=std::numeric_limits<float>::quiet_NaN();
  unsigned int m_selectedVertexId=std::numeric_limits<unsigned int>::max();
  int m_selectedVertexNTracks=-1; // raw size of the selected SvtxVertex track list
  int m_nSelectedVertexTracksPassingCuts=0; // subset passing existing track cuts
  int m_nEligible=0,m_triggerBit=-1;
  float m_treeJetChargeKappa = 1.f, m_treeTrackJetMatchR = 0.4f;
  int m_treeRequireVertexMembership = 0; // explicit nominal mode: 0 all, 1 vertex
  int m_nTracks = 0, m_nJets = 0;

  std::vector<unsigned int> m_trackId;
  std::vector<int> m_trackCharge, m_trackCrossing, m_trackNdf;
  std::vector<unsigned int> m_trackVertexId;
  // 1 = member, 0 = not a member, -1 = no selected tracking vertex.
  std::vector<int> m_trackInSelectedVertex;
  std::vector<int> m_trackNMvtx, m_trackNIntt, m_trackNTpc, m_trackNTpot;
  std::vector<float> m_trackPx, m_trackPy, m_trackPz;
  std::vector<float> m_trackPt, m_trackEta, m_trackPhi;
  std::vector<float> m_trackX, m_trackY, m_trackZ;
  std::vector<float> m_trackQuality, m_trackChi2;
  std::vector<float> m_trackDca2d, m_trackDca2dError;
  std::vector<float> m_trackDca3dXY, m_trackDca3dZ;

  std::vector<unsigned int> m_jetId;
  std::vector<float> m_jetPx, m_jetPy, m_jetPz, m_jetE;
  std::vector<float> m_jetPt, m_jetEt, m_jetEta, m_jetPhi, m_jetMass;
  std::vector<float> m_jetEmcalFrac, m_jetIhcalFrac, m_jetOhcalFrac;
  // The legacy branches always count every accepted track matched to a jet.
  std::vector<float> m_jetCharge, m_jetChargeNumerator, m_jetMatchedTrackPtSum;
  std::vector<int> m_jetNMatchedTracks;
  // Vertex-associated charge uses only tracks in the selected SvtxVertex.
  // If that vertex is unavailable: charge/numerator=NaN, count=-1.
  std::vector<float> m_jetChargeVertex, m_jetChargeNumeratorVertex;
  std::vector<int> m_jetNMatchedTracksVertex;
  // Named nominal alias selected independently of legacy jet_charge.
  std::vector<float> m_jetChargeNominal;
  // Matched track indices point into track_* arrays in this same event.
  std::vector<unsigned int> m_jetTrackOffset, m_jetTrackIndex;
  std::vector<float> m_jetTrackDeltaR;
  // Flattened constituent array: jet j owns [offset[j], offset[j+1]).
  std::vector<unsigned int> m_jetComponentOffset, m_jetComponentId;
  std::vector<int> m_jetComponentSource, m_jetComponentIEta, m_jetComponentIPhi;
  std::vector<float> m_jetComponentEnergy;
  // Vertex-corrected directions of tower constituents used in jet reconstruction.
  std::vector<float> m_jetComponentEta, m_jetComponentPhi;
};

#endif  // JETCHARGETREEMAKER_H
