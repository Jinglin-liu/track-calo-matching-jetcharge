#ifndef VERTEXSELECTIONQA_H
#define VERTEXSELECTIONQA_H

#include <fun4all/SubsysReco.h>

#include <cstdint>
#include <string>
#include <vector>

class PHCompositeNode;
class TFile;
class TTree;

// Non-filtering, pre-VertexSelection study. One entry per event reaching this
// subsystem, including events with no usable MBD or tracking vertex.
class VertexSelectionQA : public SubsysReco
{
 public:
  explicit VertexSelectionQA(const std::string& name = "VertexSelectionQA");
  ~VertexSelectionQA() override = default;

  void setOutputFile(const std::string& name) { m_outputName = name; }
  int Init(PHCompositeNode*) override;
  int process_event(PHCompositeNode*) override;
  int End(PHCompositeNode*) override;

 private:
  void resetEvent();

  std::string m_outputName = "vertex_selection_qa.root";
  TFile* m_output = nullptr;
  TTree* m_tree = nullptr;
  std::uint64_t m_entries = 0;

  int m_run = -1, m_event = -1;
  std::uint64_t m_eventIndex = 0;
  int m_schemaVersion = 2, m_tpcConditionsAvailable = 0;
  int m_tpcGainOK = -1, m_tpcFieldOK = -1;
  int m_nFiniteMbd = 0, m_nCrossing0Mbd = 0;
  std::vector<unsigned int> m_finiteMbdKey;
  std::vector<double> m_finiteMbdZ;
  std::vector<int> m_finiteMbdCrossing;
  int m_mbdCrossing = -1, m_hasValidMbd = 0, m_mbdZPass = 0;
  double m_mbdZ = 0.;
  int m_nTrackingVertices = 0, m_nCrossing0Vertices = 0;
  int m_nEligible = 0, m_nWithin6 = 0;

  // Index into the candidate arrays, -1 when unavailable.
  int m_highestIndex = -1, m_closestIndex = -1, m_busiestNearMbdIndex = -1;
  int m_nHighestTies = 0, m_nClosestTies = 0;
  int m_sameVertex = -1, m_highestPass6 = -1, m_closestPass6 = -1;
  int m_highestAccept = -1, m_closestAccept = -1, m_busiestNearAccept = -1;

  // Map keys are retained separately from object IDs for robust cross-checks.
  std::vector<unsigned int> m_vertexKey, m_vertexId, m_vertexNTracks;
  std::vector<double> m_vertexZ, m_vertexDeltaZ, m_vertexAbsDeltaZ;
  std::vector<int> m_vertexWithin6;
};

#endif
