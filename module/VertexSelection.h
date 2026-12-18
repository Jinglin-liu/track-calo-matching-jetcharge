#ifndef VERTEXSELECTION_H
#define VERTEXSELECTION_H
#include <fun4all/SubsysReco.h>
#include <cstdint>
#include <limits>
#include <string>
class PHCompositeNode;
class VertexSelection : public SubsysReco
{
 public:
  explicit VertexSelection(const std::string& name="VertexSelection");
  int process_event(PHCompositeNode*) override;
  int End(PHCompositeNode*) override;
  bool passed() const { return m_passed; }
  float mbdZ() const { return m_mbdZ; }
  float trackZ() const { return m_trackZ; }
  float deltaZ() const { return m_deltaZ; }
  unsigned int vertexId() const { return m_vertexId; }
  int eligibleTrackingVertices() const { return m_eligible; }
  void configure(bool highest, float dz) { m_highest=highest; m_limit=dz; }
  bool highest() const { return m_highest; }
  float limit() const { return m_limit; }
 private:
  bool m_highest=true;
  float m_limit=6.f; // negative disables the post-ranking distance cut
  bool m_passed=false;
  float m_mbdZ=std::numeric_limits<float>::quiet_NaN();
  float m_trackZ=std::numeric_limits<float>::quiet_NaN();
  float m_deltaZ=std::numeric_limits<float>::quiet_NaN();
  unsigned int m_vertexId=std::numeric_limits<unsigned int>::max();
  int m_eligible=0;
  std::uint64_t m_input=0,m_mbdPass=0,m_trackPass=0,m_pass=0,m_multiMbd=0;
};
#endif
