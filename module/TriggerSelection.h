#ifndef TRIGGERSELECTION_H
#define TRIGGERSELECTION_H
#include <fun4all/SubsysReco.h>
#include <calotrigger/TriggerAnalyzer.h>
#include <cstdint>
#include <string>
class PHCompositeNode;
class TriggerSelection : public SubsysReco
{
 public:
  explicit TriggerSelection(const std::string& name="TriggerSelection");
  int InitRun(PHCompositeNode*) override;
  int process_event(PHCompositeNode*) override;
  int End(PHCompositeNode*) override;
  void setTriggerName(const std::string& value) { m_name=value; }
  int triggerBit() const { return m_bit; }
 private:
  TriggerAnalyzer m_analyzer;
  std::string m_name="Jet 10 GeV + MBD NS >= 1";
  int m_bit=-1;
  std::uint64_t m_input=0, m_pass=0;
};
#endif
