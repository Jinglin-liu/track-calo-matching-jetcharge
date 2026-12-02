#include "TriggerSelection.h"
#include <fun4all/Fun4AllReturnCodes.h>
#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <calotrigger/TriggerRunInfo.h>
#include <iostream>

TriggerSelection::TriggerSelection(const std::string& name) : SubsysReco(name) {}

int TriggerSelection::InitRun(PHCompositeNode* topNode)
{
  const auto* info=findNode::getClass<TriggerRunInfo>(topNode,"TriggerRunInfo");
  if (!info) {
    std::cerr << Name() << ": missing TriggerRunInfo\n";
    return Fun4AllReturnCodes::ABORTRUN;
  }
  m_bit=-1;
  for (int bit=0;bit<64;++bit) {
    if (info->getTriggerName(bit)!=m_name) continue;
    if (m_bit>=0) {
      std::cerr << Name() << ": duplicate trigger name " << m_name << '\n';
      return Fun4AllReturnCodes::ABORTRUN;
    }
    m_bit=bit;
  }
  if (m_bit<0) {
    std::cerr << Name() << ": unknown exact run trigger '" << m_name << "'\n";
    info->identify(std::cerr);
    return Fun4AllReturnCodes::ABORTRUN;
  }
  std::cout << Name() << ": scaled trigger '" << m_name << "' bit=" << m_bit << '\n';
  return Fun4AllReturnCodes::EVENT_OK;
}
int TriggerSelection::process_event(PHCompositeNode* topNode)
{
  ++m_input;
  if (m_bit<0 || m_analyzer.decodeTriggers(topNode)!=0)
    return Fun4AllReturnCodes::ABORTRUN;
  if (!m_analyzer.didTriggerFire(m_bit))
    return Fun4AllReturnCodes::ABORTEVENT;
  ++m_pass;
  return Fun4AllReturnCodes::EVENT_OK;
}
int TriggerSelection::End(PHCompositeNode*)
{
  std::cout << Name() << " cutflow: input=" << m_input
            << " scaled_trigger=" << m_pass << " bit=" << m_bit << '\n';
  return Fun4AllReturnCodes::EVENT_OK;
}
