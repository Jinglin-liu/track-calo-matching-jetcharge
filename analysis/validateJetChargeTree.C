#include "JetChargeValidation.h"
// One production file per call, including valid zero-entry segments.
int validateJetChargeTree(const char* path)
{
  TFile file(path);
  auto* tree = dynamic_cast<TTree*>(file.Get("JetChargeTree"));
  auto* settings = file.Get("JetChargeSelection");
  if (!tree || !settings || file.TestBit(TFile::kRecovered)) return 1;
  const std::string cfg = settings->GetTitle();
  if (!Run25QA::Validation::schema(tree)) return 1;
  TTreeReader reader(tree);
  Run25QA::Validation validation(reader,cfg);
  while (reader.Next()) if (validation.check(path)) return 1;
  const auto rows=validation.rows;
  if (rows!=tree->GetEntries()) return 1;
  std::cout << "PASS " << rows << " entries " << cfg << std::endl;
  return 0;
}
