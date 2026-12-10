#include "VertexSelectionQAReader.h"
#include <TSystem.h>

// input is a ROOT filename or an isolated directory wildcard.
void validateVertexSelectionQA(const char* input)
{
  const auto result = VertexQAStudy::read(input, [](VertexQAStudy::Row&) {});
  result.print(std::cout);
  if (!result.ok()) gSystem->Exit(1);
}
