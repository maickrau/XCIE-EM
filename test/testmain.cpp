#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "InternalDeclarations.h"

EMHelperVariables getHelpers(const std::vector<CellMatch>& cellMatches, const std::vector<std::tuple<size_t, size_t, double>>& regionWeights)
{
	return getHelpers(cellMatches, regionWeights, {});
}
