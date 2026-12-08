// Tests for the acyclic branch ("tree component") handling in the EM:
// leaves of the cell-variant graph with monoallelic edges are pruned before the EM
// (filterOutAcyclicBranches), their reads are summarized as extra matches, and their
// phases are reconstructed after the EM (extendTreeComponents).

#include <algorithm>
#include <random>
#include <set>
#include <map>
#include "../src/EM.h"
#include "InternalDeclarations.h"
#include "TestHelpers.h"
#include "doctest.h"

using TestHelpers::makeMatch;

namespace
{

const double escapeBoundary = 0.001;

struct Edge
{
	std::string cell;
	std::string variant;
	size_t count;
};

// A dataset where all expression is from the active chrX: each edge has only the allele
// which is on the active chrX given the true phases.
struct ConsistentData
{
	std::map<std::string, bool> variantIsMatRef;
	std::map<std::string, bool> cellIsMatActive;
	std::vector<Edge> edges;
	std::vector<CellMatch> matches() const
	{
		std::vector<CellMatch> result;
		for (const auto& e : edges)
		{
			bool refOnActive = variantIsMatRef.at(e.variant) == cellIsMatActive.at(e.cell);
			result.push_back(makeMatch(e.cell, e.variant, !refOnActive, e.count));
		}
		return result;
	}
};

// Core: cells k1, k2 and variants V1, V2 form a cycle, nothing is pruned.
// Pruned parts:
//   L1: leaf cell on V1
//   T1: leaf variant on core cell k1
//   C3 - T2 - C4: chain hanging off V2 (C4 leaf, then T2, then C3 become leaves)
//   I1 - IV: isolated cell-variant pair
//   JV1 - J1 - JV2 - J2: isolated path
ConsistentData mixedGraph()
{
	ConsistentData data;
	data.variantIsMatRef = { { "X:100:A:G", true }, { "X:200:A:G", false }, { "X:300:A:G", false }, { "X:400:A:G", true }, { "X:500:A:G", true }, { "X:600:A:G", false }, { "X:700:A:G", true } };
	data.cellIsMatActive = { { "k1", true }, { "k2", false }, { "L1", false }, { "C3", true }, { "C4", false }, { "I1", false }, { "J1", true }, { "J2", false } };
	data.edges = {
		{ "k1", "X:100:A:G", 3 }, { "k1", "X:200:A:G", 3 }, { "k2", "X:100:A:G", 3 }, { "k2", "X:200:A:G", 3 },
		{ "L1", "X:100:A:G", 2 },
		{ "k1", "X:300:A:G", 4 },
		{ "C3", "X:200:A:G", 1 }, { "C3", "X:400:A:G", 2 }, { "C4", "X:400:A:G", 3 },
		{ "I1", "X:500:A:G", 2 },
		{ "J1", "X:600:A:G", 1 }, { "J1", "X:700:A:G", 2 }, { "J2", "X:700:A:G", 1 },
	};
	return data;
}

const std::set<std::string> corePrunedNoneVariants { "X:100:A:G", "X:200:A:G" };
const std::set<std::string> coreCells { "k1", "k2" };

bool edgeSatisfied(const EMResult& result, size_t cell, const std::tuple<size_t, size_t, size_t>& edge)
{
	const bool refOnActive = result.variantIsMatRef[std::get<0>(edge)] == result.cellIsMatActive[cell];
	return refOnActive ? std::get<2>(edge) == 0 : std::get<1>(edge) == 0;
}

size_t unsatisfiedEdges(const EMResult& result, const EMHelperVariables& helpers)
{
	size_t count = 0;
	for (size_t cell = 0; cell < helpers.numCells(); cell++)
	{
		for (const auto& edge : helpers.allVariantsPerCell[cell])
		{
			if (!edgeSatisfied(result, cell, edge)) count += 1;
		}
	}
	return count;
}

EMResult truthResult(const ConsistentData& data, const EMHelperVariables& helpers)
{
	EMResult result = initializeResult(helpers);
	for (const auto& pair : data.variantIsMatRef) result.variantIsMatRef[helpers.variantNameToIndex.at(pair.first)] = pair.second;
	for (const auto& pair : data.cellIsMatActive) result.cellIsMatActive[helpers.cellNameToIndex.at(pair.first)] = pair.second;
	for (auto& e : result.variantEscapeFraction) e = 0.3;
	for (auto& e : result.cellEscapeFraction) e = 0.3;
	return result;
}

void checkMirroredAdjacency(const std::vector<std::vector<std::tuple<size_t, size_t, size_t>>>& cellsPerVariant, const std::vector<std::vector<std::tuple<size_t, size_t, size_t>>>& variantsPerCell)
{
	size_t edges1 = 0;
	size_t edges2 = 0;
	for (size_t cell = 0; cell < variantsPerCell.size(); cell++)
	{
		for (const auto& t : variantsPerCell[cell])
		{
			edges1 += 1;
			const auto& other = cellsPerVariant[std::get<0>(t)];
			CHECK(std::find(other.begin(), other.end(), std::make_tuple(cell, std::get<1>(t), std::get<2>(t))) != other.end());
		}
	}
	for (const auto& list : cellsPerVariant) edges2 += list.size();
	CHECK(edges1 == edges2);
}

}

TEST_SUITE("TreeComponents")
{

TEST_CASE("pruning removes leaves and chains but keeps cycles")
{
	auto data = mixedGraph();
	EMHelperVariables helpers = getHelpers(data.matches(), {});
	for (const auto& pair : helpers.variantNameToIndex)
	{
		INFO("variant ", pair.first);
		bool expectedTree = corePrunedNoneVariants.count(pair.first) == 0;
		CHECK(helpers.treeComponentVariants[pair.second] == expectedTree);
		if (expectedTree) CHECK(helpers.activeCellsPerVariant[pair.second].empty());
	}
	for (const auto& pair : helpers.cellNameToIndex)
	{
		INFO("cell ", pair.first);
		bool expectedTree = coreCells.count(pair.first) == 0;
		CHECK(helpers.treeComponentCells[pair.second] == expectedTree);
		if (expectedTree) CHECK(helpers.activeVariantsPerCell[pair.second].empty());
	}
	SUBCASE("core keeps exactly its own edges")
	{
		for (const std::string cell : { "k1", "k2" })
		{
			const auto& edges = helpers.activeVariantsPerCell[helpers.cellNameToIndex.at(cell)];
			REQUIRE(edges.size() == 2);
			for (const auto& t : edges) CHECK(helpers.treeComponentVariants[std::get<0>(t)] == false);
		}
		for (const std::string variant : { "X:100:A:G", "X:200:A:G" })
		{
			const auto& edges = helpers.activeCellsPerVariant[helpers.variantNameToIndex.at(variant)];
			REQUIRE(edges.size() == 2);
			for (const auto& t : edges) CHECK(helpers.treeComponentCells[std::get<0>(t)] == false);
		}
	}
	SUBCASE("active adjacency lists stay mirror images and all lists keep every edge")
	{
		checkMirroredAdjacency(helpers.activeCellsPerVariant, helpers.activeVariantsPerCell);
		checkMirroredAdjacency(helpers.allCellsPerVariant, helpers.allVariantsPerCell);
		size_t allEdges = 0;
		for (const auto& list : helpers.allVariantsPerCell) allEdges += list.size();
		CHECK(allEdges == data.edges.size());
	}
}

TEST_CASE("pruning keeps leaves with biallelic edges")
{
	auto data = mixedGraph();
	auto matches = data.matches();
	// leaf cell B1 on V1 with both alleles: informative about escape, so not pruned
	matches.push_back(makeMatch("B1", "X:100:A:G", false, 1));
	matches.push_back(makeMatch("B1", "X:100:A:G", true, 1));
	// leaf variant BV on k2 with both alleles
	matches.push_back(makeMatch("k2", "X:900:A:G", false, 2));
	matches.push_back(makeMatch("k2", "X:900:A:G", true, 1));
	EMHelperVariables helpers = getHelpers(matches, {});
	CHECK(!helpers.treeComponentCells[helpers.cellNameToIndex.at("B1")]);
	CHECK(helpers.activeVariantsPerCell[helpers.cellNameToIndex.at("B1")].size() == 1);
	CHECK(!helpers.treeComponentVariants[helpers.variantNameToIndex.at("X:900:A:G")]);
	CHECK(helpers.activeCellsPerVariant[helpers.variantNameToIndex.at("X:900:A:G")].size() == 1);
	// the monoallelic leaf L1 is still pruned
	CHECK(helpers.treeComponentCells[helpers.cellNameToIndex.at("L1")]);
}

TEST_CASE("pruning picks exactly one seed variant per fully pruned component")
{
	auto data = mixedGraph();
	EMHelperVariables helpers = getHelpers(data.matches(), {});
	std::set<std::string> seedNames;
	for (size_t v : helpers.treeComponentSeedVariants)
	{
		for (const auto& pair : helpers.variantNameToIndex) if (pair.second == v) seedNames.insert(pair.first);
	}
	REQUIRE(helpers.treeComponentSeedVariants.size() == 2);
	CHECK(seedNames.count("X:500:A:G") == 1);
	CHECK((seedNames.count("X:600:A:G") + seedNames.count("X:700:A:G")) == 1);
	for (size_t v : helpers.treeComponentSeedVariants) CHECK(helpers.treeComponentVariants[v]);
}

TEST_CASE("filterOutAcyclicBranches on raw adjacency lists")
{
	SUBCASE("star: a variant with only leaf cells is pruned completely")
	{
		std::vector<std::vector<std::tuple<size_t, size_t, size_t>>> cellsPerVariant { { std::make_tuple<size_t, size_t, size_t>(0, 1, 0), std::make_tuple<size_t, size_t, size_t>(1, 0, 2), std::make_tuple<size_t, size_t, size_t>(2, 3, 0) } };
		std::vector<std::vector<std::tuple<size_t, size_t, size_t>>> variantsPerCell { { std::make_tuple<size_t, size_t, size_t>(0, 1, 0) }, { std::make_tuple<size_t, size_t, size_t>(0, 0, 2) }, { std::make_tuple<size_t, size_t, size_t>(0, 3, 0) } };
		std::vector<size_t> seeds;
		std::vector<bool> treeVariants(1, false);
		std::vector<bool> treeCells(3, false);
		filterOutAcyclicBranches(cellsPerVariant, variantsPerCell, seeds, treeVariants, treeCells);
		CHECK(treeVariants == std::vector<bool> { true });
		CHECK(treeCells == std::vector<bool> { true, true, true });
		CHECK(seeds == std::vector<size_t> { 0 });
		CHECK(cellsPerVariant[0].empty());
		for (const auto& list : variantsPerCell) CHECK(list.empty());
	}
	SUBCASE("long path is pruned completely from both ends")
	{
		// v0 - c0 - v1 - c1 - v2 - c2 - v3
		const size_t n = 4;
		std::vector<std::vector<std::tuple<size_t, size_t, size_t>>> cellsPerVariant(n);
		std::vector<std::vector<std::tuple<size_t, size_t, size_t>>> variantsPerCell(n - 1);
		for (size_t c = 0; c + 1 < n; c++)
		{
			for (size_t v : { c, c + 1 })
			{
				cellsPerVariant[v].emplace_back(c, 1, 0);
				variantsPerCell[c].emplace_back(v, 1, 0);
			}
		}
		std::vector<size_t> seeds;
		std::vector<bool> treeVariants(n, false);
		std::vector<bool> treeCells(n - 1, false);
		filterOutAcyclicBranches(cellsPerVariant, variantsPerCell, seeds, treeVariants, treeCells);
		CHECK(std::count(treeVariants.begin(), treeVariants.end(), true) == (long)n);
		CHECK(std::count(treeCells.begin(), treeCells.end(), true) == (long)(n - 1));
		CHECK(seeds.size() == 1);
	}
	SUBCASE("even cycle is not pruned")
	{
		// c0 - v0 - c1 - v1 - c0
		std::vector<std::vector<std::tuple<size_t, size_t, size_t>>> cellsPerVariant { { std::make_tuple<size_t, size_t, size_t>(0, 1, 0), std::make_tuple<size_t, size_t, size_t>(1, 1, 0) }, { std::make_tuple<size_t, size_t, size_t>(0, 0, 1), std::make_tuple<size_t, size_t, size_t>(1, 0, 1) } };
		std::vector<std::vector<std::tuple<size_t, size_t, size_t>>> variantsPerCell { { std::make_tuple<size_t, size_t, size_t>(0, 1, 0), std::make_tuple<size_t, size_t, size_t>(1, 0, 1) }, { std::make_tuple<size_t, size_t, size_t>(0, 1, 0), std::make_tuple<size_t, size_t, size_t>(1, 0, 1) } };
		auto before1 = cellsPerVariant;
		auto before2 = variantsPerCell;
		std::vector<size_t> seeds;
		std::vector<bool> treeVariants(2, false);
		std::vector<bool> treeCells(2, false);
		filterOutAcyclicBranches(cellsPerVariant, variantsPerCell, seeds, treeVariants, treeCells);
		CHECK(treeVariants == std::vector<bool> { false, false });
		CHECK(treeCells == std::vector<bool> { false, false });
		CHECK(seeds.empty());
		CHECK(cellsPerVariant == before1);
		CHECK(variantsPerCell == before2);
	}
}

TEST_CASE("pruned nodes on random graphs are exactly those outside the 2-core of monoallelic edges")
{
	// Reference: repeatedly remove any node with exactly one remaining edge if that edge is monoallelic.
	for (size_t seed = 0; seed < 50; seed++)
	{
		INFO("seed ", seed);
		std::mt19937 rng(seed);
		std::uniform_real_distribution<double> u(0, 1);
		size_t numCells = 5 + seed % 30;
		size_t numVariants = 5 + (seed * 7) % 30;
		double density = 0.03 + 0.15 * u(rng);
		std::vector<CellMatch> matches;
		for (size_t c = 0; c < numCells; c++)
		{
			bool any = false;
			for (size_t v = 0; v < numVariants; v++)
			{
				if (u(rng) > density && !(v + 1 == numVariants && !any)) continue;
				any = true;
				size_t ref = u(rng) < 0.6 ? 1 + rng() % 3 : 0;
				size_t alt = (ref == 0 || u(rng) < 0.2) ? 1 + rng() % 3 : 0;
				if (ref > 0) matches.push_back(makeMatch("c" + std::to_string(c), "X:" + std::to_string(v + 1) + ":A:G", false, ref));
				if (alt > 0) matches.push_back(makeMatch("c" + std::to_string(c), "X:" + std::to_string(v + 1) + ":A:G", true, alt));
			}
		}
		EMHelperVariables helpers = getHelpers(matches, {});
		// reference implementation
		auto cellsPerVariant = helpers.allCellsPerVariant;
		auto variantsPerCell = helpers.allVariantsPerCell;
		std::vector<bool> removedVariant(helpers.numVariants(), false);
		std::vector<bool> removedCell(helpers.numCells(), false);
		auto remainingCellEdges = [&](size_t cell) { std::vector<std::tuple<size_t, size_t, size_t>> r; for (auto t : variantsPerCell[cell]) if (!removedVariant[std::get<0>(t)]) r.push_back(t); return r; };
		auto remainingVariantEdges = [&](size_t variant) { std::vector<std::tuple<size_t, size_t, size_t>> r; for (auto t : cellsPerVariant[variant]) if (!removedCell[std::get<0>(t)]) r.push_back(t); return r; };
		bool changed = true;
		while (changed)
		{
			changed = false;
			for (size_t cell = 0; cell < helpers.numCells(); cell++)
			{
				if (removedCell[cell]) continue;
				auto r = remainingCellEdges(cell);
				if (r.size() == 0 || (r.size() == 1 && (std::get<1>(r[0]) == 0 || std::get<2>(r[0]) == 0)))
				{
					removedCell[cell] = true;
					changed = true;
				}
			}
			for (size_t variant = 0; variant < helpers.numVariants(); variant++)
			{
				if (removedVariant[variant]) continue;
				auto r = remainingVariantEdges(variant);
				if (r.size() == 0 || (r.size() == 1 && (std::get<1>(r[0]) == 0 || std::get<2>(r[0]) == 0)))
				{
					removedVariant[variant] = true;
					changed = true;
				}
			}
		}
		CHECK(helpers.treeComponentCells == removedCell);
		CHECK(helpers.treeComponentVariants == removedVariant);
		checkMirroredAdjacency(helpers.activeCellsPerVariant, helpers.activeVariantsPerCell);
		for (size_t v = 0; v < helpers.numVariants(); v++)
		{
			for (auto t : helpers.activeCellsPerVariant[v])
			{
				CHECK(!helpers.treeComponentCells[std::get<0>(t)]);
				CHECK(!helpers.treeComponentVariants[v]);
			}
		}
	}
}

TEST_CASE("variantExtraTreeComponentMatches counts reads of pruned cells on kept variants")
{
	auto data = mixedGraph();
	EMHelperVariables helpers = getHelpers(data.matches(), {});
	CHECK(helpers.variantExtraTreeComponentMatches[helpers.variantNameToIndex.at("X:100:A:G")] == 2);
	CHECK(helpers.variantExtraTreeComponentMatches[helpers.variantNameToIndex.at("X:200:A:G")] == 1);
	for (const std::string v : { "X:300:A:G", "X:400:A:G", "X:500:A:G", "X:600:A:G", "X:700:A:G" })
	{
		CHECK(helpers.variantExtraTreeComponentMatches[helpers.variantNameToIndex.at(v)] == 0);
	}
	size_t total = 0;
	for (const auto& e : data.edges) total += e.count;
	CHECK(helpers.totalCoverage == total);
}

TEST_CASE("kept cells count their reads on pruned variants in the cell likelihood")
{
	auto data = mixedGraph();
	auto dataMore = data;
	for (auto& e : dataMore.edges) if (e.variant == "X:300:A:G") e.count = 40;
	EMHelperVariables helpers = getHelpers(data.matches(), {});
	EMHelperVariables helpersMore = getHelpers(dataMore.matches(), {});
	REQUIRE(helpers.treeComponentVariants[helpers.variantNameToIndex.at("X:300:A:G")]);
	const size_t k1 = helpers.cellNameToIndex.at("k1");
	REQUIRE(helpersMore.cellNameToIndex.at("k1") == k1);
	EMResult result = truthResult(data, helpers);
	std::vector<bool> ignoreNothing(helpers.numVariants(), false);
	double derivative = getCellLogProbDerivative(result, helpers, k1, 0.3, true, ignoreNothing);
	double derivativeMore = getCellLogProbDerivative(result, helpersMore, k1, 0.3, true, ignoreNothing);
	CHECK(derivativeMore < derivative);
	CHECK(helpers.cellExtraTreeComponentMatches.size() == helpers.numCells());
}

TEST_CASE("variant scores sum to the total log probability used by the EM")
{
	auto data = mixedGraph();
	EMHelperVariables helpers = getHelpers(data.matches(), {});
	EMResult result = truthResult(data, helpers);
	double sum = 0;
	for (size_t v = 0; v < helpers.numVariants(); v++)
	{
		sum += getVariantLogProbs(result, helpers, v, result.variantEscapeFraction[v], result.variantIsMatRef[v]);
	}
	CHECK(sum == doctest::Approx(getTotalLogProbNoTrees(result, helpers)));
}

TEST_CASE("variant escape derivative matches the numeric derivative with pruned cells")
{
	auto data = mixedGraph();
	EMHelperVariables helpers = getHelpers(data.matches(), {});
	EMResult result = truthResult(data, helpers);
	const double h = 1e-6;
	for (const std::string name : { "X:100:A:G", "X:200:A:G" })
	{
		size_t v = helpers.variantNameToIndex.at(name);
		for (double Xe : { 0.05, 0.3, 0.7 })
		{
			for (bool mat : { true, false })
			{
				double numeric = (getVariantLogProbs(result, helpers, v, Xe + h, mat) - getVariantLogProbs(result, helpers, v, Xe - h, mat)) / (2 * h);
				CHECK(getVariantLogProbDerivative(result, helpers, v, Xe, mat) == doctest::Approx(numeric).epsilon(1e-4).scale(1));
			}
		}
	}
}

TEST_CASE("extendTreeComponents keeps pruned nodes that are already consistent")
{
	auto data = mixedGraph();
	EMHelperVariables helpers = getHelpers(data.matches(), {});
	EMResult result = truthResult(data, helpers);
	extendTreeComponents(result, helpers);
	CHECK(unsatisfiedEdges(result, helpers) == 0);
	for (const std::string cell : { "k1", "k2" }) CHECK(result.cellEscapeFraction[helpers.cellNameToIndex.at(cell)] == 0.3);
	for (const std::string variant : { "X:100:A:G", "X:200:A:G" }) CHECK(result.variantEscapeFraction[helpers.variantNameToIndex.at(variant)] == 0.3);
}

TEST_CASE("extendTreeComponents phases every pruned node from the core")
{
	auto data = mixedGraph();
	EMHelperVariables helpers = getHelpers(data.matches(), {});
	EMResult result = truthResult(data, helpers);
	for (size_t v = 0; v < helpers.numVariants(); v++) if (helpers.treeComponentVariants[v]) result.variantIsMatRef[v] = !result.variantIsMatRef[v];
	for (size_t c = 0; c < helpers.numCells(); c++) if (helpers.treeComponentCells[c]) result.cellIsMatActive[c] = !result.cellIsMatActive[c];
	extendTreeComponents(result, helpers);
	CHECK(unsatisfiedEdges(result, helpers) == 0);
	// pruned nodes attached to the core get the true phase, since the core is at the truth
	for (const std::string variant : { "X:300:A:G", "X:400:A:G" }) CHECK(result.variantIsMatRef[helpers.variantNameToIndex.at(variant)] == data.variantIsMatRef.at(variant));
	for (const std::string cell : { "L1", "C3", "C4" }) CHECK(result.cellIsMatActive[helpers.cellNameToIndex.at(cell)] == data.cellIsMatActive.at(cell));
	for (size_t v = 0; v < helpers.numVariants(); v++) if (helpers.treeComponentVariants[v]) CHECK(result.variantEscapeFraction[v] == escapeBoundary);
	for (size_t c = 0; c < helpers.numCells(); c++) if (helpers.treeComponentCells[c]) CHECK(result.cellEscapeFraction[c] == escapeBoundary);
}

TEST_CASE("runEM output satisfies every edge of perfectly consistent data")
{
	auto data = mixedGraph();
	EMHelperVariables helpers = getHelpers(data.matches(), {});
	size_t failingSeeds = 0;
	for (size_t seed = 0; seed < 10; seed++)
	{
		EMOutput output = runEM(data.matches(), {}, seed, 20, 0.95, 1, {});
		if (unsatisfiedEdges(output.result, output.helpers) > 0) failingSeeds += 1;
	}
	CHECK(failingSeeds == 0);
}

namespace
{

ConsistentData sparseData(size_t numVariants, size_t numCells, size_t maxReadsPerCell, size_t seed)
{
	std::mt19937 rng(seed);
	std::uniform_real_distribution<double> u(0, 1);
	ConsistentData data;
	for (size_t v = 0; v < numVariants; v++) data.variantIsMatRef["X:" + std::to_string(v + 1) + ":A:G"] = u(rng) < 0.5;
	for (size_t c = 0; c < numCells; c++)
	{
		std::string cell = "c" + std::to_string(c);
		data.cellIsMatActive[cell] = u(rng) < 0.5;
		size_t reads = 1 + rng() % maxReadsPerCell;
		std::set<size_t> variants;
		for (size_t r = 0; r < reads; r++) variants.insert(rng() % numVariants);
		for (size_t v : variants) data.edges.push_back({ cell, "X:" + std::to_string(v + 1) + ":A:G", 1 + rng() % 2 });
	}
	return data;
}

}

TEST_CASE("runEM phases pruned leaf cells of sparse consistent data correctly")
{
	// many cells per variant: the pruned nodes are leaf cells hanging off kept variants
	auto data = sparseData(60, 300, 4, 3);
	EMOutput output = runEM(data.matches(), {}, 0, 20, 0.95, 2, {});
	size_t prunedCells = 0;
	for (bool b : output.helpers.treeComponentCells) if (b) prunedCells += 1;
	CHECK(prunedCells > 10);
	CHECK(unsatisfiedEdges(output.result, output.helpers) == 0);
}

TEST_CASE("runEM phases pruned leaf variants of sparse consistent data correctly")
{
	auto data = sparseData(600, 300, 8, 5);
	EMOutput output = runEM(data.matches(), {}, 0, 20, 0.95, 2, {});
	size_t prunedVariants = 0;
	for (bool b : output.helpers.treeComponentVariants) if (b) prunedVariants += 1;
	CHECK(prunedVariants > 10);
	INFO("pruned variants ", prunedVariants);
	CHECK(unsatisfiedEdges(output.result, output.helpers) == 0);
}

TEST_CASE("pruned leaf cells on an XIST variant get the activity implied by XIST")
{
	auto data = mixedGraph();
	// make X:100 an XIST variant: its reads come from the inactive chrX
	std::vector<CellMatch> matches;
	for (const auto& e : data.edges)
	{
		bool refOnActive = data.variantIsMatRef.at(e.variant) == data.cellIsMatActive.at(e.cell);
		bool expressedIsRef = (e.variant == "X:100:A:G") ? !refOnActive : refOnActive;
		matches.push_back(makeMatch(e.cell, e.variant, !expressedIsRef, e.count));
	}
	std::vector<std::tuple<size_t, size_t, double>> weights { std::make_tuple<size_t, size_t, double>(50, 150, -1) };
	EMHelperVariables helpers = getHelpers(matches, weights);
	REQUIRE(helpers.variantWeight[helpers.variantNameToIndex.at("X:100:A:G")] == -1);
	REQUIRE(helpers.treeComponentCells[helpers.cellNameToIndex.at("L1")]);
	EMResult result = truthResult(data, helpers);
	extendTreeComponents(result, helpers);
	CHECK(result.cellIsMatActive[helpers.cellNameToIndex.at("L1")] == data.cellIsMatActive.at("L1"));
	SUBCASE("through runEM")
	{
		EMOutput output = runEM(matches, {}, 0, 20, 0.95, 2, weights);
		const auto& h = output.helpers;
		bool flip = output.result.variantIsMatRef[h.variantNameToIndex.at("X:200:A:G")] != data.variantIsMatRef.at("X:200:A:G");
		CHECK((output.result.cellIsMatActive[h.cellNameToIndex.at("L1")] != data.cellIsMatActive.at("L1")) == flip);
	}
}

TEST_CASE("an isolated cell-variant pair is phased consistently with zero confidence" * doctest::should_fail())
{
	std::vector<CellMatch> matches { makeMatch("c", "X:1:A:G", false, 5) };
	EMOutput output = runEM(matches, {}, 0, 20, 0.95, 1, {});
	REQUIRE(output.helpers.numVariants() == 1);
	REQUIRE(output.helpers.numCells() == 1);
	CHECK(output.helpers.treeComponentVariants[0]);
	CHECK(output.helpers.treeComponentCells[0]);
	// ref read is on the active chrX
	CHECK(output.result.variantIsMatRef[0] == output.result.cellIsMatActive[0]);
	// flipping both is equally good, so there's no information about either phase on its own
	CHECK(output.additions.variantPhaseConfidence[0] == doctest::Approx(0));
	CHECK(output.additions.cellActiveConfidence[0] == doctest::Approx(0));
}

TEST_CASE("pruned nodes attached to a confidently phased core get a phase confidence")
{
	auto data = mixedGraph();
	// make the core and the leaf edges strong
	for (auto& e : data.edges) e.count *= 10;
	EMOutput output = runEM(data.matches(), {}, 0, 20, 0.95, 2, {});
	const auto& h = output.helpers;
	REQUIRE(output.additions.cellActiveConfidence[h.cellNameToIndex.at("k1")] > 2);
	CHECK(output.additions.variantPhaseConfidence[h.variantNameToIndex.at("X:300:A:G")] > 2);
	CHECK(output.additions.cellActiveConfidence[h.cellNameToIndex.at("L1")] > 2);
}


namespace
{

// like unsatisfiedEdges, but on XIST-weighted variants (negative weight) the expressed allele
// must be on the inactive chrX
size_t unsatisfiedEdgesWithXIST(const EMResult& result, const EMHelperVariables& helpers)
{
	size_t count = 0;
	for (size_t cell = 0; cell < helpers.numCells(); cell++)
	{
		for (const auto& edge : helpers.allVariantsPerCell[cell])
		{
			const size_t variant = std::get<0>(edge);
			bool refOnExpressed = result.variantIsMatRef[variant] == result.cellIsMatActive[cell];
			if (helpers.variantWeight[variant] < 0) refOnExpressed = !refOnExpressed;
			if (refOnExpressed ? std::get<2>(edge) != 0 : std::get<1>(edge) != 0) count += 1;
		}
	}
	return count;
}

// matches where XIST variants (given by name) are expressed from the inactive chrX
std::vector<CellMatch> matchesWithXIST(const ConsistentData& data, const std::set<std::string>& xistVariants)
{
	std::vector<CellMatch> matches;
	for (const auto& e : data.edges)
	{
		bool refOnActive = data.variantIsMatRef.at(e.variant) == data.cellIsMatActive.at(e.cell);
		bool expressedIsRef = xistVariants.count(e.variant) ? !refOnActive : refOnActive;
		matches.push_back(makeMatch(e.cell, e.variant, !expressedIsRef, e.count));
	}
	return matches;
}

}

TEST_CASE("XIST flip is applied along pruned branches, not only at their roots" * doctest::should_fail())
{
	// BUG: extendTreeComponents applies the XIST flip when pushing the roots of pruned branches,
	// but the propagation inside the while loop still uses (alt > 0) ^ phase without the flip.
	// A pruned XIST variant therefore passes the wrong activity on to its pruned cells.
	auto data = mixedGraph();
	// the chain C3 - X:400 - C4 hangs off the kept variant X:200. Make X:400 an XIST variant.
	std::vector<std::tuple<size_t, size_t, double>> weights { std::make_tuple<size_t, size_t, double>(350, 450, -1) };
	auto matches = matchesWithXIST(data, { "X:400:A:G" });
	EMHelperVariables helpers = getHelpers(matches, weights);
	REQUIRE(helpers.variantWeight[helpers.variantNameToIndex.at("X:400:A:G")] == -1);
	REQUIRE(helpers.treeComponentVariants[helpers.variantNameToIndex.at("X:400:A:G")]);
	REQUIRE(helpers.treeComponentCells[helpers.cellNameToIndex.at("C4")]);
	EMResult result = truthResult(data, helpers);
	extendTreeComponents(result, helpers);
	CHECK(unsatisfiedEdgesWithXIST(result, helpers) == 0);
	CHECK(result.cellIsMatActive[helpers.cellNameToIndex.at("C4")] == data.cellIsMatActive.at("C4"));
	SUBCASE("in a fully pruned component started from a seed")
	{
		// isolated path JV1 - J1 - JV2 - J2 with JV1 as XIST
		std::vector<std::tuple<size_t, size_t, double>> weights2 { std::make_tuple<size_t, size_t, double>(550, 650, -1) };
		auto matches2 = matchesWithXIST(data, { "X:600:A:G" });
		EMHelperVariables helpers2 = getHelpers(matches2, weights2);
		EMResult result2 = truthResult(data, helpers2);
		extendTreeComponents(result2, helpers2);
		CHECK(unsatisfiedEdgesWithXIST(result2, helpers2) == 0);
	}
}

TEST_CASE("kept cells count weighted reads on pruned PAR and XIST variants" * doctest::should_fail())
{
	// BUG: cellExtraTreeComponentMatches is now a weighted double (count * variantWeight), but it is
	// passed to logprob / logprobDerivativeCe which take the count as size_t, so it's truncated:
	// 4 reads on a pruned PAR variant (weight 0.1) give 0.4, truncated to 0 reads. XIST variants
	// have weight -1, so their reads are subtracted from the cell's other pruned reads, and when
	// the sum is negative it is skipped entirely. The pruned reads of a kept cell are always on
	// the chrX which the model treats as expressed (the variant is phased to agree), so they
	// should count with |weight|.
	auto data = mixedGraph();
	const size_t pruned = 4; // reads of k1 on the pruned leaf variant X:300
	auto derivativeContribution = [&](double weight)
	{
		std::vector<std::tuple<size_t, size_t, double>> weights;
		if (weight != 1) weights.emplace_back(250, 350, weight);
		auto matches = weight < 0 ? matchesWithXIST(data, { "X:300:A:G" }) : data.matches();
		EMHelperVariables helpers = getHelpers(matches, weights);
		REQUIRE(helpers.treeComponentVariants[helpers.variantNameToIndex.at("X:300:A:G")]);
		const size_t k1 = helpers.cellNameToIndex.at("k1");
		EMResult result = truthResult(data, helpers);
		std::vector<bool> ignoreNothing(helpers.numVariants(), false);
		double with = getCellLogProbDerivative(result, helpers, k1, 0.3, true, ignoreNothing);
		helpers.cellExtraTreeComponentMatches[k1] = 0;
		double without = getCellLogProbDerivative(result, helpers, k1, 0.3, true, ignoreNothing);
		return with - without;
	};
	double full = derivativeContribution(1);
	REQUIRE(full < 0);
	INFO("contribution of ", pruned, " unweighted reads: ", full);
	CHECK(derivativeContribution(0.1) == doctest::Approx(0.1 * full));
	CHECK(derivativeContribution(-1) == doctest::Approx(full));
}

TEST_CASE("output helpers don't count pruned reads twice" * doctest::should_fail())
{
	// BUG: runEM copies allCellsPerVariant / allVariantsPerCell into the active lists before
	// getEMAdditions, so the pruned edges are now included directly, but the extra-match terms
	// (variantExtraTreeComponentMatches, cellExtraTreeComponentMatches) are still added on top.
	// The pruned reads are counted twice in the escape estimates, confidence intervals and
	// confidences in getEMAdditions, and in any later getVariantLogProbs / getCellLogProb call
	// on output.helpers. Per-variant and per-cell scores should then sum to the total.
	auto data = mixedGraph();
	EMOutput output = runEM(data.matches(), {}, 0, 20, 0.95, 1, {});
	const auto& h = output.helpers;
	double variantSum = 0;
	for (size_t v = 0; v < h.numVariants(); v++) variantSum += getVariantLogProbs(output.result, h, v, output.result.variantEscapeFraction[v], output.result.variantIsMatRef[v]);
	std::vector<bool> ignoreNothing(h.numVariants(), false);
	double cellSum = 0;
	for (size_t c = 0; c < h.numCells(); c++) cellSum += getCellLogProb(output.result, h, c, output.result.cellEscapeFraction[c], output.result.cellIsMatActive[c], ignoreNothing);
	double total = getTotalLogProb(output.result, h);
	CHECK(variantSum == doctest::Approx(total));
	CHECK(cellSum == doctest::Approx(total));
}

TEST_CASE("the EM objective includes the reads of kept cells on pruned variants" * doctest::should_fail())
{
	// BUG (minor): maximizeCellStates optimizes Ce with getCellLogProb, which includes the kept
	// cell's reads on pruned variants (cellExtraTreeComponentMatches), but the EM objective
	// getTotalLogProbNoTrees only adds the pruned cells' reads on kept variants
	// (variantExtraTreeComponentMatches). The cell updates and the objective used for convergence
	// logging and for picking the best of several runs disagree, so per-cell scores don't sum to it.
	auto data = mixedGraph();
	EMHelperVariables helpers = getHelpers(data.matches(), {});
	EMResult result = truthResult(data, helpers);
	std::vector<bool> ignoreNothing(helpers.numVariants(), false);
	double cellSum = 0;
	for (size_t c = 0; c < helpers.numCells(); c++) cellSum += getCellLogProb(result, helpers, c, result.cellEscapeFraction[c], result.cellIsMatActive[c], ignoreNothing);
	CHECK(cellSum == doctest::Approx(getTotalLogProbNoTrees(result, helpers)));
}

TEST_CASE("leaf cells don't add to the phase confidence of the variant they were phased from" * doctest::should_fail())
{
	// BUG (design): getEMAdditions now uses all edges, so a kept variant's confidence includes its
	// pruned leaf cells. Their activity was derived from the variant itself in extendTreeComponents,
	// so they agree with it by construction and carry no information about its phase, but each one
	// adds its reads to the confidence. The isolated cell-variant pair test shows the same thing:
	// a lone pair with 5 reads gets confidence 3.47 for both. Adding 10 leaf cells to X:100 should
	// not change its confidence much.
	auto data = mixedGraph();
	auto withLeaves = data;
	for (size_t i = 0; i < 10; i++)
	{
		std::string cell = "leaf" + std::to_string(i);
		withLeaves.cellIsMatActive[cell] = i % 2 == 0;
		withLeaves.edges.push_back({ cell, "X:100:A:G", 3 });
	}
	EMOutput output = runEM(data.matches(), {}, 0, 20, 0.95, 2, {});
	EMOutput outputLeaves = runEM(withLeaves.matches(), {}, 0, 20, 0.95, 2, {});
	double confidence = output.additions.variantPhaseConfidence[output.helpers.variantNameToIndex.at("X:100:A:G")];
	double confidenceLeaves = outputLeaves.additions.variantPhaseConfidence[outputLeaves.helpers.variantNameToIndex.at("X:100:A:G")];
	INFO("without leaves ", confidence, " with leaves ", confidenceLeaves);
	CHECK(confidenceLeaves < confidence + 1);
}

}
