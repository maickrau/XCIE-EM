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

TEST_CASE("kept cells count their reads on pruned variants in the cell likelihood" * doctest::should_fail())
{
	// BUG: cellExtraTreeComponentMatches is sized by numVariants and indexed by the pruned
	// variant, but getCellLogProb / getCellLogProbDerivative look it up while looping over the
	// cell's kept (active) variants, whose entries are always 0. So the reads of a kept cell on
	// pruned variants never enter the cell's escape estimate. Here k1 has 4 reads on the
	// pruned leaf variant X:300; changing that count must change k1's escape derivative.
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

TEST_CASE("variant scores sum to the total log probability used by the EM" * doctest::should_fail())
{
	// BUG: in getVariantLogProbs and getVariantLogProbDerivative the variantExtraTreeComponentMatches
	// term is inside the loop over the variant's active cells, so it is added once per active
	// cell instead of once. getNonnormalizedTotalLogProbNoTrees adds it once. X:100 has two
	// active cells and 2 extra reads from the pruned leaf cell L1.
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

TEST_CASE("extendTreeComponents phases every pruned node from the core" * doctest::should_fail())
{
	// BUG: extendTreeComponents only starts from (a) seed variants of fully pruned components and
	// (b) cells adjacent to variants which lost edges. It never starts from kept cells which lost
	// edges, so a pruned leaf variant on a kept cell (X:300 on k1) is never visited and keeps its
	// random initial phase. Also, (b) loops over pruned variants too and pushes their cells using
	// the pruned variant's random phase, which can orient a whole pruned branch (C3 - X:400 - C4)
	// inconsistently with the core. Here every pruned node starts with the wrong phase.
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

TEST_CASE("runEM output satisfies every edge of perfectly consistent data" * doctest::should_fail())
{
	// BUG: see "extendTreeComponents phases every pruned node from the core"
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

TEST_CASE("runEM phases pruned leaf variants of sparse consistent data correctly" * doctest::should_fail())
{
	// BUG: see "extendTreeComponents phases every pruned node from the core".
	// more variants than cells: many variants are seen in a single cell and are pruned leaves
	// hanging off kept cells. Those are never visited by extendTreeComponents.
	auto data = sparseData(600, 300, 8, 5);
	EMOutput output = runEM(data.matches(), {}, 0, 20, 0.95, 2, {});
	size_t prunedVariants = 0;
	for (bool b : output.helpers.treeComponentVariants) if (b) prunedVariants += 1;
	CHECK(prunedVariants > 10);
	INFO("pruned variants ", prunedVariants);
	CHECK(unsatisfiedEdges(output.result, output.helpers) == 0);
}

TEST_CASE("pruned leaf cells on an XIST variant get the activity implied by XIST" * doctest::should_fail())
{
	// BUG: extendTreeComponents sets a pruned cell's activity so that its reads are on the active
	// chrX ((alt > 0) ^ variantIsMatRef), but for XIST-weighted variants (negative weight) the
	// expressed allele is on the inactive chrX. A leaf cell whose only reads are XIST reads gets
	// the opposite of the activity XIST implies, and the error propagates down the branch.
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

TEST_CASE("an isolated cell-variant pair is phased consistently with zero confidence")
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

TEST_CASE("pruned nodes attached to a confidently phased core get a phase confidence" * doctest::should_fail())
{
	// Probably a regression: getEMAdditions computes confidences only from the active (kept)
	// edges, so every pruned cell and variant gets confidence 0. A leaf variant seen with 20 reads
	// in a single, confidently phased cell is in fact confidently phased (its phase follows from
	// the cell), but it now has confidence 0 and is excluded from all confidence 2 outputs. Before
	// the pruning it had a positive confidence. Same for leaf cells on confidently phased variants.
	auto data = mixedGraph();
	// make the core and the leaf edges strong
	for (auto& e : data.edges) e.count *= 10;
	EMOutput output = runEM(data.matches(), {}, 0, 20, 0.95, 2, {});
	const auto& h = output.helpers;
	REQUIRE(output.additions.cellActiveConfidence[h.cellNameToIndex.at("k1")] > 2);
	CHECK(output.additions.variantPhaseConfidence[h.variantNameToIndex.at("X:300:A:G")] > 2);
	CHECK(output.additions.cellActiveConfidence[h.cellNameToIndex.at("L1")] > 2);
}

}
