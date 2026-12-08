#include <tuple>
#include <regex>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <sstream>
#include <cassert>
#include <random>
#include <algorithm>
#include "Logger.h"
#include "EM.h"
#include "Common.h"
#include "FileHandler.h"
#include "AlleleSpecificExpression.h"

const double epsilon = 0.0001; // comparisons should be strict but add an epsilon because of float rounding issues
const double escapeBoundary = 0.001; // bounds X-chromosome inactivation escape to 0+this .. 1-this
const double maxEscape = 1.0;

struct EMCache
{
public:
	std::vector<double> variantMatScores;
	std::vector<double> variantPatScores;
	std::vector<double> variantXeMat;
	std::vector<double> variantXePat;
	std::vector<bool> hasVariant;
	std::vector<double> cellMatScores;
	std::vector<double> cellPatScores;
	std::vector<double> cellCeMat;
	std::vector<double> cellCePat;
	std::vector<bool> hasCell;
};

struct NoiseMaker
{
public:
	double getNoise()
	{
		return magnitude * normalDistribution(generator);
	}
	void initializeSeed(const size_t seed)
	{
		generator = std::mt19937 { seed };
	}
	double magnitude;
private:
	std::mt19937 generator;
	std::normal_distribution<> normalDistribution;
};

size_t EMHelperVariables::numVariants() const
{
	return variantNameToIndex.size();
}

size_t EMHelperVariables::numCells() const
{
	return cellNameToIndex.size();
}

void initializeRandomly(EMResult& result, const std::unordered_map<size_t, bool>& forcedPhases, const size_t randomSeed)
{
	std::mt19937 mt(randomSeed);
	std::uniform_real_distribution<double> uniform(0, 1);
	for (size_t i = 0; i < result.cellIsMatActive.size(); i++)
	{
		if (uniform(mt) < 0.5)
		{
			result.cellIsMatActive[i] = true;
		}
	}
	for (size_t i = 0; i < result.variantIsMatRef.size(); i++)
	{
		if (forcedPhases.count(i) == 1)
		{
			result.variantIsMatRef[i] = forcedPhases.at(i);
		}
		else
		{
			if (uniform(mt) < 0.5)
			{
				result.variantIsMatRef[i] = true;
			}
		}
	}
	for (size_t i = 0; i < result.variantEscapeFraction.size(); i++)
	{
		result.variantEscapeFraction[i] = escapeBoundary + (maxEscape - 2.0 * maxEscape * escapeBoundary) * uniform(mt);
	}
	for (size_t i = 0; i < result.cellEscapeFraction.size(); i++)
	{
		result.cellEscapeFraction[i] = escapeBoundary + (maxEscape - 2.0 * maxEscape * escapeBoundary) * uniform(mt);
	}
}

double logprob(const size_t n, const double cellCoverageFraction, const double variantCoverage, const double cellEscapeFraction, const double variantEscapeFraction, const double weight, const bool active)
{
	assert(cellCoverageFraction >= 0.0 - epsilon);
	assert(cellCoverageFraction <= 1.0 + epsilon);
	assert(cellEscapeFraction >= 0.0 - epsilon);
	assert(cellEscapeFraction <= maxEscape + epsilon);
	assert(variantEscapeFraction >= 0.0 - epsilon);
	assert(variantEscapeFraction <= maxEscape + epsilon);
	const double E = 1.0 - (1.0-cellEscapeFraction) * (1.0-variantEscapeFraction);
	double lambda;
	if (active)
	{
		double Ef = 1.0 - E * 0.5;
		lambda = cellCoverageFraction * variantCoverage * Ef;
	}
	else
	{
		double Ef = E * 0.5;
		lambda = cellCoverageFraction * variantCoverage * Ef;
	}
	if (n == 0) return -lambda * weight;
	assert(lambda > 0);
	double result = n * log(lambda) - lambda;
	for (size_t i = 2; i <= n; i++)
	{
		result -= log(i);
	}
	assert(result < epsilon);
	return result * weight;
}

// derivative by Ce
// assumed to sum over all variants, in which case some terms cancel out and are left out
// not accurate for the derivative over one variant
inline double logprobDerivativeCe(const size_t n, const double cellEscapeFraction, const double variantEscapeFraction, const double weight, const bool active)
{
	assert(cellEscapeFraction >= 0.0 - epsilon);
	assert(cellEscapeFraction <= maxEscape + epsilon);
	assert(variantEscapeFraction >= 0.0 - epsilon);
	assert(variantEscapeFraction <= maxEscape + epsilon);
	const double E = 1.0 - (1.0-cellEscapeFraction) * (1.0-variantEscapeFraction);
	if (active)
	{
		double Ef = 1.0 - E * 0.5;
		return (double)n / Ef * (-1) * (1.0 - variantEscapeFraction) / 2.0 * weight;
	}
	else
	{
		double Ef = E * 0.5;
		return (double)n / Ef * (1.0 - variantEscapeFraction) / 2.0 * weight;
	}
}

// derivative by Xe
// assumed to sum over all cells, in which case some terms cancel out and are left out
// not accurate for the derivative over one cell
inline double logprobDerivativeXe(const size_t n, const double cellEscapeFraction, const double variantEscapeFraction, const double weight, const bool active)
{
	assert(cellEscapeFraction >= 0.0 - epsilon);
	assert(cellEscapeFraction <= maxEscape + epsilon);
	assert(variantEscapeFraction >= 0.0 - epsilon);
	assert(variantEscapeFraction <= maxEscape + epsilon);
	const double E = 1.0 - (1.0-cellEscapeFraction) * (1.0-variantEscapeFraction);
	if (active)
	{
		double Ef = 1.0 - E * 0.5;
		return (double)n / Ef * (-1) * (1.0 - cellEscapeFraction) / 2.0 * weight;
	}
	else
	{
		double Ef = E * 0.5;
		return (double)n / Ef * (1.0 - cellEscapeFraction) / 2.0 * weight;
	}
}

double getCellLogProbDerivative(const EMResult& result, const EMHelperVariables& helpers, const size_t cell, const double Ce, const bool matActive, const std::vector<bool>& ignoreTheseVariantsForNow)
{
	double derivativeSum = 0;
	for (const auto& t : helpers.activeVariantsPerCell[cell])
	{
		const size_t variant = std::get<0>(t);
		const size_t refCount = std::get<1>(t);
		const size_t altCount = std::get<2>(t);
		if (ignoreTheseVariantsForNow[variant]) continue;
		const double Xe = result.variantEscapeFraction[variant];
		assert(Xe >= escapeBoundary - epsilon);
		assert(Xe <= maxEscape - escapeBoundary + epsilon);
		const double weight = std::fabs(helpers.variantWeight[variant]);
		const bool flipXISTPhase = helpers.variantWeight[variant] < 0;
		const bool activeMatchPhase = flipXISTPhase ^ (result.variantIsMatRef[variant] == matActive);
		if (refCount > 0)
		{
			derivativeSum += logprobDerivativeCe(refCount, Ce, Xe, weight, activeMatchPhase);
		}
		if (altCount > 0)
		{
			derivativeSum += logprobDerivativeCe(altCount, Ce, Xe, weight, !activeMatchPhase);
		}
	}
	if (helpers.cellExtraTreeComponentMatches[cell].size() > 0)
	{
		for (auto t : helpers.cellExtraTreeComponentMatches[cell])
		{
			derivativeSum += logprobDerivativeCe(t.first, Ce, escapeBoundary, std::fabs(t.second), true);
		}
	}
	return derivativeSum;
}

double getCellLogProb(const EMResult& result, const EMHelperVariables& helpers, const size_t cell, const double Ce, const bool matActive, const std::vector<bool>& ignoreTheseVariantsForNow)
{
	double logProbSum = 0;
	const double f_j = helpers.cellCoverageFraction[cell];
	assert(f_j >= 0.0 - epsilon);
	assert(f_j <= 1.0 + epsilon);
	for (const auto& t : helpers.activeVariantsPerCell[cell])
	{
		const size_t variant = std::get<0>(t);
		const size_t refCount = std::get<1>(t);
		const size_t altCount = std::get<2>(t);
		if (ignoreTheseVariantsForNow[variant]) continue;
		const double Xe = result.variantEscapeFraction[variant];
		assert(Xe >= escapeBoundary - epsilon);
		assert(Xe <= maxEscape - escapeBoundary + epsilon);
		const size_t c_i = helpers.variantCoverage[variant];
		assert(refCount+altCount <= c_i);
		const double weight = std::fabs(helpers.variantWeight[variant]);
		const bool flipXISTPhase = helpers.variantWeight[variant] < 0;
		const bool activeMatchPhase = flipXISTPhase ^ (result.variantIsMatRef[variant] == matActive);
		if (refCount > 0)
		{
			logProbSum += logprob(refCount, f_j, c_i, Ce, Xe, weight, activeMatchPhase) - logprob(0, f_j, c_i, Ce, Xe, weight, activeMatchPhase);
		}
		if (altCount > 0)
		{
			logProbSum += logprob(altCount, f_j, c_i, Ce, Xe, weight, !activeMatchPhase) - logprob(0, f_j, c_i, Ce, Xe, weight, !activeMatchPhase);
		}
	}
	if (helpers.cellExtraTreeComponentMatches[cell].size() > 0)
	{
		for (auto t : helpers.cellExtraTreeComponentMatches[cell])
		{
			logProbSum += logprob(t.first, f_j, t.first, Ce, escapeBoundary, std::fabs(t.second), true) - logprob(0, f_j, t.first, Ce, escapeBoundary, std::fabs(t.second), true);
		}
	}
	return logProbSum;
}

double getVariantLogProbDerivative(const EMResult& result, const EMHelperVariables& helpers, const size_t variant, const double Xe, const bool matRef)
{
	double derivativeSum = 0;
	const double weight = std::fabs(helpers.variantWeight[variant]);
	const bool flipXISTPhase = helpers.variantWeight[variant] < 0;
	for (const auto& t : helpers.activeCellsPerVariant[variant])
	{
		const size_t cell = std::get<0>(t);
		const size_t refCount = std::get<1>(t);
		const size_t altCount = std::get<2>(t);
		const double Ce = result.cellEscapeFraction[cell];
		const bool activeMatchPhase = flipXISTPhase ^ (result.cellIsMatActive[cell] == matRef);
		if (refCount > 0)
		{
			derivativeSum += logprobDerivativeXe(refCount, Ce, Xe, weight, activeMatchPhase);
		}
		if (altCount > 0)
		{
			derivativeSum += logprobDerivativeXe(altCount, Ce, Xe, weight, !activeMatchPhase);
		}
	}
	if (helpers.variantExtraTreeComponentMatches[variant] > 0)
	{
		derivativeSum += logprobDerivativeXe(helpers.variantExtraTreeComponentMatches[variant], escapeBoundary, Xe, weight, true);
	}
	return derivativeSum;
}

double getVariantLogProbs(const EMResult& result, const EMHelperVariables& helpers, const size_t variant, const double Xe, const bool matRef)
{
	const size_t c_i = helpers.variantCoverage.at(variant);
	double logProbSum = 0;
	const double weight = std::fabs(helpers.variantWeight[variant]);
	const bool flipXISTPhase = helpers.variantWeight[variant] < 0;
	for (const auto& t : helpers.activeCellsPerVariant[variant])
	{
		const size_t cell = std::get<0>(t);
		const size_t refCount = std::get<1>(t);
		const size_t altCount = std::get<2>(t);
		const double f_j = helpers.cellCoverageFraction[cell];
		const double Ce = result.cellEscapeFraction[cell];
		const bool activeMatchPhase = flipXISTPhase ^ (result.cellIsMatActive[cell] == matRef);
		if (refCount > 0)
		{
			logProbSum += logprob(refCount, f_j, c_i, Ce, Xe, weight, activeMatchPhase) - logprob(0, f_j, c_i, Ce, Xe, weight, activeMatchPhase);
		}
		if (altCount > 0)
		{
			logProbSum += logprob(altCount, f_j, c_i, Ce, Xe, weight, !activeMatchPhase) - logprob(0, f_j, c_i, Ce, Xe, weight, !activeMatchPhase);
		}
	}
	if (helpers.variantExtraTreeComponentMatches[variant] > 0)
	{
		logProbSum += logprob(helpers.variantExtraTreeComponentMatches[variant], (double)helpers.variantExtraTreeComponentMatches[variant]/(double)helpers.totalCoverage, c_i, escapeBoundary, Xe, weight, true) - logprob(0, (double)helpers.variantExtraTreeComponentMatches[variant]/(double)helpers.totalCoverage, c_i, escapeBoundary, Xe, weight, true);
	}
	return logProbSum;
}

double binarySearchOptimalCe(const EMResult& result, const EMHelperVariables& helpers, const size_t cell, const bool mat, const std::vector<bool>& ignoreTheseVariantsForNow)
{
	double min = escapeBoundary;
	double max = maxEscape - escapeBoundary;
	// find derivative zero
	for (size_t i = 0; i < 10; i++)
	{
		double mid = (min+max) / 2.0;
		double derivativeHere = getCellLogProbDerivative(result, helpers, cell, mid, mat, ignoreTheseVariantsForNow);
		if (derivativeHere > 0)
		{
			min = mid;
		}
		else
		{
			max = mid;
		}
	}
	assert(max-min < 0.001);
	// round down to nearest 0.001
	double Ce = (int)(1000.0 * (max+min)/2.0) * 0.001;
	if (Ce < escapeBoundary) Ce = escapeBoundary;
	if (Ce > maxEscape - escapeBoundary) Ce = maxEscape - escapeBoundary;
	double biggerCe = Ce + 0.001;
	if (biggerCe > maxEscape - escapeBoundary) biggerCe = maxEscape - escapeBoundary;
	if (biggerCe != Ce)
	{
		double CeScore = getCellLogProb(result, helpers, cell, Ce, mat, ignoreTheseVariantsForNow);
		double biggerCeScore = getCellLogProb(result, helpers, cell, biggerCe, mat, ignoreTheseVariantsForNow);
		if (biggerCeScore > CeScore) return biggerCe;
	}
	return Ce;
}

std::pair<double, double> getOptimalCellCe(const EMResult& result, const EMHelperVariables& helpers, const size_t cell, const std::vector<bool>& ignoreTheseVariantsForNow)
{
	double matCe = binarySearchOptimalCe(result, helpers, cell, true, ignoreTheseVariantsForNow);
	double patCe = binarySearchOptimalCe(result, helpers, cell, false, ignoreTheseVariantsForNow);
	return std::make_pair(matCe, patCe);
}

double binarySearchOptimalXe(const EMResult& result, const EMHelperVariables& helpers, const size_t variant, const bool mat)
{
	double min = escapeBoundary;
	double max = maxEscape - escapeBoundary;
	// find derivative zero
	for (size_t i = 0; i < 10; i++)
	{
		double mid = (min+max) / 2.0;
		double derivativeHere = getVariantLogProbDerivative(result, helpers, variant, mid, mat);
		if (derivativeHere > 0)
		{
			min = mid;
		}
		else
		{
			max = mid;
		}
	}
	assert(max-min < 0.001);
	// round down to nearest 0.001
	double Xe = (int)(1000.0 * (max+min)/2.0) * 0.001;
	if (Xe < escapeBoundary) Xe = escapeBoundary;
	if (Xe > maxEscape - escapeBoundary) Xe = maxEscape - escapeBoundary;
	double biggerXe = Xe + 0.001;
	if (biggerXe > maxEscape - escapeBoundary) biggerXe = maxEscape - escapeBoundary;
	if (biggerXe != Xe)
	{
		double XeScore = getVariantLogProbs(result, helpers, variant, Xe, mat);
		double biggerXeScore = getVariantLogProbs(result, helpers, variant, biggerXe, mat);
		if (biggerXeScore >= XeScore) return biggerXe;
	}
	return Xe;
}

std::pair<double, double> getOptimalVariantXe(const EMResult& result, const EMHelperVariables& helpers, const size_t variant)
{
	double matXe = binarySearchOptimalXe(result, helpers, variant, true);
	double patXe = binarySearchOptimalXe(result, helpers, variant, false);
	return std::make_pair(matXe, patXe);
}

void merge(std::vector<size_t>& variantParent, size_t v1, size_t v2)
{
	while (variantParent[v1] != variantParent[variantParent[v1]]) variantParent[v1] = variantParent[variantParent[v1]];
	while (variantParent[v2] != variantParent[variantParent[v2]]) variantParent[v2] = variantParent[variantParent[v2]];
	v1 = variantParent[v1];
	v2 = variantParent[v2];
	assert(variantParent[v1] == v1);
	assert(variantParent[v2] == v2);
	variantParent[v2] = v1;
}

size_t find(std::vector<size_t>& variantParent, size_t variant)
{
	while (variantParent[variant] != variantParent[variantParent[variant]]) variantParent[variant] = variantParent[variantParent[variant]];
	return variantParent[variant];
}

bool maximizeVariantStates(EMResult& result, EMCache& cache, const std::unordered_map<size_t, bool>& forcedPhases, const EMHelperVariables& helpers, const std::vector<bool>& ignoreTheseVariantsForNow, NoiseMaker& noise)
{
	bool changed = false;
	size_t phasesChanged = 0;
	size_t escapeChanged = 0;
	for (size_t variant = 0; variant < result.variantIsMatRef.size(); variant++)
	{
		if (ignoreTheseVariantsForNow[variant]) continue;
		if (helpers.treeComponentVariants[variant]) continue;
		double matXe = cache.variantXeMat[variant];
		double patXe = cache.variantXePat[variant];
		bool thisChanged = false;
		if (!cache.hasVariant[variant])
		{
			std::tie(matXe, patXe) = getOptimalVariantXe(result, helpers, variant);
			cache.variantXeMat[variant] = matXe;
			cache.variantXePat[variant] = patXe;
			cache.hasVariant[variant] = true;
			if (forcedPhases.count(variant) == 0)
			{
				cache.variantMatScores[variant] = getVariantLogProbs(result, helpers, variant, matXe, true);
				cache.variantPatScores[variant] = getVariantLogProbs(result, helpers, variant, patXe, false);
			}
		}
		if (forcedPhases.count(variant) == 0)
		{
			double matRefLogProbSum = cache.variantMatScores[variant] + noise.getNoise();
			double patRefLogProbSum = cache.variantPatScores[variant] + noise.getNoise();
			if (patRefLogProbSum > matRefLogProbSum + epsilon)
			{
				if (result.variantIsMatRef[variant])
				{
					result.variantIsMatRef[variant] = false;
					thisChanged = true;
					phasesChanged += 1;
				}
			}
			if (matRefLogProbSum > patRefLogProbSum + epsilon)
			{
				if (!result.variantIsMatRef[variant])
				{
					result.variantIsMatRef[variant] = true;
					thisChanged = true;
					phasesChanged += 1;
				}
			}
		}
		else
		{
			assert(result.variantIsMatRef[variant] == forcedPhases.at(variant));
		}
		if (result.variantIsMatRef[variant])
		{
			if (matXe > result.variantEscapeFraction[variant]+epsilon || matXe < result.variantEscapeFraction[variant]-epsilon)
			{
				thisChanged = true;
				escapeChanged += 1;
			}
			result.variantEscapeFraction[variant] = matXe;
		}
		else
		{
			if (patXe > result.variantEscapeFraction[variant]+epsilon || patXe < result.variantEscapeFraction[variant]-epsilon)
			{
				thisChanged = true;
				escapeChanged += 1;
			}
			result.variantEscapeFraction[variant] = patXe;
		}
		if (thisChanged)
		{
			changed = true;
			for (const auto& t : helpers.activeCellsPerVariant[variant])
			{
				cache.hasCell[std::get<0>(t)] = false;
			}
		}
	}
	Logger::Log.log(Logger::LogLevel::DetailedDebugInfo) << phasesChanged << " variant phases changed, " << escapeChanged << " variant escapes changed" << std::endl;
	return changed;
}

bool maximizeCellStates(EMResult& result, EMCache& cache, const EMHelperVariables& helpers, const std::vector<bool>& ignoreTheseVariantsForNow, NoiseMaker& noise)
{
	bool changed = false;
	size_t cellsChanged = 0;
	size_t escapeChanged = 0;
	for (size_t cell = 0; cell < result.cellIsMatActive.size(); cell++)
	{
		if (helpers.treeComponentCells[cell]) continue;
		double matCe = cache.cellCeMat[cell];
		double patCe = cache.cellCePat[cell];
		if (!cache.hasCell[cell])
		{
			std::tie(matCe, patCe) = getOptimalCellCe(result, helpers, cell, ignoreTheseVariantsForNow);
			cache.cellCeMat[cell] = matCe;
			cache.cellCePat[cell] = patCe;
			cache.hasCell[cell] = true;
			cache.cellMatScores[cell] = getCellLogProb(result, helpers, cell, matCe, true, ignoreTheseVariantsForNow);
			cache.cellPatScores[cell] = getCellLogProb(result, helpers, cell, patCe, false, ignoreTheseVariantsForNow);
		}
		bool thisChanged = false;
		double matActiveLogProbSum = cache.cellMatScores[cell] + noise.getNoise();
		double patActiveLogProbSum = cache.cellPatScores[cell] + noise.getNoise();
		// should be strict comparison but add epsilon because of floating point rounding
		if (matActiveLogProbSum > patActiveLogProbSum + epsilon)
		{
			if (!result.cellIsMatActive[cell])
			{
				thisChanged = true;
				result.cellIsMatActive[cell] = true;
				cellsChanged += 1;
			}
		}
		if (patActiveLogProbSum > matActiveLogProbSum + epsilon)
		{
			if (result.cellIsMatActive[cell])
			{
				thisChanged = true;
				result.cellIsMatActive[cell] = false;
				cellsChanged += 1;
			}
		}
		if (result.cellIsMatActive[cell])
		{
			if (matCe > result.cellEscapeFraction[cell] + epsilon || matCe < result.cellEscapeFraction[cell] - epsilon)
			{
				thisChanged = true;
				escapeChanged += 1;
			}
			result.cellEscapeFraction[cell] = matCe;
		}
		else
		{
			if (patCe > result.cellEscapeFraction[cell] + epsilon || patCe < result.cellEscapeFraction[cell] - epsilon)
			{
				thisChanged = true;
				escapeChanged += 1;
			}
			result.cellEscapeFraction[cell] = patCe;
		}
		if (thisChanged)
		{
			changed = true;
			for (const auto& t : helpers.activeVariantsPerCell[cell])
			{
				cache.hasVariant[std::get<0>(t)] = false;
			}
		}
	}
	Logger::Log.log(Logger::LogLevel::DetailedDebugInfo) << cellsChanged << " cell actives changed, " << escapeChanged << " cell escapes changed" << std::endl;
	return changed;
}

double getNonnormalizedTotalLogProb(const EMResult& result, const EMHelperVariables& helpers, const std::vector<bool>& ignoreTheseVariantsForNow)
{
	double total = 0;
	for (size_t variant = 0; variant < result.variantIsMatRef.size(); variant++)
	{
		if (ignoreTheseVariantsForNow[variant]) continue;
		const double Xe = result.variantEscapeFraction.at(variant);
		const double c_i = helpers.variantCoverage.at(variant);
		const bool variantIsMat = result.variantIsMatRef[variant];
		const double weight = std::fabs(helpers.variantWeight[variant]);
		const bool flipXISTPhase = helpers.variantWeight[variant] < 0;
		for (const auto& t : helpers.allCellsPerVariant[variant])
		{
			const size_t cell = std::get<0>(t);
			const size_t refCount = std::get<1>(t);
			const size_t altCount = std::get<2>(t);
			const double Ce = result.cellEscapeFraction[cell];
			const bool cellIsMat = result.cellIsMatActive[cell];
			const double f_j = helpers.cellCoverageFraction[cell];
			if (refCount > 0) total += logprob(refCount, f_j, c_i, Ce, Xe, weight, flipXISTPhase ^ (variantIsMat == cellIsMat)) - logprob(0, f_j, c_i, Ce, Xe, weight, flipXISTPhase ^ (variantIsMat == cellIsMat));
			if (altCount > 0) total += logprob(altCount, f_j, c_i, Ce, Xe, weight, flipXISTPhase ^ (variantIsMat != cellIsMat)) - logprob(0, f_j, c_i, Ce, Xe, weight, flipXISTPhase ^ (variantIsMat != cellIsMat));
		}
	}
	return total;
}

double getNonnormalizedTotalLogProbNoTrees(const EMResult& result, const EMHelperVariables& helpers, const std::vector<bool>& ignoreTheseVariantsForNow)
{
	double total = 0;
	for (size_t variant = 0; variant < result.variantIsMatRef.size(); variant++)
	{
		if (ignoreTheseVariantsForNow[variant]) continue;
		const double Xe = result.variantEscapeFraction.at(variant);
		const double c_i = helpers.variantCoverage.at(variant);
		const bool variantIsMat = result.variantIsMatRef[variant];
		const double weight = std::fabs(helpers.variantWeight[variant]);
		const bool flipXISTPhase = helpers.variantWeight[variant] < 0;
		for (const auto& t : helpers.activeCellsPerVariant[variant])
		{
			const size_t cell = std::get<0>(t);
			const size_t refCount = std::get<1>(t);
			const size_t altCount = std::get<2>(t);
			const double Ce = result.cellEscapeFraction[cell];
			const bool cellIsMat = result.cellIsMatActive[cell];
			const double f_j = helpers.cellCoverageFraction[cell];
			if (refCount > 0) total += logprob(refCount, f_j, c_i, Ce, Xe, weight, flipXISTPhase ^ (variantIsMat == cellIsMat)) - logprob(0, f_j, c_i, Ce, Xe, weight, flipXISTPhase ^ (variantIsMat == cellIsMat));
			if (altCount > 0) total += logprob(altCount, f_j, c_i, Ce, Xe, weight, flipXISTPhase ^ (variantIsMat != cellIsMat)) - logprob(0, f_j, c_i, Ce, Xe, weight, flipXISTPhase ^ (variantIsMat != cellIsMat));
		}
		if (helpers.variantExtraTreeComponentMatches[variant] > 0)
		{
			total += logprob(helpers.variantExtraTreeComponentMatches[variant], (double)helpers.variantExtraTreeComponentMatches[variant]/(double)helpers.totalCoverage, c_i, escapeBoundary, Xe, weight, true) - logprob(0, (double)helpers.variantExtraTreeComponentMatches[variant]/(double)helpers.totalCoverage, c_i, escapeBoundary, Xe, weight, true);
		}
	}
	return total;
}

double getTotalLogProb(const EMResult& result, const EMHelperVariables& helpers, const std::vector<bool>& ignoreTheseVariantsForNow)
{
	return getNonnormalizedTotalLogProb(result, helpers, ignoreTheseVariantsForNow);
}

double getTotalLogProb(const EMResult& result, const EMHelperVariables& helpers)
{
	std::vector<bool> empty;
	empty.resize(helpers.numVariants(), false);
	return getNonnormalizedTotalLogProb(result, helpers, empty);
}

double getTotalLogProbNoTrees(const EMResult& result, const EMHelperVariables& helpers, const std::vector<bool>& ignoreTheseVariantsForNow)
{
	return getNonnormalizedTotalLogProbNoTrees(result, helpers, ignoreTheseVariantsForNow);
}

double getTotalLogProbNoTrees(const EMResult& result, const EMHelperVariables& helpers)
{
	std::vector<bool> empty;
	empty.resize(helpers.numVariants(), false);
	return getNonnormalizedTotalLogProbNoTrees(result, helpers, empty);
}

std::pair<double, double> getVariantEscapeConfidenceInterval(const EMResult& result, const EMHelperVariables& helpers, const size_t variantIndex, const double escapePointEstimate, const bool matRef, const double confidenceIntervalWidth)
{
	double wantedScoreDifference = log((1.0-confidenceIntervalWidth)/2.0);
	double pointEstimateLogProb = getVariantLogProbs(result, helpers, variantIndex, escapePointEstimate, matRef);
	double minResult = escapeBoundary;
	double maxResult = maxEscape - escapeBoundary;
	for (int delta = 0; delta < 1000 && escapePointEstimate+(double)delta*0.001 < maxEscape-escapeBoundary; delta++)
	{
		double escape = escapePointEstimate + (double)delta * 0.001;
		double estimateHere = getVariantLogProbs(result, helpers, variantIndex, escape, matRef);
		if (estimateHere <= pointEstimateLogProb + wantedScoreDifference)
		{
			maxResult = escape;
			break;
		}
	}
	for (int delta = 0; delta < 1000 && escapePointEstimate-(double)delta*0.001 > escapeBoundary; delta++)
	{
		double escape = escapePointEstimate - (double)delta * 0.001;
		double estimateHere = getVariantLogProbs(result, helpers, variantIndex, escape, matRef);
		if (estimateHere <= pointEstimateLogProb + wantedScoreDifference)
		{
			minResult = escape;
			break;
		}
	}
	return std::make_pair(minResult, maxResult);
}

std::pair<double, double> getCellEscapeConfidenceInterval(const EMResult& result, const EMHelperVariables& helpers, const size_t cellIndex, const double escapePointEstimate, const bool matActive, const double confidenceIntervalWidth, const std::vector<bool>& ignoreTheseVariantsForNow)
{
	double wantedScoreDifference = log((1.0-confidenceIntervalWidth)/2.0);
	double pointEstimateLogProb = getCellLogProb(result, helpers, cellIndex, escapePointEstimate, matActive, ignoreTheseVariantsForNow);
	double minResult = escapeBoundary;
	double maxResult = maxEscape - escapeBoundary;
	for (int delta = 0; delta < 1000 && escapePointEstimate+(double)delta*0.001 < maxEscape-escapeBoundary; delta++)
	{
		double escape = escapePointEstimate + (double)delta * 0.001;
		double estimateHere = getCellLogProb(result, helpers, cellIndex, escape, matActive, ignoreTheseVariantsForNow);
		if (estimateHere <= pointEstimateLogProb + wantedScoreDifference)
		{
			maxResult = escape;
			break;
		}
	}
	for (int delta = 0; delta < 1000 && escapePointEstimate-(double)delta*0.001 > escapeBoundary; delta++)
	{
		double escape = escapePointEstimate - (double)delta * 0.001;
		double estimateHere = getCellLogProb(result, helpers, cellIndex, escape, matActive, ignoreTheseVariantsForNow);
		if (estimateHere <= pointEstimateLogProb + wantedScoreDifference)
		{
			minResult = escape;
			break;
		}
	}
	return std::make_pair(minResult, maxResult);
}

void filterOutAcyclicBranches(std::vector<std::vector<std::tuple<size_t, size_t, size_t>>>& activeCellsPerVariant, std::vector<std::vector<std::tuple<size_t, size_t, size_t>>>& activeVariantsPerCell, std::vector<size_t>& treeComponentSeedVariants, std::vector<bool>& treeComponentVariants, std::vector<bool>& treeComponentCells, const std::unordered_map<std::string, size_t>& variantNameToIndex, const std::unordered_map<std::string, bool>& forcedPhases)
{
	std::vector<bool> variantInitiallyHadCoverage;
	variantInitiallyHadCoverage.resize(activeCellsPerVariant.size(), false);
	for (size_t i = 0; i < activeCellsPerVariant.size(); i++)
	{
		if (activeCellsPerVariant[i].size() > 0) variantInitiallyHadCoverage[i] = true;
	}
	std::vector<size_t> variantComponent;
	for (size_t i = 0; i < activeCellsPerVariant.size(); i++)
	{
		variantComponent.emplace_back(i);
	}
	for (size_t cell = 0; cell < activeVariantsPerCell.size(); cell++)
	{
		for (size_t i = 1; i < activeVariantsPerCell[cell].size(); i++)
		{
			size_t leftVariant = std::get<0>(activeVariantsPerCell[cell][0]);
			size_t rightVariant = std::get<0>(activeVariantsPerCell[cell][i]);
			merge(variantComponent, leftVariant, rightVariant);
		}
	}
	std::unordered_set<size_t> components;
	for (size_t i = 0; i < variantComponent.size(); i++)
	{
		components.insert(find(variantComponent, i));
	}
	std::vector<size_t> checkVariants;
	std::vector<size_t> checkCells;
	for (size_t i = 0; i < activeCellsPerVariant.size(); i++)
	{
		assert(!treeComponentVariants[i]);
		if (activeCellsPerVariant[i].size() != 1) continue;
		checkVariants.emplace_back(i);
	}
	for (size_t i = 0; i < activeVariantsPerCell.size(); i++)
	{
		assert(!treeComponentCells[i]);
		if (activeVariantsPerCell[i].size() != 1) continue;
		checkCells.emplace_back(i);
	}
	std::unordered_set<size_t> forcedVariants;
	for (const auto& pair : forcedPhases)
	{
		if (variantNameToIndex.count(pair.first) == 0) continue;
		forcedVariants.insert(variantNameToIndex.at(pair.first));
	}
	while (true)
	{
		if (checkCells.size() == 0 && checkVariants.size() == 0) break;
		if (checkCells.size() > 0)
		{
			size_t cell = checkCells.back();
			checkCells.pop_back();
			if (activeVariantsPerCell[cell].size() != 1) continue;
			if (std::get<1>(activeVariantsPerCell[cell][0]) > 0 && std::get<2>(activeVariantsPerCell[cell][0]) > 0) continue;
			size_t variant = std::get<0>(activeVariantsPerCell[cell][0]);
			bool found = false;
			assert(activeCellsPerVariant[variant].size() >= 1);
			for (size_t i = 0; i < activeCellsPerVariant[variant].size(); i++)
			{
				if (std::get<0>(activeCellsPerVariant[variant][i]) != cell) continue;
				if (std::get<1>(activeCellsPerVariant[variant][i]) != std::get<1>(activeVariantsPerCell[cell][0])) continue;
				if (std::get<2>(activeCellsPerVariant[variant][i]) != std::get<2>(activeVariantsPerCell[cell][0])) continue;
				std::swap(activeCellsPerVariant[variant][i], activeCellsPerVariant[variant].back());
				activeCellsPerVariant[variant].pop_back();
				assert(!treeComponentVariants[variant]);
				if (activeCellsPerVariant[variant].size() == 0) treeComponentVariants[variant] = true;
				found = true;
				break;
			}
			assert(found);
			activeVariantsPerCell[cell].pop_back();
			assert(!treeComponentCells[cell]);
			treeComponentCells[cell] = true;
			if (activeCellsPerVariant[variant].size() == 1) checkVariants.emplace_back(variant);
			continue;
		}
		if (checkVariants.size() > 0)
		{
			size_t variant = checkVariants.back();
			checkVariants.pop_back();
			if (activeCellsPerVariant[variant].size() != 1) continue;
			if (forcedVariants.count(variant) == 1) continue;
			if (std::get<1>(activeCellsPerVariant[variant][0]) > 0 && std::get<2>(activeCellsPerVariant[variant][0]) > 0) continue;
			size_t cell = std::get<0>(activeCellsPerVariant[variant][0]);
			bool found = false;
			assert(activeVariantsPerCell[cell].size() >= 1);
			for (size_t i = 0; i < activeVariantsPerCell[cell].size(); i++)
			{
				if (std::get<0>(activeVariantsPerCell[cell][i]) != variant) continue;
				if (std::get<1>(activeVariantsPerCell[cell][i]) != std::get<1>(activeCellsPerVariant[variant][0])) continue;
				if (std::get<2>(activeVariantsPerCell[cell][i]) != std::get<2>(activeCellsPerVariant[variant][0])) continue;
				std::swap(activeVariantsPerCell[cell][i], activeVariantsPerCell[cell].back());
				activeVariantsPerCell[cell].pop_back();
				assert(!treeComponentCells[cell]);
				if (activeVariantsPerCell[cell].size() == 0) treeComponentCells[cell] = true;
				found = true;
				break;
			}
			assert(found);
			activeCellsPerVariant[variant].pop_back();
			assert(!treeComponentVariants[variant]);
			treeComponentVariants[variant] = true;
			if (activeVariantsPerCell[cell].size() == 1) checkCells.emplace_back(cell);
			continue;
		}
	}
	std::unordered_set<size_t> coveredComponents;
	for (size_t i = 0; i < activeCellsPerVariant.size(); i++)
	{
		if (activeCellsPerVariant[i].size() > 0)
		{
			coveredComponents.insert(variantComponent[i]);
		}
	}
	for (size_t i = 0; i < activeCellsPerVariant.size(); i++)
	{
		if (activeCellsPerVariant[i].size() == 0 && variantInitiallyHadCoverage[i])
		{
			if (coveredComponents.count(variantComponent[i]) == 0)
			{
				treeComponentSeedVariants.emplace_back(i);
				coveredComponents.insert(variantComponent[i]);
			}
		}
	}
}

EMHelperVariables getHelpers(const std::vector<CellMatch>& cellMatches, const std::vector<std::tuple<size_t, size_t, double>>& regionWeights, const std::unordered_map<std::string, bool>& forcedPhases)
{
	EMHelperVariables helpers;
	for (const auto& t : cellMatches)
	{
		if (helpers.variantNameToIndex.count(t.variant) == 0)
		{
			size_t index = helpers.numVariants();
			helpers.variantNameToIndex[t.variant] = index;
		}
		if (helpers.cellNameToIndex.count(t.cell) == 0)
		{
			size_t index = helpers.numCells();
			helpers.cellNameToIndex[t.cell] = index;
		}
	}
	helpers.activeCellsPerVariant.resize(helpers.numVariants());
	helpers.allCellsPerVariant.resize(helpers.numVariants());
	helpers.allVariantsPerCell.resize(helpers.numCells());
	helpers.activeVariantsPerCell.resize(helpers.numCells());
	helpers.variantCoverage.resize(helpers.numVariants(), 0);
	helpers.cellCoverage.resize(helpers.numCells(), 0);
	helpers.cellCoverageFraction.resize(helpers.numCells(), 0);
	helpers.variantExtraTreeComponentMatches.resize(helpers.numVariants(), 0);
	helpers.cellExtraTreeComponentMatches.resize(helpers.numCells());
	helpers.treeComponentVariants.resize(helpers.numVariants(), false);
	helpers.treeComponentCells.resize(helpers.numCells(), false);
	std::vector<std::unordered_map<size_t, std::pair<size_t, size_t>>> cellVariantRefAltCount;
	cellVariantRefAltCount.resize(helpers.numCells());
	helpers.variantWeight.resize(helpers.numVariants(), 1);
	for (auto pair : helpers.variantNameToIndex)
	{
		size_t i = pair.second;
		size_t pos = parseVariantPosition(pair.first);
		for (auto t : regionWeights)
		{
			if (std::get<0>(t) > pos) continue;
			if (std::get<1>(t) <= pos) continue;
			helpers.variantWeight[i] = std::get<2>(t);
		}
	}
	for (const auto& t : cellMatches)
	{
		const size_t variantIndex = helpers.variantNameToIndex.at(t.variant);
		const size_t cellIndex = helpers.cellNameToIndex.at(t.cell);
		helpers.variantCoverage[variantIndex] += t.count;
		helpers.cellCoverage[cellIndex] += t.count;
		if (t.alt)
		{
			cellVariantRefAltCount[cellIndex][variantIndex].second += t.count;
		}
		else
		{
			cellVariantRefAltCount[cellIndex][variantIndex].first += t.count;
		}
	}
	for (size_t cell = 0; cell < helpers.numCells(); cell++)
	{
		for (const auto& pair : cellVariantRefAltCount[cell])
		{
			const size_t variant = pair.first;
			const size_t refCount = pair.second.first;
			const size_t altCount = pair.second.second;
			helpers.activeCellsPerVariant[variant].emplace_back(cell, refCount, altCount);
			helpers.allCellsPerVariant[variant].emplace_back(cell, refCount, altCount);
			helpers.activeVariantsPerCell[cell].emplace_back(variant, refCount, altCount);
			helpers.allVariantsPerCell[cell].emplace_back(variant, refCount, altCount);
		}
	}
	filterOutAcyclicBranches(helpers.activeCellsPerVariant, helpers.activeVariantsPerCell, helpers.treeComponentSeedVariants, helpers.treeComponentVariants, helpers.treeComponentCells, helpers.variantNameToIndex, forcedPhases);
	for (size_t cell = 0; cell < helpers.allVariantsPerCell.size(); cell++)
	{
		for (auto t : helpers.allVariantsPerCell[cell])
		{
			size_t variant = std::get<0>(t);
			size_t coverage = std::get<1>(t) + std::get<2>(t);
			if (helpers.treeComponentCells[cell] && !helpers.treeComponentVariants[variant])
			{
				helpers.variantExtraTreeComponentMatches[variant] += coverage;
			}
			if (!helpers.treeComponentCells[cell] && helpers.treeComponentVariants[variant])
			{
				helpers.cellExtraTreeComponentMatches[cell].emplace_back(coverage, helpers.variantWeight[variant]);
			}
		}
	}
	helpers.totalCoverage = 0;
	for (const auto& t : cellMatches)
	{
		const size_t cellIndex = helpers.cellNameToIndex.at(t.cell);
		helpers.totalCoverage += t.count;
		helpers.cellCoverageFraction[cellIndex] += t.count;
	}
	for (size_t cell = 0; cell < helpers.cellCoverageFraction.size(); cell++)
	{
		helpers.cellCoverageFraction[cell] /= (double)helpers.totalCoverage;
	}
	return helpers;
}

void getMaximumLikelihoodEM(EMResult& result, const std::vector<CellMatch>& cellMatches, const std::unordered_map<size_t, bool>& forcedPhases, const EMHelperVariables& helpers, const size_t noiseSeed, const double initialNoiseMagnitude, const double noiseDecay)
{
	assert(result.variantIsMatRef.size() == helpers.numVariants());
	assert(result.variantEscapeFraction.size() == helpers.numVariants());
	assert(result.cellIsMatActive.size() == helpers.numCells());
	assert(result.cellEscapeFraction.size() == helpers.numCells());
	size_t iteration = 0;
	double logprob = getTotalLogProbNoTrees(result, helpers);
	Logger::Log.log(Logger::LogLevel::DetailedDebugInfo) << "initial non-normalized log likelihood sum " << logprob << std::endl;
	NoiseMaker noise;
	noise.initializeSeed(noiseSeed);
	noise.magnitude = initialNoiseMagnitude;
	std::vector<bool> ignoreNothing;
	ignoreNothing.resize(helpers.numVariants(), false);
	EMCache cache;
	cache.variantPatScores.resize(helpers.numVariants(), 0);
	cache.variantMatScores.resize(helpers.numVariants(), 0);
	cache.variantXeMat.resize(helpers.numVariants(), 0);
	cache.variantXePat.resize(helpers.numVariants(), 0);
	cache.hasVariant.resize(helpers.numVariants(), false);
	cache.cellPatScores.resize(helpers.numCells(), 0);
	cache.cellMatScores.resize(helpers.numCells(), 0);
	cache.cellCeMat.resize(helpers.numCells(), 0);
	cache.cellCePat.resize(helpers.numCells(), 0);
	cache.hasCell.resize(helpers.numCells(), false);
	while (true)
	{
		Logger::Log.log(Logger::LogLevel::DetailedDebugInfo) << "iteration " << iteration << " noise magnitude " << noise.magnitude << std::endl;
		bool variantChanged = maximizeVariantStates(result, cache, forcedPhases, helpers, ignoreNothing, noise);
		if (variantChanged)
		{
			logprob = getTotalLogProbNoTrees(result, helpers, ignoreNothing);
			Logger::Log.log(Logger::LogLevel::DetailedDebugInfo) << "iteration " << iteration << " non-normalized log likelihood sum " << logprob << std::endl;
		}
		bool cellChanged = maximizeCellStates(result, cache, helpers, ignoreNothing, noise);
		if (cellChanged)
		{
			logprob = getTotalLogProbNoTrees(result, helpers, ignoreNothing);
			Logger::Log.log(Logger::LogLevel::DetailedDebugInfo) << "iteration " << iteration << " non-normalized log likelihood sum " << logprob << std::endl;
		}
		iteration += 1;
		if (!cellChanged && !variantChanged)
		{
			if (noise.magnitude == 0)
			{
				break;
			}
			noise.magnitude = 0;
			continue;
		}
		noise.magnitude *= noiseDecay;
	}
	logprob = getTotalLogProbNoTrees(result, helpers);
	Logger::Log.log(Logger::LogLevel::DetailedDebugInfo) << "final non-normalized log likelihood sum " << logprob << std::endl;
}

EMResult initializeResult(const EMHelperVariables& helpers)
{
	EMResult result;
	result.variantIsMatRef.resize(helpers.numVariants(), false);
	result.variantEscapeFraction.resize(helpers.numVariants(), -1);
	result.cellIsMatActive.resize(helpers.numCells(), false);
	result.cellEscapeFraction.resize(helpers.numCells(), -1);
	return result;
}

EMResultAdditions getEMAdditions(const std::vector<CellMatch>& cellMatches, const EMResult& result, const EMHelperVariables& helpers)
{
	EMResultAdditions additions;
	additions.variantPhaseConfidence.resize(helpers.numVariants(), 0);
	additions.variantEscapeCILow.resize(helpers.numVariants(), 0);
	additions.variantEscapeCIHigh.resize(helpers.numVariants(), 0);
	additions.cellActiveConfidence.resize(helpers.numCells(), 0);
	additions.cellActiveConfidenceOnlyNonescape.resize(helpers.numCells(), 0);
	additions.cellEscapeCILow.resize(helpers.numCells(), 0);
	additions.cellEscapeCIHigh.resize(helpers.numCells(), 0);
	std::vector<bool> ignoreNothing;
	ignoreNothing.resize(helpers.numVariants(), false);
	std::vector<bool> ignoreEscapeVariants;
	ignoreEscapeVariants.resize(helpers.numVariants(), false);
	for (size_t i = 0 ; i < result.variantEscapeFraction.size(); i++)
	{
		if (result.variantEscapeFraction[i] <= escapeBoundary + epsilon) continue;
		ignoreEscapeVariants[i] = true;
	}
	for (size_t variantIndex = 0; variantIndex < helpers.numVariants(); variantIndex++)
	{
		const bool matRef = result.variantIsMatRef[variantIndex];
		double matXe, patXe;
		std::tie(matXe, patXe) = getOptimalVariantXe(result, helpers, variantIndex);
		double phaseScoreDifference = getVariantLogProbs(result, helpers, variantIndex, matRef ? matXe : patXe, matRef);
		phaseScoreDifference -= getVariantLogProbs(result, helpers, variantIndex, matRef ? patXe : matXe, !matRef);
		double escapeConfidenceIntervalMin, escapeConfidenceIntervalMax;
		std::tie(escapeConfidenceIntervalMin, escapeConfidenceIntervalMax) = getVariantEscapeConfidenceInterval(result, helpers, variantIndex, matRef ? matXe : patXe, matRef, 0.95);
		additions.variantPhaseConfidence[variantIndex] = phaseScoreDifference;
		additions.variantEscapeCILow[variantIndex] = escapeConfidenceIntervalMin;
		additions.variantEscapeCIHigh[variantIndex] = escapeConfidenceIntervalMax;
	}
	for (size_t cellIndex = 0; cellIndex < helpers.numCells(); cellIndex++)
	{
		const bool matActive = result.cellIsMatActive[cellIndex];
		double matCe, patCe;
		std::tie(matCe, patCe) = getOptimalCellCe(result, helpers, cellIndex, ignoreNothing);
		double scoreDifference = getCellLogProb(result, helpers, cellIndex, matActive ? matCe : patCe, matActive, ignoreNothing);
		scoreDifference -= getCellLogProb(result, helpers, cellIndex, matActive ? patCe : matCe, !matActive, ignoreNothing);
		double escapeConfidenceIntervalMin, escapeConfidenceIntervalMax;
		std::tie(escapeConfidenceIntervalMin, escapeConfidenceIntervalMax) = getCellEscapeConfidenceInterval(result, helpers, cellIndex, matActive ? matCe : patCe, matActive, 0.95, ignoreNothing);
		additions.cellActiveConfidence[cellIndex] = scoreDifference;
		additions.cellEscapeCILow[cellIndex] = escapeConfidenceIntervalMin;
		additions.cellEscapeCIHigh[cellIndex] = escapeConfidenceIntervalMax;
	}
	for (size_t cellIndex = 0; cellIndex < helpers.numCells(); cellIndex++)
	{
		const bool matActive = result.cellIsMatActive[cellIndex];
		double matCe, patCe;
		std::tie(matCe, patCe) = getOptimalCellCe(result, helpers, cellIndex, ignoreEscapeVariants);
		double scoreDifference = getCellLogProb(result, helpers, cellIndex, matActive ? matCe : patCe, matActive, ignoreEscapeVariants);
		scoreDifference -= getCellLogProb(result, helpers, cellIndex, matActive ? patCe : matCe, !matActive, ignoreEscapeVariants);
		additions.cellActiveConfidenceOnlyNonescape[cellIndex] = scoreDifference;
	}
	return additions;
}

std::unordered_map<size_t, bool> parseForcedPhases(const std::unordered_map<std::string, bool>& forcedPhases, const EMHelperVariables& helpers)
{
	std::unordered_map<size_t, bool> result;
	for (const auto& pair : forcedPhases)
	{
		if (helpers.variantNameToIndex.count(pair.first) == 0) continue;
		result[helpers.variantNameToIndex.at(pair.first)] = pair.second;
	}
	return result;
}

void extendTreeComponents(EMResult& output, const EMHelperVariables& helpers)
{
	std::vector<std::pair<size_t, bool>> checkVariants;
	std::vector<std::pair<size_t, bool>> checkCells;
	std::vector<bool> visitedVariants;
	std::vector<bool> visitedCells;
	visitedCells.resize(helpers.numCells(), true);
	visitedVariants.resize(helpers.numVariants(), true);
	for (size_t cell = 0; cell < helpers.numCells(); cell++)
	{
		if (!helpers.treeComponentCells[cell]) continue;
		visitedCells[cell] = false;
	}
	for (size_t variant = 0; variant < helpers.numVariants(); variant++)
	{
		if (!helpers.treeComponentVariants[variant]) continue;
		visitedVariants[variant] = false;
	}
	for (size_t variant = 0; variant < helpers.numVariants(); variant++)
	{
		for (auto t : helpers.allCellsPerVariant[variant])
		{
			size_t cell = std::get<0>(t);
			bool flipXISTPhase = false;
			if (helpers.variantWeight[variant] < 0) flipXISTPhase = true;
			if (helpers.treeComponentCells[cell] && !helpers.treeComponentVariants[variant])
			{
				checkCells.emplace_back(cell, (std::get<2>(t) > 0) ^ output.variantIsMatRef[variant] ^ flipXISTPhase);
			}
			if (!helpers.treeComponentCells[cell] && helpers.treeComponentVariants[variant])
			{
				checkVariants.emplace_back(variant, (std::get<2>(t) > 0) ^ output.cellIsMatActive[cell] ^ flipXISTPhase);
			}
		}
	}
	if (helpers.treeComponentSeedVariants.size() > 0)
	{
		for (size_t variant : helpers.treeComponentSeedVariants)
		{
			checkVariants.emplace_back(variant, true);
		}
	}
	while (checkCells.size() > 0 || checkVariants.size() > 0)
	{
		if (checkVariants.size() > 0)
		{
			auto top = checkVariants.back();
			checkVariants.pop_back();
			if (visitedVariants[top.first]) continue;
			bool flipXISTPhase = false;
			if (helpers.variantWeight[top.first] < 0) flipXISTPhase = true;
			visitedVariants[top.first] = true;
			output.variantIsMatRef[top.first] = top.second;
			for (auto t : helpers.allCellsPerVariant[top.first])
			{
				size_t cell = std::get<0>(t);
				if (visitedCells[cell]) continue;
				checkCells.emplace_back(cell, (std::get<2>(t) > 0) ^ output.variantIsMatRef[top.first] ^ flipXISTPhase);
			}
			output.variantEscapeFraction[top.first] = escapeBoundary;
		}
		if (checkCells.size() > 0)
		{
			auto top = checkCells.back();
			checkCells.pop_back();
			if (visitedCells[top.first]) continue;
			visitedCells[top.first] = true;
			output.cellIsMatActive[top.first] = top.second;
			for (auto t : helpers.allVariantsPerCell[top.first])
			{
				size_t variant = std::get<0>(t);
				if (visitedVariants[variant]) continue;
				bool flipXISTPhase = false;
				if (helpers.variantWeight[variant] < 0) flipXISTPhase = true;
				checkVariants.emplace_back(variant, (std::get<2>(t) > 0) ^ output.cellIsMatActive[top.first] ^ flipXISTPhase);
			}
			output.cellEscapeFraction[top.first] = escapeBoundary;
		}
	}
}

EMOutput runEM(const std::vector<CellMatch>& cellMatches, const std::unordered_map<std::string, bool>& forcedPhases, const size_t randomSeed, const double initialNoiseMagnitude, const double noiseDecay, const size_t numTries, const std::vector<std::tuple<size_t, size_t, double>>& regionWeights)
{
	double bestScore = -100000.0;
	Logger::Log.log(Logger::LogLevel::DebugInfo) << "get helper variables" << std::endl;
	EMHelperVariables helpers = getHelpers(cellMatches, regionWeights, forcedPhases);
	Logger::Log.log(Logger::LogLevel::DetailedDebugInfo) << helpers.treeComponentCells.size() << " tree component cells, " << helpers.treeComponentVariants.size() << " tree component variants, " << helpers.treeComponentSeedVariants.size() << " seed variants" << std::endl;
	EMResult bestResult;
	std::unordered_map<size_t, bool> parsedForcedPhases = parseForcedPhases(forcedPhases, helpers);
	for (size_t iteration = 0; iteration < numTries; iteration++)
	{
		Logger::Log.log(Logger::LogLevel::Always) << "EM run " << (iteration+1) << "/" << numTries << std::endl;
		Logger::Log.log(Logger::LogLevel::DebugInfo) << "initialize" << std::endl;
		EMResult result = initializeResult(helpers);
		size_t randomSeedHere = randomSeed + iteration;
		Logger::Log.log(Logger::LogLevel::DebugInfo) << "initialize with random seed " << randomSeedHere << std::endl;
		initializeRandomly(result, parsedForcedPhases, randomSeedHere);
		Logger::Log.log(Logger::LogLevel::DebugInfo) << "run EM" << std::endl;
		getMaximumLikelihoodEM(result, cellMatches, parsedForcedPhases, helpers, randomSeedHere, initialNoiseMagnitude, noiseDecay);
		double score = getTotalLogProbNoTrees(result, helpers);
		Logger::Log.log(Logger::LogLevel::DebugInfo) << "got score " << score << std::endl;
		if (iteration == 0 || score > bestScore)
		{
			Logger::Log.log(Logger::LogLevel::DebugInfo) << "best so far" << std::endl;
			bestScore = score;
			bestResult = result;
		}
	}
	Logger::Log.log(Logger::LogLevel::DebugInfo) << "best EM score before acyclic extension " << bestScore << std::endl;
	extendTreeComponents(bestResult, helpers);
	double finalScore = getTotalLogProb(bestResult, helpers);
	Logger::Log.log(Logger::LogLevel::Always) << "best score " << finalScore << std::endl;
	EMOutput output;
	std::swap(output.result, bestResult);
	std::swap(output.helpers, helpers);
	output.helpers.activeCellsPerVariant = output.helpers.allCellsPerVariant;
	output.helpers.activeVariantsPerCell = output.helpers.allVariantsPerCell;
	output.helpers.variantExtraTreeComponentMatches.clear();
	output.helpers.variantExtraTreeComponentMatches.resize(output.helpers.numVariants(), 0);
	output.helpers.cellExtraTreeComponentMatches.clear();
	output.helpers.cellExtraTreeComponentMatches.resize(output.helpers.numCells());
	output.additions = getEMAdditions(cellMatches, output.result, output.helpers);
	return output;
}
