#ifndef TSV_H
#define TSV_H

#include <sstream>
#include <fstream>
#include <cmath>
#include <boost/iostreams/filtering_streambuf.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/copy.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/device/file.hpp>

#include "qcstruct.h"

namespace bamstats
{

  template<typename TVector>
  inline double
  _homopolymerIndel(TVector const& vec) {
    double vecTotal = 0;
    for(uint32_t i = 0; i < vec.size(); ++i) vecTotal += vec[i];
    double vecFrac = 0;
    if (vecTotal > 0) {
      for(uint32_t i = 0; i < vec.size() - 1; ++i) vecFrac += vec[i];
      vecFrac /= vecTotal;
    }
    return vecFrac;
  }

  template<typename TRgMapIterator>
  inline int32_t
  _medISize(TRgMapIterator const& itRg, int32_t const deflayout) {
    int32_t medISize = 0;
    switch(deflayout) {
    case 0:
      medISize = medianFromHistogram(itRg->second.pc.fPlus);
      break;
    case 1:
      medISize = medianFromHistogram(itRg->second.pc.fMinus);
      break;
    case 2:
      medISize = medianFromHistogram(itRg->second.pc.rPlus);
      break;
    case 3:
      medISize = medianFromHistogram(itRg->second.pc.rMinus);
      break;
    default:
      break;
    }
    return medISize;
  }

  template<typename TVector>
  inline uint32_t
  _lastNonZeroIdx(TVector const& vec, uint32_t const lastIdx) {
    uint32_t lastNonZeroIdx = 0;
    for(uint32_t i = 0; ((i < vec.size()) && (i < lastIdx)); ++i)
      if (vec[i] > 0) lastNonZeroIdx = i;
    return lastNonZeroIdx;
  }

  template<typename TVector>
  inline uint32_t
  _lastNonZeroIdx(TVector const& vec) {
    return _lastNonZeroIdx(vec, vec.size());
  }

  template<typename TVector>
  inline float
  _lastPercentage(TVector const& vec, uint32_t const lastIdx) {
    float cumsum = 0;
    for(uint32_t i = 0; i <= lastIdx; ++i) cumsum += vec[i];
    return ((float) (vec[lastIdx]) * 100.0) / cumsum;
  }

  template<typename TVector>
  inline float
  _lastPercentage(TVector const& vec) {
    return _lastPercentage(vec, vec.size() - 1);
  }

  template<typename TVector>
  inline uint32_t
  _lastNonZeroIdxACGTN(TVector const& vec, uint32_t const read12) {
    uint32_t lastNonZeroIdx = 0;
    for(uint32_t i = 0; i < vec.nCount[read12].size(); ++i) {
      uint64_t bcount = vec.aCount[read12][i] + vec.cCount[read12][i] + vec.gCount[read12][i] + vec.tCount[read12][i] + vec.nCount[read12][i];
      if (bcount > 0) lastNonZeroIdx = i;
    }
    return lastNonZeroIdx;
  }

  template<typename TVector>
  inline uint32_t
  _lastNonZeroIdxISize(TVector const& vec, uint32_t const lastIdx) {
    uint32_t maxFPlus = _lastNonZeroIdx(vec.fPlus, lastIdx);
    uint32_t maxFMinus = _lastNonZeroIdx(vec.fMinus, lastIdx);
    uint32_t maxRPlus = _lastNonZeroIdx(vec.rPlus, lastIdx);
    uint32_t maxRMinus = _lastNonZeroIdx(vec.rMinus, lastIdx);
    uint32_t lastValidISIdx = maxFPlus;
    if (maxFMinus > lastValidISIdx) lastValidISIdx = maxFMinus;
    if (maxRPlus > lastValidISIdx) lastValidISIdx = maxRPlus;
    if (maxRMinus > lastValidISIdx) lastValidISIdx = maxRMinus;
    return lastValidISIdx;
  }

  template<typename TVector>
  inline uint32_t
  _lastNonZeroIdxISize(TVector const& vec) {
    return _lastNonZeroIdxISize(vec, vec.fPlus.size());
  }
  
  template<typename TVector>
  inline uint32_t
  _lastCoverageLevel(BedCounts const& be, ReferenceFeatures const& rf, std::string const& rg, uint32_t const nchr, TVector& fracAboveCov) {
    typedef typename TVector::value_type TValue;
    
    uint32_t lastLevel = 0;
    for(uint32_t level = 0; level<200000; ++level) {
      uint32_t aboveLevel = 0;
      uint32_t totalTargets = 0;
      for(uint32_t refIndex = 0; refIndex < nchr; ++refIndex) {
	typename BedCounts::TRgBpMap::const_iterator itChr = be.gCov[refIndex].find(rg);
	if (itChr == be.gCov[refIndex].end()) continue;
	for(uint32_t i = 0; i < rf.gRegions[refIndex].size(); ++i) {
	  ++totalTargets;
	  if (itChr->second[i] > level) ++aboveLevel;
	}
      }
      if (!totalTargets) break;
      TValue frac = (TValue) aboveLevel / (TValue) totalTargets;
      fracAboveCov.push_back(frac);
      lastLevel = level + 1;
      if (frac < 0.01) break;
    }
    return lastLevel;
  }

  template<typename TRgMapIterator>
  inline uint64_t
  _totalReadCount(TRgMapIterator const& itRg) {
    return itRg->second.rc.total;
  }

  template<typename TRgMapIterator>
  inline int32_t
  _defLayout(TRgMapIterator const& itRg) {
    int32_t deflayout = 0;
    int64_t maxcount = itRg->second.pc.orient[0];
    for(int32_t i = 1; i<4; ++i) {
      if (itRg->second.pc.orient[i] > maxcount) {
	maxcount = itRg->second.pc.orient[i];
	deflayout = i;
      }
    }
    return deflayout;
  }

  inline std::string
  _defLayoutToString(int32_t const dl) {
    if (dl == 0) return "F+";
    else if (dl == 1) return "F-";
    else if (dl == 2) return "R+";
    else if (dl == 3) return "R-";
    else return "NA";
  }
  
  // One value of the summary table
  enum SummaryType { SUM_NA, SUM_INT, SUM_DBL, SUM_STR };

  struct SummaryValue {
    SummaryType type;
    int64_t i;
    double d;
    std::string s;

    SummaryValue() : type(SUM_NA), i(0), d(0) {}
  };

  inline SummaryValue
  _sumInt(int64_t const v) {
    SummaryValue sv;
    sv.type = SUM_INT;
    sv.i = v;
    return sv;
  }

  inline SummaryValue
  _sumDbl(double const v) {
    SummaryValue sv;
    if (std::isfinite(v)) {
      sv.type = SUM_DBL;
      sv.d = v;
    }
    return sv;
  }

  inline SummaryValue
  _sumRatio(double const num, double const den) {
    if (den == 0) return SummaryValue();
    return _sumDbl(num / den);
  }

  inline SummaryValue
  _sumStr(std::string const& v) {
    SummaryValue sv;
    sv.type = SUM_STR;
    sv.s = v;
    return sv;
  }

  inline std::string
  _sumToString(SummaryValue const& sv) {
    if (sv.type == SUM_NA) return "NA";
    if (sv.type == SUM_STR) return sv.s;
    std::ostringstream s;
    if (sv.type == SUM_INT) s << sv.i;
    else s << sv.d;
    return s.str();
  }

  struct SummaryRow {
    std::vector<std::string> columns;
    std::vector<SummaryValue> values;

    void add(std::string const& name, SummaryValue const& sv) {
      columns.push_back(name);
      values.push_back(sv);
    }
  };

  // Length at which half of all bases are in reads of at least this length
  template<typename TVector>
  inline int64_t
  _n50FromHistogram(TVector const& vec) {
    uint64_t total = 0;
    for(uint64_t i = 0; i < vec.size(); ++i) total += i * (uint64_t) vec[i];
    uint64_t cumsum = 0;
    for(int64_t i = (int64_t) vec.size() - 1; i > 0; --i) {
      cumsum += (uint64_t) i * (uint64_t) vec[i];
      if ((cumsum > 0) && (2 * cumsum >= total)) return i;
    }
    return 0;
  }

  // Smallest value with at least the given fraction of all observations at or below it
  template<typename TVector>
  inline int64_t
  _quantileFromHistogram(TVector const& vec, double const quantile) {
    uint64_t total = 0;
    for(uint64_t i = 0; i < vec.size(); ++i) total += vec[i];
    uint64_t target = (uint64_t) std::ceil(quantile * (double) total);
    if (target < 1) target = 1;
    uint64_t cumsum = 0;
    for(uint64_t i = 0; i < vec.size(); ++i) {
      cumsum += vec[i];
      if (cumsum >= target) return i;
    }
    return 0;
  }

  template<typename TVector>
  inline uint64_t
  _sumHistogram(TVector const& vec, uint32_t const from) {
    uint64_t total = 0;
    for(uint64_t i = from; i < vec.size(); ++i) total += vec[i];
    return total;
  }

  template<typename TVector>
  inline SummaryValue
  _meanOfHistogram(TVector const& vec) {
    double total = 0;
    double wsum = 0;
    for(uint64_t i = 0; i < vec.size(); ++i) {
      total += (double) vec[i];
      wsum += (double) i * (double) vec[i];
    }
    return _sumRatio(wsum, total);
  }

  // Summary statistics of one read group
  template<typename TConfig, typename TRgMapIterator>
  inline void
  _summaryRow(TConfig const& c, BedCounts const& be, ReferenceFeatures const& rf, TRgMapIterator const& itRg, SummaryRow& sr) {
    ReadGroupStats const& rg = itRg->second;
    sr.add("Sample", _sumStr(c.sampleName));
    sr.add("Library", _sumStr(itRg->first));

    // Read counts
    uint64_t totalReadCount = _totalReadCount(itRg);
    uint64_t mappedCount = rg.rc.mapped1 + rg.rc.mapped2;
    sr.add("#QCFail", _sumInt(rg.rc.qcfail));
    sr.add("QCFailFraction", _sumRatio(rg.rc.qcfail, totalReadCount));
    sr.add("#DuplicateMarked", _sumInt(rg.rc.dup));
    sr.add("DuplicateFraction", _sumRatio(rg.rc.dup, totalReadCount));
    sr.add("#Unmapped", _sumInt(rg.rc.unmap));
    sr.add("UnmappedFraction", _sumRatio(rg.rc.unmap, totalReadCount));
    sr.add("#Mapped", _sumInt(mappedCount));
    sr.add("MappedFraction", _sumRatio(mappedCount, totalReadCount));
    sr.add("#MappedRead1", _sumInt(rg.rc.mapped1));
    sr.add("#MappedRead2", _sumInt(rg.rc.mapped2));
    sr.add("RatioMapped2vsMapped1", _sumRatio(rg.rc.mapped2, rg.rc.mapped1));
    sr.add("#MappedForward", _sumInt(rg.rc.forward));
    sr.add("MappedForwardFraction", _sumRatio(rg.rc.forward, mappedCount));
    sr.add("#MappedReverse", _sumInt(rg.rc.reverse));
    sr.add("MappedReverseFraction", _sumRatio(rg.rc.reverse, mappedCount));
    sr.add("#SecondaryAlignments", _sumInt(rg.rc.secondary));
    sr.add("SecondaryAlignmentFraction", _sumRatio(rg.rc.secondary, mappedCount));
    sr.add("#SupplementaryAlignments", _sumInt(rg.rc.supplementary));
    sr.add("SupplementaryAlignmentFraction", _sumRatio(rg.rc.supplementary, mappedCount));
    sr.add("#SplicedAlignments", _sumInt(rg.rc.spliced));
    sr.add("SplicedAlignmentFraction", _sumRatio(rg.rc.spliced, mappedCount));

    // Paired counts
    int64_t paired = rg.pc.paired / 2;
    int64_t mapped = rg.pc.mapped / 2;
    int64_t mappedSameChr = rg.pc.mappedSameChr / 2;
    int64_t mappedProper = rg.pc.mappedProper / 2;
    sr.add("#Pairs", _sumInt(paired));
    sr.add("#MappedPairs", _sumInt(mapped));
    sr.add("MappedPairsFraction", _sumRatio(mapped, paired));
    sr.add("#MappedSameChr", _sumInt(mappedSameChr));
    sr.add("MappedSameChrFraction", _sumRatio(mappedSameChr, paired));
    sr.add("#MappedProperPair", _sumInt(mappedProper));
    sr.add("MappedProperFraction", _sumRatio(mappedProper, paired));

    // Error rates
    uint64_t alignedbases = rg.bc.matchCount + rg.bc.mismatchCount + rg.bc.delCount + rg.bc.insCount;
    sr.add("#ReferenceBp", _sumInt(rf.referencebp));
    sr.add("#ReferenceNs", _sumInt(rf.ncount));
    sr.add("#AlignedBases", _sumInt(alignedbases));
    sr.add("#MatchedBases", _sumInt(rg.bc.matchCount));
    sr.add("MatchRate", _sumRatio(rg.bc.matchCount, alignedbases));
    sr.add("#MismatchedBases", _sumInt(rg.bc.mismatchCount));
    sr.add("MismatchRate", _sumRatio(rg.bc.mismatchCount, alignedbases));
    sr.add("#DeletionsCigarD", _sumInt(rg.bc.delCount));
    sr.add("DeletionRate", _sumRatio(rg.bc.delCount, alignedbases));
    sr.add("HomopolymerContextDel", _sumDbl(_homopolymerIndel(rg.bc.delHomACGTN)));
    sr.add("#InsertionsCigarI", _sumInt(rg.bc.insCount));
    sr.add("InsertionRate", _sumRatio(rg.bc.insCount, alignedbases));
    sr.add("HomopolymerContextIns", _sumDbl(_homopolymerIndel(rg.bc.insHomACGTN)));
    sr.add("#SoftClipped", _sumInt(rg.bc.softClipCount));
    sr.add("SoftClipRate", _sumRatio(rg.bc.softClipCount, mappedCount));
    sr.add("#HardClipped", _sumInt(rg.bc.hardClipCount));
    sr.add("HardClipRate", _sumRatio(rg.bc.hardClipCount, mappedCount));
    sr.add("ErrorRate", _sumRatio(rg.bc.mismatchCount + rg.bc.delCount + rg.bc.insCount, alignedbases));

    // Read length, library layout and insert size
    int32_t deflayout = _defLayout(itRg);
    bool isizeAvailable = ((rg.pc.paired) && (rg.pc.totalISizeCount));
    if (rg.pc.paired) sr.add("MedianReadLength", _sumStr(boost::lexical_cast<std::string>(medianFromHistogram(rg.rc.lRc[0])) + ":" + boost::lexical_cast<std::string>(medianFromHistogram(rg.rc.lRc[1]))));
    else sr.add("MedianReadLength", _sumInt(medianFromHistogram(rg.rc.readLength)));
    sr.add("DefaultLibraryLayout", isizeAvailable ? _sumStr(_defLayoutToString(deflayout)) : SummaryValue());
    sr.add("MedianInsertSize", isizeAvailable ? _sumInt(_medISize(itRg, deflayout)) : SummaryValue());

    // Coverage
    uint64_t nonN = rf.referencebp - rf.ncount;
    if (c.meanCoverage) sr.add("MedianCoverage", _meanOfHistogram(rg.bc.bpWithCoverage));
    else sr.add("MedianCoverage", _sumInt(medianFromHistogram(rg.bc.bpWithCoverage)));
    if (mappedCount > 0) sr.add("SDCoverage", _sumDbl(1000.0 * sdFromHistogram(rg.bc.bpWithCoverage) / std::sqrt((double) mappedCount)));
    else sr.add("SDCoverage", SummaryValue());
    sr.add("CoveredBp", _sumInt(rg.bc.nd));
    sr.add("FractionCovered", _sumRatio(rg.bc.nd, nonN));
    sr.add("BpCov1ToCovNRatio", _sumRatio(rg.bc.n1, rg.bc.nd));
    sr.add("BpCov1ToCov2Ratio", _sumRatio(rg.bc.n1, rg.bc.n2));
    sr.add("MedianMAPQ", _sumInt(medianFromHistogram(rg.qc.qcount)));

    // Bed metrics
    uint64_t alignedBedBases = 0;
    if (c.hasRegionFile) {
      typename BedCounts::TOnTargetMap::const_iterator itOT = be.onTarget.find(itRg->first);
      if ((itOT != be.onTarget.end()) && (!itOT->second.empty())) alignedBedBases = itOT->second[0];
      sr.add("#TotalBedBp", _sumInt(rf.totalBedSize));
      sr.add("#AlignedBasesInBed", _sumInt(alignedBedBases));
      sr.add("FractionInBed", _sumRatio(alignedBedBases, alignedbases));
      if ((alignedbases > 0) && (nonN > 0) && (rf.totalBedSize > 0)) sr.add("EnrichmentOverBed", _sumRatio((double) alignedBedBases / (double) alignedbases, (double) rf.totalBedSize / (double) nonN));
      else sr.add("EnrichmentOverBed", SummaryValue());
    }
    if (c.isMitagged) {
      sr.add("#MItagged", _sumInt(rg.rc.mitagged));
      sr.add("FractionMItagged", _sumRatio(rg.rc.mitagged, totalReadCount));
      sr.add("#UMIs", _sumInt(rg.rc.umi.count() + rg.rc.umiHash.size()));
    }
    if (c.isHaplotagged) {
      sr.add("#HaploTagged", _sumInt(rg.rc.haplotagged));
      sr.add("FractionHaploTagged", _sumRatio(rg.rc.haplotagged, totalReadCount));
      sr.add("#PhasedBlocks", _sumInt(phasedBlocks(rg.rc.brange)));
      sr.add("N50PhasedBlockLength", _sumInt(n50PhasedBlockLength(rg.rc.brange)));
    }

    // Per-read statistics of primary alignments
    uint64_t primaryReads = _sumHistogram(rg.rc.readLength, 0);
    sr.add("#MappedReadBases", _sumInt(rg.rc.readBases));
    sr.add("MeanReadLength", _sumRatio(rg.rc.readBases, primaryReads));
    sr.add("N50ReadLength", primaryReads ? _sumInt(_n50FromHistogram(rg.rc.readLength)) : SummaryValue());
    sr.add("MaxReadLength", primaryReads ? _sumInt(_lastNonZeroIdx(rg.rc.readLength)) : SummaryValue());
    sr.add("MedianReadIdentity", _sumHistogram(rg.rc.readIdentity, 0) ? _sumDbl((double) medianFromHistogram(rg.rc.readIdentity) / 10000.0) : SummaryValue());
    sr.add("MedianReadQuality", _sumHistogram(rg.rc.readQuality, 0) ? _sumDbl((double) medianFromHistogram(rg.rc.readQuality) / 10.0) : SummaryValue());

    // Coverage depth and breadth
    uint64_t covTotal = _sumHistogram(rg.bc.bpWithCoverage, 0);
    sr.add("MeanCoverage", _meanOfHistogram(rg.bc.bpWithCoverage));
    sr.add("FractionCov10x", _sumRatio(_sumHistogram(rg.bc.bpWithCoverage, 10), covTotal));
    sr.add("FractionCov20x", _sumRatio(_sumHistogram(rg.bc.bpWithCoverage, 20), covTotal));
    sr.add("FractionCov30x", _sumRatio(_sumHistogram(rg.bc.bpWithCoverage, 30), covTotal));

    // Target coverage
    if (c.hasRegionFile) {
      uint64_t targetBp = _sumHistogram(rg.bc.targetBpWithCoverage, 0);
      SummaryValue meanTargetCov = _meanOfHistogram(rg.bc.targetBpWithCoverage);
      sr.add("MeanTargetCoverage", meanTargetCov);
      sr.add("MedianTargetCoverage", targetBp ? _sumInt(medianFromHistogram(rg.bc.targetBpWithCoverage)) : SummaryValue());
      sr.add("FractionTargetCov10x", _sumRatio(_sumHistogram(rg.bc.targetBpWithCoverage, 10), targetBp));
      sr.add("FractionTargetCov20x", _sumRatio(_sumHistogram(rg.bc.targetBpWithCoverage, 20), targetBp));
      sr.add("FractionTargetCov30x", _sumRatio(_sumHistogram(rg.bc.targetBpWithCoverage, 30), targetBp));
      // Mean coverage divided by the coverage that 80% of the target bases reach
      sr.add("Fold80BasePenalty", targetBp ? _sumRatio(meanTargetCov.d, (double) _quantileFromHistogram(rg.bc.targetBpWithCoverage, 0.2)) : SummaryValue());
      uint64_t targets = 0;
      uint64_t zeroTargets = 0;
      for(uint32_t refIndex = 0; refIndex < be.gCov.size(); ++refIndex) {
	typename BedCounts::TRgBpMap::const_iterator itChr = be.gCov[refIndex].find(itRg->first);
	if (itChr == be.gCov[refIndex].end()) continue;
	for(uint32_t i = 0; i < itChr->second.size(); ++i) {
	  ++targets;
	  if (itChr->second[i] == 0) ++zeroTargets;
	}
      }
      sr.add("FractionTargetsZeroCov", _sumRatio(zeroTargets, targets));
    }
  }

  // Read length histogram of the first read, binned for long reads
  template<typename TReadCounts>
  inline uint32_t
  _readLengthHistogram(TReadCounts const& rc, bool const paired, std::vector<uint64_t>& hist) {
    if ((paired) || (_lastNonZeroIdx(rc.readLength) < (uint32_t) rc.maxReadLength)) {
      hist.assign(rc.lRc[0].begin(), rc.lRc[0].end());
      return 1;
    }
    uint32_t binsize = 1000;
    hist.assign(rc.readLength.size() / binsize + 1, 0);
    for(uint32_t i = 0; i < rc.readLength.size(); ++i) hist[i / binsize] += rc.readLength[i];
    return binsize;
  }

  // Key metrics in the MultiQC custom content format
  template<typename TConfig, typename TRGMap>
  inline void
  qcMultiqcOut(TConfig const& c, TRGMap const& rgMap, BedCounts const& be, ReferenceFeatures const& rf) {
    // Column, title, description, format
    const char* mqc[][4] = {
      {"#Mapped", "Mapped", "Mapped alignments", "{:,.0f}"},
      {"MappedFraction", "Mapped fraction", "Fraction of mapped reads", "{:,.4f}"},
      {"DuplicateFraction", "Duplicates", "Fraction of duplicate-marked reads", "{:,.4f}"},
      {"ErrorRate", "Error rate", "Mismatches, insertions and deletions per aligned base", "{:,.4f}"},
      {"MedianInsertSize", "Insert size", "Median insert size", "{:,.0f}"},
      {"MedianCoverage", "Median cov", "Median coverage (mean coverage if -m is used)", "{:,.1f}"},
      {"MeanCoverage", "Mean cov", "Mean coverage", "{:,.2f}"},
      {"FractionCov10x", ">=10x", "Fraction of the reference with at least 10x coverage", "{:,.4f}"},
      {"FractionCov30x", ">=30x", "Fraction of the reference with at least 30x coverage", "{:,.4f}"},
      {"MeanReadLength", "Mean length", "Mean read length", "{:,.0f}"},
      {"N50ReadLength", "N50", "Read length N50", "{:,.0f}"},
      {"MedianReadIdentity", "Identity", "Median gap-compressed read identity", "{:,.4f}"},
      {"MedianReadQuality", "Read quality", "Median of the mean read quality", "{:,.1f}"},
      {"MeanTargetCoverage", "Target cov", "Mean coverage of target bases", "{:,.2f}"},
      {"FractionTargetCov20x", "Target >=20x", "Fraction of target bases with at least 20x coverage", "{:,.4f}"},
      {"Fold80BasePenalty", "Fold-80", "Mean target coverage divided by the coverage reached by 80% of the target bases", "{:,.2f}"}
    };
    uint32_t nmqc = sizeof(mqc) / sizeof(mqc[0]);

    std::ofstream mqfile(c.multiqcout.string().c_str());
    bool header = true;
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      SummaryRow sr;
      _summaryRow(c, be, rf, itRg, sr);
      std::vector<int32_t> col(nmqc, -1);
      for(uint32_t k = 0; k < nmqc; ++k) {
	for(uint32_t i = 0; i < sr.columns.size(); ++i) {
	  if (sr.columns[i] == mqc[k][0]) col[k] = i;
	}
      }
      if (header) {
	mqfile << "# id: 'alfred_qc'" << std::endl;
	mqfile << "# section_name: 'Alfred QC'" << std::endl;
	mqfile << "# description: 'Key alignment statistics of alfred qc v" << alfredVersionNumber << "'" << std::endl;
	mqfile << "# plot_type: 'table'" << std::endl;
	mqfile << "# pconfig:" << std::endl;
	mqfile << "#     id: 'alfred_qc_table'" << std::endl;
	mqfile << "#     title: 'Alfred QC'" << std::endl;
	mqfile << "#     namespace: 'Alfred'" << std::endl;
	mqfile << "# headers:" << std::endl;
	for(uint32_t k = 0; k < nmqc; ++k) {
	  if (col[k] < 0) continue;
	  mqfile << "#     '" << mqc[k][0] << "':" << std::endl;
	  mqfile << "#         title: '" << mqc[k][1] << "'" << std::endl;
	  mqfile << "#         description: '" << mqc[k][2] << "'" << std::endl;
	  mqfile << "#         format: '" << mqc[k][3] << "'" << std::endl;
	}
	mqfile << "Sample";
	for(uint32_t k = 0; k < nmqc; ++k) {
	  if (col[k] >= 0) mqfile << "\t" << mqc[k][0];
	}
	mqfile << std::endl;
	header = false;
      }
      // One row per read group
      if (rgMap.size() > 1) mqfile << c.sampleName << "_" << itRg->first;
      else mqfile << c.sampleName;
      for(uint32_t k = 0; k < nmqc; ++k) {
	if (col[k] < 0) continue;
	mqfile << "\t";
	if (sr.values[col[k]].type != SUM_NA) mqfile << _sumToString(sr.values[col[k]]);
      }
      mqfile << std::endl;
    }
    mqfile.close();
  }

  template<typename TConfig, typename TRGMap>
  inline void
  qcTsvOut(TConfig const& c, bam_hdr_t const* hdr, TRGMap const& rgMap, BedCounts const& be, ReferenceFeatures const& rf) {
    // Outfile
    boost::iostreams::filtering_ostream rcfile;
    rcfile.push(boost::iostreams::gzip_compressor());
    rcfile.push(boost::iostreams::file_sink(c.outfile.string(), std::ios_base::out | std::ios_base::binary));

    // Output header
    rcfile << "# This file was produced by alfred v" << alfredVersionNumber << "." << std::endl;
    rcfile << "# This file contains alignment statistics for all reads." << std::endl;

    // Output metrics
    rcfile << "# Alignment summary metrics (ME)." << std::endl;
    rcfile << "# Use `zgrep ^ME <outfile> | cut -f 2-` to extract this part." << std::endl;
    {
      bool header = true;
      for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
	SummaryRow sr;
	_summaryRow(c, be, rf, itRg, sr);
	if (header) {
	  rcfile << "ME";
	  for(uint32_t i = 0; i < sr.columns.size(); ++i) rcfile << "\t" << sr.columns[i];
	  rcfile << std::endl;
	  header = false;
	}
	rcfile << "ME";
	for(uint32_t i = 0; i < sr.values.size(); ++i) rcfile << "\t" << _sumToString(sr.values[i]);
	rcfile << std::endl;
      }
    }

    // Output read length histogram
    rcfile << "# Read length distribution (RL)." << std::endl;
    rcfile << "# Use `zgrep ^RL <outfile> | cut -f 2-` to extract this part." << std::endl;
    rcfile << "RL\tSample\tReadlength\tCount\tFraction\tLibrary\tRead" << std::endl;
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      std::vector<uint64_t> rl1;
      uint32_t rlBin = _readLengthHistogram(itRg->second.rc, itRg->second.pc.paired, rl1);
      uint32_t lastValidRL = _lastNonZeroIdx(rl1);
      double total = 0;
      for(uint32_t i = 0; i <= lastValidRL; ++i) total += rl1[i];
      for(uint32_t i = 0; i <= lastValidRL; ++i) {
	double frac = 0;
	if (total > 0) frac = (double) rl1[i] / total;
	rcfile << "RL\t" << c.sampleName << "\t" << i * rlBin << "\t" << rl1[i] << "\t" << frac << "\t" << itRg->first << "\tRead1" << std::endl;
      }
      if (itRg->second.pc.paired) {
	total = 0;
	lastValidRL = _lastNonZeroIdx(itRg->second.rc.lRc[1]);
	for(uint32_t i = 0; i <= lastValidRL; ++i) total += itRg->second.rc.lRc[1][i];
	for(uint32_t i = 0; i <= lastValidRL; ++i) {
	  double frac = 0;
	  if (total > 0) frac = (double) itRg->second.rc.lRc[1][i] / total;
	  rcfile << "RL\t" << c.sampleName << "\t" << i << "\t" << itRg->second.rc.lRc[1][i] << "\t" << frac << "\t" << itRg->first << "\tRead2" << std::endl;
	}
      }
    }

    // Output mean base quality
    rcfile << "# Mean base quality (BQ)." << std::endl;
    rcfile << "# Use `zgrep ^BQ <outfile> | cut -f 2-` to extract this part." << std::endl;
    rcfile << "BQ\tSample\tPosition\tBaseQual\tLibrary\tRead" << std::endl;
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      uint32_t lastValidBQIdx = _lastNonZeroIdxACGTN(itRg->second.rc, 0);
      for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	uint64_t bcount = itRg->second.rc.bqN[0][i];
	if (bcount > 0) rcfile << "BQ\t" << c.sampleName << "\t" << i << "\t" << (double) (itRg->second.rc.bqCount[0][i]) / (double) (bcount) << "\t" << itRg->first << "\tRead1" << std::endl;
	else rcfile << "BQ\t" << c.sampleName << "\t" << i << "\tNA\t" << itRg->first << "\tRead1" << std::endl;
      }
      if (itRg->second.pc.paired) {
	lastValidBQIdx = _lastNonZeroIdxACGTN(itRg->second.rc, 1);
	for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	  uint64_t bcount = itRg->second.rc.bqN[1][i];
	  if (bcount > 0) rcfile << "BQ\t" << c.sampleName << "\t" << i << "\t" << (double) (itRg->second.rc.bqCount[1][i]) / (double) (bcount) << "\t" << itRg->first << "\tRead2" << std::endl;
	  else rcfile << "BQ\t" << c.sampleName << "\t" << i << "\tNA\t" << itRg->first << "\tRead2" << std::endl;
	}
      }
    }

    // Output per base ACGTN content
    rcfile << "# Base content (BC)." << std::endl;
    rcfile << "# Use `zgrep ^BC <outfile> | cut -f 2-` to extract this part." << std::endl;
    rcfile << "BC\tSample\tPosition\tBase\tCount\tFraction\tLibrary\tRead" << std::endl;
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      uint32_t lastValidBQIdx = _lastNonZeroIdxACGTN(itRg->second.rc, 0);
      for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	uint64_t bcount = itRg->second.rc.aCount[0][i] + itRg->second.rc.cCount[0][i] + itRg->second.rc.gCount[0][i] + itRg->second.rc.tCount[0][i] + itRg->second.rc.nCount[0][i];
	if (bcount > 0) {
	  rcfile << "BC\t" << c.sampleName << "\t" << i << "\tA\t" << itRg->second.rc.aCount[0][i] << "\t" << (double) itRg->second.rc.aCount[0][i] / (double) bcount << "\t" << itRg->first << "\tRead1" << std::endl;
	  rcfile << "BC\t" << c.sampleName << "\t" << i << "\tC\t" << itRg->second.rc.cCount[0][i] << "\t" << (double) itRg->second.rc.cCount[0][i] / (double) bcount << "\t" << itRg->first << "\tRead1" << std::endl;
	  rcfile << "BC\t" << c.sampleName << "\t" << i << "\tG\t" << itRg->second.rc.gCount[0][i] << "\t" << (double) itRg->second.rc.gCount[0][i] / (double) bcount << "\t" << itRg->first << "\tRead1" << std::endl;
	  rcfile << "BC\t" << c.sampleName << "\t" << i << "\tT\t" << itRg->second.rc.tCount[0][i] << "\t" << (double) itRg->second.rc.tCount[0][i] / (double) bcount << "\t" << itRg->first << "\tRead1" << std::endl;
	  rcfile << "BC\t" << c.sampleName << "\t" << i << "\tN\t" << itRg->second.rc.nCount[0][i] << "\t" << (double) itRg->second.rc.nCount[0][i] / (double) bcount << "\t" << itRg->first << "\tRead1" << std::endl;
	} else {
	  rcfile << "BC\t" << c.sampleName << "\t" << i << "\tA\t" << itRg->second.rc.aCount[0][i] << "\tNA\t" << itRg->first << "\tRead1" << std::endl;
	  rcfile << "BC\t" << c.sampleName << "\t" << i << "\tC\t" << itRg->second.rc.cCount[0][i] << "\tNA\t" << itRg->first << "\tRead1" << std::endl;
	  rcfile << "BC\t" << c.sampleName << "\t" << i << "\tG\t" << itRg->second.rc.gCount[0][i] << "\tNA\t" << itRg->first << "\tRead1" << std::endl;
	  rcfile << "BC\t" << c.sampleName << "\t" << i << "\tT\t" << itRg->second.rc.tCount[0][i] << "\tNA\t" << itRg->first << "\tRead1" << std::endl;
	  rcfile << "BC\t" << c.sampleName << "\t" << i << "\tN\t" << itRg->second.rc.nCount[0][i] << "\tNA\t" << itRg->first << "\tRead1" << std::endl;
	}
      }
      if (itRg->second.pc.paired) {
	lastValidBQIdx = _lastNonZeroIdxACGTN(itRg->second.rc, 1);
	for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	  uint64_t bcount = itRg->second.rc.aCount[1][i] + itRg->second.rc.cCount[1][i] + itRg->second.rc.gCount[1][i] + itRg->second.rc.tCount[1][i] + itRg->second.rc.nCount[1][i];
	  if (bcount > 0) {
	    rcfile << "BC\t" << c.sampleName << "\t" << i << "\tA\t" << itRg->second.rc.aCount[1][i] << "\t" << (double) itRg->second.rc.aCount[1][i] / (double) bcount << "\t" << itRg->first << "\tRead2" << std::endl;
	    rcfile << "BC\t" << c.sampleName << "\t" << i << "\tC\t" << itRg->second.rc.cCount[1][i] << "\t" << (double) itRg->second.rc.cCount[1][i] / (double) bcount << "\t" << itRg->first << "\tRead2" << std::endl;
	    rcfile << "BC\t" << c.sampleName << "\t" << i << "\tG\t" << itRg->second.rc.gCount[1][i] << "\t" << (double) itRg->second.rc.gCount[1][i] / (double) bcount << "\t" << itRg->first << "\tRead2" << std::endl;
	    rcfile << "BC\t" << c.sampleName << "\t" << i << "\tT\t" << itRg->second.rc.tCount[1][i] << "\t" << (double) itRg->second.rc.tCount[1][i] / (double) bcount << "\t" << itRg->first << "\tRead2" << std::endl;
	    rcfile << "BC\t" << c.sampleName << "\t" << i << "\tN\t" << itRg->second.rc.nCount[1][i] << "\t" << (double) itRg->second.rc.nCount[1][i] / (double) bcount << "\t" << itRg->first << "\tRead2" << std::endl;
	  } else {
	    rcfile << "BC\t" << c.sampleName << "\t" << i << "\tA\t" << itRg->second.rc.aCount[1][i] << "\tNA\t" << itRg->first << "\tRead2" << std::endl;
	    rcfile << "BC\t" << c.sampleName << "\t" << i << "\tC\t" << itRg->second.rc.cCount[1][i] << "\tNA\t" << itRg->first << "\tRead2" << std::endl;
	    rcfile << "BC\t" << c.sampleName << "\t" << i << "\tG\t" << itRg->second.rc.gCount[1][i] << "\tNA\t" << itRg->first << "\tRead2" << std::endl;
	    rcfile << "BC\t" << c.sampleName << "\t" << i << "\tT\t" << itRg->second.rc.tCount[1][i] << "\tNA\t" << itRg->first << "\tRead2" << std::endl;
	    rcfile << "BC\t" << c.sampleName << "\t" << i << "\tN\t" << itRg->second.rc.nCount[1][i] << "\tNA\t" << itRg->first << "\tRead2" << std::endl;
	  }
	}
      }
    }


    // Output mapping quality histogram
    rcfile << "# Mapping quality histogram (MQ)." << std::endl;
    rcfile << "# Use `zgrep ^MQ <outfile> | cut -f 2-` to extract this part." << std::endl;
    rcfile << "MQ\tSample\tMappingQuality\tCount\tFraction\tLibrary" << std::endl;
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      uint32_t lastValidMQ = 0;
      for(uint32_t i = 0; i < itRg->second.qc.qcount.size(); ++i)
	if (itRg->second.qc.qcount[i] > 0) lastValidMQ = i;
      double total = 0;
      for(uint32_t i = 0; i <= lastValidMQ; ++i) total += itRg->second.qc.qcount[i];
      for(uint32_t i = 0; i <= lastValidMQ; ++i) {
	double frac = 0;
	if (total > 0) frac = (double) itRg->second.qc.qcount[i] / total;
	rcfile << "MQ\t" << c.sampleName << "\t" << i << "\t" << itRg->second.qc.qcount[i] << "\t" << frac << "\t" << itRg->first << std::endl;
      }
    }    

    // Output per-read identity and quality of primary alignments
    rcfile << "# Read identity distribution (RI)." << std::endl;
    rcfile << "# Use `zgrep ^RI <outfile> | cut -f 2-` to extract this part." << std::endl;
    rcfile << "RI\tSample\tIdentity\tCount\tFraction\tLibrary" << std::endl;
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      double total = _sumHistogram(itRg->second.rc.readIdentity, 0);
      for(uint32_t i = 0; i < itRg->second.rc.readIdentity.size(); ++i) {
	if (itRg->second.rc.readIdentity[i]) rcfile << "RI\t" << c.sampleName << "\t" << (double) i / 10000.0 << "\t" << itRg->second.rc.readIdentity[i] << "\t" << (double) itRg->second.rc.readIdentity[i] / total << "\t" << itRg->first << std::endl;
      }
    }
    rcfile << "# Mean read quality distribution (RQ)." << std::endl;
    rcfile << "# Use `zgrep ^RQ <outfile> | cut -f 2-` to extract this part." << std::endl;
    rcfile << "RQ\tSample\tQuality\tCount\tFraction\tLibrary" << std::endl;
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      double total = _sumHistogram(itRg->second.rc.readQuality, 0);
      for(uint32_t i = 0; i < itRg->second.rc.readQuality.size(); ++i) {
	if (itRg->second.rc.readQuality[i]) rcfile << "RQ\t" << c.sampleName << "\t" << (double) i / 10.0 << "\t" << itRg->second.rc.readQuality[i] << "\t" << (double) itRg->second.rc.readQuality[i] / total << "\t" << itRg->first << std::endl;
      }
    }

    // Output coverage histograms
    rcfile << "# Coverage histogram (CO)." << std::endl;
    rcfile << "# Use `zgrep ^CO <outfile> | cut -f 2-` to extract this part." << std::endl;
    rcfile << "CO\tSample\tCoverage\tCount\tQuantile\tLibrary" << std::endl;
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      uint32_t lastValidCO = 0;
      for(uint32_t i = 0; i < itRg->second.bc.bpWithCoverage.size(); ++i)
	if (itRg->second.bc.bpWithCoverage[i] > 0) lastValidCO = i;
      // Ignore last bucket that collects all higher coverage bases
      uint64_t totalCO = 0;
      for(uint32_t i = 0; i < itRg->second.bc.bpWithCoverage.size() - 1; ++i) totalCO += itRg->second.bc.bpWithCoverage[i];
      uint64_t cumsum = 0;
      for(uint32_t i = 0; i <= lastValidCO; ++i) {
	double quant = 0;
	if (totalCO > 0) quant = (double) cumsum / (double) totalCO;
	rcfile << "CO\t" << c.sampleName << "\t" << i << "\t" << itRg->second.bc.bpWithCoverage[i] << "\t" << quant << "\t" << itRg->first << std::endl;
	cumsum += itRg->second.bc.bpWithCoverage[i];
      }
    }

    // Output mapping statistics by chromosome
    rcfile << "# Chromosome mapping statistics (CM)." << std::endl;
    rcfile << "# Use `zgrep ^CM <outfile> | cut -f 2-` to extract this part." << std::endl;
    rcfile << "CM\tSample\tLibrary\tChrom\tSize\tMapped\tMappedFraction\tObsExpRatio" << std::endl;
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      uint64_t totalMappedChr = 0;
      for(uint32_t i = 0; i < itRg->second.rc.mappedchr.size(); ++i) totalMappedChr += itRg->second.rc.mappedchr[i];
      for(uint32_t i = 0; i < itRg->second.rc.mappedchr.size(); ++i) {
	double frac = 0;
	if (totalMappedChr > 0) frac = (double) itRg->second.rc.mappedchr[i] / (double) totalMappedChr;
	double expect = (double) (hdr->target_len[i] - rf.chrGC[i].ncount) / (double) (rf.referencebp - rf.ncount);
	double obsexprat = frac / expect;
	rcfile << "CM\t" << c.sampleName << "\t" << itRg->first << "\t" << hdr->target_name[i] << "\t" << hdr->target_len[i] << "\t" << itRg->second.rc.mappedchr[i] << "\t" << frac << "\t" << obsexprat << std::endl;
      }
    }
    
    // Output insert size histograms
    rcfile << "# Insert size histogram (IS)." << std::endl;
    rcfile << "# Use `zgrep ^IS <outfile> | cut -f 2-` to extract this part." << std::endl;
    rcfile << "IS\tSample\tInsertSize\tCount\tLayout\tQuantile\tLibrary" << std::endl;
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      uint32_t lastValidISIdx = _lastNonZeroIdxISize(itRg->second.pc);
      // Ignore last bucket that collects all other pairs
      uint64_t totalFR = 0;
      for(uint32_t i = 0; i < itRg->second.pc.fPlus.size() - 1; ++i) totalFR += itRg->second.pc.fPlus[i] + itRg->second.pc.fMinus[i] + itRg->second.pc.rPlus[i] + itRg->second.pc.rMinus[i];
      uint64_t cumsum = 0;
      for(uint32_t i = 0; i <= lastValidISIdx; ++i) {
	double quant = 0;
	if (totalFR > 0) quant = (double) cumsum / (double) totalFR;
	rcfile << "IS\t" << c.sampleName << "\t" << i << "\t" << itRg->second.pc.fPlus[i] << "\tF+\t" << quant << "\t" << itRg->first << std::endl;
	rcfile << "IS\t" << c.sampleName << "\t" << i << "\t" << itRg->second.pc.fMinus[i] << "\tF-\t" << quant << "\t" << itRg->first << std::endl;
	rcfile << "IS\t" << c.sampleName << "\t" << i << "\t" << itRg->second.pc.rPlus[i] << "\tR+\t" << quant << "\t" << itRg->first << std::endl;
	rcfile << "IS\t" << c.sampleName << "\t" << i << "\t" << itRg->second.pc.rMinus[i] << "\tR-\t" << quant << "\t" << itRg->first << std::endl;		
	cumsum += itRg->second.pc.fPlus[i] + itRg->second.pc.fMinus[i] + itRg->second.pc.rPlus[i] + itRg->second.pc.rMinus[i];
      }
    }

    // Homopolymer InDel context
    rcfile << "# InDel context (IC)." << std::endl;
    rcfile << "# Use `zgrep ^IC <outfile> | cut -f 2-` to extract this part." << std::endl;
    rcfile << "IC\tSample\tLibrary\tInDel\tHomopolymer\tCount\tFraction" << std::endl;
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      double total = 0;
      for(uint32_t i = 0; i < itRg->second.bc.delHomACGTN.size(); ++i) total += itRg->second.bc.delHomACGTN[i];
      for(uint32_t i = 0; i < itRg->second.bc.delHomACGTN.size(); ++i) {
	double frac = 0;
	if (total > 0) frac = (double) itRg->second.bc.delHomACGTN[i] / total;
	rcfile << "IC\t" << c.sampleName << "\t" << itRg->first << "\tDEL\t";
	if (i == 0) rcfile << 'A';
	else if (i == 1) rcfile << 'C';
	else if (i == 2) rcfile << 'G';
	else if (i == 3) rcfile << 'T';
	else if (i == 4) rcfile << 'N';
	else rcfile << "None";
	rcfile << "\t" << itRg->second.bc.delHomACGTN[i] << "\t" << frac << std::endl;
      }
    }
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      double total = 0;
      for(uint32_t i = 0; i < itRg->second.bc.insHomACGTN.size(); ++i) total += itRg->second.bc.insHomACGTN[i];
      for(uint32_t i = 0; i < itRg->second.bc.insHomACGTN.size(); ++i) {
	double frac = 0;
	if (total > 0) frac = (double) itRg->second.bc.insHomACGTN[i] / total;
	rcfile << "IC\t" << c.sampleName << "\t" << itRg->first << "\tINS\t";
	if (i == 0) rcfile << 'A';
	else if (i == 1) rcfile << 'C';
	else if (i == 2) rcfile << 'G';
	else if (i == 3) rcfile << 'T';
	else if (i == 4) rcfile << 'N';
	else rcfile << "None";
	rcfile << "\t" << itRg->second.bc.insHomACGTN[i] << "\t" << frac << std::endl;
      }
    }

    // InDel size
    rcfile << "# InDel size (IZ)." << std::endl;
    rcfile << "# Use `zgrep ^IZ <outfile> | cut -f 2-` to extract this part." << std::endl;
    rcfile << "IZ\tSample\tLibrary\tInDel\tSize\tCount" << std::endl;
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      for(uint32_t i = 1; i < itRg->second.bc.delSize.size(); ++i) 
	rcfile << "IZ\t" << c.sampleName << "\t" << itRg->first << "\tDEL\t" << i << "\t" << itRg->second.bc.delSize[i] << std::endl;
      for(uint32_t i = 1; i < itRg->second.bc.insSize.size(); ++i) 
	rcfile << "IZ\t" << c.sampleName << "\t" << itRg->first << "\tINS\t" << i << "\t" << itRg->second.bc.insSize[i] << std::endl;
    }

    // Reference GC content
    rcfile << "# Chromosome GC-content (CG)." << std::endl;
    rcfile << "# Use `zgrep ^CG <outfile> | cut -f 2-` to extract this part." << std::endl;
    rcfile << "CG\tChromosome\tSize\tnumN\tnumGC\tGCfraction" << std::endl;
    for(uint32_t i = 0; i < rf.chrGC.size(); ++i) {
      // Only chromosomes with mapped data
      if (rf.chrGC[i].ncount + rf.chrGC[i].gccount > 0) {
	double total = hdr->target_len[i] - rf.chrGC[i].ncount;
	if (total > 0) {
	  double frac = (double) rf.chrGC[i].gccount / total;
	  rcfile << "CG\t" << hdr->target_name[i] << "\t" << hdr->target_len[i] << "\t" << rf.chrGC[i].ncount << "\t" << rf.chrGC[i].gccount << "\t" << frac << std::endl;
	}
      }
    }

    // GC-content
    rcfile << "# GC-content (GC)." << std::endl;
    rcfile << "# Use `zgrep ^GC <outfile> | cut -f 2-` to extract this part." << std::endl;
    rcfile << "GC\tSample\tLibrary\tGCcontent\tfractionOfReads" << std::endl;
    {
      double total = 0;
      for(uint32_t i = 0; i < 102; ++i) total += rf.refGcContent[i];
      for(uint32_t i = 0; i < 102; ++i) {
	double frac = 0;
	if (total > 0) frac = (double) rf.refGcContent[i] / total;
	rcfile << "GC\tReference\tReference\t" << (double) i / (double) 101 << "\t" << frac << std::endl;
      }
    }
    if (c.hasRegionFile) {
      double total = 0;
      for(uint32_t i = 0; i < 102; ++i) total += be.bedGcContent[i];
      for(uint32_t i = 0; i < 102; ++i) {
	double frac = 0;
	if (total > 0) frac = (double) be.bedGcContent[i] / total;
	rcfile << "GC\tTarget\tTarget\t" << (double) i / (double) 101 << "\t" << frac << std::endl;
      }
    }
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      double total = 0;
      for(uint32_t i = 0; i < 102; ++i) total += itRg->second.rc.gcContent[i];
      for(uint32_t i = 0; i < 102; ++i) {
	double frac = 0;
	if (total > 0) frac = (double) itRg->second.rc.gcContent[i] / total;
	rcfile << "GC\t" << c.sampleName << "\t" << itRg->first << "\t" << (double) i / (double) 101 << "\t" << frac << std::endl;
      }
    }

    if (c.hasRegionFile) {
      // Output avg. bed coverage
      rcfile << "# Avg. target coverage (TC)." << std::endl;
      rcfile << "# Use `zgrep ^TC <outfile> | cut -f 2-` to extract this part." << std::endl;
      rcfile << "TC\tSample\tLibrary\tChr\tStart\tEnd\tAvgCov" << std::endl;
      for(int32_t refIndex = 0; refIndex < hdr->n_targets; ++refIndex) {
	for(typename BedCounts::TRgBpMap::const_iterator itChr = be.gCov[refIndex].begin(); itChr != be.gCov[refIndex].end(); ++itChr) {
	  for(uint32_t i = 0; i < rf.gRegions[refIndex].size(); ++i) {
	    rcfile << "TC\t" << c.sampleName << "\t" << itChr->first << "\t" << hdr->target_name[refIndex] << "\t" << rf.gRegions[refIndex][i].start << "\t" << rf.gRegions[refIndex][i].end << "\t" << itChr->second[i] << std::endl;
	  }
	}
      }
      
      // Output on-target rate
      rcfile << "# On target rate (OT)." << std::endl;
      rcfile << "# Use `zgrep ^OT <outfile> | cut -f 2-` to extract this part." << std::endl;
      rcfile << "OT\tSample\tLibrary\tExtension\tOnTarget" << std::endl;
      for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
	uint64_t alignedbases = itRg->second.bc.matchCount + itRg->second.bc.mismatchCount;
	typename BedCounts::TOnTargetMap::const_iterator itOT = be.onTarget.find(itRg->first);
	for(uint32_t k = 0; k < itOT->second.size(); ++k) {
	  rcfile << "OT\t" << c.sampleName << "\t" << itRg->first << "\t" << k * be.stepsize << "\t" << (double) itOT->second[k] / (double) alignedbases << std::endl;
	}
      }
    }

    if (c.isHaplotagged) {
      // Output phased block length histogram
      rcfile << "# Phased block length (PS)." << std::endl;
      rcfile << "# Use `zgrep ^PS <outfile> | cut -f 2-` to extract this part." << std::endl;
      rcfile << "PS\tSample\tChr\tStart\tEnd\tPSid\tSize\tLibrary" << std::endl;
      for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
	for(int32_t refIndex = 0; refIndex < (int32_t) itRg->second.rc.brange.size(); ++refIndex) {
	  for(typename ReadCounts::TBlockRange::const_iterator itBR = itRg->second.rc.brange[refIndex].begin(); itBR != itRg->second.rc.brange[refIndex].end(); ++itBR) {
	    if (itBR->second.first < itBR->second.second) {
	      rcfile << "PS\t" << c.sampleName << "\t" <<  hdr->target_name[refIndex] << "\t" << itBR->second.first << "\t" << itBR->second.second << "\t" << itBR->first << "\t" << (itBR->second.second - itBR->second.first) << "\t" << itRg->first << std::endl;
	    }
	  }
	}
      }
    }
  }  
 
}

#endif
