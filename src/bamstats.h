#ifndef BAMSTATS_H
#define BAMSTATS_H

#include <limits>

#include <boost/dynamic_bitset.hpp>
#include <boost/unordered_map.hpp>
#include <boost/date_time/posix_time/posix_time.hpp>
#include <boost/date_time/gregorian/gregorian.hpp>
#include <boost/iostreams/device/file.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/filter/zlib.hpp>
#include <boost/iostreams/filter/gzip.hpp>

#include <htslib/sam.h>
#include <htslib/faidx.h>

#include "tenX.h"
#include "util.h"
#include "json.h"
#include "tsv.h"
#include "qcstruct.h"

namespace bamstats
{

  template<typename TChromosomeRegions, typename TBpCoverage, typename TBedCounts>
  inline void
  _summarizeBedCoverage(TChromosomeRegions const& chrRegions, TBpCoverage const& cov, int32_t refIndex, std::string const& rg, TBedCounts& be, std::vector<uint64_t>& targetBpWithCoverage) {
    typename BedCounts::TRgBpMap::iterator itChr = be.gCov[refIndex].find(rg);
    typename BedCounts::TOnTargetMap::iterator itOT = be.onTarget.find(rg);
    static bool saturated = false;
    typename TBpCoverage::value_type const maxCov = std::numeric_limits<typename TBpCoverage::value_type>::max();
    for(int32_t s = 0; s < (int32_t) itOT->second.size(); ++s) {
      // Avoid over-counting
      typedef boost::dynamic_bitset<> TBitSet;
      TBitSet used(cov.size());
      for(uint32_t i = 0; i<chrRegions.size(); ++i) {
	int64_t otCov = 0;
	int32_t rStart = std::max(0, chrRegions[i].start - s * be.stepsize);
	int32_t rEnd = std::min((int32_t) cov.size(), chrRegions[i].end + s * be.stepsize);
	for(int32_t k = rStart; k < rEnd; ++k) {
	  if (!used[k]) {
	    otCov += cov[k];
	    used[k] = 1;
	    if (s == 0) {
	      if (cov[k] >= targetBpWithCoverage.size()) targetBpWithCoverage.resize((std::size_t) cov[k] + 1, 0);
	      ++targetBpWithCoverage[cov[k]];
	    }
	  }
	}
	itOT->second[s] += otCov;
	if (s == 0) {
	  int64_t avgCov = 0;
	  for(int32_t k = rStart; k < rEnd; ++k) {
	    avgCov += cov[k];
	    if ((!saturated) && (cov[k] == maxCov)) {
	      saturated = true;
	      std::cerr << "Warning: Coverage reached the maximum of " << (uint64_t) maxCov << "x in target regions." << std::endl;
	    }
	  }
	  if (chrRegions[i].start < chrRegions[i].end) itChr->second[i] = (typename BedCounts::TAvgCov) ( (double) avgCov / (double) (chrRegions[i].end - chrRegions[i].start));
	  else itChr->second[i] = (typename BedCounts::TAvgCov) (0);
	}
      }
    }
  }

  template<typename TConfig>
  inline int32_t
  bamStatsRun(TConfig& c) {
    // Load bam file
    samFile* samfile = sam_open(c.bamFile.string().c_str(), "r");
    hts_set_fai_filename(samfile, c.genome.string().c_str());
    if ((c.threads > 1) && (hts_set_threads(samfile, c.threads) != 0)) std::cerr << "Warning: Could not start " << c.threads << " decompression threads." << std::endl;
    bam_hdr_t* hdr = sam_hdr_read(samfile);

    // Collect reference features
    ReferenceFeatures rf(hdr->n_targets);

    // Parse regions from BED file or create one region per chromosome
    if (c.hasRegionFile) {
      std::vector<BedRecord> bedrec;
      if (!_readBedRecords(c.regionFile, bedrec)) return 1;
      for(uint32_t i = 0; i < bedrec.size(); ++i) {
	// Map chromosome names to the bam header chromosome IDs
	int32_t chrid = bam_name2id(hdr, bedrec[i].chr.c_str());
	if (chrid >= 0) {
	  // Clip regions at the chromosome end
	  int32_t start = std::min(bedrec[i].start, (int32_t) hdr->target_len[chrid]);
	  int32_t end = std::min(bedrec[i].end, (int32_t) hdr->target_len[chrid]);
	  rf.gRegions[chrid].push_back(Interval(start, end));
	}
      }

      // Get total bed size
      for(int32_t refIndex = 0; refIndex < hdr->n_targets; ++refIndex) {
	typedef boost::dynamic_bitset<> TBitSet;
	TBitSet bedcovered(hdr->target_len[refIndex]);
	for(uint32_t i = 0; i < rf.gRegions[refIndex].size(); ++i)
	  for(int32_t k = rf.gRegions[refIndex][i].start; (k < rf.gRegions[refIndex][i].end) && (k < (int32_t) hdr->target_len[refIndex]); ++k) bedcovered[k] = 1;
	rf.chrBedSize[refIndex] = bedcovered.count();
	rf.totalBedSize += rf.chrBedSize[refIndex];
      }
    }
    
    // Debug code
    //uint32_t rIndex = 0;
    //for(TGenomicRegions::const_iterator itG = rf.gRegions.begin(); itG != rf.gRegions.end(); ++itG, ++rIndex) {
    //for(TChromosomeRegions::const_iterator itC = itG->begin(); itC != itG->end(); ++itC) {
    //std::cout << rIndex << ',' << hdr->target_name[rIndex] << ',' << itC->start << ',' << itC->end << std::endl;
    //}
    //}

    // BED file statistics
    BedCounts be(hdr->n_targets, 25, 20);
    
    // Read group statistics
    typedef std::set<std::string> TRgSet;
    TRgSet rgs;
    getRGs(std::string(hdr->text), rgs);
    if (c.ignoreRG) rgs.insert("DefaultLib");
    if ((c.singleRG) && (rgs.find(c.rgname) == rgs.end())) {
	std::cerr << "Read group is not present in BAM file: " << c.rgname << std::endl;
	return 1;
    }
    typedef boost::unordered_map<std::string, ReadGroupStats> TRGMap;
    TRGMap rgMap;
    auto addReadGroup = [&](std::string const& rgName) -> typename TRGMap::iterator {
      typename TRGMap::iterator itNew = rgMap.insert(std::make_pair(rgName, ReadGroupStats(hdr->n_targets))).first;
      for(int32_t refIndex = 0; refIndex < hdr->n_targets; ++refIndex) {
	typename BedCounts::TRgBpMap::iterator itChr = be.gCov[refIndex].insert(std::make_pair(rgName, typename BedCounts::TBpCov())).first;
	itChr->second.resize(rf.gRegions[refIndex].size());
	typename BedCounts::TOnTargetMap::iterator itOT = be.onTarget.insert(std::make_pair(rgName, typename BedCounts::TOnTargetBp())).first;
	itOT->second.resize(be.onTSize, 0);
      }
      return itNew;
    };
    for(typename TRgSet::const_iterator itRg = rgs.begin(); itRg != rgs.end(); ++itRg) {
      if (((c.ignoreRG) && (*itRg == "DefaultLib")) || ((c.singleRG) && (*itRg == c.rgname)) || ((!c.ignoreRG) && (!c.singleRG))) addReadGroup(*itRg);
    }

    // Parse reference and BAM file
    boost::posix_time::ptime now = boost::posix_time::second_clock::local_time();
    std::cout << '[' << boost::posix_time::to_simple_string(now) << "] " << "BAM file parsing" << std::endl;

    // GC- and N-content
    typedef boost::dynamic_bitset<> TBitSet;
    TBitSet nrun;
    TBitSet gcref;

    // Find N95 chromosome length
    {
      std::vector<uint32_t> chrlen(hdr->n_targets, 0);
      uint64_t genomelen = 0;
      for(int32_t refIndex = 0; refIndex < hdr->n_targets; ++refIndex) {
	chrlen[refIndex] = hdr->target_len[refIndex];
	genomelen += hdr->target_len[refIndex];
      }
      std::sort(chrlen.begin(), chrlen.end(), std::greater<uint32_t>());
      uint64_t cumsum = 0;
      for(uint32_t i = 0; i < chrlen.size(); ++i) {
	cumsum += chrlen[i];
	if (cumsum > genomelen * c.nXChrLen) {
	  if (chrlen[i] < c.minChrLen) c.minChrLen = chrlen[i];
	  break;
	}
      }
    }

    // Load chromosome sequence, N-mask and reference GC content
    char* seq = NULL;
    faidx_t* fai = fai_load(c.genome.string().c_str());
    std::vector<bool> seen(hdr->n_targets, false);
    auto loadChromosome = [&](int32_t const refIndex) -> bool {
      int32_t seqlen = -1;
      std::string tname(hdr->target_name[refIndex]);
      seq = faidx_fetch_seq(fai, tname.c_str(), 0, hdr->target_len[refIndex], &seqlen);
      if ((seq == NULL) || (seqlen != (int32_t) hdr->target_len[refIndex])) {
	std::cerr << "Failed to load reference sequence for " << tname << std::endl;
	return false;
      }

      // Set N-mask
      nrun.clear();
      nrun.resize(hdr->target_len[refIndex], false);
      gcref.clear();
      gcref.resize(hdr->target_len[refIndex], false);
      rf.referencebp += hdr->target_len[refIndex];
      for(uint32_t i = 0; i < hdr->target_len[refIndex]; ++i) {
	seq[i] = std::toupper(seq[i]);
	if ((seq[i] == 'C') || (seq[i] == 'G')) gcref[i] = 1;
	if ((seq[i] == 'n') || (seq[i] == 'N')) {
	  nrun[i] = 1;
	  ++rf.ncount;
	}
      }
      // Reference GC
      rf.chrGC[refIndex].ncount = nrun.count();
      rf.chrGC[refIndex].gccount = gcref.count();
      if ((hdr->target_len[refIndex] > 101) && (hdr->target_len[refIndex] >= c.minChrLen)) {
	uint32_t nsum = 0;
	uint32_t gcsum = 0;
	uint32_t halfwin = 50;
	for(uint32_t pos = halfwin; pos < hdr->target_len[refIndex] - halfwin; ++pos) {
	  if (pos == halfwin) {
	    for(uint32_t i = pos - halfwin; i<pos+halfwin+1; ++i) {
	      nsum += nrun[i];
	      gcsum += gcref[i];
	    }
	  } else {
	    nsum -= nrun[pos - halfwin - 1];
	    gcsum -= gcref[pos - halfwin - 1];
	    nsum += nrun[pos + halfwin];
	    gcsum += gcref[pos + halfwin];
	  }
	  if (!nsum) ++rf.refGcContent[gcsum];
	}
	if ((c.hasRegionFile) && (!rf.gRegions[refIndex].empty())) {
	  // Target GC
	  for(uint32_t k = 0; k < rf.gRegions[refIndex].size(); ++k) {
	    nsum = 0;
	    gcsum = 0;
	    int32_t regstart = std::max(rf.gRegions[refIndex][k].start, (int32_t) halfwin);
	    int32_t regend = std::min(rf.gRegions[refIndex][k].end, (int32_t) (hdr->target_len[refIndex] - halfwin));
	    if (regstart < regend) {
	      for(int32_t pos = regstart; pos < regend; ++pos) {
		if (pos == regstart) {
		  for(int32_t i = pos - halfwin; i < (int32_t) (pos+halfwin+1); ++i) {
		    nsum += nrun[i];
		    gcsum += gcref[i];
		  }
		} else {
		  nsum -= nrun[pos - halfwin - 1];
		  gcsum -= gcref[pos - halfwin - 1];
		  nsum += nrun[pos + halfwin];
		  gcsum += gcref[pos + halfwin];
		}
		if (!nsum) ++be.bedGcContent[gcsum];
	      }
	    }
	  }
	}
      }
      return true;
    };

    // Parse genome
    int32_t refIndex = -1;
    uint64_t flushedNonN = 0;
    uint64_t flushedTargetBp = 0;
    std::vector<double> phredError(256, 0);
    for(uint32_t i = 0; i < phredError.size(); ++i) phredError[i] = std::pow(10.0, -(double) i / 10.0);
    bam1_t* rec = bam_init1();
    while (_samRead1(samfile, hdr, rec) >= 0) {
      // New chromosome?
      if ((!(rec->core.flag & BAM_FUNMAP)) && (rec->core.tid != refIndex)) {
	
	// Summarize bp-level coverage
	if (refIndex != -1) {
	  for(typename TRGMap::iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
	    if ((c.hasRegionFile) && (!rf.gRegions[refIndex].empty())) _summarizeBedCoverage(rf.gRegions[refIndex], itRg->second.bc.cov, refIndex, itRg->first, be, itRg->second.bc.targetBpWithCoverage);
	    for(uint32_t i = 0; i < hdr->target_len[refIndex]; ++i) {
	      if (itRg->second.bc.cov[i] >= 1) {
		++itRg->second.bc.nd;
		if (itRg->second.bc.cov[i] == 1) ++itRg->second.bc.n1;
		if (itRg->second.bc.cov[i] == 2) ++itRg->second.bc.n2;
	      }
	      if (!nrun[i]) {
		if (itRg->second.bc.cov[i] >= itRg->second.bc.bpWithCoverage.size()) itRg->second.bc.bpWithCoverage.resize(itRg->second.bc.cov[i] + 1, 0); 
		++itRg->second.bc.bpWithCoverage[itRg->second.bc.cov[i]];
	      }
	    }
	    itRg->second.bc.cov.clear();
	  }
	  flushedNonN += hdr->target_len[refIndex] - rf.chrGC[refIndex].ncount;
	  flushedTargetBp += rf.chrBedSize[refIndex];
	  if (seq != NULL) free(seq);
	}
	refIndex = rec->core.tid;
	
	// Load chromosome
	if (!loadChromosome(refIndex)) return 1;
	seen[refIndex] = true;
	
	// Resize coverage vectors
	for(typename TRGMap::iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) itRg->second.bc.cov.resize(hdr->target_len[refIndex], 0);
      }
      
      // Get the library information
      std::string rG = "DefaultLib";
      if (!c.ignoreRG) {
	uint8_t *rgptr = bam_aux_get(rec, "RG");
	if (rgptr) {
	  char* rg = (char*) (rgptr + 1);
	  rG = std::string(rg);
	}
	if ((c.singleRG) && (rG != c.rgname)) continue;
      }
      typename TRGMap::iterator itRg = rgMap.find(rG);
      if (itRg == rgMap.end()) {
	// Reads without read group tag or with a read group that is not in the header
	std::cerr << "Warning: Read group " << rG << " is not defined in the BAM header." << std::endl;
	itRg = addReadGroup(rG);
	itRg->second.bc.bpWithCoverage[0] += flushedNonN;
	itRg->second.bc.targetBpWithCoverage[0] += flushedTargetBp;
	if (refIndex != -1) itRg->second.bc.cov.resize(hdr->target_len[refIndex], 0);
      }

      // Alignments behind the reference end
      if ((!(rec->core.flag & BAM_FUNMAP)) && (((rec->core.pos >= (int32_t) hdr->target_len[refIndex]) || (lastAlignedPosition(rec) > hdr->target_len[refIndex])))) {
	std::cerr << "Alignment is past the reference end: " << hdr->target_name[refIndex] << ':' << rec->core.pos << std::endl;
	continue;
      }

      // Secondary and supplementary alignments are additional records of a read
      bool primary = (!(rec->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)));

      // Paired counts, primary alignments only
      if ((primary) && (rec->core.flag & BAM_FPAIRED)) {
	++itRg->second.pc.paired;
	if (!((rec->core.flag & BAM_FUNMAP) || (rec->core.flag & BAM_FMUNMAP))) {
	  ++itRg->second.pc.mapped;
	  if (rec->core.tid == rec->core.mtid) {
	    ++itRg->second.pc.mappedSameChr;
	    if (rec->core.flag & BAM_FPROPER_PAIR) ++itRg->second.pc.mappedProper;
	    // Each pair once
	    if ((!(rec->core.flag & (BAM_FQCFAIL | BAM_FDUP))) && ((rec->core.pos > rec->core.mpos) || ((rec->core.pos == rec->core.mpos) && (rec->core.flag & BAM_FREAD2)))) {
	      ++itRg->second.pc.totalISizeCount;
	      int32_t outerISize = rec->core.pos - rec->core.mpos + alignmentLength(rec);
	      int32_t lay = layout(rec);
	      if ((rec->core.pos == rec->core.mpos) && (lay == 3)) lay = 2; // Opposite strands, identical start
	      switch(lay) {
	      case 0:
		++itRg->second.pc.orient[0];
		if (outerISize < itRg->second.pc.maxInsertSize) ++itRg->second.pc.fPlus[outerISize];
		else ++itRg->second.pc.fPlus[itRg->second.pc.maxInsertSize];
		break;
	      case 1:
		++itRg->second.pc.orient[1];
		if (outerISize < itRg->second.pc.maxInsertSize) ++itRg->second.pc.fMinus[outerISize];
		else ++itRg->second.pc.fMinus[itRg->second.pc.maxInsertSize];
		break;
	      case 2:
		++itRg->second.pc.orient[2];
		if (outerISize < itRg->second.pc.maxInsertSize) ++itRg->second.pc.rPlus[outerISize];
		else ++itRg->second.pc.rPlus[itRg->second.pc.maxInsertSize];
		break;
	      case 3:
		++itRg->second.pc.orient[3];
		if (outerISize < itRg->second.pc.maxInsertSize) ++itRg->second.pc.rMinus[outerISize];
		else ++itRg->second.pc.rMinus[itRg->second.pc.maxInsertSize];
		break;
	      default:
		break;
	      }
	    }
	  }
	}
      }

      // Read counts
      if (rec->core.flag & BAM_FSECONDARY) ++itRg->second.rc.secondary;
      if (rec->core.flag & BAM_FSUPPLEMENTARY) ++itRg->second.rc.supplementary;
      if (primary) {
	++itRg->second.rc.total;
	if (rec->core.flag & BAM_FQCFAIL) ++itRg->second.rc.qcfail;
	if (rec->core.flag & BAM_FDUP) ++itRg->second.rc.dup;
	if (rec->core.flag & BAM_FUNMAP) ++itRg->second.rc.unmap;
      }
      if (!(rec->core.flag & BAM_FUNMAP)) ++itRg->second.rc.mappedchr[refIndex];

      // Only evaluate mapped, non-duplicate records that passed QC
      if (rec->core.flag & (BAM_FUNMAP | BAM_FQCFAIL | BAM_FDUP)) continue;
      if ((rec->core.flag & BAM_FSECONDARY) && (!c.secondary)) continue;
      if ((rec->core.flag & BAM_FSUPPLEMENTARY) && (!c.supplementary)) continue;
      if (!primary) ++itRg->second.rc.total;
      ++itRg->second.qc.qcount[(int32_t) rec->core.qual];
      if (rec->core.flag & BAM_FREAD2) ++itRg->second.rc.mapped2;
      else ++itRg->second.rc.mapped1;
      if (rec->core.flag & BAM_FREVERSE) ++itRg->second.rc.reverse;
      else ++itRg->second.rc.forward;
      if (rec->core.l_qseq) {
	if (rec->core.l_qseq < itRg->second.rc.maxReadLength) ++itRg->second.rc.lRc[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][rec->core.l_qseq];
	else ++itRg->second.rc.lRc[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength];
      } else {
	int32_t slen = sequenceLength(rec);
	if (slen < itRg->second.rc.maxReadLength) ++itRg->second.rc.lRc[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][slen];
	else ++itRg->second.rc.lRc[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength];
      }

      // Fetch molecule identifier
      uint8_t* miptr = bam_aux_get(rec, "MI");
      if (miptr) {
	c.isMitagged = true;
	++itRg->second.rc.mitagged;
	if (*miptr == 'Z') {
	  // MI:Z as defined in the SAM specification
	  itRg->second.rc.umiHash.insert(std::hash<std::string>()(std::string(bam_aux2Z(miptr))));
	} else {
	  int32_t mitag = bam_aux2i(miptr);
	  if ((mitag>=0) && (mitag < itRg->second.rc.maxUMI)) {
	    // Lazy resize
	    if (itRg->second.rc.umi.empty()) itRg->second.rc.umi.resize(itRg->second.rc.maxUMI, false);
	    itRg->second.rc.umi[mitag] = true;
	  }
	}
      }
      
      // Fetch haplotype tag
      uint8_t* hpptr = bam_aux_get(rec, "HP");
      if (hpptr) {
	c.isHaplotagged = true;
	++itRg->second.rc.haplotagged;

	// If no phased block assume all in one phased block
	int32_t psId = 0;
	uint8_t* psptr = bam_aux_get(rec, "PS");
	if (psptr) psId = bam_aux2i(psptr);
	if ((int32_t) itRg->second.rc.brange.size() <= refIndex) itRg->second.rc.brange.resize(refIndex + 1, ReadCounts::TBlockRange());
	if (itRg->second.rc.brange[refIndex].find(psId) == itRg->second.rc.brange[refIndex].end()) {
	  itRg->second.rc.brange[refIndex].insert(std::make_pair(psId, std::make_pair(rec->core.pos, lastAlignedPosition(rec))));
	} else {
	  itRg->second.rc.brange[refIndex][psId].first = std::min((int32_t) rec->core.pos, itRg->second.rc.brange[refIndex][psId].first);
	  itRg->second.rc.brange[refIndex][psId].second = std::max((int32_t) lastAlignedPosition(rec), itRg->second.rc.brange[refIndex][psId].second);
	}
      }

      // Get the read sequence
      typedef std::vector<uint8_t> TQuality;
      TQuality quality;
      quality.resize(rec->core.l_qseq);
      std::string sequence;
      sequence.resize(rec->core.l_qseq);
      uint8_t* seqptr = bam_get_seq(rec);
      uint8_t* qualptr = bam_get_qual(rec);
      bool hasQual = ((rec->core.l_qseq > 0) && (qualptr[0] != 0xff)); // Base qualities can be missing
      for (int32_t i = 0; i < rec->core.l_qseq; ++i) {
	quality[i] = qualptr[i];
	sequence[i] = "=ACMGRSVTWYHKDBN"[bam_seqi(seqptr, i)];
	//char c = 33 + quality[i];
	int32_t relpos = i;
	if (rec->core.flag & BAM_FREVERSE) {
	  relpos = rec->core.l_qseq - i - 1;
	  if (relpos < itRg->second.rc.maxReadLength) {
	    if (hasQual) {
	      itRg->second.rc.bqCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][relpos] += (uint64_t) quality[i];
	      ++itRg->second.rc.bqN[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][relpos];
	    }
	    if ((sequence[i] == 'N') || (sequence[i] == 'n')) ++itRg->second.rc.nCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][relpos];
	    else if ((sequence[i] == 'A') || (sequence[i] == 'a')) ++itRg->second.rc.tCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][relpos];
	    else if ((sequence[i] == 'C') || (sequence[i] == 'c')) ++itRg->second.rc.gCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][relpos];
	    else if ((sequence[i] == 'G') || (sequence[i] == 'g')) ++itRg->second.rc.cCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][relpos];
	    else if ((sequence[i] == 'T') || (sequence[i] == 't')) ++itRg->second.rc.aCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][relpos];
	  } else {
	    if (hasQual) {
	      itRg->second.rc.bqCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength] += (uint64_t) quality[i];
	      ++itRg->second.rc.bqN[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength];
	    }
	    if ((sequence[i] == 'N') || (sequence[i] == 'n')) ++itRg->second.rc.nCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength];
	    else if ((sequence[i] == 'A') || (sequence[i] == 'a')) ++itRg->second.rc.tCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength];
	    else if ((sequence[i] == 'C') || (sequence[i] == 'c')) ++itRg->second.rc.gCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength];
	    else if ((sequence[i] == 'G') || (sequence[i] == 'g')) ++itRg->second.rc.cCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength];
	    else if ((sequence[i] == 'T') || (sequence[i] == 't')) ++itRg->second.rc.aCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength];
	  }
	} else {
	  if (relpos < itRg->second.rc.maxReadLength) {
	    if (hasQual) {
	      itRg->second.rc.bqCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][relpos] += (uint64_t) quality[i];
	      ++itRg->second.rc.bqN[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][relpos];
	    }
	    if ((sequence[i] == 'N') || (sequence[i] == 'n')) ++itRg->second.rc.nCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][relpos];
	    else if ((sequence[i] == 'A') || (sequence[i] == 'a')) ++itRg->second.rc.aCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][relpos];
	    else if ((sequence[i] == 'C') || (sequence[i] == 'c')) ++itRg->second.rc.cCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][relpos];
	    else if ((sequence[i] == 'G') || (sequence[i] == 'g')) ++itRg->second.rc.gCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][relpos];
	    else if ((sequence[i] == 'T') || (sequence[i] == 't')) ++itRg->second.rc.tCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][relpos];
	  } else {
	    if (hasQual) {
	      itRg->second.rc.bqCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength] += (uint64_t) quality[i];
	      ++itRg->second.rc.bqN[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength];
	    }
	    if ((sequence[i] == 'N') || (sequence[i] == 'n')) ++itRg->second.rc.nCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength];
	    else if ((sequence[i] == 'A') || (sequence[i] == 'a')) ++itRg->second.rc.aCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength];
	    else if ((sequence[i] == 'C') || (sequence[i] == 'c')) ++itRg->second.rc.cCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength];
	    else if ((sequence[i] == 'G') || (sequence[i] == 'g')) ++itRg->second.rc.gCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength];
	    else if ((sequence[i] == 'T') || (sequence[i] == 't')) ++itRg->second.rc.tCount[(uint32_t) ((rec->core.flag & BAM_FREAD2) != 0)][itRg->second.rc.maxReadLength];
	  }
	}
      }

      // Sequence GC content
      {
	int32_t gcwin = 101;
	int32_t fragstart = rec->core.pos;
	if (rec->core.flag & BAM_FREVERSE) fragstart = (int32_t) lastAlignedPosition(rec) - gcwin;
	int32_t fragend = fragstart + gcwin;
	if ((hdr->target_len[refIndex] >= c.minChrLen) && (fragstart >= 0) && (fragend <= (int32_t) hdr->target_len[refIndex])) {
	  int32_t ncount = 0;
	  for(int32_t i = fragstart; i < fragend; ++i) {
	    if (nrun[i]) ++ncount;
	  }
	  if (!ncount) {
	    int32_t gccont = 0;
	    for(int32_t i = fragstart; i < fragend; ++i) {
	      if (gcref[i]) ++gccont;
	    }
	    ++itRg->second.rc.gcContent[gccont];
	  }
	}
      }
      
      // Get the reference slice
      const char* refslice = seq + rec->core.pos;
      
      // Debug 
      //std::cout << matchCount << ',' << mismatchCount << ',' << delCount << ',' << insCount << ',' << softClipCount << ',' << hardClipCount << std::endl;
      //std::cout << refslice << std::endl;
      //std::cout << sequence << std::endl;

      uint32_t rp = 0; // reference pointer
      uint32_t sp = 0; // sequence pointer

      
      // Parse the CIGAR
      uint32_t* cigar = bam_get_cigar(rec);
      bool spliced = false;
      bool softClippedOnce = false;
      bool hardClippedOnce = false;
      uint32_t hardClipLength = 0;
      uint64_t prevMatch = itRg->second.bc.matchCount;
      uint64_t prevMismatch = itRg->second.bc.mismatchCount;
      uint64_t prevGap = itRg->second.bc.delCount + itRg->second.bc.insCount;
      for (std::size_t i = 0; i < rec->core.n_cigar; ++i) {
	if ((bam_cigar_op(cigar[i]) == BAM_CMATCH) || (bam_cigar_op(cigar[i]) == BAM_CEQUAL) || (bam_cigar_op(cigar[i]) == BAM_CDIFF)) {
	  // match or mismatch
	  for(std::size_t k = 0; k<bam_cigar_oplen(cigar[i]);++k) {
	    if (rec->core.l_qseq) {
	      if (sequence[sp] == refslice[rp]) ++itRg->second.bc.matchCount;
	      else ++itRg->second.bc.mismatchCount;
	    } else {
	      if (bam_cigar_op(cigar[i]) == BAM_CEQUAL) ++itRg->second.bc.matchCount;
	      else if (bam_cigar_op(cigar[i]) == BAM_CDIFF) ++itRg->second.bc.mismatchCount;
	    }
	    // Count bp-level coverage
	    if (itRg->second.bc.cov[rec->core.pos + rp] < itRg->second.bc.maxCoverage) ++itRg->second.bc.cov[rec->core.pos + rp];
	    ++sp;
	    ++rp;
	  }
	} else if (bam_cigar_op(cigar[i]) == BAM_CDEL) {
	  ++itRg->second.bc.delCount;
	  if (rec->core.l_qseq) ++itRg->second.bc.delHomACGTN[homopolymerContext(sequence, sp, 3)];
	  if (bam_cigar_oplen(cigar[i]) < itRg->second.bc.maxIndelSize) ++itRg->second.bc.delSize[bam_cigar_oplen(cigar[i])];
	  else ++itRg->second.bc.delSize[itRg->second.bc.maxIndelSize];
	  rp += bam_cigar_oplen(cigar[i]);
	} else if (bam_cigar_op(cigar[i]) == BAM_CINS) {
	  ++itRg->second.bc.insCount;
	  if (rec->core.l_qseq) ++itRg->second.bc.insHomACGTN[homopolymerContext(sequence, sp, 3)];
	  if (bam_cigar_oplen(cigar[i]) < itRg->second.bc.maxIndelSize) ++itRg->second.bc.insSize[bam_cigar_oplen(cigar[i])];
	  else ++itRg->second.bc.insSize[itRg->second.bc.maxIndelSize];
	  sp += bam_cigar_oplen(cigar[i]);
	} else if (bam_cigar_op(cigar[i]) == BAM_CSOFT_CLIP) {
	  if (!softClippedOnce) {
	    ++itRg->second.bc.softClipCount;
	    softClippedOnce = true;
	  }
	  sp += bam_cigar_oplen(cigar[i]);
	} else if(bam_cigar_op(cigar[i]) == BAM_CHARD_CLIP) {
	  if (!hardClippedOnce) {
	    ++itRg->second.bc.hardClipCount;
	    hardClippedOnce = true;
	  }
	  hardClipLength += bam_cigar_oplen(cigar[i]);
	} else if (bam_cigar_op(cigar[i]) == BAM_CREF_SKIP) {
	  if (!spliced) {
	    ++itRg->second.rc.spliced;
	    spliced = true;
	  }
	  rp += bam_cigar_oplen(cigar[i]);
	} else if (bam_cigar_op(cigar[i]) == BAM_CPAD) {
	} else {
	  std::cerr << "Unknown Cigar options" << std::endl;
	  return 1;
	}
      }

      // Per-read statistics, primary alignments only
      if (primary) {
	// Read length
	int64_t readLength = hardClipLength;
	if (rec->core.l_qseq) readLength += rec->core.l_qseq;
	else readLength += sequenceLength(rec);
	itRg->second.rc.readBases += readLength;
	if (readLength > itRg->second.rc.maxLongReadLength) readLength = itRg->second.rc.maxLongReadLength;
	if (readLength >= (int64_t) itRg->second.rc.readLength.size()) itRg->second.rc.readLength.resize(readLength + 1, 0);
	++itRg->second.rc.readLength[readLength];

	// Gap-compressed identity
	uint64_t readMatch = itRg->second.bc.matchCount - prevMatch;
	uint64_t readMismatch = itRg->second.bc.mismatchCount - prevMismatch;
	uint64_t readGap = itRg->second.bc.delCount + itRg->second.bc.insCount - prevGap;
	if (readMatch + readMismatch > 0) ++itRg->second.rc.readIdentity[(uint32_t) ((10000 * readMatch) / (readMatch + readMismatch + readGap))];

	// Mean read quality from the mean error probability
	if (hasQual) {
	  double errorSum[4] = {0, 0, 0, 0};
	  int32_t qi = 0;
	  for(; qi + 4 <= rec->core.l_qseq; qi += 4) {
	    errorSum[0] += phredError[qualptr[qi]];
	    errorSum[1] += phredError[qualptr[qi + 1]];
	    errorSum[2] += phredError[qualptr[qi + 2]];
	    errorSum[3] += phredError[qualptr[qi + 3]];
	  }
	  for(; qi < rec->core.l_qseq; ++qi) errorSum[0] += phredError[qualptr[qi]];
	  double readQual = -10.0 * std::log10((errorSum[0] + errorSum[1] + errorSum[2] + errorSum[3]) / (double) rec->core.l_qseq);
	  int32_t qbin = (int32_t) (readQual * 10.0 + 1e-6);
	  if (qbin < 0) qbin = 0;
	  if (qbin >= (int32_t) itRg->second.rc.readQuality.size()) qbin = itRg->second.rc.readQuality.size() - 1;
	  ++itRg->second.rc.readQuality[qbin];
	}
      }
    }
    
    // Summarize bp-level coverage
    if (refIndex != -1) {
      for(typename TRGMap::iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
	if ((c.hasRegionFile) && (!rf.gRegions[refIndex].empty())) _summarizeBedCoverage(rf.gRegions[refIndex], itRg->second.bc.cov, refIndex, itRg->first, be, itRg->second.bc.targetBpWithCoverage);
	for(uint32_t i = 0; i < hdr->target_len[refIndex]; ++i) {
	  if (itRg->second.bc.cov[i] >= 1) {
	    ++itRg->second.bc.nd;
	    if (itRg->second.bc.cov[i] == 1) ++itRg->second.bc.n1;
	    if (itRg->second.bc.cov[i] == 2) ++itRg->second.bc.n2;
	  }
	  if (!nrun[i]) {
	    if (itRg->second.bc.cov[i] >= itRg->second.bc.bpWithCoverage.size()) itRg->second.bc.bpWithCoverage.resize(itRg->second.bc.cov[i] + 1, 0); 
	    ++itRg->second.bc.bpWithCoverage[itRg->second.bc.cov[i]];
	  }
	}
	itRg->second.bc.cov.clear();
      }
      if (seq != NULL) free(seq);
    }

    // Chromosomes without alignments are part of the genome-wide statistics
    for(int32_t idx = 0; idx < hdr->n_targets; ++idx) {
      if (seen[idx]) continue;
      seq = NULL;
      if (!loadChromosome(idx)) return 1;
      uint64_t nonN = hdr->target_len[idx] - rf.chrGC[idx].ncount;
      for(typename TRGMap::iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
	itRg->second.bc.bpWithCoverage[0] += nonN;
	itRg->second.bc.targetBpWithCoverage[0] += rf.chrBedSize[idx];
      }
      free(seq);
    }

    // Output
    if (c.hasJsonOut) qcJsonOut(c, hdr, rgMap, be, rf);
    if (c.hasTsvOut) qcTsvOut(c, hdr, rgMap, be, rf);
    if (c.hasMultiqcOut) qcMultiqcOut(c, rgMap, be, rf);
    
    // clean-up
    bam_destroy1(rec);
    fai_destroy(fai);
    bam_hdr_destroy(hdr);
    sam_close(samfile);
    
    now = boost::posix_time::second_clock::local_time();
    std::cout << '[' << boost::posix_time::to_simple_string(now) << "] Done." << std::endl;
    
#ifdef PROFILE
    ProfilerStop();
#endif


    return 0;
  }

}

#endif
