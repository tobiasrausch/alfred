#ifndef JSON_H
#define JSON_H

#include <boost/iostreams/filtering_streambuf.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/copy.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/device/file.hpp>

#include <nlohmann/json.hpp>

#include "tsv.h"

namespace bamstats
{
  

  template<typename TConfig, typename TRGMap>
  inline void
  qcJsonOut(TConfig const& c, bam_hdr_t const* hdr, TRGMap const& rgMap, BedCounts const& be, ReferenceFeatures const& rf) {
    boost::iostreams::filtering_ostream rfile;
    rfile.push(boost::iostreams::gzip_compressor());
    rfile.push(boost::iostreams::file_sink(c.jsonout.string(), std::ios_base::out | std::ios_base::binary));

    // Sample information
    rfile << '{';
    nlohmann::json meta;
    meta["method"] = "alfred";
    meta["version"] = alfredVersionNumber;
    meta["subcommand"] = "qc";
    meta["regionFile"] = c.regionFile.string();
    meta["jsonout"] = c.jsonout.string();
    meta["outfile"] = c.outfile.string();
    meta["multiqcout"] = c.multiqcout.string();
    meta["threads"] = c.threads;
    meta["genome"] = c.genome.string();
    meta["bamFile"] = c.bamFile.string();
    meta["sampleName"] = c.sampleName;
    meta["rgname"] = c.rgname;
    meta["minChrLen"] = c.minChrLen;
    meta["secondary"] = c.secondary;
    meta["supplementary"] = c.supplementary;
    meta["isHaplotagged"] = c.isHaplotagged;
    meta["isMitagged"] = c.isMitagged;
    meta["nXChrLen"] = c.nXChrLen;
    meta["ignoreRG"] = c.ignoreRG;
    meta["singleRG"] = c.singleRG;
    rfile << "\"meta\":" << meta.dump() << ',';
    
    rfile << "\"samples\":[";
    nlohmann::json sp;
    sp["id"] = c.sampleName;

    // Summary Table
    {
      nlohmann::json j;
      j["id"] = "summaryTable";
      j["title"] = "Summary Statistics";
      j["type"] = "table";
      
      // Columns and rows
      j["data"]["columns"] = nlohmann::json::array();
      j["data"]["rows"] = nlohmann::json::array();
      for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
	SummaryRow sr;
	_summaryRow(c, be, rf, itRg, sr);
	if (j["data"]["columns"].empty()) j["data"]["columns"] = sr.columns;
	nlohmann::json row = nlohmann::json::array();
	for(uint32_t i = 0; i < sr.values.size(); ++i) {
	  if (sr.values[i].type == SUM_INT) row.push_back(sr.values[i].i);
	  else if (sr.values[i].type == SUM_DBL) row.push_back(sr.values[i].d);
	  else if (sr.values[i].type == SUM_STR) row.push_back(sr.values[i].s);
	  else row.push_back(nullptr);
	}
	j["data"]["rows"].push_back(row);
      }
      sp["summary"] = j;
    }
    
    // Read-group information
    sp["readGroups"] = nlohmann::json::array();

    // All read-groups
    for(typename TRGMap::const_iterator itRg = rgMap.begin(); itRg != rgMap.end(); ++itRg) {
      nlohmann::json rg;
      rg["id"] = itRg->first;
      rg["metrics"] = nlohmann::json::array();

      // Base content read1
      {
	nlohmann::json j;
	// Paired-end?
	if (itRg->second.pc.paired) {
	  j["id"] = "baseContentRead1";
	  j["title"] = "Base content distribution read1";
	} else {
	  j["id"] = "baseContent";
	  j["title"] = "Base content distribution";
	}
	uint32_t lastValidBQIdx = _lastNonZeroIdxACGTN(itRg->second.rc, 0);
	j["x"]["data"] = nlohmann::json::array();
	j["x"]["axis"]["title"] = "Position in read";
	{
	  nlohmann::json axisX;
	  nlohmann::json valx = nlohmann::json::array();
	  for(uint32_t i = 0; i <= lastValidBQIdx; ++i) valx.push_back(i);
	  axisX["values"] = valx;
	  j["x"]["data"].push_back(axisX);
	}
	j["y"]["data"] = nlohmann::json::array();
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	    uint64_t bcount = itRg->second.rc.aCount[0][i] + itRg->second.rc.cCount[0][i] + itRg->second.rc.gCount[0][i] + itRg->second.rc.tCount[0][i] + itRg->second.rc.nCount[0][i];
	    if (bcount > 0) valy.push_back((double) itRg->second.rc.aCount[0][i] / (double) bcount);
	    else valy.push_back(nullptr);
	  }
	  axisY["values"] = valy;
	  axisY["title"] = "A";
	  j["y"]["data"].push_back(axisY);
	}
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	    uint64_t bcount = itRg->second.rc.aCount[0][i] + itRg->second.rc.cCount[0][i] + itRg->second.rc.gCount[0][i] + itRg->second.rc.tCount[0][i] + itRg->second.rc.nCount[0][i];
	    if (bcount > 0) valy.push_back((double) itRg->second.rc.cCount[0][i] / (double) bcount);
	    else valy.push_back(nullptr);
	  }
	  axisY["values"] = valy;
	  axisY["title"] = "C";
	  j["y"]["data"].push_back(axisY);
	}
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	    uint64_t bcount = itRg->second.rc.aCount[0][i] + itRg->second.rc.cCount[0][i] + itRg->second.rc.gCount[0][i] + itRg->second.rc.tCount[0][i] + itRg->second.rc.nCount[0][i];
	    if (bcount > 0) valy.push_back((double) itRg->second.rc.gCount[0][i] / (double) bcount);
	    else valy.push_back(nullptr);
	  }
	  axisY["values"] = valy;
	  axisY["title"] = "G";
	  j["y"]["data"].push_back(axisY);
	}
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	    uint64_t bcount = itRg->second.rc.aCount[0][i] + itRg->second.rc.cCount[0][i] + itRg->second.rc.gCount[0][i] + itRg->second.rc.tCount[0][i] + itRg->second.rc.nCount[0][i];
	    if (bcount > 0) valy.push_back((double) itRg->second.rc.tCount[0][i] / (double) bcount);
	    else valy.push_back(nullptr);
	  }
	  axisY["values"] = valy;
	  axisY["title"] = "T";
	  j["y"]["data"].push_back(axisY);
	}
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	    uint64_t bcount = itRg->second.rc.aCount[0][i] + itRg->second.rc.cCount[0][i] + itRg->second.rc.gCount[0][i] + itRg->second.rc.tCount[0][i] + itRg->second.rc.nCount[0][i];
	    if (bcount > 0) valy.push_back((double) itRg->second.rc.nCount[0][i] / (double) bcount);
	    else valy.push_back(nullptr);
	  }
	  axisY["values"] = valy;
	  axisY["title"] = "N";
	  j["y"]["data"].push_back(axisY);
	}
	j["y"]["axis"]["title"] = "Base Fraction";
	j["type"] = "line";
	rg["metrics"].push_back(j);
      }

      // Paired-end?
      if (itRg->second.pc.paired) {
	// Base content read2
	{
	  nlohmann::json j;
	  j["id"] = "baseContentRead2";
	  j["title"] = "Base content distribution read2";
	  uint32_t lastValidBQIdx = _lastNonZeroIdxACGTN(itRg->second.rc, 1);
	  j["x"]["data"] = nlohmann::json::array();
	  j["x"]["axis"]["title"] = "Position in read";
	  {
	    nlohmann::json axisX;
	    nlohmann::json valx = nlohmann::json::array();
	    for(uint32_t i = 0; i <= lastValidBQIdx; ++i) valx.push_back(i);
	    axisX["values"] = valx;
	    j["x"]["data"].push_back(axisX);
	  }
	  j["y"]["data"] = nlohmann::json::array();
	  {
	    nlohmann::json axisY;
	    nlohmann::json valy = nlohmann::json::array();
	    for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	      uint64_t bcount = itRg->second.rc.aCount[1][i] + itRg->second.rc.cCount[1][i] + itRg->second.rc.gCount[1][i] + itRg->second.rc.tCount[1][i] + itRg->second.rc.nCount[1][i];
	      if (bcount > 0) valy.push_back((double) itRg->second.rc.aCount[1][i] / (double) bcount);
	      else valy.push_back(nullptr);
	    }
	    axisY["values"] = valy;
	    axisY["title"] = "A";
	    j["y"]["data"].push_back(axisY);
	  }
	  {
	    nlohmann::json axisY;
	    nlohmann::json valy = nlohmann::json::array();
	    for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	      uint64_t bcount = itRg->second.rc.aCount[1][i] + itRg->second.rc.cCount[1][i] + itRg->second.rc.gCount[1][i] + itRg->second.rc.tCount[1][i] + itRg->second.rc.nCount[1][i];
	      if (bcount > 0) valy.push_back((double) itRg->second.rc.cCount[1][i] / (double) bcount);
	      else valy.push_back(nullptr);
	    }
	    axisY["values"] = valy;
	    axisY["title"] = "C";
	    j["y"]["data"].push_back(axisY);
	  }
	  {
	    nlohmann::json axisY;
	    nlohmann::json valy = nlohmann::json::array();
	    for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	      uint64_t bcount = itRg->second.rc.aCount[1][i] + itRg->second.rc.cCount[1][i] + itRg->second.rc.gCount[1][i] + itRg->second.rc.tCount[1][i] + itRg->second.rc.nCount[1][i];
	      if (bcount > 0) valy.push_back((double) itRg->second.rc.gCount[1][i] / (double) bcount);
	      else valy.push_back(nullptr);
	    }
	    axisY["values"] = valy;
	    axisY["title"] = "G";
	    j["y"]["data"].push_back(axisY);
	  }
	  {
	    nlohmann::json axisY;
	    nlohmann::json valy = nlohmann::json::array();
	    for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	      uint64_t bcount = itRg->second.rc.aCount[1][i] + itRg->second.rc.cCount[1][i] + itRg->second.rc.gCount[1][i] + itRg->second.rc.tCount[1][i] + itRg->second.rc.nCount[1][i];
	      if (bcount > 0) valy.push_back((double) itRg->second.rc.tCount[1][i] / (double) bcount);
	      else valy.push_back(nullptr);
	    }
	    axisY["values"] = valy;
	    axisY["title"] = "T";
	    j["y"]["data"].push_back(axisY);
	  }
	  {
	    nlohmann::json axisY;
	    nlohmann::json valy = nlohmann::json::array();
	    for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	      uint64_t bcount = itRg->second.rc.aCount[1][i] + itRg->second.rc.cCount[1][i] + itRg->second.rc.gCount[1][i] + itRg->second.rc.tCount[1][i] + itRg->second.rc.nCount[1][i];
	      if (bcount > 0) valy.push_back((double) itRg->second.rc.nCount[1][i] / (double) bcount);
	      else valy.push_back(nullptr);
	    }
	    axisY["values"] = valy;
	    axisY["title"] = "N";
	    j["y"]["data"].push_back(axisY);
	  }
	  j["y"]["axis"]["title"] = "Base Fraction";
	  j["type"] = "line";
	  rg["metrics"].push_back(j);
	}
      }
	
      // Read-length
      {
	std::vector<uint64_t> rl1;
	uint32_t rlBin = _readLengthHistogram(itRg->second.rc, itRg->second.pc.paired, rl1);
	uint32_t lastValidRL1 = (rlBin == 1) ? _lastNonZeroIdx(rl1, itRg->second.rc.maxReadLength) : _lastNonZeroIdx(rl1);
	float lastFrac1 = (rlBin == 1) ? _lastPercentage(itRg->second.rc.lRc[0], itRg->second.rc.maxReadLength) : 0;
	float lastFrac2 = _lastPercentage(itRg->second.rc.lRc[1], itRg->second.rc.maxReadLength);
	nlohmann::json j;
	j["id"] = "readLength";
	j["title"] = "Read length distribution";
	if (itRg->second.pc.paired) {
	  if ((lastFrac1 > 0) || (lastFrac2 > 0)) {
	    std::string rlstr = boost::lexical_cast<std::string>(lastFrac1) + "%, " + boost::lexical_cast<std::string>(lastFrac2) + "% of all reads >= " + boost::lexical_cast<std::string>(itRg->second.rc.maxReadLength) + "bp";
	    j["subtitle"] = rlstr;
	  }
	} else {
	  if (lastFrac1 > 0) {
	    std::string rlstr = boost::lexical_cast<std::string>(lastFrac1) + "% of all reads >= " + boost::lexical_cast<std::string>(itRg->second.rc.maxReadLength) + "bp";
	    j["subtitle"] = rlstr;
	  }
	}
	j["x"]["data"] = nlohmann::json::array();
	j["x"]["axis"]["title"] = "Read length";
	{
	  nlohmann::json axisX;
	  nlohmann::json valx = nlohmann::json::array();
	  for(uint32_t i = 0; i <= lastValidRL1; ++i) valx.push_back(i * rlBin);
	  axisX["values"] = valx;
	  j["x"]["data"].push_back(axisX);
	}
	// Paired-end?
	if (itRg->second.pc.paired) {
	  nlohmann::json axisX;
	  nlohmann::json valx = nlohmann::json::array();
	  uint32_t lastValidRL = _lastNonZeroIdx(itRg->second.rc.lRc[1], itRg->second.rc.maxReadLength);
	  for(uint32_t i = 0; i <= lastValidRL; ++i) valx.push_back(i);
	  axisX["values"] = valx;
	  j["x"]["data"].push_back(axisX);
	}
	j["y"]["data"] = nlohmann::json::array();
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  for(uint32_t i = 0; i <= lastValidRL1; ++i) valy.push_back(rl1[i]);
	  axisY["values"] = valy;
	  if (itRg->second.pc.paired) axisY["title"] = "Read1";
	  j["y"]["data"].push_back(axisY);
	}
	// Paired-end?
	if (itRg->second.pc.paired) {
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  uint32_t lastValidRL = _lastNonZeroIdx(itRg->second.rc.lRc[1], itRg->second.rc.maxReadLength);
	  for(uint32_t i = 0; i <= lastValidRL; ++i) valy.push_back(itRg->second.rc.lRc[1][i]);
	  axisY["values"] = valy;
	  axisY["title"] = "Read2";
	  j["y"]["data"].push_back(axisY);
	}
	j["y"]["axis"]["title"] = "Count";
	j["type"] = "bar";
	j["options"]["layout"] = "group";
	rg["metrics"].push_back(j);
      }
      
      // Mean Base Quality
      {
	nlohmann::json j;
	j["id"] = "baseQuality";
	j["title"] = "Mean base quality distribution";
	j["x"]["data"] = nlohmann::json::array();
	j["x"]["axis"]["title"] = "Read position";
	{
	  nlohmann::json axisX;
	  nlohmann::json valx = nlohmann::json::array();
	  uint32_t lastValidBQIdx = _lastNonZeroIdxACGTN(itRg->second.rc, 0);
	  for(uint32_t i = 0; i <= lastValidBQIdx; ++i) valx.push_back(i);
	  axisX["values"] = valx;
	  j["x"]["data"].push_back(axisX);
	}	  
	// Paired-end?
	if (itRg->second.pc.paired) {
	  // Multiple x-axis (for different read length)
	  nlohmann::json axisX;
	  nlohmann::json valx = nlohmann::json::array();
	  uint32_t lastValidBQIdx = _lastNonZeroIdxACGTN(itRg->second.rc, 1);
	  for(uint32_t i = 0; i <= lastValidBQIdx; ++i) valx.push_back(i);
	  axisX["values"] = valx;
	  j["x"]["data"].push_back(axisX);
	}
	j["y"]["data"] = nlohmann::json::array();
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  uint32_t lastValidBQIdx = _lastNonZeroIdxACGTN(itRg->second.rc, 0);
	  for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	    uint64_t bcount = itRg->second.rc.bqN[0][i];
	    if (bcount > 0) valy.push_back((double) (itRg->second.rc.bqCount[0][i]) / (double) (bcount));
	    else valy.push_back(nullptr);
	  }
	  axisY["values"] = valy;
	  if (itRg->second.pc.paired) axisY["title"] = "Read1";
	  j["y"]["data"].push_back(axisY);
	}
	// Paired-end?
	if (itRg->second.pc.paired) {
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  uint32_t lastValidBQIdx = _lastNonZeroIdxACGTN(itRg->second.rc, 1);
	  for(uint32_t i = 0; i <= lastValidBQIdx; ++i) {
	    uint64_t bcount = itRg->second.rc.bqN[1][i];
	    if (bcount > 0) valy.push_back((double) (itRg->second.rc.bqCount[1][i]) / (double) (bcount));
	    else valy.push_back(nullptr);
	  }
	  axisY["values"] = valy;
	  axisY["title"] = "Read2";
	  j["y"]["data"].push_back(axisY);
	}
	j["y"]["axis"]["title"] = "Average base quality";
	j["type"] = "line";
	rg["metrics"].push_back(j);
      }

      // Mapping quality histogram
      {
	nlohmann::json j;
	j["id"] = "mappingQuality";
	j["title"] = "Mapping quality distribution";
	j["x"]["data"] = nlohmann::json::array();
	j["x"]["axis"]["title"] = "Mapping Quality";
	uint32_t lastValidMQ = _lastNonZeroIdx(itRg->second.qc.qcount);
	{
	  nlohmann::json axisX;
	  nlohmann::json valx = nlohmann::json::array();
	  for(uint32_t i = 0; i <= lastValidMQ; ++i) valx.push_back(i);
	  axisX["values"] = valx;
	  j["x"]["data"].push_back(axisX);
	}
	j["y"]["data"] = nlohmann::json::array();
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  for(uint32_t i = 0; i <= lastValidMQ; ++i) valy.push_back(itRg->second.qc.qcount[i]);
	  axisY["values"] = valy;
	  j["y"]["data"].push_back(axisY);
	}
	j["y"]["axis"]["title"] = "Count";
	j["type"] = "bar";
	j["options"]["layout"] = "group";
	rg["metrics"].push_back(j);
      }

      // Read identity and mean read quality of primary alignments
      for(uint32_t metric = 0; metric < 2; ++metric) {
	std::vector<uint32_t> const& hist = (metric == 0) ? itRg->second.rc.readIdentity : itRg->second.rc.readQuality;
	if (!_sumHistogram(hist, 0)) continue;
	uint32_t firstBin = 0;
	while ((firstBin < hist.size()) && (!hist[firstBin])) ++firstBin;
	uint32_t lastBin = _lastNonZeroIdx(hist);
	nlohmann::json j;
	j["id"] = (metric == 0) ? "readIdentity" : "readQuality";
	j["title"] = (metric == 0) ? "Read identity distribution" : "Mean read quality distribution";
	j["x"]["data"] = nlohmann::json::array();
	j["x"]["axis"]["title"] = (metric == 0) ? "Gap-compressed identity" : "Mean read quality";
	nlohmann::json axisX;
	nlohmann::json valx = nlohmann::json::array();
	nlohmann::json axisY;
	nlohmann::json valy = nlohmann::json::array();
	for(uint32_t i = firstBin; i <= lastBin; ++i) {
	  valx.push_back((metric == 0) ? ((double) i / 10000.0) : ((double) i / 10.0));
	  valy.push_back(hist[i]);
	}
	axisX["values"] = valx;
	j["x"]["data"].push_back(axisX);
	j["y"]["data"] = nlohmann::json::array();
	axisY["values"] = valy;
	j["y"]["data"].push_back(axisY);
	j["y"]["axis"]["title"] = "Count";
	j["type"] = "line";
	rg["metrics"].push_back(j);
      }

      // Coverage Histogram
      {
	// Ignore last bucket because it counts >= the max. coverage value
	uint32_t lastValidCO = _lastNonZeroIdx(itRg->second.bc.bpWithCoverage, itRg->second.bc.bpWithCoverage.size() - 1);
	float lastFrac = _lastPercentage(itRg->second.bc.bpWithCoverage);
	nlohmann::json j;
	j["id"] = "coverageHistogram";
	j["title"] = "Coverage histogram";
	if (lastFrac > 0) {
	  std::string rlstr = boost::lexical_cast<std::string>(lastFrac) + "% of all bases with >= " + boost::lexical_cast<std::string>(itRg->second.bc.bpWithCoverage.size() - 1) + "x coverage";
	  j["subtitle"] = rlstr;
	}
	j["x"]["data"] = nlohmann::json::array();
	j["x"]["axis"]["title"] = "Coverage";
	j["x"]["axis"]["range"] = {1, 60};
	{
	  nlohmann::json axisX;
	  nlohmann::json valx = nlohmann::json::array();
	  for(uint32_t i = 0; i <= lastValidCO; ++i) valx.push_back(i);
	  axisX["values"] = valx;
	  j["x"]["data"].push_back(axisX);
	}
	j["y"]["data"] = nlohmann::json::array();
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  for(uint32_t i = 0; i <= lastValidCO; ++i) valy.push_back(itRg->second.bc.bpWithCoverage[i]);
	  axisY["values"] = valy;
	  j["y"]["data"].push_back(axisY);
	}
	j["y"]["axis"]["title"] = "Count";
	j["type"] = "line";
	rg["metrics"].push_back(j);
      }

      // Insert Size Histogram
      {
	uint32_t lastValidIS = _lastNonZeroIdxISize(itRg->second.pc, itRg->second.pc.maxInsertSize);	
	// Only output for PE data
	if (lastValidIS > 0) {
	  int32_t deflayout = _defLayout(itRg);
	  float lastFrac = 0;
	  if (deflayout == 0) lastFrac = _lastPercentage(itRg->second.pc.fPlus, itRg->second.pc.maxInsertSize);
	  else if (deflayout == 1) lastFrac = _lastPercentage(itRg->second.pc.fMinus, itRg->second.pc.maxInsertSize);
	  else if (deflayout == 2) lastFrac = _lastPercentage(itRg->second.pc.rPlus, itRg->second.pc.maxInsertSize);
	  else if (deflayout == 3) lastFrac = _lastPercentage(itRg->second.pc.rMinus, itRg->second.pc.maxInsertSize);
	  else lastFrac = 0;
	  nlohmann::json j;
	  j["id"] = "insertSize";
	  j["title"] = "Insert size histogram";
	  j["x"]["data"] = nlohmann::json::array();
	  j["x"]["axis"]["title"] = "Insert Size";
	  j["x"]["axis"]["range"] = {0, 1000};
	  if (lastFrac > 0) {
	    std::string rlstr = boost::lexical_cast<std::string>(lastFrac) + "% of all ";
	    rlstr += _defLayoutToString(deflayout);
	    rlstr += " pairs span >= " + boost::lexical_cast<std::string>(itRg->second.pc.maxInsertSize) + "bp";
	    j["subtitle"] = rlstr;
	  }
	  {
	    nlohmann::json axisX;
	    nlohmann::json valx = nlohmann::json::array();
	    for(uint32_t i = 0; i <= lastValidIS; ++i) valx.push_back(i);
	    axisX["values"] = valx;
	    j["x"]["data"].push_back(axisX);
	  }
	  j["y"]["data"] = nlohmann::json::array();
	  {
	    nlohmann::json axisY;
	    nlohmann::json valy = nlohmann::json::array();
	    for(uint32_t i = 0; i <= lastValidIS; ++i) valy.push_back(itRg->second.pc.fPlus[i]);
	    axisY["values"] = valy;
	    axisY["title"] = "F+";
	    j["y"]["data"].push_back(axisY);
	  }
	  {
	    nlohmann::json axisY;
	    nlohmann::json valy = nlohmann::json::array();
	    for(uint32_t i = 0; i <= lastValidIS; ++i) valy.push_back(itRg->second.pc.fMinus[i]);
	    axisY["values"] = valy;
	    axisY["title"] = "F-";
	    j["y"]["data"].push_back(axisY);
	  }
	  {
	    nlohmann::json axisY;
	    nlohmann::json valy = nlohmann::json::array();
	    for(uint32_t i = 0; i <= lastValidIS; ++i) valy.push_back(itRg->second.pc.rPlus[i]);
	    axisY["values"] = valy;
	    axisY["title"] = "R+";
	    j["y"]["data"].push_back(axisY);
	  }
	  {
	    nlohmann::json axisY;
	    nlohmann::json valy = nlohmann::json::array();
	    for(uint32_t i = 0; i <= lastValidIS; ++i) valy.push_back(itRg->second.pc.rMinus[i]);
	    axisY["values"] = valy;
	    axisY["title"] = "R-";
	    j["y"]["data"].push_back(axisY);
	  }
	  j["y"]["axis"]["title"] = "Count";
	  j["type"] = "line";
	  rg["metrics"].push_back(j);
	}
      }

      // Bed specific data
      if (c.hasRegionFile) {
	// On target rate
	{
	  nlohmann::json j;
	  j["id"] = "onTarget";
	  j["title"] = "On-target rate";
	  j["x"]["data"] = nlohmann::json::array();
	  j["x"]["axis"]["title"] = "Target Extension";
	  uint64_t alignedbases = itRg->second.bc.matchCount + itRg->second.bc.mismatchCount;
	  typename BedCounts::TOnTargetMap::const_iterator itOT = be.onTarget.find(itRg->first);
	  {
	    nlohmann::json axisX;
	    nlohmann::json valx = nlohmann::json::array();
	    for(uint32_t i = 0; i < itOT->second.size(); ++i) valx.push_back(i * be.stepsize);
	    axisX["values"] = valx;
	    j["x"]["data"].push_back(axisX);
	  }
	  j["y"]["data"] = nlohmann::json::array();
	  {
	    nlohmann::json axisY;
	    nlohmann::json valy = nlohmann::json::array();
	    for(uint32_t i = 0; i < itOT->second.size(); ++i) {
	      if (alignedbases > 0) valy.push_back((double) itOT->second[i] / (double) alignedbases);
	      else valy.push_back(nullptr);
	    }
	    axisY["values"] = valy;
	    j["y"]["data"].push_back(axisY);
	  }
	  j["y"]["axis"]["title"] = "Fraction on target";
	  j["y"]["axis"]["range"] = {0, 1};
	  j["type"] = "line";
	  rg["metrics"].push_back(j);
	}

	// Avg. target coverage
	{
	  nlohmann::json j;
	  j["id"] = "targetCoverage";
	  j["title"] = "Targets above coverage threshold";
	  j["x"]["data"] = nlohmann::json::array();
	  j["x"]["axis"]["title"] = "Coverage Level";
	  std::vector<double> fracAboveCov;
	  uint32_t maxBedCov = _lastCoverageLevel(be, rf, itRg->first, hdr->n_targets, fracAboveCov);
	  {
	    nlohmann::json axisX;
	    nlohmann::json valx = nlohmann::json::array();
	    for(uint32_t i = 0; i < maxBedCov; ++i) valx.push_back(i);
	    axisX["values"] = valx;
	    j["x"]["data"].push_back(axisX);
	  }
	  j["y"]["data"] = nlohmann::json::array();
	  {
	    nlohmann::json axisY;
	    nlohmann::json valy = nlohmann::json::array();
	    for(uint32_t i = 0; i < maxBedCov; ++i) valy.push_back(fracAboveCov[i]);
	    axisY["values"] = valy;
	    j["y"]["data"].push_back(axisY);
	  }
	  j["y"]["axis"]["title"] = "Fraction above coverage";
	  j["y"]["axis"]["range"] = {0, 1};
	  j["type"] = "line";
	  rg["metrics"].push_back(j);
	}
      }

      // InDel Size
      {
	nlohmann::json j;
	j["id"] = "indelSize";
	j["title"] = "InDel Size";
	j["x"]["data"] = nlohmann::json::array();
	j["x"]["axis"]["title"] = "InDel Size";
	j["x"]["axis"]["range"] = {0, 10};
	uint32_t lastSize = itRg->second.bc.delSize.size();
	if (itRg->second.bc.insSize.size() > lastSize) lastSize = itRg->second.bc.insSize.size();
	{
	  nlohmann::json axisX;
	  nlohmann::json valx = nlohmann::json::array();
	  for(uint32_t i = 0; i < lastSize; ++i) valx.push_back(i);
	  axisX["values"] = valx;
	  j["x"]["data"].push_back(axisX);
	}
	j["y"]["data"] = nlohmann::json::array();
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  for(uint32_t i = 0; i < lastSize; ++i) {
	    if (i < itRg->second.bc.delSize.size()) valy.push_back(itRg->second.bc.delSize[i]);
	    else valy.push_back(0);
	  }
	  axisY["values"] = valy;
	  axisY["title"] = "Deletion";
	  j["y"]["data"].push_back(axisY);
	}
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  for(uint32_t i = 0; i < lastSize; ++i) {
	    if (i < itRg->second.bc.insSize.size()) valy.push_back(itRg->second.bc.insSize[i]);
	    else valy.push_back(0);
	  }
	  axisY["values"] = valy;
	  axisY["title"] = "Insertion";
	  j["y"]["data"].push_back(axisY);
	}
	j["y"]["axis"]["title"] = "Count";
	j["type"] = "bar";
	j["options"]["layout"] = "group";
	rg["metrics"].push_back(j);
      }

      // GC Content
      {
	nlohmann::json j;
	j["id"] = "gcContent";
	j["title"] = "GC content";
	j["x"]["data"] = nlohmann::json::array();
	j["x"]["axis"]["title"] = "GC fraction";
	double refTotal = 0;
	double sampleTotal = 0;
	double beTotal = 0;
	for(uint32_t i = 0; i < 102; ++i) {
	  refTotal += rf.refGcContent[i];
	  sampleTotal += itRg->second.rc.gcContent[i];
	  if (c.hasRegionFile) beTotal += be.bedGcContent[i];
	}
	{
	  nlohmann::json axisX;
	  nlohmann::json valx = nlohmann::json::array();
	  for(uint32_t i = 0; i < 102; ++i) valx.push_back((double) i / (double) 101);
	  axisX["values"] = valx;
	  j["x"]["data"].push_back(axisX);
	}
	j["y"]["data"] = nlohmann::json::array();
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  for(uint32_t i = 0; i < 102; ++i) {
	    if (refTotal > 0) valy.push_back((double) (rf.refGcContent[i]) / (double) refTotal);
	    else valy.push_back(nullptr);
	  }
	  axisY["values"] = valy;
	  axisY["title"] = "Reference";
	  j["y"]["data"].push_back(axisY);
	}
	if (c.hasRegionFile) {
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  for(uint32_t i = 0; i < 102; ++i) {
	    if (beTotal > 0) valy.push_back((double) be.bedGcContent[i] / (double) beTotal);
	    else valy.push_back(nullptr);
	  }
	  axisY["values"] = valy;
	  axisY["title"] = "Target";
	  j["y"]["data"].push_back(axisY);
	}
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  for(uint32_t i = 0; i < 102; ++i) {
	    if (sampleTotal > 0) valy.push_back((double) itRg->second.rc.gcContent[i] / (double) sampleTotal);
	    else valy.push_back(nullptr);
	  }
	  axisY["values"] = valy;
	  axisY["title"] = "Sample";
	  j["y"]["data"].push_back(axisY);
	}
	j["y"]["axis"]["title"] = "Normalized Fraction";
	j["type"] = "line";
	rg["metrics"].push_back(j);
      }

      // Homopolymer InDel Context
      {
	nlohmann::json j;
	j["id"] = "homIndelContext";
	j["title"] = "InDel Context";
	j["x"]["data"] = nlohmann::json::array();
	nlohmann::json axisX;
	axisX["values"] = {"A", "C", "G", "T", "N", "None"};
	j["x"]["data"].push_back(axisX);
	j["x"]["axis"]["title"] = "Homopolymer";
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();	
	  for(uint32_t i = 0; i < itRg->second.bc.delHomACGTN.size(); ++i) valy.push_back(itRg->second.bc.delHomACGTN[i]);
	  axisY["values"] = valy;
	  axisY["title"] = "Deletion";
	  j["y"]["data"].push_back(axisY);
	}
	{
	  nlohmann::json axisY;
	  nlohmann::json valy = nlohmann::json::array();
	  for(uint32_t i = 0; i < itRg->second.bc.insHomACGTN.size(); ++i) valy.push_back(itRg->second.bc.insHomACGTN[i]);
	  axisY["values"] = valy;
	  axisY["title"] = "Insertion";
	  j["y"]["data"].push_back(axisY);
	}
	j["y"]["axis"]["title"] = "Count";
	j["type"] = "bar";
	j["options"]["layout"] = "group";
	rg["metrics"].push_back(j);
      }
      
      // Mapping statistics by chromosome
      {
	nlohmann::json j;
	j["id"] = "mappingByChromosome";
	j["title"] = "Mapping statistics by chromosome";
	j["data"]["columns"] = {"Chr", "Size", "#N", "#GC", "GC-fraction", "mapped", "fracTotal", "observedExpected"};
	uint64_t totalMappedChr = 0;
	for(uint32_t i = 0; i < itRg->second.rc.mappedchr.size(); ++i) totalMappedChr += itRg->second.rc.mappedchr[i];
	j["data"]["rows"] = nlohmann::json::array();
	for(uint32_t i = 0; i < itRg->second.rc.mappedchr.size(); ++i) {
	  if (hdr->target_len[i] >= c.minChrLen) {	    	
	    nlohmann::json row = nlohmann::json::array();
	    row.push_back(hdr->target_name[i]);
	    row.push_back(hdr->target_len[i]);
	    row.push_back(rf.chrGC[i].ncount);
	    row.push_back(rf.chrGC[i].gccount);
	    double frac = 0;
	    if (totalMappedChr > 0) frac = (double) itRg->second.rc.mappedchr[i] / (double) totalMappedChr;
	    double expect = 0;
	    if ((rf.referencebp - rf.ncount) > 0) expect = (double) (hdr->target_len[i] - rf.chrGC[i].ncount) / (double) (rf.referencebp - rf.ncount);
	    double totalBases = hdr->target_len[i] - rf.chrGC[i].ncount;
	    if (totalBases > 0) row.push_back((double) rf.chrGC[i].gccount / totalBases);
	    else row.push_back(nullptr);
	    row.push_back(itRg->second.rc.mappedchr[i]);
	    if (totalMappedChr > 0) row.push_back(frac);
	    else row.push_back(nullptr);
	    if ((totalMappedChr > 0) && (expect > 0)) row.push_back(frac / expect);
	    else row.push_back(nullptr);
	    j["data"]["rows"].push_back(row);
	  }
	}
	j["type"] = "table";
	rg["metrics"].push_back(j);
      }
      sp["readGroups"].push_back(rg);
    }
    rfile << sp.dump();
    rfile << "]}" << std::endl;
    rfile.pop();
  }
 
}

#endif
