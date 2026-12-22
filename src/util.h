#ifndef UTIL_H
#define UTIL_H

#include <boost/filesystem.hpp>
#include <boost/lexical_cast.hpp>
#include <boost/tokenizer.hpp>
#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string.hpp>
#include <boost/iostreams/filtering_streambuf.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/copy.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/device/file.hpp>
#include <boost/math/distributions/binomial.hpp>

#include <fstream>
#include <stdexcept>
#include <zlib.h>
#include <htslib/hts.h>
#include <htslib/bgzf.h>
#include <htslib/kseq.h>
#include <htslib/sam.h>

KSEQ_INIT(gzFile, gzread) // only ONCE in project


namespace bamstats
{

  #ifndef COVTYPE
  #define COVTYPE uint16_t
  #endif

  // htslib returns -1 at end-of-file and < -1 for truncated or undecodable input
  inline int32_t
  _samRead1(samFile* fp, bam_hdr_t* hdr, bam1_t* rec) {
    int32_t ret = sam_read1(fp, hdr, rec);
    if (ret < -1) throw std::runtime_error("Failed to read alignment record. Truncated or corrupt file, or missing/mismatching CRAM reference?");
    return ret;
  }

  inline int32_t
  _samItrNext(samFile* fp, hts_itr_t* itr, bam1_t* rec) {
    int32_t ret = sam_itr_next(fp, itr, rec);
    if (ret < -1) throw std::runtime_error("Failed to read alignment record. Truncated or corrupt file, or missing/mismatching CRAM reference?");
    return ret;
  }

  struct BedRecord {
    std::string chr;
    int32_t start;
    int32_t end;

    BedRecord(std::string const& c, int32_t const s, int32_t const e) : chr(c), start(s), end(e) {}
  };

  // Read BED
  inline bool
  _readBedRecords(boost::filesystem::path const& p, std::vector<BedRecord>& bedrec) {
    std::ifstream file(p.string().c_str(), std::ios_base::in | std::ios_base::binary);
    if (!file.is_open()) {
      std::cerr << "Cannot open BED file: " << p.string() << std::endl;
      return false;
    }
    unsigned char magic[2] = {0, 0};
    file.read((char*) magic, 2);
    bool gz = ((file.gcount() == 2) && (magic[0] == 0x1f) && (magic[1] == 0x8b));
    file.clear();
    file.seekg(0, std::ios_base::beg);
    boost::iostreams::filtering_streambuf<boost::iostreams::input> dataIn;
    if (gz) dataIn.push(boost::iostreams::gzip_decompressor());
    dataIn.push(file);
    std::istream instream(&dataIn);
    std::string line;
    uint32_t lineno = 0;
    while(std::getline(instream, line)) {
      ++lineno;
      typedef boost::tokenizer< boost::char_separator<char> > Tokenizer;
      boost::char_separator<char> sep(" \t,;\r");
      Tokenizer tokens(line, sep);
      std::vector<std::string> fields(tokens.begin(), tokens.end());
      if (fields.empty()) continue;
      if ((fields[0][0] == '#') || (fields[0] == "track") || (fields[0] == "browser")) continue;
      int32_t start = 0;
      int32_t end = 0;
      bool valid = (fields.size() >= 3);
      if (valid) {
	try {
	  start = boost::lexical_cast<int32_t>(fields[1]);
	  end = boost::lexical_cast<int32_t>(fields[2]);
	} catch (const boost::bad_lexical_cast&) {
	  valid = false;
	}
      }
      if ((!valid) || (start < 0) || (end < start)) {
	std::cerr << "Invalid BED record in " << p.string() << " (line " << lineno << "): " << line << std::endl;
	return false;
      }
      bedrec.push_back(BedRecord(fields[0], start, end));
    }
    return true;
  }

  inline bool
  _outputWritable(boost::filesystem::path const& p) {
    // Pipes, devices and symbolic links are left untouched
    boost::system::error_code ec;
    boost::filesystem::file_status lst = boost::filesystem::symlink_status(p, ec);
    if ((boost::filesystem::exists(lst)) && (!boost::filesystem::is_regular_file(lst))) return (!boost::filesystem::is_directory(p, ec));
    bool existed = boost::filesystem::exists(lst);
    std::ofstream test(p.string().c_str(), std::ios_base::out | std::ios_base::app);
    bool ok = test.is_open();
    test.close();
    if ((ok) && (!existed)) boost::filesystem::remove(p);
    return ok;
  }

  struct Interval {
    int32_t start;
    int32_t end;
    
    Interval(int32_t s, int32_t e) : start(s), end(e) {}

    bool operator<(const Interval& s2) const {
      return start < s2.start;
    }
  };


  inline double
  binomTest(uint32_t x, uint32_t n, double p) {
    boost::math::binomial binomialdist(n, p);
    double cutoff = pdf(binomialdist, x);
    double pval = 0.0;
    for(uint32_t k = 0; k <= n; ++k) {
      double p = pdf(binomialdist, k);
      if (p <= cutoff * (1 + 1e-7)) pval +=p;
    }
    return pval;
  }


  
  inline unsigned hash_string(const char *s) {
    unsigned h = 37;
    while (*s) {
      h = (h * 54059) ^ (s[0] * 76963);
      s++;
    }
    return h;
  }


  struct IntervalLabel {
    int32_t start;
    int32_t end;
    char strand;
    int32_t lid;

    explicit IntervalLabel(int32_t s) : start(s), end(s+1), strand('*'), lid(-1) {}
    IntervalLabel(int32_t s, int32_t e, char t, int32_t l) : start(s), end(e), strand(t), lid(l) {}

    bool operator<(const IntervalLabel& s2) const {
      return start < s2.start;
    }
  };

  struct IntervalLabelId {
    int32_t start;
    int32_t end;
    char strand;
    int32_t lid;
    int32_t eid;

    explicit IntervalLabelId(int32_t s) : start(s), end(s+1), strand('*'), lid(-1), eid(-1) {}
    IntervalLabelId(int32_t s, int32_t e, char t, int32_t l, int32_t i) : start(s), end(e), strand(t), lid(l), eid(i) {}

    bool operator<(const IntervalLabelId& s2) const {
      return start < s2.start;
    }
  };

  template<typename TRecord>
  struct SortIntervalLabel {
    inline bool operator()(TRecord const& s1, TRecord const& s2) const {
      return s1.lid < s2.lid;
    }
  };
  
  inline void
  _insertInterval(std::vector<IntervalLabel>& cr, int32_t s, int32_t e, char strand, int32_t lid, int32_t) {
    // Uniqueness not necessary because we flatten the interval map
    cr.push_back(IntervalLabel(s, e, strand, lid));
  }

  inline void
  _insertInterval(std::vector<IntervalLabelId>& cr, int32_t s, int32_t e, char strand, int32_t lid, int32_t eid) {
    // Check uniqueness
    bool isUnique = true;
    for(uint32_t i = 0; i < cr.size(); ++i) {
      if ((cr[i].start == s) && (cr[i].end == e) && (cr[i].strand == strand) && (cr[i].lid == lid)) {
	isUnique = false;
	break;
      }
    }
    if (isUnique) cr.push_back(IntervalLabelId(s, e, strand, lid, eid));
  }

  inline bool
  _strandOkay(bam1_t* rec, char const strand, uint16_t const stranded) {
    if (stranded) {
      // Single-end reads carry no READ1 flag, treat them as first-in-pair
      bool firstRead = ((!(rec->core.flag & BAM_FPAIRED)) || (rec->core.flag & BAM_FREAD1));
      if (stranded == 1) {
	if (firstRead) {
	  if (rec->core.flag & BAM_FREVERSE) {
	    if (strand != '-') return false;
	  } else {
	    if (strand != '+') return false;
	  }
	} else {
	  if (rec->core.flag & BAM_FREVERSE) {
	    if (strand != '+') return false;
	  } else {
	    if (strand != '-') return false;
	  }
	}
      } else {
	if (firstRead) {
	  if (rec->core.flag & BAM_FREVERSE) {
	    if (strand != '+') return false;
	  } else {
	    if (strand != '-') return false;
	  }
	} else {
	  if (rec->core.flag & BAM_FREVERSE) {
	    if (strand != '-') return false;
	  } else {
	    if (strand != '+') return false;
	  }
	}
      }
    }
    return true;
  }

  inline std::size_t hash_read(bam1_t* rec) {
    std::size_t seed = hash_string(bam_get_qname(rec));
    boost::hash_combine(seed, rec->core.tid);
    boost::hash_combine(seed, rec->core.pos);
    boost::hash_combine(seed, (rec->core.flag & BAM_FREAD2));
    return seed;
  }
  
  inline std::size_t hash_pair(bam1_t* rec) {
    std::size_t seed = hash_string(bam_get_qname(rec));
    boost::hash_combine(seed, rec->core.tid);
    boost::hash_combine(seed, rec->core.pos);
    boost::hash_combine(seed, rec->core.mtid);
    boost::hash_combine(seed, rec->core.mpos);
    return seed;
  }

  template<typename TGenomicRegions>
  inline void
  getGeneLength(TGenomicRegions const& gRegions, std::vector<uint32_t>& geneLength) {
    for(uint32_t refIndex = 0; refIndex < gRegions.size(); ++refIndex) {
      for(uint32_t i = 0; i < gRegions[refIndex].size(); ++i) {
	geneLength[gRegions[refIndex][i].lid] += gRegions[refIndex][i].end - gRegions[refIndex][i].start;
      }
    }
  }
  
  inline int32_t
  homopolymerContext(std::string const& s, int32_t idx, int32_t homlen) {
    for(int32_t i = std::max(0, idx - (homlen - 1)); i <= (idx + 1); ++i) {
      if (i + homlen <= (int32_t) s.size()) {
	bool hompoly = true;
	for(int32_t k = i + 1; k < i + homlen; ++k) {
	  if (s[k] != s[i]) {
	    hompoly = false;
	    break;
	  }
	}
	if (hompoly) {
	  if (s[i] == 'A') return 0;
	  else if (s[i] == 'C') return 1;
	  else if (s[i] == 'G') return 2;
	  else if (s[i] == 'T') return 3;
	  else if (s[i] == 'N') return 4;
	}
      }
    }
    return 5; // None
  }

  inline std::size_t hash_pair_mate(bam1_t* rec) {
    std::size_t seed = hash_string(bam_get_qname(rec));
    boost::hash_combine(seed, rec->core.mtid);
    boost::hash_combine(seed, rec->core.mpos);
    boost::hash_combine(seed, rec->core.tid);
    boost::hash_combine(seed, rec->core.pos);
    return seed;
  }

  inline bool is_gff3(boost::filesystem::path const& f) {
    std::ifstream in(f.string().c_str());
    if (!in) return false;
    in.close();

    std::ifstream file(f.string().c_str(), std::ios_base::in | std::ios_base::binary);
    boost::iostreams::filtering_streambuf<boost::iostreams::input> dataIn;
    dataIn.push(boost::iostreams::gzip_decompressor());
    dataIn.push(file);
    std::istream instream(&dataIn);
    std::string gline;
    std::getline(instream, gline);
    bool gff = false;
    if ((gline.size()>=5) && (gline.substr(0,5) == "##gff")) gff = true;
    file.close();
    return gff;
  }
    
  inline bool is_gz(boost::filesystem::path const& f) {
    std::ifstream bfile(f.string().c_str(), std::ios_base::binary | std::ios::ate);
    bfile.seekg(0, std::ios::beg);
    char byte1;
    bfile.read(&byte1, 1);
    char byte2;
    bfile.read(&byte2, 1);
    bfile.close();
    if ((byte1 == '\x1F') && (byte2 == '\x8B')) return true;
    else return false;
  }

  inline int32_t
  inputType(std::string const& path) {
    htsFile *hts_fp = hts_open(path.c_str(), "r");
    if (hts_fp == NULL) return -1;
    else {
      std::string ext = std::string(hts_format_file_extension(hts_get_format(hts_fp)));
      hts_close(hts_fp);
      if ((ext == "bam") || (ext == "cram")) return 0;
      else if (ext == "fa") return 1;
      else if (ext == "fq") return 2;
      else {
        return -1;
      }
    }
  }

  // F+ 0
  // F- 1
  // R+ 2
  // R- 3
  inline uint8_t
  layout(bam1_t const* rec) {
    if (!(rec->core.flag & BAM_FREVERSE)) {
      if (!(rec->core.flag & BAM_FMREVERSE)) return 0;
      else return (rec->core.pos < rec->core.mpos) ? 2 : 3;
    } else {
      if (!(rec->core.flag & BAM_FMREVERSE)) return (rec->core.pos > rec->core.mpos) ? 2 : 3;
      else return 1;
    }
  }
  
  inline uint32_t alignmentLength(bam1_t const* rec) {
    uint32_t* cigar = bam_get_cigar(rec);
    uint32_t alen = 0;
    for (uint32_t i = 0; i < rec->core.n_cigar; ++i)
      if ((bam_cigar_op(cigar[i]) == BAM_CMATCH) || (bam_cigar_op(cigar[i]) == BAM_CEQUAL) || (bam_cigar_op(cigar[i]) == BAM_CDIFF) || (bam_cigar_op(cigar[i]) == BAM_CDEL) || (bam_cigar_op(cigar[i]) == BAM_CREF_SKIP)) alen += bam_cigar_oplen(cigar[i]);
    return alen;
  }

  inline uint32_t sequenceLength(bam1_t const* rec) {
    uint32_t* cigar = bam_get_cigar(rec);
    uint32_t slen = 0;
    for (uint32_t i = 0; i < rec->core.n_cigar; ++i)
      if ((bam_cigar_op(cigar[i]) == BAM_CMATCH) || (bam_cigar_op(cigar[i]) == BAM_CEQUAL) || (bam_cigar_op(cigar[i]) == BAM_CDIFF) || (bam_cigar_op(cigar[i]) == BAM_CINS) || (bam_cigar_op(cigar[i]) == BAM_CSOFT_CLIP)) slen += bam_cigar_oplen(cigar[i]);
    return slen;
  }

  inline uint32_t
  lastAlignedPosition(bam1_t const* rec) {
    return rec->core.pos + alignmentLength(rec);
  }

  inline uint32_t halfAlignmentLength(bam1_t* rec) {
    return (alignmentLength(rec) / 2);
  }

  inline void
  reverseComplement(std::string& sequence) 
  {
    std::string rev = boost::to_upper_copy(std::string(sequence.rbegin(), sequence.rend()));
    std::size_t i = 0;
    for(std::string::iterator revIt = rev.begin(); revIt != rev.end(); ++revIt, ++i) {
      switch (*revIt) {
      case 'A': sequence[i]='T'; break;
      case 'C': sequence[i]='G'; break;
      case 'G': sequence[i]='C'; break;
      case 'T': sequence[i]='A'; break;
      case 'N': sequence[i]='N'; break;
      default: sequence[i]='N'; break;
      }
    }
  }

  inline double
  entropy(std::string const& st) {
    typedef double TPrecision;
    std::vector<char> stvec(st.begin(), st.end());
    std::set<char> alphabet(stvec.begin(), stvec.end());
    TPrecision ent = 0;
    for(std::set<char>::const_iterator c = alphabet.begin(); c != alphabet.end(); ++c) {
      int ctr = 0;
      for (std::vector<char>::const_iterator s = stvec.begin(); s != stvec.end(); ++s)
	if (*s == *c) ++ctr;
      TPrecision freq = (TPrecision) ctr / (TPrecision) stvec.size();
      ent += (freq) * log(freq)/log(2);
    }
    return -ent;
  }
  
  inline bool
  getSMTag(std::string const& header, std::string const& fileName, std::string& sampleName) {
    std::set<std::string> smIdentifiers;
    std::string delimiters("\n");
    typedef std::vector<std::string> TStrParts;
    TStrParts lines;
    boost::split(lines, header, boost::is_any_of(delimiters));
    TStrParts::const_iterator itH = lines.begin();
    TStrParts::const_iterator itHEnd = lines.end();
    bool rgPresent = false;
    for(;itH!=itHEnd; ++itH) {
      if (itH->find("@RG")==0) {
	std::string delim("\t ");
	TStrParts keyval;
	boost::split(keyval, *itH, boost::is_any_of(delim));
	TStrParts::const_iterator itKV = keyval.begin();
	TStrParts::const_iterator itKVEnd = keyval.end();
	for(;itKV != itKVEnd; ++itKV) {
	  size_t sp = itKV->find(":");
	  if (sp != std::string::npos) {
	    std::string field = itKV->substr(0, sp);
	    if (field == "SM") {
	      rgPresent = true;
	      std::string rgSM = itKV->substr(sp+1);
	      smIdentifiers.insert(rgSM);
	    }
	  }
	}
      }
    }
    if (!rgPresent) {
      sampleName = fileName;
      return true;
    } else if (smIdentifiers.size() == 1) {
      sampleName = *(smIdentifiers.begin());
      return true;
    } else {
      sampleName = "";
      return false;
    }
  }

  inline void
  getRGs(std::string const& header, std::set<std::string>& rgs) {
    // Get read groups
    std::string delimiters("\n");
    typedef std::vector<std::string> TStrParts;
    TStrParts lines;
    boost::split(lines, header, boost::is_any_of(delimiters));
    TStrParts::const_iterator itH = lines.begin();
    TStrParts::const_iterator itHEnd = lines.end();
    bool rgPresent = false;
    for(;itH!=itHEnd; ++itH) {
      if (itH->find("@RG")==0) {
	std::string delim("\t ");
	TStrParts keyval;
	boost::split(keyval, *itH, boost::is_any_of(delim));
	TStrParts::const_iterator itKV = keyval.begin();
	TStrParts::const_iterator itKVEnd = keyval.end();
	for(;itKV != itKVEnd; ++itKV) {
	  size_t sp = itKV->find(":");
	  if (sp != std::string::npos) {
	    std::string field = itKV->substr(0, sp);
	    if (field == "ID") {
	      rgPresent = true;
	      std::string rgID = itKV->substr(sp+1);
	      rgs.insert(rgID);
	    }
	  }
	}
      }
    }
    if (!rgPresent) rgs.insert("DefaultLib");
  }

  template<typename TConfig>
  inline int32_t
  countRGs(TConfig const& c) {
    samFile* samfile = sam_open(c.bamFile.string().c_str(), "r");
    hts_set_fai_filename(samfile, c.genome.string().c_str());
    bam_hdr_t* hdr = sam_hdr_read(samfile);
    std::set<std::string> rgs;
    getRGs(std::string(hdr->text), rgs);
    bam_hdr_destroy(hdr);
    sam_close(samfile);
    return rgs.size();
  }


  template<typename TVector>
  inline int32_t
  medianFromHistogram(TVector const& vec) {
    int64_t tc = 0;
    for(typename TVector::const_iterator it = vec.begin(); it != vec.end(); ++it) tc += *it;
    int64_t medind = (tc + 1) / 2;
    tc = 0;
    for(int32_t i = 0; i < (int32_t) vec.size(); ++i) {
      tc += (int64_t) vec[i];
      if (tc >= medind) return i;
    }
    return 0;
  }

  template<typename TVector>
  inline double
  meanFromHistogram(TVector const& vec) {
    int64_t tc = 0;
    for(typename TVector::const_iterator it = vec.begin(); it != vec.end(); ++it) tc += *it;
    int64_t mean = 0;
    for(int32_t i = 0; i < (int32_t) vec.size(); ++i) mean += (int64_t) (vec[i]) * (int64_t) (i);
    return (double) mean / (double) tc;
  }

  template<typename TVector>
  inline double
  sdFromHistogram(TVector const& vec) {
    double mu = meanFromHistogram(vec);
    int64_t tc = 0;
    for(typename TVector::const_iterator it = vec.begin(); it != vec.end(); ++it) tc += *it;
    double sd = 0;
    for(int32_t i = 0; i < (int32_t) vec.size(); ++i) sd += (double) (vec[i]) * ((double) (i) - mu) * ((double) (i) - mu);
    return std::sqrt((double) sd / (double) tc);
  }

  inline bool
  loadSingleFasta(std::string const& filename, std::string& faname, std::string& seq, bool nonACGTN) {
    faname = "";
    std::string tmpfasta = "";
    std::ifstream fafile(filename.c_str());
    if (fafile.good()) {
      std::string line;
      while(std::getline(fafile, line)) {
	if (!line.empty()) {
	  if (line[0] == '>') {
	    if (!faname.empty()) {
	      std::cerr << "Only single-chromosome FASTA files are supported." << std::endl;
	      return false;
	    }
	    if (line.at(line.length() - 1) == '\r' ){
	      faname = line.substr(1, line.length() - 2);
	    } else {
	      faname = line.substr(1);
	    }
	  } else {
	    if (line.at(line.length() - 1) == '\r' ){
	      tmpfasta += boost::to_upper_copy(line.substr(0, line.length() - 1));
	    } else {
	      tmpfasta += boost::to_upper_copy(line);
	    }
	  }
	}
      }
      fafile.close();
    }
    // Check FASTA
    for(uint32_t k = 0; k < tmpfasta.size(); ++k) {
      if (nonACGTN) seq += tmpfasta[k];
      else {
	if ((tmpfasta[k] == 'A') || (tmpfasta[k] == 'C') || (tmpfasta[k] == 'G') || (tmpfasta[k] == 'T') || (tmpfasta[k] == 'N')) seq += tmpfasta[k];
      }
    }
    if (seq.size() != tmpfasta.size()) {
      std::cerr << "FASTA file " << filename << " contains illegal nucleotides!" << std::endl;
      return false;
    } else return true;
  }


}

#endif
