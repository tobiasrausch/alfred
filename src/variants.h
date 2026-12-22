#ifndef VARIANTS_H
#define VARIANTS_H

#include <boost/unordered_map.hpp>
#include <boost/algorithm/string.hpp>
#include <htslib/sam.h>


namespace bamstats
{

  struct BiallelicVariant {
    int32_t pos;
    std::string ref;
    std::string alt;
    bool hap;

    explicit BiallelicVariant(int32_t p) : pos(p), ref(""), alt(""), hap(0) {}
    BiallelicVariant(int32_t p, std::string const& r, std::string  const& a, bool h) : pos(p), ref(r), alt(a), hap(h) {}

    bool operator<(const BiallelicVariant& s2) const {
      return pos < s2.pos;
    }
  };


  inline bool
  _checkVariantFile(htsFile* ifile, bcf_hdr_t* hdr, std::string const& filename, std::string const& sample) {
    if (ifile->format.format != bcf) {
      std::cerr << "Variant file is not in BCF format: " << filename << std::endl;
      std::cerr << "Please convert it using 'bcftools view -O b' and index it." << std::endl;
      return false;
    }
    if (bcf_hdr_id2int(hdr, BCF_DT_SAMPLE, sample.c_str()) < 0) {
      std::cerr << "Sample " << sample << " is not present in " << filename << std::endl;
      return false;
    }
    return true;
  }

  template<typename TVariants>
  inline bool
  _loadVariants(htsFile* ifile, hts_idx_t* bcfidx, bcf_hdr_t* hdr, std::string const& sample, std::string const& chrom, bool const phasedOnly, TVariants& pV) {
    typedef typename TVariants::value_type TVariant;
    
    int32_t sampleIndex = -1;
    for (int i = 0; i < bcf_hdr_nsamples(hdr); ++i)
      if (hdr->samples[i] == sample) sampleIndex = i;
    if (sampleIndex < 0) return false;
        
    // Genotypes
    int ngt = 0;
    int32_t* gt = NULL;

    // Collect het. bi-allelic variants for this chromosome
    int32_t chrid = bcf_hdr_name2id(hdr, chrom.c_str());
    int32_t lastpos = -1;
    if (chrid < 0) return false;
    hts_itr_t* itervcf = bcf_itr_querys(bcfidx, hdr, chrom.c_str());
    if (itervcf != NULL) {
      bcf1_t* rec = bcf_init1();
      while (bcf_itr_next(ifile, itervcf, rec) >= 0) {
	// Only bi-allelic variants
	if (rec->n_allele == 2) {
	  bcf_unpack(rec, BCF_UN_ALL);
	  if (bcf_get_genotypes(hdr, rec, &gt, &ngt) != 2 * bcf_hdr_nsamples(hdr)) continue;
	  if ((phasedOnly) && (!bcf_gt_is_phased(gt[sampleIndex*2 + 1]))) continue;
	  if ((bcf_gt_allele(gt[sampleIndex*2]) != -1) && (bcf_gt_allele(gt[sampleIndex*2 + 1]) != -1) && (!bcf_gt_is_missing(gt[sampleIndex*2])) && (!bcf_gt_is_missing(gt[sampleIndex*2 + 1]))) {
	    int gt_type = bcf_gt_allele(gt[sampleIndex*2]) + bcf_gt_allele(gt[sampleIndex*2 + 1]);
	    if (gt_type == 1) {
	      if (rec->pos != lastpos) {
		// Only one variant per position
		pV.push_back(TVariant(rec->pos, std::string(rec->d.allele[0]), std::string(rec->d.allele[1]), bcf_gt_allele(gt[sampleIndex*2])));
		lastpos = rec->pos;
	      }
	    }
	  }
	}
      }
      bcf_destroy(rec);
      hts_itr_destroy(itervcf);
    }
    if (gt != NULL) free(gt);
    return true;
  }

  
  template<typename TVariants>
  inline bool
  _loadVariants(std::string const& sample, std::string const& chrom, std::string const& bcffile, bool const phasedOnly, TVariants& pV) {
    // Load BCF file
    htsFile* ifile = bcf_open(bcffile.c_str(), "r");
    hts_idx_t* bcfidx = bcf_index_load(bcffile.c_str());
    bcf_hdr_t* hdr = bcf_hdr_read(ifile);

    bool retVal = _loadVariants(ifile, bcfidx, hdr, sample, chrom, phasedOnly, pV);
    
    // Close BCF
    bcf_hdr_destroy(hdr);
    hts_idx_destroy(bcfidx);
    bcf_close(ifile);
    
    return retVal;
  }

}

#endif
