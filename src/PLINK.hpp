
// All C++ codes related to PLINK file manipulation

#ifndef PLINK_HPP
#define PLINK_HPP

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

namespace plink {

class PlinkClass{
private:
  
  // added on 03/14/2021
  std::string m_allele_order;           // "ref-first" (default for BGEN) or "alt-first" (default for PLINK)
  
  // information from bim file
  uint32_t m_m0, m_m;
  std::vector<std::string> m_chr;               // Chromosome code (either an integer, or 'X'/'Y'/'XY'/'MT'; '0' indicates unknown) or name
  std::vector<std::string> m_marker_in_plink;     // Variant identifier
  std::vector<float> m_gd;                      // Position in morgans or centimorgans (safe to use dummy value of '0')
  std::vector<uint32_t> m_pd;                   // Base-pair coordinate (1-based; limited to 2^31-2)
  std::vector<std::string> m_alt;               // Allele 1 (corresponding to clear bits in .bed; usually minor)
  std::vector<std::string> m_ref;               // Allele 2 (corresponding to set bits in .bed; usually major)
  
  // information from fam file
  std::vector<std::string> m_sample_in_plink;
  uint32_t m_n0, m_n;
  unsigned long long int m_num_bytes_of_each_marker0, m_num_bytes_of_each_marker;
  
  // input file stream of .bed file
  //std::ifstream m_ibedFile;
  FILE *m_fin = NULL;

  // PLINK files
  std::string m_bim_file, m_fam_file, m_bed_file;
  std::vector<uint32_t> m_pos_sample_in_plink;
  
  // https://www.cog-genomics.org/plink/1.9/formats#bed
  // PLINK format
  // The two-bit genotype codes have the following meanings:
  // 00	Homozygous for first allele in .bim file
  // 01	Missing genotype
  // 10	Heterozygous
  // 11	Homozygous for second allele in .bim file
  
  const static unsigned char HOM_REF = 0x3;  // 0b11 ;
  const static unsigned char HET = 0x2;      // 0b10 ;
  const static unsigned char HOM_ALT = 0x0;  // 0b00 ;
  const static unsigned char MISSING = 0x1;  // 0b01 ;
  
  // or use "arma::datum::nan"
  // std::map<int8_t, int8_t> m_genoMaps = {{3, 0},{2, 1},{0, 2},{1, -1}};
  std::map<int8_t, int8_t> m_geno_maps_alt_first = {{3, 0},{2, 1},{0, 2},{1, -1}};
  std::map<int8_t, int8_t> m_geno_maps_ref_first = {{3, 2},{2, 1},{0, 0},{1, -1}};
  
  // pipeline: OneMarkerG4 --> bufferG4 --> bufferG1 --> OneMarkerG1
  std::vector<unsigned char> m_one_marker_g4;
  
  // void setChrMaps();
  void read_bim_file();
  void read_fam_file();

  void set_plink_obj(std::string t_bim_file,
                   std::string t_fam_file,
                   std::string t_bed_file);
  void close_geno_file();
  
  // extract geno (0,1,2,3) at specific pos (0,1,2,3) of address c (1 byte)  
  void get_genotype(unsigned char* t_c, const int t_pos, int& t_geno) {
    t_geno = ((*t_c) >> (t_pos << 1)) & 0x3;  // 0b11 = 0x3 
  }
  
public:
  
  PlinkClass(std::string t_bim_file,
             std::string t_fam_file,
             std::string t_bed_file,
             std::string t_allele_order);
  
  void set_pos_sample_in_plink(std::vector<std::string> & t_sample_in_model);
  
  void get_one_marker(uint64_t & t_g_index_prev,
  			uint64_t & t_g_index,        // different meanings for different genoType
                         std::string& t_ref,       // REF allele
                         std::string& t_alt,       // ALT allele (should probably be minor allele, otherwise, computation time will increase)
                         std::string& t_marker,    // marker ID extracted from genotype file
                         uint32_t& t_pd,           // base position
                         std::string& t_chr,       // chromosome
                         double& t_alt_freq,        // frequency of ALT allele
                         double& t_alt_counts,      // counts of ALT allele
                         double& t_missing_rate,    // missing rate
                         double& t_impute_info,     // imputation information score, i.e., R2 (all 1 for PLINK)
                         bool & t_is_output_index_for_missing,               // if true, output index of missing genotype data
                         std::vector<uint>& t_index_for_missing,     // index of missing genotype data
                         bool & t_is_only_output_non_zero,                   // is true, only output a vector of non-zero genotype. (NOTE: if ALT allele is not minor allele, this might take much computation time)
                         std::vector<uint>& t_index_for_non_zero,
                         bool & t_is_true_genotype, // only used in PLINK. check m_genoMaps for details about the genotype mapping in PLINK
			 arma::vec & t_one_marker_g1);
			 //std::vector<double>& OneMarkerG1);

  // The packed 2-bit bytes of marker t_g_index, all m_n0 samples, in .bed order; valid until the next read.
  const std::vector<unsigned char> & read_marker_bytes(uint64_t t_g_index);
  uint32_t get_m0(){return m_m0;}
  uint32_t get_n0(){return m_n0;}
  uint32_t get_n(){return m_n;}

  ~PlinkClass() { if (m_fin) fclose(m_fin); }

};

}

#endif
