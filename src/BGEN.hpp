#ifndef BGEN_HPP
#define BGEN_HPP

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

// #include <Rcpp.h>

namespace bgen {

class BgenClass{
private:

  std::string m_allele_order; // added by Wenjian Bi on 03/14/2021: "alt-first" or "ref-first"
  
  // vcf file and the index file (.tbi)
  std::string m_bgen_file_name, m_bgen_file_index;

  //variables to reading in bgen
  FILE *m_fin = NULL;
  //std::ifstream m_ibgenFile;
  std::vector <unsigned char> m_buf;
  std::vector <unsigned char> m_z_buf;
  uint m_z_buf_lens;
  uint m_buf_lens; 


  std::vector<int32_t> m_pos_sample_in_bgen;
  std::vector<int32_t> m_pos_sample_in_model;
  bool m_is_drop_missing_dosages_in_bgen;
  bool m_is_query;
  bool m_is_sparse_dosages_in_bgen;

  uint32_t m_m0, m_m;
  uint32_t m_n0, m_n;
  std::vector<std::string> m_marker_in_bgen;     // Variant identifier  
  std::vector<std::string> m_sample_in_bgen;

  double m_min_maf, m_max_maf;
  double m_min_info;

  void set_bgen_obj(const std::string t_bgen_file_name,
                 const std::string t_bgen_file_index,
                 std::vector<std::string> & t_sample_in_bgen);
  void set_pos_sample_in_bgen(std::vector<std::string> & t_sample_in_model);
  void parse_layout2(unsigned char *t_buf, unsigned int t_buf_len, const unsigned char *t_z_buf, unsigned int t_z_buf_len,std::string & t_snp_name, arma::vec & t_dosages, double & t_ac, double & t_af, std::vector<uint> & t_indexfor_missing, double & t_info, std::vector<uint> & t_i_index, bool t_is_imputation);
  void set_is_sparse_dosage_in_bgen (bool t_is_sparse_dosage_in_bgen);
  void set_is_drop_missing_dosages_in_bgen (bool t_is_dropmissingdosages_in_bgen);
  void close_geno_file();
  
public:

  BgenClass(std::string t_bgen_file_name,
            std::string t_bgen_file_index,
            std::vector<std::string>  t_sample_in_bgen,
            std::vector<std::string>  t_sample_in_model,
            bool t_is_sparse_dosage_in_bgen,
            bool t_is_dropmissingdosages_in_bgen,
            std::string t_allele_order);
	  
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
                         bool& t_is_bool_read,        // only used in BGEN, Wei, if you want, you can add details here.
 			arma::vec & t_dosages,
			bool t_is_imputation);
 			//std::vector<double> & dosages);


  // Rcpp::List getOneMarker(int t_fileStartPos);
  // get dosages/genotypes of one marker
  /*
  bool getOneMarker(uint32_t t_posMarker,
		         double& t_freq,
			 double& t_ac,
			 double& t_info,
                         double& t_missingRate,
                         std::vector<uint32_t>& t_posMissingGeno,
                         std::string& t_a1,
                         std::string& t_a2,
                         std::string& t_marker,
			 std::string& t_rsid,
                         genfile::bgen::uint32_t& t_pd,
                         std::string& t_chrMarker,
			 std::vector<double> & t_dosage);
  */

  uint32_t get_n0(){return m_n0;};
  uint32_t get_n(){return m_n;};

  ~BgenClass() { close_geno_file(); }
};

}

#endif
