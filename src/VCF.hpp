#ifndef VCF_HPP
#define VCF_HPP

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

#include "savvy/reader.hpp"
#include "savvy/region.hpp"
#include "variant_group_iterator.hpp" 



namespace vcf {
 
  class VcfClass{
  private:

 // vcf file and the index file (.tbi)
   std::string m_vcf_file, m_vcf_index_file;
   //field in vcf to test. GT or DS 
   std::string m_chr;
   int32_t m_start = 0;
   int32_t m_end = 0;
   std::string m_marker_ids_to_exclude;
   std::string m_marker_ids_to_include; 
   std::vector<int32_t> m_pos_sample_in_vcf;
   std::vector<int32_t> m_sample_in_model, m_pos_sample_in_model;
   bool m_is_drop_missing_dosages;
   bool m_is_sparse_dosages_in_vcf; 

   uint32_t m_m0, m_m;
   uint32_t m_n0, m_n;
   std::vector<std::string> m_marker_in_vcf;     // Variant identifier  
   std::vector<std::string> m_sample_in_vcf;
 
   bool m_is_vcf_open; 
    
   //savvy objects for streaming vcf files
   //savvy::reader m_marker_file{""};
   //VcfHeader header;
   //savvy::variant<std::vector<float>> m_record;

   //savvy::variant_group_iterator m_it_;
   std::string m_fmt_field;
   savvy::reader m_marker_file{""};
   variant_group_iterator m_it;

   bool set_vcf_obj(const std::string & t_vcf_file_name,
                  const std::string & t_vcf_file_index,
                  const std::string & t_vcf_field);
   void set_pos_sample_in_vcf(std::vector<std::string> & t_sample_in_model);
   void set_is_sparse_dosage_in_vcf (bool t_is_sparse_dosage_in_vcf);
   void read_sample_ids();

  public:

   VcfClass(std::string t_vcf_file_name,
            std::string t_vcf_file_index,
            std::string t_vcf_field,
            bool t_is_sparse_dosage_in_vcf,
            std::vector<std::string> t_sample_in_model);
 
 
   //set up the iterator 
   void set_iterator(std::string & t_variant_list);
   void set_iterator(std::string & t_chrom, int & t_beg_pd, int & t_end_pd);

   void move_forward_iterator(int t_i);

   bool check_iterator_end();
 
   // get t_dosage/genotypes of one marker

   void get_one_marker(
                                  std::string& t_ref,       // REF allele
                                  std::string& t_alt,       // ALT allele (should probably be minor allele, otherwise, computation time will increase)
                                  std::string& t_marker,    // marker ID extracted from genotype file
                                  uint32_t& t_pd,           // base position
                                  std::string& t_chr,       // chromosome
                                  double& t_alt_freq,        // frequency of ALT allele
                                  double& t_alt_counts,      // counts of ALT allele
                                  double& t_missing_rate,    // missing rate
                                  double& t_impute_info,     // imputation information score, i.e., R2 (all 1 for PLINK)
                                  bool t_is_output_index_for_missing,               // if true, output index of missing genotype data
                                  std::vector<uint32_t>& t_index_for_missingfor_one_marker,     // index of missing genotype data
                                  bool t_is_only_output_non_zero,                   // is true, only output a vector of non-zero genotype. (NOTE: if ALT allele is not minor allele, this might take much computation time)
                                  std::vector<uint32_t>& t_index_for_non_zero,
                                  //if true, the marker has been read successfully
                                  bool & t_is_bool_read,
                                  arma::vec & t_dosages,
				  bool t_is_imputation);


    uint32_t get_n0(){return m_n0;}
    uint32_t get_n(){return m_n;}


    bool get_one_marker_id(std::string& t_ref,       // REF allele
                                  std::string& t_alt,       // ALT allele (should probably be minor allele, otherwise, computation time will increase)
                                  std::string& t_marker,    // marker ID extracted from genotype file
                                  uint32_t& t_pd,           // base position
                                  std::string& t_chr);	



 };
 
}

#endif
