// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
 
#include "savvy/reader.hpp"
#include "savvy/region.hpp"
#include "variant_group_iterator.hpp"


#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <Rcpp.h>
#include <stdlib.h>
#include <cstring>
#include <limits>


#include "VCF.hpp"





using namespace std;
 
namespace vcf {
 
  // multiallelic records are not supported: reading only the first ALT would misreport the record
  static void stop_unless_one_alt(const savvy::site_info& t_site)
  {
    if (t_site.alts().size() != 1)
      Rcpp::stop("VCF record " + t_site.chromosome() + ":" + std::to_string(t_site.position()) + " has " +
                 std::to_string(t_site.alts().size()) + " ALT alleles; only biallelic records are supported.");
  }

  VcfClass::VcfClass(std::string t_vcf_file_name,
            std::string t_vcf_file_index,
            std::string t_vcf_field,
	    bool t_is_sparse_dosage_in_vcf,
            std::vector<std::string> t_sample_in_model)
   {
     bool is_vcf_open;	   
     is_vcf_open = set_vcf_obj(t_vcf_file_name,
              t_vcf_file_index,
              t_vcf_field);
 
     set_pos_sample_in_vcf(t_sample_in_model);
     set_is_sparse_dosage_in_vcf(t_is_sparse_dosage_in_vcf); 
   }
 
  
   bool VcfClass::set_vcf_obj(const std::string & t_vcf_file_name,
                  const std::string & t_vcf_file_index,
                  const std::string & t_vcf_field)
   {
     //using namespace Rcpp;
     m_marker_file = savvy::reader(t_vcf_file_name);
     bool is_vcf_open = m_marker_file.good();
    std::string fmt_field;
    if(is_vcf_open){
    fmt_field = t_vcf_field;
    std::cout << "Open VCF done" << std::endl;
    cout << "To read the field " << t_vcf_field << endl;
    std::cout << "Number of meta lines in the vcf file (lines starting with ##): " << m_marker_file.headers().size() << endl;
    m_n0 = m_marker_file.samples().size();
    std::cout << "Number of samples in the vcf file: " << m_n0 << endl;

    if (std::find_if(m_marker_file.format_headers().begin(), m_marker_file.format_headers().end(),
      [&](const savvy::header_value_details& t_h) { return t_h.id == fmt_field; }) == m_marker_file.format_headers().end()) {
      if ((fmt_field == "DS" || fmt_field == "GT") && std::find_if(m_marker_file.format_headers().begin(), m_marker_file.format_headers().end(),
        [&](const savvy::header_value_details& t_h) { return t_h.id == "HDS"; }) != m_marker_file.format_headers().end()) {
        fmt_field = "HDS";
      } else {
        Rcpp::stop("vcfField (" + fmt_field + ") not present in genotype file.");
      }
    }
    m_fmt_field = fmt_field;
  } else {
    Rcpp::stop("Cannot open VCF file: " + t_vcf_file_name);
  }
  return(is_vcf_open);
 }
 
  void VcfClass::set_iterator(std::string & t_chrom, int & t_beg_pd, int& t_end_pd)
  {
      m_it = variant_group_iterator(m_marker_file, savvy::region(t_chrom, t_beg_pd, t_end_pd));
      //variant_group_iterator end{};
  }


  void VcfClass::set_iterator(std::string & t_variant_list)
  {
      m_it = variant_group_iterator(m_marker_file, t_variant_list);
      //variant_group_iterator end{}; 
  }

  void VcfClass::move_forward_iterator(int t_i)
  {	

	for(int j = 0; j < t_i; j++){
		++m_it;
	}
  }

  bool VcfClass::check_iterator_end()
  {	 
	bool is_end_file = false;
        variant_group_iterator end{};	
        if(m_it != end){
		is_end_file = false;
	}else{
		is_end_file = true;
	}
	return(is_end_file);
	//std::cout << "isEndFile " << isEndFile << std::endl;	
  }

  void VcfClass::set_pos_sample_in_vcf(std::vector<std::string> & t_sample_in_model)
  {
     std::cout << "Setting position of samples in VCF files...." << std::endl;
     m_n = t_sample_in_model.size();
   std::cout << "m_N " << m_n << std::endl;

     read_sample_ids();
     Rcpp::CharacterVector sample_in_vcf(m_n0);
     for(uint32_t i = 0; i < m_n0; i++)
       sample_in_vcf(i) = m_sample_in_vcf.at(i);

   Rcpp::CharacterVector sample_in_model = Rcpp::CharacterVector::create();

   if(m_n != 0){
     //Rcpp::CharacterVector SampleInModel(m_N);
     for(uint32_t i = 0; i < m_n; i++)
       sample_in_model.push_back(t_sample_in_model.at(i));	     
       //SampleInModel(i) = t_SampleInModel.at(i);
   }else{
     m_n = m_n0;
     //Rcpp::CharacterVector SampleInModel(m_N);
     for(uint32_t i = 0; i < m_n; i++)
        sample_in_model.push_back(sample_in_vcf(i));
   }	   

     Rcpp::IntegerVector pos_sample_in_vcf = Rcpp::match(sample_in_model, sample_in_vcf);
     for(uint32_t i = 0; i < m_n; i++){
       if(Rcpp::IntegerVector::is_na(pos_sample_in_vcf.at(i)))
          Rcpp::stop("At least one subject requested is not in VCF file.");
     }

     Rcpp::IntegerVector pos_sample_in_model = Rcpp::match(sample_in_vcf, sample_in_model);
     m_pos_sample_in_model.resize(m_n0);
     for(uint32_t i = 0; i < m_n0; i++){
       if(Rcpp::IntegerVector::is_na(pos_sample_in_model.at(i))){
         m_pos_sample_in_model.at(i) = -1;
       }else{
         m_pos_sample_in_model.at(i) = pos_sample_in_model.at(i) - 1;   // convert "starting from 1" to "starting from 0"
       }
     }
  }

   // get dosages/genotypes of one marker   
   void VcfClass::get_one_marker(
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
				  bool t_is_imputation)
				  //std::vector<double> & t_dosage) 
   {

     bool is_read_variant = true;
     variant_group_iterator end{};
     if(m_it != end){
       stop_unless_one_alt(*m_it);
       savvy::compressed_vector<float> variant_dosages;
       if (!m_it->get_format(m_fmt_field, variant_dosages))
         Rcpp::stop("VCF record " + m_it->chromosome() + ":" + std::to_string(m_it->position()) + " has no " + m_fmt_field + " field.");
       t_chr = m_it->chromosome();
       //t_pd = std::to_string(m_it_->position());
       t_pd = m_it->position();
       t_ref = m_it->ref();
       t_alt = m_it->alts()[0];
       t_marker = m_it->id(); 
       float marker_info = 1.f;
       if(t_is_imputation){
       	m_it->get_info("R2", marker_info);
       	t_impute_info = double(marker_info);
       }else{
	t_impute_info = 1.0;
       }

       double dosage;
       t_alt_counts = 0;
       int missing_cnt = 0;

       t_dosages.clear();
       t_dosages.set_size(m_n);
       t_dosages.fill(arma::fill::zeros);
       //t_dosage.clear();
       //t_dosage.reserve(m_N);
       std::size_t ploidy = m_n0 ? variant_dosages.size() / m_n0 : 1;
       savvy::stride_reduce(variant_dosages, ploidy);
       for (auto dose_it = variant_dosages.begin(); dose_it != variant_dosages.end(); ++dose_it) {
        int j = dose_it.offset();
        if(m_pos_sample_in_model[j] >= 0) {
          if (std::isnan(*dose_it)) {
            t_dosages[m_pos_sample_in_model[j]] = -1;		  
            ++missing_cnt;
            t_index_for_missingfor_one_marker.push_back(m_pos_sample_in_model[j]);
          }else{
	    t_dosages[m_pos_sample_in_model[j]] = *dose_it; 		 	 
	    if(*dose_it > 0){
              t_index_for_non_zero.push_back(m_pos_sample_in_model[j]);
	     }		    
            //dosagesforOneMarker[genetest_sample_idx_vcfDosage[i]] = *dose_it;
            t_alt_counts = t_alt_counts + *dose_it;
          }
        }
      }

       if(missing_cnt > 0){
         if(missing_cnt == m_n){
           t_alt_freq = 0;
         }else{
           t_alt_freq = t_alt_counts / 2 / (double)(m_n - missing_cnt);
         }
	 t_missing_rate = missing_cnt/double(m_n);
        }else{
          t_alt_freq = t_alt_counts / 2 / (double)(m_n);
	 t_missing_rate = 0; 
        } 
     }else{
       is_read_variant = false;	     
       std::cout << "Reach the end of the vcf file" << std::endl;
     }
     t_is_bool_read = is_read_variant;  
     //return(isReadVariant);    	  
   }
 
void VcfClass::set_is_sparse_dosage_in_vcf (bool t_is_sparse_dosage_in_vcf){
  m_is_sparse_dosages_in_vcf = t_is_sparse_dosage_in_vcf;
}

void VcfClass::read_sample_ids(){
  std::vector< std::string > sample_id_list (m_marker_file.samples().begin(), m_marker_file.samples().end());
  m_sample_in_vcf = sample_id_list;
}

bool VcfClass::get_one_marker_id(std::string& t_ref,       // REF allele
                                  std::string& t_alt,       // ALT allele (should probably be minor allele, otherwise, computation time will increase)
                                  std::string& t_marker,    // marker ID extracted from genotype file
                                  uint32_t& t_pd,           // base position
                                  std::string& t_chr){
     variant_group_iterator end{};
     bool is_read_variant = true;

     if(m_it != end){
       stop_unless_one_alt(*m_it);
       t_chr = m_it->chromosome();
       t_pd = m_it->position();
       t_ref = m_it->ref();
       t_alt = m_it->alts()[0];
       t_marker = m_it->id();
    }else{
	is_read_variant = false;
    }
    return(is_read_variant);
}

}
