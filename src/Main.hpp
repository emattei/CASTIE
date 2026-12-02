#ifndef MAIN_HPP
#define MAIN_HPP

#define ARMA_USE_SUPERLU 1
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>


bool unified_get_one_marker(std::string & t_geno_type,   // "PLINK", "BGEN"
				uint64_t & t_g_index_prev,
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
                               bool & t_is_only_output_non_zero,                   // if true, only output a vector of non-zero genotype. (NOTE: if ALT allele is not minor allele, this might take much computation time)
                               std::vector<uint>& t_index_for_non_zero,
			       arma::vec & t_g_vec,
			       bool t_is_imputation);

#endif
