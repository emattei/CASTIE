#ifndef LDMAT_HPP
#define LDMAT_HPP

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>





void setGlobalVarsInCPP_LDmat(std::string t_impute_method,
                               double t_dosage_zerod_cutoff,
                               double t_dosage_zerod_MAC_cutoff,

                               double t_missing_cutoff,
                               double t_maxMAFLimit,

                               double t_min_maf_marker,
                               double t_min_mac_marker,
                               double t_min_info_marker,
                               unsigned int t_max_markers_region);




void LDmatRegionInCPP(
                           std::string t_genoType,     // "PLINK", "BGEN"
                           std::vector<std::string> & t_genoIndex_prev,
                           std::vector<std::string> & t_genoIndex,
                           arma::mat & annoIndicatorMat,
                           std::string t_outputFile,
                           unsigned int t_n,           // sample size
                           bool t_isImputation,
                           std::vector<std::string> & annoStringVec,
                           std::string regionName);


void write_outfile_single_ld_mat(
                        std::vector<std::string> & t_chr_vec,
                        std::vector<std::string> & t_pos_vec,
                        std::vector<std::string> & t_ref_vec,
                        std::vector<std::string> & t_alt_vec,
                        std::vector<std::string> & t_info_vec,
                        std::vector<double> & t_alt_counts_vec,
                        std::vector<double> & t_missing_rate_vec,
                        std::vector<uint32_t> & t_n_vec,
                        std::string t_region_name);


bool openOutfile_single_LDmat(bool isappend);

void closeOutfile_single_LDmat(bool t_commit);
#endif
