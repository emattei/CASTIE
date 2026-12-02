#define ARMA_USE_SUPERLU 1
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <vector>
#include <cstdio>         // std::remove
#include <fstream>
#include <memory>
#include <string.h>
// Currently, omp does not work well, will check it later
// error: SET_VECTOR_ELT() can only be applied to a 'list', not a 'character'
// remove all Rcpp::List to check if it works
#ifdef _OPENMP
#include <omp.h>
#endif

#include "Main.hpp"

#include "PLINK.hpp"
#include "BGEN.hpp"
#include "VCF.hpp"
#include "SAIGE_test.hpp"
#include "UTIL.hpp"
#include "genotype_index.hpp"
#include "CCT.hpp"
#include "GENO_null.hpp"
#include "SKAT_funcs.hpp"


#include <Rcpp.h>
#include <RcppParallel.h>
#include <tbb/concurrent_vector.h>

#include <boost/math/distributions/beta.hpp>
#include <boost/algorithm/string/join.hpp>

// Functions defined in this file, declared ahead of their first use
void set_dup_sample_index(arma::uvec & t_dup_sample_Index);

void setAssocTest_GlobalVarsInCPP(std::string t_impute_method,
                double t_missing_cutoff,
                               double t_min_maf_marker,
                               double t_min_mac_marker,
                               double t_min_info_marker,
                               double t_dosage_zerod_cutoff,
                               double t_dosage_zerod_MAC_cutoff,
			       std::string t_outputFilePrefix,
			        double t_MACCutoffforER);

                               //arma::vec & t_weights_beta,


void setAssocTest_GlobalVarsInCPP_GbyE(
                                arma::mat & t_emat,
                                bool t_isgxe,
				arma::imat & t_isUseSandwichVarianceMat,
                                double t_pval_cutoff_for_gxe,
                                arma::mat & t_XV_gxe,
                                arma::mat & t_XXVX_inv_gxe,
                                arma::mat & t_y_gxe,
                                arma::mat & t_res_gxe,
                                arma::mat & t_mu2_gxe,
                                arma::mat & t_mu_gxe,
                                arma::mat & t_varWeights_gxe,
				bool t_is_permute_e,
				bool t_is_permute_ginge);


void setMarker_GlobalVarsInCPP(
                               bool t_isOutputMoreDetails,
                               int t_marker_chunksize,
			       arma::mat & t_emat,
			       bool t_isgxe
                               );


void setRegion_GlobalVarsInCPP(
                               arma::vec t_max_maf_region,
                               unsigned int t_max_markers_region,
                               double t_MACCutoff_to_CollapseUltraRare,
			       double t_min_gourpmac_for_burdenonly);



void mainMarkerInCPP(
                           std::string & t_genoType,     // "PLINK", "BGEN"
                           std::vector<std::string> t_traitType,
			   std::vector<std::string> & t_genoIndex_prev,
                           std::vector<std::string>  & t_genoIndex,
                           bool & t_isMoreOutput,
                           bool & t_isImputation,
			   bool & t_isFirth);


void unified_get_marker_pval(
                           arma::vec & t_g_vec,
                           bool t_is_only_output_non_zero,
                           arma::uvec & t_index_for_non_zero_vec,
                           arma::uvec & t_index_for_zero_vec,
                           double& t_beta,
                           double& t_se_beta,
                           double& t_pval,
                           double& t_pval_no_spa,
                           double& t_tstat,
			   double& t_gy,
                           double& t_var_t,
                           double t_alt_freq,
                           bool & t_is_spa_converge,
                           arma::vec & t_gtilde,
                           bool & t_is_gtilde,
			   bool  t_is_region,
			   arma::vec & t_p2_vec,
			   bool t_is_condition, 
			   double& t_beta_c,
                           double& t_se_beta_c,
                           double& t_pval_c,
                           double& t_pval_no_spa_c,
                           double& t_tstat_c,
                           double& t_var_t_c,
			   arma::rowvec & t_g1tilde_p_g2tilde_vec,
			    bool & t_is_firth,
			   bool & t_is_firth_converge,
			   bool t_is_er,
			   bool t_isnoadj_cov,
                                bool t_is_sparse_grm); 


void unified_get_marker_pval_gxe(
                           arma::vec & t_g_vec,
                           bool t_is_only_output_non_zero,
                           arma::uvec & t_index_for_non_zero_vec,
                           arma::uvec & t_index_for_zero_vec,
                           double& t_beta,
                           double& t_se_beta,
                           double& t_pval,
                           double& t_pval_no_spa,
                           double& t_tstat,
                           double& t_gy,
                           double& t_var_t,
                           double t_alt_freq,
                           bool & t_is_spa_converge,
                           arma::vec & t_gtilde,
                           bool & t_is_gtilde,
                           bool  t_is_region,
                           arma::vec & t_p2_vec,
                           bool t_is_condition,
                           double& t_beta_c,
                           double& t_se_beta_c,
                           double& t_pval_c,
                           double& t_pval_no_spa_c,
                           double& t_tstat_c,
                           double& t_var_t_c,
                           arma::rowvec & t_g1tilde_p_g2tilde_vec,
                           bool & t_is_firth,
                           bool & t_is_firth_converge,
                           bool t_is_er,
                           bool t_isnoadj_cov,
                           bool t_is_sparse_grm,
			   bool t_issw_v);



Rcpp::List mainRegionInCPP(
                           std::string t_genoType,     // "PLINK", "BGEN"
                           std::vector<std::string> & t_genoIndex_prev,
                           std::vector<std::string> & t_genoIndex,
                           arma::mat & annoIndicatorMat,
			   std::vector<std::string> & t_weightlistvec,
                           arma::vec & maxMAFVec,
                           arma::vec & minMAFVec,
                           std::string t_outputFile,
                           std::string t_traitType,
                           unsigned int t_n,           // sample size
                           arma::mat & P1Mat,            // edited on 2021-08-19: to avoid repeated memory allocation of P1Mat and P2Mat
                           arma::mat & P2Mat,
                           std::string t_regionTestType,
                           bool t_isImputation,
			   arma::mat & t_Beta_param,
                           arma::mat & t_weight,
                           arma::mat & t_weight_cond,
			   bool t_isIncludeNoWeights,
                           bool t_isSingleinGroupTest,
                           bool t_isOutputMarkerList,
                           std::vector<std::string> & annoStringVec,
                           std::string regionName,
			   bool t_isFastTest,
                           bool t_isMoreOutput);

void setPLINKobjInCPP(std::string t_bimFile,
                      std::string t_famFile,
                      std::string t_bedFile,
                      std::vector<std::string> & t_SampleInModel,
                      std::string t_AlleleOrder);



void setBGENobjInCPP(std::string t_bgenFileName,
                     std::string t_bgenFileIndex,
                     std::vector<std::string> & t_SampleInBgen,
                     std::vector<std::string> & t_SampleInModel,
                     std::string t_AlleleOrder);

void setVCFobjInCPP(std::string t_vcfFileName,
            std::string t_vcfFileIndex,
            std::string t_vcfField,
            std::vector<std::string> & t_SampleInModel);


void setSAIGEobjInCPP(arma::mat & t_XVX,
        arma::mat & t_XXVX_inv,
        arma::mat & t_XV,
        arma::mat & t_XVX_inv_XV,
        arma::mat & t_Sigma_iXXSigma_iX,
        arma::mat & t_X,
        arma::mat &  t_S_a,
        arma::mat & t_res,
        arma::mat & t_mu2,
        arma::mat & t_mu,
        arma::mat & t_varRatio_sparse,
        arma::mat & t_varRatio_null,
        arma::mat & t_varRatio_null_noXadj,
        arma::mat & t_varRatio_null_eg,
        arma::mat & t_varRatio_sparse_eg,
        arma::vec & t_cateVarRatioMinMACVecExclude,
        arma::vec & t_cateVarRatioMaxMACVecInclude,
        double t_SPA_Cutoff,
        arma::mat & t_tauvec,
        arma::mat & t_varWeightsvec,
        std::vector<std::string> & t_traitType,
        arma::mat & t_y,
        std::string t_impute_method,
        bool t_flagSparseGRM,
        bool t_isnoadjCov,
        double t_pval_cutoff_for_fastTest,
        bool t_isCondition,
        std::vector<uint32_t> & t_condition_genoIndex,
        bool t_is_Firth_beta,
        double t_pCutoffforFirth,
        arma::mat & t_offset,
        arma::mat & t_resout,
        arma::sp_mat & t_SigmaMat_sp,
        float t_tauVal_sp,
        arma::sp_mat & t_Ilongmat,
        arma::vec & t_I_longl_vec,
        arma::sp_mat & t_Tlongmat,
        arma::vec & t_T_longl_vec,
        bool t_is_EmpSPA,
        arma::mat & t_cumul,
	bool t_is_gxe,
        arma::mat &  t_XV_gxe,
        
	arma::mat &  t_X_gxe,
        arma::mat &  t_XVX_inv_XV_gxe,
        arma::mat &  t_XVX_gxe,
	                arma::mat & t_S_a_gxe,
        arma::mat & t_XXVX_inv_gxe,
        arma::mat & t_y_gxe,
        arma::mat & t_res_gxe,
        arma::mat & t_mu2_gxe,
        arma::mat & t_mu_gxe,
        arma::mat & t_varWeights_gxe
        );



void assign_conditionMarkers_factors(
                           std::string t_genoType,     // "plink", "bgen", "vcf"
                           std::vector<std::string> & t_genoIndex_prev,
                           std::vector<std::string> & t_genoIndex,
                           unsigned int t_n,
                           arma::mat & t_weight_cond,
			   arma::mat & t_Beta_param,
			   bool is_equal_weight_in_groupTest
                           );


void assign_conditionMarkers_factors_binary_region(
                           arma::vec & scalefactor_G2_cond);


void assign_conditionMarkers_factors_binary_region_multiTrait(
                           arma::mat & scalefactor_G2_cond,
			   unsigned int oml);


void set_iterator_inVcf(std::string & variantList);

bool check_Vcf_end();

arma::vec fast_logistf_fit(arma::mat & x,
                arma::vec & y,
                arma::vec & weight,
                arma::vec & offset,
                bool firth,
                arma::uvec & col_fit,
        arma::vec init,
        int maxit,
        int maxstep,
        int maxhs,
        double lconv,
        double gconv,
        double xconv);

Rcpp::List RegionSetUpConditional_binary_InCPP(arma::vec & t_weight_cond);

void closeGenoFile(std::string & t_genoType);

bool openOutfile(std::string t_traitType, bool isappend);


bool openOutfile_singleinGroup(std::string t_traitType, bool t_isImputation, bool isappend, bool t_isMoreOutput);

bool openOutfile_single(std::string t_traitType, bool t_isImputation, bool isappend, bool t_isMoreOutput, bool t_isGbyE);

void closeOutfile_single(bool t_commit);

void write_outfile_single(bool t_is_more_output,
      bool t_is_imputation,
                        bool t_is_condition,
			bool t_is_firth,
                         int t_m_firth,
                         int t_m_firth_converge,
			std::vector<std::string> & t_trait_type, 
                        std::vector<std::string> & t_chr_vec,
                        std::vector<std::string> & t_pos_vec,
                        std::vector<std::string> & t_marker_vec,
                        std::vector<std::string> & t_ref_vec,
                        std::vector<std::string> & t_alt_vec,
                        std::vector<double> & t_alt_counts_vec,
                        std::vector<double> & t_alt_freq_vec,
                        std::vector<double> & t_imputation_info_vec,
                        std::vector<double> & t_missing_rate_vec,
                        std::vector<double> & t_beta_vec,
                        std::vector<double> & t_se_beta_vec,
                        std::vector<double> & t_tstat_vec,
                        std::vector<double> & t_var_t_vec,
                        std::vector<double> & t_pval_vec,
                        std::vector<double> & t_pval_na_vec,
                        std::vector<bool>  & t_is_spa_converge_vec,
                        std::vector<double> & t_beta_c_vec,
                        std::vector<double> & t_se_beta_c_vec,
                        std::vector<double> & t_tstat_c_vec,
                        std::vector<double> & t_var_t_c_vec,
                        std::vector<double> & t_pval_c_vec,
                        std::vector<double> & t_pval_na_c_vec,
                        std::vector<double> & t_af_case_vec,
                        std::vector<double> & t_af_ctrl_vec,
                        std::vector<uint32_t> & t_n_case_vec,
                        std::vector<uint32_t> & t_n_ctrl_vec,
                        std::vector<double>  & t_n_case_hom_vec,
                        std::vector<double>  & t_n_ctrl_het_vec,
                        std::vector<double>  & t_n_case_het_vec,
                        std::vector<double>  & t_n_ctrl_hom_vec,
                        std::vector<uint32_t> & t_n_vec,
   			bool t_is_gby_e,
                        std::vector<std::string> & t_beta_ge_c_str_vec,
                        std::vector<std::string> & t_se_beta_ge_c_str_vec,
                        std::vector<std::string> & t_pval_ge_c_str_vec,
                        std::vector<std::string> & t_pval_no_spa_ge_c_str_vec,
                        std::vector<std::string>  & t_pval_skat_ge_c_vec,
			unsigned int t_itt,
			unsigned int t_nmarkers);






void set_flagSparseGRM_cur_SAIGE(bool t_flagSparseGRM_cur);

void set_flagSparseGRM_cur_SAIGE_org();


void write_outfile_burden(std::string t_region_name,
                        std::vector<std::string>  & t_burden_anno_name_vec,
                        std::vector<std::string> & t_burden_max_maf_name_vec,
                        arma::vec & t_burden_pval_vec,
                        std::vector<double> & t_burden_beta_vec,
                        std::vector<double> & t_burden_se_beta_vec,
                        arma::vec & t_burden_pval_c_vec,
                        std::vector<double> & t_burden_beta_c_vec,
                        std::vector<double> & t_burden_se_beta_c_vec,
                        arma::vec & t_mac_group_vec,
                        arma::vec & t_mac_case_group_vec,
                        arma::vec & t_mac_control_group_vec,
                        arma::vec & t_num_rare_group_vec,
                        arma::vec & t_num_ultra_rare_group_vec,
                        double t_cctpval,
                        double t_cctpval_cond,
			                        unsigned int  t_q_weight,
                        unsigned int t_q_anno,
                        unsigned int t_q_maf,
                        bool t_is_condition,
                        unsigned int t_itt);

void copy_singleInGroup();

void set_variance_ratio(double t_mac, bool t_is_single_variance_ratio, bool t_isno_xadj);

int write_outfile_single_in_group(bool t_is_more_output,
                        bool t_is_imputation,
                        bool t_is_condition,
                        bool t_is_firth,
                         int t_m_firth,
                         int t_m_firth_converge,
                        std::vector<std::string> & t_trait_type,
                        std::vector<std::string> & t_chr_vec,
                        std::vector<std::string> & t_pos_vec,
                        std::vector<std::string> & t_marker_vec,
                        std::vector<std::string> & t_ref_vec,
                        std::vector<std::string> & t_alt_vec,
                        std::vector<double> & t_alt_counts_vec,
                        std::vector<double> & t_alt_freq_vec,
                        std::vector<double> & t_imputation_info_vec,
                        std::vector<double> & t_missing_rate_vec,
                        std::vector<double> & t_beta_vec,
                        std::vector<double> & t_se_beta_vec,
                        std::vector<double> & t_tstat_vec,
                        std::vector<double> & t_var_t_vec,
                        std::vector<double> & t_pval_vec,
                        std::vector<double> & t_pval_na_vec,
                        std::vector<bool>  & t_is_spa_converge_vec,
                        std::vector<double> & t_beta_c_vec,
                        std::vector<double> & t_se_beta_c_vec,
                        std::vector<double> & t_tstat_c_vec,
                        std::vector<double> & t_var_t_c_vec,
                        std::vector<double> & t_pval_c_vec,
                        std::vector<double> & t_pval_na_c_vec,
                        std::vector<double> & t_af_case_vec,
                        std::vector<double> & t_af_ctrl_vec,
                        std::vector<uint32_t> & t_n_case_vec,
                        std::vector<uint32_t> & t_n_ctrl_vec,
                        std::vector<double>  & t_n_case_hom_vec,
                        std::vector<double>  & t_n_ctrl_het_vec,
                        std::vector<double>  & t_n_case_het_vec,
                        std::vector<double>  & t_n_ctrl_hom_vec,
                        std::vector<uint32_t> & t_n_vec,
			std::ofstream & t_out_file_single_in_group,
			unsigned int t_itt,
			unsigned int t_nmarkers);

uint32_t Unified_getSampleSizeinGeno(std::string & t_genoType);
uint32_t Unified_getSampleSizeinAnalysis(std::string & t_genoType);


void setupSparseGRM_new(arma::sp_mat & t_spGRM);

void set_I_longl_mat(arma::sp_mat & t_Ilongmat, arma::vec & t_I_longl_vec);

void set_T_longl_mat(arma::sp_mat & t_Tlongmat, arma::vec & t_T_longl_vec);

arma::fvec getCrossprodMatAndKin(arma::fcolvec& bVec, bool LOCO);

arma::fcolvec getCrossprod_multiV(arma::fcolvec& bVec, arma::fvec& wVec, arma::fvec& tauVec, bool LOCO);

arma::fvec getDiagOfSigma_multiV(arma::fvec& wVec, arma::fvec& tauVec, bool LOCO);

void gen_sp_Sigma_multiV(arma::fvec& wVec,  arma::fvec& tauVec);

arma::fvec getPCG1ofSigmaAndVector_multiV(arma::fvec& wVec,  arma::fvec& tauVec, arma::fvec& bVec, int maxiterPCG, float tolPCG, bool LOCO);


void set_seed(unsigned int seed);

void set_permute_ginge_indices(std::vector<std::string> sample_ids);

void set_permute_ginge_indices_direct(arma::ivec indices);

Rcpp::NumericVector nb(int n);

void setStartEndIndex(int startIndex, int endIndex, int chromIndex);

void setStartEndIndexVec( arma::ivec & startIndex_vec,  arma::ivec & endIndex_vec);

float calCV(arma::fvec& xVec);

arma::fmat getSigma_X_multiV(arma::fvec& wVec, arma::fvec& tauVec,arma::fmat& Xmat, int maxiterPCG, float tolPCG, bool LOCO);

arma::fvec  getSigma_G_multiV(arma::fvec& wVec, arma::fvec& tauVec,arma::fvec& Gvec, int maxiterPCG, float tolPCG, bool LOCO);

Rcpp::List fitglmmaiRPCG_multiV(arma::fvec& Yvec, arma::fmat& Xmat, arma::fvec &wVec,  arma::fvec & tauVec, arma::ivec & fixtauVec, arma::fvec& Sigma_iY, arma::fmat & Sigma_iX, arma::fmat & cov,
int nrun, int maxiterPCG, float tolPCG, float tol, float traceCVcutoff, bool LOCO);

arma::fvec getMeanDiagofKmat(bool LOCO);

arma::ivec updatefixrhoidx0(arma::fvec & t_tau0_vec, float t_tol);

arma::ivec tau_update_value(arma::fvec & t_tau0_vec);

Rcpp::List getAIScore_multiV(arma::fvec& Yvec, arma::fmat& Xmat, arma::fvec& wVec,  arma::fvec& tauVec, arma::ivec & fixtauVec,
arma::fvec& Sigma_iY, arma::fmat & Sigma_iX, arma::fmat & cov,
int nrun, int maxiterPCG, float tolPCG, float traceCVcutoff, bool LOCO);


arma::fvec GetTrace_multiV(arma::fmat Sigma_iX, arma::fmat& Xmat, arma::fvec& wVec, arma::fvec& tauVec, arma::ivec & fixtauVec, arma::fmat& cov1,  int nrun, int maxiterPCG, float tolPCG, float traceCVcutoff, bool LOCO);


Rcpp::List getCoefficients_multiV(arma::fvec& Yvec, arma::fmat& Xmat, arma::fvec& wVec,  arma::fvec& tauVec, int maxiterPCG, float tolPCG, bool LOCO);


void setminMAC_VarianceRatio(float t_minMACVarRatio, float t_maxMACVarRatio, bool t_isVarianceRatioinGeno);


arma::fvec get_GRMdiagVec();


void setminMAFforGRM(float minMAFforGRM);


void setmaxMissingRateforGRM(float maxMissingforGRM);


void set_Diagof_StdGeno_LOCO();


arma::fvec get_DiagofKin();

arma::fvec parallelCrossProd_usingSubMarker(arma::fcolvec & bVec);

arma::fvec getCrossprodMatAndKin_usingSubMarker(arma::fcolvec& bVec);

float parallelInnerProduct(std::vector<float> &x, std::vector<float> &y);

Rcpp::List createSparseKin(arma::fvec& markerIndexVec, float relatednessCutoff, arma::fvec& wVec,  arma::fvec& tauVec);


Rcpp::List refineKin(float relatednessCutoff);

arma::fmat getColfromStdGenoMultiMarkersMat(arma::uvec & a);

int getNColStdGenoMultiMarkersMat();

int getNRowStdGenoMultiMarkersMat();

void setSubMarkerIndex(arma::ivec &subMarkerIndexRandom);

void setRelatednessCutoff(float a);

double innerProduct(Rcpp::NumericVector x, Rcpp::NumericVector y) ;

arma::fvec getDiagOfSigma_noV(arma::fvec& wVec, arma::fvec& tauVec, bool LOCO);

arma::fcolvec getCrossprod_noV(arma::fcolvec& bVec, arma::fvec& wVec, arma::fvec& tauVec, bool LOCO);

arma::fvec getPCG1ofSigmaAndVector_noV(arma::fvec& wVec,  arma::fvec& tauVec, arma::fvec& bVec, int maxiterPCG, float tolPCG, bool LOCO);

arma::fvec  getSigma_G_noV(arma::fvec& wVec, arma::fvec& tauVec,arma::fvec& Gvec, int maxiterPCG, float tolPCG, bool LOCO);


void set_useGRMtoFitNULL(bool useGRMtoFitNULL);

void set_isSparseGRM(bool t_isSparseGRM);

void set_store_sigma(bool isstoreSigma);

void set_num_Kmat(int t_num_Kmat);

int get_numofV();

arma::umat set_covarianceidx_Mat();

//void set_Vmat_vec_longlVar();

void closeGenoFile_plink();

int gettotalMarker();

arma::fvec getAlleleFreqVec();

arma::ivec getMACVec();

arma::ivec getMACVec_forVarRatio();

arma::ivec getIndexVec_forVarRatio();

bool getIsVarRatioGeno();

arma::ivec getSubMarkerIndex();

std::vector<bool> getQCdMarkerIndex();

int getSubMarkerNum();

void init_kin_value_vec_final(int t_ni);

int getNnomissingOut();

int getMsub_MAFge_minMAFtoConstructGRM();

int getMsub_MAFge_minMAFtoConstructGRM_singleChr();

void Get_MultiMarkersBySample_StdGeno_Mat();

void Get_MultiMarkersBySample_StdGeno(arma::fvec& markerIndexVec, std::vector<float> &stdGenoMultiMarkers);


arma::fvec parallelCrossProd(arma::fcolvec & bVec);

float innerProductFun(std::vector<float> &x, std::vector<float> & y);

arma::fvec parallelCrossProd_full(arma::fcolvec & bVec, int & markerNum);

arma::fvec parallelCrossProd_LOCO(arma::fcolvec & bVec);

void printComb(int N);

void findIndiceRelatedSample();

void parallelcalsparseGRM(arma::fvec &GRMvec);

void  parallelsumTwoVec(arma::fvec &x);

void setgenoNULL();

void setgeno(std::string bedfile, std::string bimfile, std::string famfile, std::vector<int> & subSampleInGeno, std::vector<bool> & indicatorGenoSamplesWithPheno, float memoryChunk, bool isDiagofKinSetAsOne);

arma::ivec Get_OneSNP_Geno(int SNPIdx);

arma::ivec Get_OneSNP_Geno_forVarRatio(int SNPIdx);

arma::fvec Get_OneSNP_StdGeno(int SNPIdx);

arma::fvec  getSigma_G_V(arma::fvec& wVec, float tauVal, float tauVal0, arma::fvec& Gvec, int maxiterPCG, float tolPCG);

arma::fvec getPCG1ofSigmaAndVector_V(arma::fvec& wVec,  float tauVal, float tauVal0, arma::fvec& bVec, int maxiterPCG, float tolPCG);

arma::fcolvec getCrossprod_V(arma::fcolvec& bVec, arma::fvec& wVec, float tauVal, float tauVal0);

arma::fvec getDiagOfSigma_V(arma::fvec& wVec, float tauVal, float tauVal0);

void set_T_longl_mat_SAIGEtest(arma::sp_mat & t_Tlongmat, arma::vec & t_T_longl_vec);

void set_I_longl_mat_SAIGEtest(arma::sp_mat & t_Ilongmat, arma::vec & t_I_longl_vec);

void  get_index_in_another_vector(std::vector<uint> & t_nonzero_ind_orig, arma::uvec & t_dup_ind, arma::uvec &  t_nonzero_ind_new_arma);

arma::sp_fmat get_sp_Sigma_to_R();

std::string join(std::vector<std::string> const &t_strings, std::string t_delim);

Rcpp::List get_skat_pvalue_rcpp(arma::vec & t_score, arma::mat &  t_phi, arma::vec & t_r_corr);



void mainMarkerInCPP_multi(
                           std::string & t_genoType,     // "PLINK", "BGEN"
                           std::vector<std::string> & t_traitType,
                           std::vector<std::string> & t_genoIndex_prev,
                           std::vector<std::string> & t_genoIndex,
                           bool & t_isMoreOutput,
                           bool & t_isImputation,
                           bool & t_isFirth);

Rcpp::List  getOneMarkerID_VCF(
                               std::string & t_ref,       // REF allele
                               std::string & t_alt,       // ALT allele (should probably be minor allele, otherwise, computation time will increase)
                               std::string & t_marker,    // marker ID extracted from genotype file
                               uint32_t & t_pd,           // base position
                               std::string & t_chr       // chromosome
                               );
void assign_g_outputFilePrefixSingle( std::string t_outputFilePrefixSingle);

void assign_g_outputFilePrefix( std::string t_outputFilePrefix);

void assign_g_outputFilePrefix0( std::string t_outputFilePrefix);

void removeOutfile_singleinGroup_temp();

void removeOutfile_inGroup();

void removeOutfile_inSingle();

void addNewKat( arma::sp_mat & t_Kmat);

arma::sp_fmat gettI_Sigma_I_multiV(arma::fvec& wVec, arma::fvec& tauVec, int maxiterPCG, float tolPCG, bool LOCO);

arma::fcolvec getCrossprod_multiV_eMat(arma::fcolvec& bVec, arma::fvec& wVec, arma::fvec& tauVec, bool LOCO);

arma::fvec getCrossprodMatAndKin_eMat(arma::fcolvec& bVec, bool LOCO);

arma::fvec getCrossprodMatAndKin_eMat_Imat(arma::fcolvec& bVec, bool LOCO);

arma::fvec getCrossprodMatAndI_eMat(arma::fcolvec& bVec, bool LOCO);

arma::fvec getCrossprodMatAndI_eMat_Imat(arma::fcolvec& bVec, bool LOCO);

arma::fvec getDiagOfSigma_multiV_eMat(arma::fvec& wVec, arma::fvec& tauVec, bool LOCO);

arma::fvec getprod_eMat(arma::fvec& bVec);

Rcpp::List fitglmmaiRPCG_multiV_eMat(arma::fvec& Yvec, arma::fmat& Xmat, arma::fvec &wVec,  arma::fvec & tauVec, arma::ivec & fixtauVec, arma::fvec& Sigma_iY, arma::fmat & Sigma_iX, arma::fmat & cov,
int nrun, int maxiterPCG, float tolPCG, float tol, float traceCVcutoff, bool LOCO);

Rcpp::List getAIScore_multiV_eMat(arma::fvec& Yvec, arma::fmat& Xmat, arma::fvec& wVec,  arma::fvec& tauVec, arma::ivec & fixtauVec,
arma::fvec& Sigma_iY, arma::fmat & Sigma_iX, arma::fmat & cov,
int nrun, int maxiterPCG, float tolPCG, float traceCVcutoff, bool LOCO);

arma::fvec GetTrace_multiV_eMat(arma::fmat Sigma_iX, arma::fmat& Xmat, arma::fvec& wVec, arma::fvec& tauVec, arma::ivec & fixtauVec, arma::fmat& cov1,  int nrun, int maxiterPCG, float tolPCG, float traceCVcutoff, bool LOCO);

void set_g_omp_num_threads(unsigned int t_omp_num_threads);

arma::fvec getprodImatImattbVec(arma::fvec & bVec);


// global objects for different genotype formats

static std::unique_ptr<plink::PlinkClass> g_plink_obj;
static std::unique_ptr<bgen::BgenClass> g_bgen_obj;
static std::unique_ptr<vcf::VcfClass> g_vcf_obj;

// The only place that reads the format string R passes; the reader functions switch on the result.
enum class GenoFormat { plink, bgen, vcf };
static GenoFormat geno_format(const std::string & t_geno_type){
  if(t_geno_type == "plink") return GenoFormat::plink;
  if(t_geno_type == "bgen") return GenoFormat::bgen;
  if(t_geno_type == "vcf") return GenoFormat::vcf;
  throw std::invalid_argument("Unknown genotype format '" + t_geno_type + "'");
}
static saige::SAIGEClass* g_saige_obj = NULL;
static null_geno::NullGenoClass* g_null_geno_obj = NULL;
//single, SAIGE
//Region, SAIGE-GENE+
//Step 1: NULL model
//


//Step 1
bool g_is_use_sparse_sigma_for_model_fitting = false;
std::vector<arma::sp_fmat> g_kmat_vec;
arma::sp_fmat g_i_longl_mat;
arma::sp_fmat g_i_longl_mat_t;
arma::sp_fmat g_t_longl_mat;
arma::uvec g_i_longl_vec;
arma::uvec g_i_start_indices;
arma::fvec g_t_longl_vec;
arma::sp_fmat g_sp_grm;
arma::sp_fmat g_sp_sigma;
arma::sp_fmat g_sp_sigma_no_v;
arma::sp_fmat g_sp_sigma_v;
bool g_is_sparse_grm;
bool g_is_store_sigma;
int g_num_kmat;
bool g_is_grm;
bool g_use_pcg = false;
arma::umat g_covariance_idx_mat;
arma::uvec g_covariance_idx_mat_col1;
arma::uvec g_covariance_idx_mat_col2;
arma::uvec g_covariance_idx_mat_col3;
arma::uvec g_covariance_idx_mat_notcol1;
arma::fmat g_e_mat;
bool g_per_context_tau = false;  // tau = (tau0, tau1, one slope tau per E column)
bool g_exact_trace = false;     // GetTrace_multiV_eMat: exact donor-block traces instead of random vectors
bool g_active_set_ai = false;    // AI step: components at 0 with a negative score stay at 0 (see aiStep)
arma::fvec  g_eet_eigenval_vec;
arma::fvec g_eet_diag_vec;
arma::fmat g_eet_eigenvec_mat;
arma::fmat g_eet_sqrt_eigen_mat;

arma::fvec g_r_eet_diag_vec;
unsigned int g_omp_num_threads;
//arma::fvec g_var_weights;



//Step 2
// global variables for analysis
std::string g_impute_method;      // "mean", "minor", or "drop", //drop is not allowed
double g_missing_rate_cutoff;
//unsigned int g_omp_num_threads;
double g_marker_min_maf_cutoff;
double g_marker_min_mac_cutoff;
double g_region_min_mac_cutoff;    // for Rare Variants (RVs) whose MAC < this value, we aggregate these variants like SAIGE-GENE+ 
double g_marker_min_info_cutoff;
arma::vec g_region_max_maf_cutoff;
double g_min_gourpmac_for_burdenonly;
double g_max_maf_limit;
unsigned int g_region_max_markers_cutoff;   // maximal number of markers in one chunk, only used for region-based analysis to reduce memory usage
bool g_is_output_more_details;
int g_marker_chunksize;

std::string g_method_to_collapse_ultra_rare;
double g_dosage_cutoff_for_ultra_rare_presence;

double g_dosage_zerod_mac_cutoff;
double g_dosage_zerod_cutoff;
bool g_marker_test_end = false;

//arma::vec g_weights_beta(2);

bool  g_is_firth_beta;
double g_p_cutoff_for_firth;
double g_mac_cutoff_for_er;

arma::uvec g_dup_sample_index;
int g_n_unique = 0;

//std::ofstream OutFile;
//std::ofstream OutFile_singleInGroup;
//std::ofstream OutFile_single;
//std::ofstream OutFile_singleInGroup_temp;
// one stream per trait for each output file
OutfileSet g_single_outfiles;
OutfileSet g_region_outfiles;
OutfileSet g_single_in_group_outfiles;
OutfileSet g_single_in_group_temp_outfiles;


std::string g_output_file_prefix0;
std::string g_output_file_prefix_group;
std::string g_output_file_prefix_single_in_group;
std::string g_output_file_prefix_single_in_group_temp;
std::string g_output_file_prefix_single;

arma::mat g_emat;
arma::fmat g_emat_f;
bool g_isgxe;
double g_pval_cutoff_for_gxe;
arma::imat g_isswemat;

bool g_is_permute_e;
bool g_is_permute_ginge;
arma::uvec g_permute_ginge_indices;
arma::uvec g_permute_e_indices;
std::vector<std::string> g_permute_sample_ids;

// [[Rcpp::export]]
void setAssocTest_GlobalVarsInCPP(std::string t_impute_method,
		double t_missing_cutoff,
                               double t_min_maf_marker,
                               double t_min_mac_marker,
                               double t_min_info_marker,
			       double t_dosage_zerod_cutoff,
                               double t_dosage_zerod_MAC_cutoff,
			       std::string t_outputFilePrefix,
			       double t_MACCutoffforER)
{
			       //arma::vec & t_weights_beta, 
  g_impute_method = t_impute_method;
  g_missing_rate_cutoff = t_missing_cutoff;
  g_marker_min_maf_cutoff = t_min_maf_marker;
  g_marker_min_mac_cutoff = t_min_mac_marker;
  g_marker_min_info_cutoff = t_min_info_marker;
  g_dosage_zerod_cutoff = t_dosage_zerod_cutoff;
  g_dosage_zerod_mac_cutoff = t_dosage_zerod_MAC_cutoff;
  //g_weights_beta = t_weights_beta;
  g_output_file_prefix_group = t_outputFilePrefix;
  g_output_file_prefix_single_in_group = t_outputFilePrefix + ".singleAssoc.txt";
  g_output_file_prefix_single_in_group_temp = t_outputFilePrefix + ".singleAssoc.txt_temp";
  g_output_file_prefix_single = t_outputFilePrefix;
  g_mac_cutoff_for_er = t_MACCutoffforER;
}


// Enable model-based (closed-form Sigma) conditioning of the GxE score on the
// marginal G score. t_X_cell_gxe: cell-level design, traits stacked by rows;
// t_W_gxe: null-model working weights, one column per trait.
// [[Rcpp::export]]
void setGxEModelCondInCPP(arma::mat & t_X_cell_gxe,
                          arma::mat & t_W_gxe,
                          bool t_enable,
                          bool t_donor_engine)
{
	g_saige_obj->set_gxe_modelcond(t_X_cell_gxe, t_W_gxe, t_enable, t_donor_engine);
}


// [[Rcpp::export]]
void setAssocTest_GlobalVarsInCPP_GbyE(
                                arma::mat & t_emat,
                                bool t_isgxe, 
                                arma::imat & t_isUseSandwichVarianceMat,
				double t_pval_cutoff_for_gxe,
                                arma::mat & t_XV_gxe,
                                arma::mat & t_XXVX_inv_gxe,
                                arma::mat & t_y_gxe,
                                arma::mat & t_res_gxe,
                                arma::mat & t_mu2_gxe,
                                arma::mat & t_mu_gxe,
                                arma::mat & t_varWeights_gxe,
				bool t_is_permute_e,
				bool t_is_permute_ginge)
{
	//g_emat_f=t_emat;
	g_emat=t_emat;
	g_isswemat = t_isUseSandwichVarianceMat;
	//g_emat = arma::conv_to< arma::mat >::from(g_emat_f);
	g_isgxe=t_isgxe;
	g_pval_cutoff_for_gxe = t_pval_cutoff_for_gxe;
	g_is_permute_e = t_is_permute_e;
	g_is_permute_ginge = t_is_permute_ginge;
	
	// Reset permutation indices when new permutation parameters are set
	// This ensures clean state for each new analysis
	if(!g_is_permute_ginge){
		g_permute_ginge_indices.reset(); // Clear any previous custom indices
	}
	//ptr_gSAIGEobj->m_XV_gxe_mt = t_XV_gxe;
	//ptr_gSAIGEobj->m_XXVX_inv_gxe_mt = t_XXVX_inv_gxe;
	//ptr_gSAIGEobj->m_y_gxe_mt = t_y_gxe;
	//ptr_gSAIGEobj->m_res_gxe_mt = t_res_gxe;
	//ptr_gSAIGEobj->m_mu2_gxe_mt = t_mu2_gxe;
	//ptr_gSAIGEobj->m_mu_gxe_mt = t_mu_gxe;
	//ptr_gSAIGEobj->m_varWeights_gxe_mt = t_varWeights_gxe;
	if(g_is_permute_ginge){
		// Check if custom permutation indices have been set directly via R
		if(g_permute_ginge_indices.n_elem > 0){
			std::cout << "Using pre-set custom permutation indices" << std::endl;
			// Verify that the indices match the expected sample size
			if(g_permute_ginge_indices.n_elem != (g_saige_obj->m_i_longl_mat).n_cols){
				std::cout << "WARNING: Custom permutation indices size (" << g_permute_ginge_indices.n_elem 
				          << ") does not match sample size (" << (g_saige_obj->m_i_longl_mat).n_cols << ")" << std::endl;
			}
		} else if(!g_permute_sample_ids.empty()){
			std::cout << "Using custom permutation order from FAM file" << std::endl;
			// Custom permutation indices will be set later when we have access to sample IDs
			// For now, initialize with identity indices
			int n_samples = (g_saige_obj->m_i_longl_mat).n_cols;
			g_permute_ginge_indices = arma::linspace<arma::uvec>(0, n_samples-1, n_samples);
		} else {
			std::cout << "Using random permutation for G×E" << std::endl;
			g_permute_ginge_indices = arma::randperm((g_saige_obj->m_i_longl_mat).n_cols);  // Get random indices
		}
	}

	if(g_is_permute_e){
		g_permute_e_indices = arma::randperm(g_emat.n_rows);
	}
	if(g_is_permute_ginge && g_is_permute_e){
		std::cerr << "G and cell contexts can't be permuted simutaneously" << std::endl;
	}
}


// [[Rcpp::export]]
void setMarker_GlobalVarsInCPP(
			       bool t_isOutputMoreDetails,
			       int t_marker_chunksize
			       )

{
  g_is_output_more_details = t_isOutputMoreDetails;
  g_marker_chunksize = t_marker_chunksize;
}


// [[Rcpp::export]]
void set_usePCG(bool usePCG) {
    g_use_pcg = usePCG;
}


//double t_DosageCutoff_for_UltraRarePresence,
			       //std::string t_method_to_CollapseUltraRare,

  //g_method_to_CollapseUltraRare = t_method_to_CollapseUltraRare;
  //g_DosageCutoff_for_UltraRarePresence = t_DosageCutoff_for_UltraRarePresence;
// [[Rcpp::export]]
void setRegion_GlobalVarsInCPP(
                               arma::vec t_max_maf_region,
                               unsigned int t_max_markers_region,
			       double t_MACCutoff_to_CollapseUltraRare, 
			       double t_min_gourpmac_for_burdenonly)
{
  g_region_max_maf_cutoff = t_max_maf_region;
  g_max_maf_limit = g_region_max_maf_cutoff.max();
  g_region_max_markers_cutoff = t_max_markers_region;
  g_region_min_mac_cutoff = t_MACCutoff_to_CollapseUltraRare;
  g_min_gourpmac_for_burdenonly = t_min_gourpmac_for_burdenonly;
}





//////// ---------- Main function for marker-level analysis --------- ////////////
                           //std::vector<uint32_t> & t_genoIndex,

// [[Rcpp::export]]
void mainMarkerInCPP(
                           std::string & t_genoType,     // "PLINK", "BGEN"
			   std::vector<std::string> & t_traitType,
			   std::vector<std::string> & t_genoIndex_prev,
			   std::vector<std::string> & t_genoIndex,
			   bool & t_isMoreOutput,
			   bool & t_isImputation,
			   bool & t_isFirth) 
{

  int q = (t_genoIndex.size()) * (t_traitType.size());  // number of markers
  unsigned int ne = (g_emat.n_cols)/(t_traitType.size());
  // set up output
  std::vector<std::string> marker_vec(q);  // marker IDs
  std::vector<std::string> chr_vec(q);  // marker IDs
  std::vector<std::string> pos_vec(q);  // marker IDs
  std::vector<std::string> ref_vec(q);  // marker IDs
  std::vector<std::string> alt_vec(q);  // marker IDs
  std::vector<std::string> info_vec(q);    // marker information: CHR:POS:REF:ALT
  std::vector<double> alt_freq_vec(q);      // allele frequencies of ALT allele, this is not always < 0.5.
  std::vector<double> alt_counts_vec(q);    // allele counts of ALT allele.
  std::vector<double> imputation_info_vec(q);    // imputation info of ALT allele.
  std::vector<double> missing_rate_vec(q);  
  std::vector<double> beta_vec(q, arma::datum::nan);         // beta value for ALT allele
  std::vector<double> se_beta_vec(q, arma::datum::nan);       
  std::vector<double> pval_vec(q, arma::datum::nan);
  std::vector<double> tstat_vec(q, arma::datum::nan);
  std::vector<double> var_t_vec(q, arma::datum::nan);
  std::vector<double> pval_na_vec(q, arma::datum::nan);

  bool is_condition = g_saige_obj->m_is_condition;
  //if(isCondition){
  std::vector<double> beta_c_vec(q, arma::datum::nan);         // beta value for ALT allele
  std::vector<double> se_beta_c_vec(q, arma::datum::nan);
  std::vector<double> pval_c_vec(q, arma::datum::nan);
  std::vector<double> tstat_c_vec(q, arma::datum::nan);
  std::vector<double> var_t_c_vec(q, arma::datum::nan);
  std::vector<double> pval_na_c_vec(q, arma::datum::nan);
  //}

  std::vector<std::string> beta_ge_c_str_vec(q, "NA");         // beta value for ALT allele
  std::vector<std::string> se_beta_ge_c_str_vec(q, "NA");
  std::vector<std::string> pval_ge_c_str_vec(q, "NA");
  std::vector<std::string> pval_no_spa_ge_c_str_vec(q, "NA"); 
  std::vector<double> pval_skato_ge_c_vec(q, arma::datum::nan);
  std::vector<std::string> pval_skat_ge_c_vec(q, "NA");
  //std::vector<std::string> Tstat_ge_cStrVec(q, arma::datum::nan);
  //std::vector<std::string> varT_ge_cStrVec(q, arma::datum::nan);
  
  arma::rowvec g1tilde_p_g2tilde_vec(g_saige_obj->m_num_marker_cond);

  std::vector<bool>  is_spa_converge_vec(q);
  std::vector<double>  af_case_vec(q);
  std::vector<double>  af_ctrl_vec(q);
  std::vector<uint32_t>  n_case_vec(q);
  std::vector<uint32_t>  n_ctrl_vec(q);
  std::vector<double>  n_case_hom_vec(q);
  std::vector<double>  n_ctrl_het_vec(q);
  std::vector<double>  n_case_het_vec(q);
  std::vector<double>  n_ctrl_hom_vec(q);
  std::vector<uint32_t>  n_vec(q);
  std::vector<uint> index_zero_vec;
  std::vector<uint> index_non_zero_vec;
  std::vector<uint> index_for_missing;
  int n = g_saige_obj->m_n;
	  
  if(g_n_unique > 0){
    n = g_n_unique;
  }	  

 //std::cout << "n " << n << std::endl;

  arma::vec t_g_vec(n);
  arma::vec gtilde_vec(n);
  arma::vec t_p2_vec;
  
  //if(ptr_gSAIGEobj->m_isFastTest){
//    ptr_gSAIGEobj->set_flagSparseGRM_cur(false);
  //}else{
  //  ptr_gSAIGEobj->set_flagSparseGRM_cur(true);
    //ptr_gSAIGEobj->set_flagSparseGRM_cur(ptr_gSAIGEobj->m_flagSparseGRM); 
  //}


  bool has_var_ratio = true;;
  bool is_single_variance_ratio = true;

  if(g_saige_obj->m_var_ratio_null_mt.n_rows == 1){
	is_single_variance_ratio = true;
  }else{		
	is_single_variance_ratio = false;
  }


  int m_firth = 0;
  int m_firth_converge = 0;

  for(int i = 0; i < t_genoIndex.size(); i++){
    //std::cout << "i " << i << std::endl;
    if((i+1) % g_marker_chunksize == 0){
      std::cout << "Completed " << (i+1) << "/" << t_genoIndex.size() << " markers in the chunk." << std::endl;
    }
    // information of marker
    double alt_freq, alt_counts, missing_rate, impute_info, af_case, af_ctrl, n_case_hom, n_ctrl_het, n_case_het, n_ctrl_hom; 
    std::string chr, ref, alt, marker;
    uint32_t pd, n_case, n_ctrl, N;

    //free(end);

    bool flip = false;
    uint64_t g_index, g_index_prev;
    parse_genotype_indices(t_genoType, t_genoIndex_prev, t_genoIndex, i, g_index_prev, g_index);

    //Main.cpp
    //PLINK or BGEN 
    //uint32_t gIndex_temp = gIndex; 
    bool is_output_index_for_missing = true;
    bool is_only_output_non_zero = false; 
   
    //clear vectors
    index_zero_vec.clear();
    index_non_zero_vec.clear();
    index_for_missing.clear();
   
    bool is_read_marker = unified_get_one_marker(t_genoType, g_index_prev, g_index, ref, alt, marker, pd, chr, alt_freq, alt_counts, missing_rate, impute_info,
                                          is_output_index_for_missing, // bool t_isOutputIndexForMissing,
                                          index_for_missing,
                                          is_only_output_non_zero, // bool t_isOnlyOutputNonZero,
                                          index_non_zero_vec, t_g_vec, t_isImputation);
   //arma::vec timeoutput2 = getTime();   
   //printTime(timeoutput1, timeoutput2, "Unified_getOneMarker"); 
//
   if(!is_read_marker){
      //std::cout << "isReadMarker " << isReadMarker << std::endl;
      g_marker_test_end = true;
      bool is_end_file = check_Vcf_end();
      break;
    }


    std::string pds = std::to_string(pd); 
    std::string info = chr+":"+pds+":"+ref+":"+alt;

   for(int i_mt0 = 0; i_mt0 < t_traitType.size(); i_mt0++){
     int j_mt0 = i_mt0*t_genoIndex.size()+i;
     chr_vec.at(j_mt0) = chr;
     pos_vec.at(j_mt0) = pds;
     ref_vec.at(j_mt0) = ref;
     alt_vec.at(j_mt0) = alt; 
     marker_vec.at(j_mt0) = marker;               // marker IDs
     info_vec.at(j_mt0) = info;    // marker information: CHR:POS:REF:ALT
     alt_freq_vec.at(j_mt0) = alt_freq;         // allele frequencies of ALT allele, this is not always < 0.5.
     missing_rate_vec.at(j_mt0) = missing_rate;
     imputation_info_vec.at(j_mt0) = impute_info;
   }
  
    // MAF and MAC are for Quality Control (QC)
    double maf = std::min(alt_freq, 1 - alt_freq);
    int n_g = t_g_vec.n_elem;
    double mac = maf * n * (1 - missing_rate) *2;
   
   /*
   std::cout << "MAC " << MAC << std::endl;
   std::cout << "MAF " << MAF << std::endl;
   std::cout << "n " << n << std::endl;
   std::cout << "nG " << nG << std::endl;
 
    
   std::cout << "missingRate " << missingRate << std::endl;
   std::cout << "MAF " << MAF << std::endl;
   std::cout << "MAC " << MAC << std::endl;
   std::cout << "altFreq " << altFreq << std::endl;
   std::cout << "n " << n << std::endl;
   */


    // Quality Control (QC) based on missing rate, MAF, and MAC
    if((missing_rate > g_missing_rate_cutoff) || (maf < g_marker_min_maf_cutoff) || (mac < g_marker_min_mac_cutoff || impute_info < g_marker_min_info_cutoff)){
      continue;
    }else{

      // Check UTIL.cpp
      //arma::vec timeoutput3 = getTime();
      index_zero_vec.clear();
      index_non_zero_vec.clear();


      flip = impute_geno_and_flip(t_g_vec, alt_freq, alt_counts,index_for_missing, g_impute_method, g_dosage_zerod_cutoff, g_dosage_zerod_mac_cutoff, mac, index_zero_vec, index_non_zero_vec);
   
    arma::uvec index_zero_vec_arma, index_non_zero_vec_arma;
    //std::cout << "g_n_unique " << g_n_unique << std::endl;
    index_zero_vec_arma = arma::conv_to<arma::uvec>::from(index_zero_vec);
    index_non_zero_vec_arma = arma::conv_to<arma::uvec>::from(index_non_zero_vec);
     //arma::vec timeoutput4 = getTime();
     //printTime(timeoutput3, timeoutput4, "imputeGenoAndFlip");
   for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
     int j_mt = i_mt*t_genoIndex.size()+i;
     alt_freq_vec.at(j_mt) = alt_freq;         // allele frequencies of ALT allele, this is not always < 0.5.
     alt_counts_vec.at(j_mt) = alt_counts;         // allele frequencies of ALT allele, this is not always < 0.5.
//}    
     mac = std::min(alt_counts, 2*n-alt_counts);
    
   /* 
    std::cout << "MAC " << MAC << std::endl; 
    std::cout << "altCounts " << altCounts << std::endl; 
   //std::cout << "altFreq after flip " << altFreq << std::endl; 
   //std::cout << "info " << info << std::endl;
   std::cout << "flip " << flip << std::endl; 
  */

    // analysis results for single-marker
    double beta, se_beta, pval, pval_no_spa, tstat, var_t, gy;
    double beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c;

    bool is_spa_converge, is_gtilde, is_firth, is_firth_converge;
    //arma::vec t_P2Vec;
    //arma::vec t_P2Vec;
 /*
    arma::vec t_GVec0, t_GVec_cell;
    double altFreq_new, altCounts_new; 
    
    if(g_n_unique == 0){
      t_GVec0 = t_GVec;
    }else{
      //t_GVec0 = t_GVec.elem(g_dup_sample_Index);
      //t_GVec.set_size(t_GVec0.n_elem);
      //t_GVec = t_GVec0;
      t_GVec_cell = g_I_longl_mat * t_GVec;
      t_GVec0 = t_GVec;
      //indexZeroVec_arma = arma::find(t_GVec0 == 0.0);
      //indexNonZeroVec_arma = arma::find(t_GVec0 > 0.0);
      altCounts_new = arma::sum(t_GVec_cell);
      altFreq_new = arma::mean(t_GVec_cell) /2 ;
      //std::cout << "altCounts_new " << altCounts_new << std::endl;
      //
      //
      //get_indexinAnotherVector(indexNonZeroVec, g_dup_sample_Index,indexNonZeroVec_arma);
      //get_indexinAnotherVector(indexZeroVec, g_dup_sample_Index,indexZeroVec_arma);
      //std::cout << "indexNonZeroVec_arma.n_elem " << indexNonZeroVec_arma.n_elem << std::endl;
      //std::cout << "indexZeroVec_arma.n_elem " << indexZeroVec_arma.n_elem << std::endl;
      //gtildeVec.set_size(t_GVec_cell.n_elem);
    }
  */ 

    index_zero_vec.clear();
    index_non_zero_vec.clear();
    t_p2_vec.clear();
    g1tilde_p_g2tilde_vec.clear();    
    //arma::vec timeoutput5 = getTime(); 
    //std::cout << "Here1a" << std::endl;
    //set_varianceRatio(MAC, isSingleVarianceRatio);
    //ptr_gSAIGEobj->set_flagSparseGRM_cur(m_isSparseGRM);
    //if(ptr_gSAIGEobj->m_isnoadjCov){    
    //}	    
    //std::cout << "Here2d mainMarkerInCPP" << std::endl;

    //std::cout << "g_isgxe " << g_isgxe << std::endl;
    //std::cout << "ptr_gSAIGEobj->m_isCondition " << ptr_gSAIGEobj->m_isCondition << std::endl;

   if(g_isgxe && g_saige_obj->m_is_condition){
      if(g_saige_obj->m_is_condition){
           g_saige_obj->m_num_marker_cond = (g_saige_obj->m_condition_geno_index).size();
      }else{
           g_saige_obj->m_num_marker_cond = 0;
      }
   }
   g_saige_obj->assign_for_itrait(i_mt);
    bool is_region = false;

  if(g_saige_obj->m_pval_cutoff_for_fast_test < 1.0){


   g_saige_obj->set_flag_sparse_grm_cur(false);
    if(is_single_variance_ratio){
       g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, true);
    }else{	
       has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, true);
    }

  /*
    if(ptr_gSAIGEobj->m_flagSparseGRM_cur && ptr_gSAIGEobj->m_SigmaMat_sp.n_rows == 2){
	ptr_gSAIGEobj->getadjGFast(t_GVec0, gtildeVec, indexNonZeroVec_arma);    
	arma::fvec tauvec_f = arma::conv_to< arma::fvec >::from(ptr_gSAIGEobj->m_tauvec);
	arma::fvec m_mu2_f = arma::conv_to< arma::fvec >::from(ptr_gSAIGEobj->m_mu2);
	arma::fvec t_GVec_f = arma::conv_to< arma::fvec >::from(gtildeVec);
	arma::fvec sigmainvG_noV_vec = getSigma_G_noV(m_mu2_f, tauvec_f, t_GVec_f, 500, 1e-5, false);
	ptr_gSAIGEobj->m_sigmainvG_noV = arma::conv_to< arma::vec >::from(sigmainvG_noV_vec);
    }
*/
//for(int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
//    int j_mt = i_mt*t_genoIndex.size()+i;

    //std::cout << "t_GVec.n_elem " << t_GVec.n_elem << std::endl;


    if(mac > g_mac_cutoff_for_er){
      //std::cout << "Here" << std::endl;
      //bool isSparseGRM_b =  ptr_gSAIGEobj->m_flagSparseGRM_cur;
      //std::cout << "isSparseGRM_b " << isSparseGRM_b << std::endl;
      unified_get_marker_pval( 
		    t_g_vec, 
                          false, // bool t_isOnlyOutputNonZero, 
                          index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, tstat, gy, var_t,   
			  alt_freq, is_spa_converge, gtilde_vec, is_gtilde, is_region, t_p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, false, true, g_saige_obj->m_flag_sparse_grm_cur);
    }else{
      unified_get_marker_pval( 
		    t_g_vec, 
		    false, // bool t_isOnlyOutputNonZero, 
                          index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, tstat, gy, var_t,   
			  alt_freq, is_spa_converge, gtilde_vec, is_gtilde, is_region, t_p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, true, false, false);
    }


    //std::cout << "pval " << pval << std::endl;
    //std::cout << "ptr_gSAIGEobj->m_pval_cutoff_for_fastTest " << ptr_gSAIGEobj->m_pval_cutoff_for_fastTest << std::endl;
     
    if(pval < (g_saige_obj->m_pval_cutoff_for_fast_test)){
       //ptr_gSAIGEobj->set_flagSparseGRM_cur(true);

       //ptr_gSAIGEobj->set_flagSparseGRM_cur(ptr_gSAIGEobj->m_flagSparseGRM);
       g_saige_obj->set_flag_sparse_grm_cur(true);
       if(is_single_variance_ratio){
         g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, false, true); //adj X and in sample
       }else{
         has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, false, true);
       }

/*
       if(ptr_gSAIGEobj->m_flagSparseGRM_cur && ptr_gSAIGEobj->m_SigmaMat_sp.n_rows == 2){
         arma::vec t_GVec0 = g_I_longl_mat * t_GVec;	       
         ptr_gSAIGEobj->getadjGFast(t_GVec0, gtildeVec, indexNonZeroVec_arma);
         arma::fvec tauvec_f = arma::conv_to< arma::fvec >::from(ptr_gSAIGEobj->m_tauvec);
         arma::fvec m_mu2_f = arma::conv_to< arma::fvec >::from(ptr_gSAIGEobj->m_mu2);
         //arma::fvec t_GVec_f = arma::conv_to< arma::fvec >::from(t_GVec);
         arma::fvec t_GVec_f = arma::conv_to< arma::fvec >::from(gtildeVec);
         arma::fvec sigmainvG_noV_vec = getSigma_G_noV(m_mu2_f, tauvec_f, t_GVec_f, 500, 1e-5, false);
         ptr_gSAIGEobj->m_sigmainvG_noV = arma::conv_to< arma::vec >::from(sigmainvG_noV_vec);	
      }
*/


     if(mac > g_mac_cutoff_for_er || t_traitType.at(i_mt) != "binary"){

      unified_get_marker_pval(
                    t_g_vec,
                          false, // bool t_isOnlyOutputNonZero,
                          index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, tstat, gy, var_t,
                          alt_freq, is_spa_converge, gtilde_vec, is_gtilde, is_region, t_p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, false, false, g_saige_obj->m_flag_sparse_grm_cur);



     }else{
      unified_get_marker_pval(
                    t_g_vec,
                          false, // bool t_isOnlyOutputNonZero,
                          index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, tstat, gy, var_t,
                          alt_freq, is_spa_converge, gtilde_vec, is_gtilde, is_region, t_p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, true, false, false);
 
 
     }     
     }
}else{//  if(ptr_gSAIGEobj->m_pval_cutoff_for_fastTest < 1){
       //ptr_gSAIGEobj->set_flagSparseGRM_cur(ptr_gSAIGEobj->m_flagSparseGRM);
       g_saige_obj->set_flag_sparse_grm_cur(true);
       if(is_single_variance_ratio){
         g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, false, true); //adj X and in sample
       }else{
         has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, false, true);
       }

/*
       if(ptr_gSAIGEobj->m_flagSparseGRM_cur && ptr_gSAIGEobj->m_SigmaMat_sp.n_rows == 2){
         arma::vec t_GVec0 = g_I_longl_mat * t_GVec;
         ptr_gSAIGEobj->getadjGFast(t_GVec0, gtildeVec, indexNonZeroVec_arma);
         arma::fvec tauvec_f = arma::conv_to< arma::fvec >::from(ptr_gSAIGEobj->m_tauvec);
         arma::fvec m_mu2_f = arma::conv_to< arma::fvec >::from(ptr_gSAIGEobj->m_mu2);
         //arma::fvec t_GVec_f = arma::conv_to< arma::fvec >::from(t_GVec);
         arma::fvec t_GVec_f = arma::conv_to< arma::fvec >::from(gtildeVec);
         arma::fvec sigmainvG_noV_vec = getSigma_G_noV(m_mu2_f, tauvec_f, t_GVec_f, 500, 1e-5, false);
         ptr_gSAIGEobj->m_sigmainvG_noV = arma::conv_to< arma::vec >::from(sigmainvG_noV_vec);
      }
*/


     if(mac > g_mac_cutoff_for_er || t_traitType.at(i_mt) != "binary"){

      unified_get_marker_pval(
                    t_g_vec,
                          false, // bool t_isOnlyOutputNonZero,
                          index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, tstat, gy, var_t,
                          alt_freq, is_spa_converge, gtilde_vec, is_gtilde, is_region, t_p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, false, false, g_saige_obj->m_flag_sparse_grm_cur);



     }else{
      unified_get_marker_pval(
                    t_g_vec,
                          false, // bool t_isOnlyOutputNonZero,
                          index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, tstat, gy, var_t,
                          alt_freq, is_spa_converge, gtilde_vec, is_gtilde, is_region, t_p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, true, false, false);


     }


}

   if(t_traitType.at(i_mt) == "binary"){
     if(is_firth){
       m_firth = m_firth + 1;
       if(is_firth_converge){
		m_firth_converge = m_firth_converge + 1;
       }
     }
   }
   //arma::vec timeoutput6 = getTime();
   //printTime(timeoutput5, timeoutput6, "Unified_getMarkerPval");

   //indexNonZeroVec_arma.clear();
   //indexZeroVec_arma.clear();
   //std::cout << "isSPAConverge " << isSPAConverge << std::endl;
   //
   //
   //std::cout << "pval " << pval << std::endl;
   //std::cout << "pval_noSPA " << pval_noSPA << std::endl;
    beta_vec.at(j_mt) = beta * (1 - 2*flip);  // Beta if flip = false, -1*Beta is flip = true       
    se_beta_vec.at(j_mt) = se_beta;       
    pval_vec.at(j_mt) = pval;
    pval_na_vec.at(j_mt) = pval_no_spa;
    tstat_vec.at(j_mt) = tstat * (1 - 2*flip);
    var_t_vec.at(j_mt) = var_t;

    if(is_condition){
    	beta_c_vec.at(j_mt) = beta_c * (1 - 2*flip);  // Beta if flip = false, -1*Beta is flip = true
    	se_beta_c_vec.at(j_mt) = se_beta_c;
    	pval_c_vec.at(j_mt) = pval_c;
    	pval_na_c_vec.at(j_mt) = pval_no_spa_c;
    	tstat_c_vec.at(j_mt) = tstat_c * (1 - 2*flip);
    	var_t_c_vec.at(j_mt) = var_t_c;
    }
	
    if(t_traitType.at(i_mt) == "binary"){
       if(t_traitType.size() > 1){
               g_saige_obj->assign_for_itrait_binaryindices(i_mt);
	  }
      arma::vec dosage_case = t_g_vec.elem(g_saige_obj->m_case_indices);
      arma::vec dosage_ctrl = t_g_vec.elem(g_saige_obj->m_ctrl_indices);
      af_case = arma::mean(dosage_case) /2;
      af_ctrl = arma::mean(dosage_ctrl) /2;
      n_case = dosage_case.n_elem;
      n_ctrl = dosage_ctrl.n_elem;
      if(flip){
         af_case = 1-af_case;
         af_ctrl = 1-af_ctrl;
      }
      af_case_vec.at(j_mt) = af_case;
      af_ctrl_vec.at(j_mt) = af_ctrl;

      n_case_vec.at(j_mt) = n_case;
      n_ctrl_vec.at(j_mt) = n_ctrl;

      arma::uvec n_case_ctrl_het_hom0;
      if(t_isMoreOutput){	
   	n_case_ctrl_het_hom0 = arma::find(dosage_case <= 2 && dosage_case >=1.5); 
    	n_case_hom_vec.at(j_mt)  = n_case_ctrl_het_hom0.n_elem;
    	n_case_ctrl_het_hom0 = arma::find(dosage_case < 1.5 && dosage_case >= 0.5);
    	n_case_het_vec.at(j_mt) = n_case_ctrl_het_hom0.n_elem;
    	n_case_ctrl_het_hom0 = arma::find(dosage_ctrl <= 2 && dosage_ctrl >=1.5);
    	n_ctrl_hom_vec.at(j_mt) = n_case_ctrl_het_hom0.n_elem;
    	n_case_ctrl_het_hom0 = arma::find(dosage_ctrl < 1.5 && dosage_ctrl >= 0.5);
    	n_ctrl_het_vec.at(j_mt) = n_case_ctrl_het_hom0.n_elem;
	if(flip){
		n_case_hom_vec.at(j_mt) = n_case - n_case_het_vec.at(j_mt) -  n_case_hom_vec.at(j_mt);
		n_ctrl_hom_vec.at(j_mt) = n_ctrl - n_ctrl_het_vec.at(j_mt) - n_ctrl_hom_vec.at(j_mt);
	}		
      }	
    }else if(t_traitType.at(i_mt) == "quantitative" || t_traitType.at(i_mt) == "count"){
      n_vec.at(j_mt) = n;
    }

  

   if(t_traitType.at(i_mt) == "binary" || t_traitType.at(i_mt) == "count"){
      is_spa_converge_vec.at(j_mt) = is_spa_converge;
   }   

//G x E
    //unsigned int ne = g_emat.n_cols;
    std::vector<std::string> beta_c_ge_vec(ne);
    std::vector<std::string> se_beta_c_ge_vec(ne);
    std::vector<std::string> pval_no_spa_c_ge_vec(ne);
    std::vector<std::string> pval_c_ge_vec(ne);
    arma::vec pval_c_ge_double_vec(ne);
    arma::vec evec;
    if(g_isgxe && pval < g_pval_cutoff_for_gxe){
	g_saige_obj->assign_for_itrait(i_mt);
	const bool use_donor_gxe =
		g_saige_obj->m_gxe_modelcond && g_saige_obj->m_gxe_donorcond;

  	//std::cout << "Here3 G x E" << std::endl;
    	unsigned int qg = 1;
    	unsigned int nrow_e = g_emat.n_rows;
	arma::mat p2_mat_g;
    	arma::mat var_inv_mat_g(qg, qg);
    	arma::mat var_mat_g(qg, qg);
    	arma::vec tstat_vec_g(qg);
    	arma::vec p_vec_g(qg);
    	arma::vec maf_vec_g(qg);
    	arma::vec w0_g2_cond_vec_g(qg);
	arma::vec gy_vec_g(qg);
    	gy_vec_g(0) = gy;
    	double qsum_g = arma::accu(gy_vec_g);
    	arma::vec qsum_vec_g(qg);
    	qsum_vec_g(0) = qsum_g;
    	std::string beta_c_ge_str;
    	std::string se_beta_c_ge_str;
    	std::string pval_no_spa_c_ge_str;
    	std::string pval_c_ge_str;
    	arma::vec t_g_vec1;
	//for SKAT test
	arma::mat p1_matge;
	arma::mat p2_matge;
	arma::mat var_matge(ne, ne);
	//

    	arma::vec score_c_ge_vec(ne);
	//arma::vec mu_old = ptr_gSAIGEobj->m_mu_mt.col(i_mt);
        //arma::vec mu_new = mu_old % arma::exp(Beta * gtildeVec);
        //arma::vec mu_new = mu_old % arma::exp(Beta * t_GVec);
	//std::cout << "HEREa0" << std::endl;
	//double Tstat_g_diff = dot(gtildeVec, mu_new-mu_old);
        //std::cout << "Tstat_g_diff " << Tstat_g_diff << std::endl;
	//std::cout << "Tstat " << Tstat << std::endl;

	if(!use_donor_gxe){
	p2_mat_g.set_size(nrow_e, qg);
	if((g_saige_obj->m_i_longl_mat.n_cols != g_saige_obj->m_i_longl_mat.n_rows) && (t_g_vec.n_elem < g_saige_obj->m_y_gxe_mt.n_rows)){
		t_g_vec1 = (g_saige_obj->m_i_longl_mat) * t_g_vec;
		index_non_zero_vec_arma = arma::find(t_g_vec1 > 0.0);
		index_zero_vec_arma = arma::find(t_g_vec1 == 0.0);
		gtilde_vec.set_size(t_g_vec1.n_elem);
	}else{

		t_g_vec1 = t_g_vec;
	}

	if((g_saige_obj->m_i_longl_mat.n_cols != g_saige_obj->m_i_longl_mat.n_rows) && (t_g_vec.n_elem < g_saige_obj->m_y_gxe_mt.n_rows)){
	//if(t_GVec.n_elem < ptr_gSAIGEobj->m_y.n_elem){
	        //t_GVec1 = ptr_gSAIGEobj->g_I_longl_mat * t_GVec;
  		//if(!is_gtilde){
			//std::cout << "HEREa0a_0" << std::endl;
                g_saige_obj->get_adj_g_fast_gxe(t_g_vec1, gtilde_vec, index_non_zero_vec_arma);
			//std::cout << "HEREa0a_1" << std::endl;
        	//}
	 }else{
		t_g_vec1 = t_g_vec;
			//std::cout << "HEREa0a_2" << std::endl;
  		if(!is_gtilde){
                	g_saige_obj->get_adj_g_fast_gxe(t_g_vec1, gtilde_vec, index_non_zero_vec_arma);
        	}
			//std::cout << "HEREa0a_3" << std::endl;

	 }


	//arma::vec mu_gxe_old = ptr_gSAIGEobj->m_mu_gxe_mt.col(i_mt);
	//arma::vec mu_gxe_new = mu_gxe_old % arma::exp(Beta * gtildeVec);
	//arma::vec mu_gxe_new = mu_gxe_old % arma::exp(Beta * t_GVec1);
	//(ptr_gSAIGEobj->m_res_gxe_mt).col(i_mt) = ptr_gSAIGEobj->m_y_gxe_mt.col(i_mt) - mu_gxe_new;


	w0_g2_cond_vec_g(0) = 1;
     	tstat_vec_g(0) = tstat;
     	//TstatVec_g(0) = Tstat - Tstat_g_diff;
	p_vec_g(0) = pval;
	maf_vec_g(0) = maf;
	//t_P2Vec.print("t_P2Vec");

    g_saige_obj->set_flag_sparse_grm_cur(false);
    if(is_single_variance_ratio){
       //std::cout << "Here2f mainMarkerInCPP" << std::endl;
       g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, false,false);
       //std::cout << "Here2g mainMarkerInCPP" << std::endl;
    }else{
       //std::cout << "Here2gb mainMarkerInCPP" << std::endl;
       has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, false,false);
       //std::cout << "Here2gc mainMarkerInCPP" << std::endl;
    }




	//std::cout << "HEREa1" << std::endl;
	//std::cout << "gtildeVec " << gtildeVec.n_elem << std::endl;
	//std::cout << "(ptr_gSAIGEobj->m_mu2_gxe_mt) " << (ptr_gSAIGEobj->m_mu2_gxe_mt).n_rows << " " << (ptr_gSAIGEobj->m_mu2_gxe_mt).n_cols << std::endl;
        //if(t_P2Vec.n_elem == 0){
	//
	//
	//(ptr_gSAIGEobj->m_tauvec_mt).print("ptr_gSAIGEobj->m_tauvec_mt");

                if(!g_saige_obj->m_flag_sparse_grm_cur){
                        t_p2_vec = gtilde_vec % ((g_saige_obj->m_mu2_gxe_mt).col(i_mt)) *((g_saige_obj->m_tauvec_mt)(0,i_mt));
                }else{
                        t_p2_vec = g_saige_obj->get_sigma_g_v(gtilde_vec, 500, 1e-5);
                }
        //}

	//std::cout << "ptr_gSAIGEobj->m_varRatioVal null" << ptr_gSAIGEobj->m_varRatioVal << std::endl;
	//std::cout << "HEREa1a" << std::endl;
	//std::cout << "P2Mat_g " << P2Mat_g.n_rows << " " << P2Mat_g.n_cols << std::endl;
	//std::cout << "t_P2Vec " << t_P2Vec.n_elem << std::endl;
	p2_mat_g.col(0) = sqrt(g_saige_obj->m_var_ratio_val)*t_p2_vec;
	//std::cout << "HEREa1b" << std::endl;
	var_mat_g = sqrt(g_saige_obj->m_var_ratio_val)*gtilde_vec.t() * p2_mat_g;
	//VarMat_g.print("VarMat_g");
	//std::cout << "HEREa1c" << std::endl;
	var_inv_mat_g = var_mat_g.i();
	//std::cout << "HEREa2" << std::endl;

	g_saige_obj->assign_condition_factors(
                                        p2_mat_g,
                                        var_inv_mat_g,
                                        var_mat_g,
                                        tstat_vec_g,
                                        w0_g2_cond_vec_g,
                                        maf_vec_g,
                                        qsum_vec_g,
                                        gtilde_vec,
                                        p_vec_g);
	// assignConditionFactors() changes m_numMarker_cond from the value used by
	// the earlier trait assignment (normally zero here) to the synthetic
	// one-marker G conditioning set.  Refresh m_startic/m_endic before the
	// legacy variance-ratio or cell-reference path indexes those matrices.
	// The donor engine bypasses this block and does not use these indices.
	g_saige_obj->assign_for_itrait(i_mt);
	if(g_saige_obj->m_gxe_modelcond){
		// exact Var(T_G), Sigma^-1 g~ and the cell-level T_G for model-based conditioning
		g_saige_obj->prepare_gxe_cond_g(gtilde_vec, g_emat, ne);
	}
	}
	//std::cout << "HEREa3" << std::endl;
	double beta_ge, se_beta_ge, pval_ge, tstat_ge, var_t_ge, pval_no_spa_ge, beta_c_ge, se_beta_c_ge, pval_c_ge, tstat_c_ge, var_t_c_ge, pval_no_spa_c_ge, gy_ge, alt_freq_ge;
	arma::vec gtilde_vec_ge, t_p2_vec_ge, t_ge_vec;
	arma::rowvec g1tilde_p_g2tilde_vec_ge;
	arma::mat g1tilde_p_g2tilde_mat_ge(ne, tstat_vec_g.n_elem);
	bool is_spa_converge_ge, is_gtilde_ge, is_region_ge, is_firth_ge, is_firth_converge_ge;
	unsigned int ksub;

	if(!use_donor_gxe && g_is_permute_ginge){
		arma::vec t_g_vec_permute = t_g_vec.elem(g_permute_ginge_indices);
        	if((g_saige_obj->m_i_longl_mat.n_cols != g_saige_obj->m_i_longl_mat.n_rows) && (t_g_vec.n_elem < g_saige_obj->m_y_gxe_mt.n_rows)){
                	t_g_vec1 = (g_saige_obj->m_i_longl_mat) * t_g_vec_permute;
                	index_non_zero_vec_arma = arma::find(t_g_vec1 > 0.0);
                	index_zero_vec_arma = arma::find(t_g_vec1 == 0.0);
                	gtilde_vec.set_size(t_g_vec1.n_elem);
        	}else{

                	t_g_vec1 = t_g_vec_permute;
        	}
	}

	if(use_donor_gxe){
		arma::vec donor_g = t_g_vec;
		if(g_is_permute_ginge){
			donor_g = t_g_vec.elem(g_permute_ginge_indices);
		}
		g_saige_obj->prepare_gxe_cond_g_donor(donor_g, g_emat, ne);
	}


	for(unsigned int k = 0; k < ne; k++){
      	    ksub = i_mt * ne + k;
	    bool iswege = (g_isswemat(i_mt, k) == 1);
	    if(use_donor_gxe){
		g_saige_obj->get_marker_pval_gxe_donor(
			k,
			iswege,
			beta_c_ge,
			se_beta_c_ge,
			pval_c_ge,
			pval_no_spa_c_ge,
			tstat_c_ge,
			var_t_c_ge,
			g1tilde_p_g2tilde_vec_ge
		);
	    }else{
	    evec = g_emat.col(ksub);
	    if(g_is_permute_e){	
		arma::vec evec_permute = evec.elem(g_permute_e_indices);
		t_ge_vec = t_g_vec1 % evec_permute;
	    }else{
	    	t_ge_vec = t_g_vec1 % evec;
	    }		

	    //if(info == "1:170085453:C:A"){
	    //if(info == "1:169802760:G:T"){
	    	//t_GVec1.save("geno_1_170085453_C_A.csv", arma::csv_ascii);	
	    //	t_GVec1.save("geno_1_169802760_G_T.csv", arma::csv_ascii);	
	    	//evec.save("pseudotime_1_170085453_C_A.csv", arma::csv_ascii);	
	    	//(ptr_gSAIGEobj->m_y_mt).save("SELL_1_170085453_C_A.csv", arma::csv_ascii);	
	    //}	
		

	    //std::cout << "t_GEVec(0) " << t_GEVec(0) << std::endl;
	    //std::cout << "t_GEVec.n_elem " << t_GEVec.n_elem << std::endl;
	    //std::cout << "t_GVec1.n_elem " << t_GVec1.n_elem << std::endl;
	    //t_GEVec = gtildeVec % evec;
	    //
	    //
	    //double corGandGE = calculatePearsonCorrelation(t_GVec1, evec);
	    //std::cout << "corGandGE " << corGandGE << std::endl;
	    //
	    alt_freq_ge = arma::mean(t_ge_vec)/2;
	    is_gtilde_ge = false;
	    gtilde_vec_ge.clear();
	    t_p2_vec_ge.clear();
	    g1tilde_p_g2tilde_vec_ge.clear();

		
	    if(!g_saige_obj->m_flag_sparse_grm_cur){
	        //std::cout << "ksub c " << ksub << std::endl;
	    	g_saige_obj->m_var_ratio_val = g_saige_obj->m_var_ratio_null_eg_mt(k,i_mt);		
	//	ptr_gSAIGEobj->m_varRatio_null_eg(k);
	    }else{
	    	g_saige_obj->m_var_ratio_val =  g_saige_obj->m_var_ratio_sparse_eg_mt(k,i_mt);
	//	ptr_gSAIGEobj->m_varRatioVal = ptr_gSAIGEobj->m_varRatio_sparse_eg(k);
	    }

//std::cout << "HEREa4" << std::endl;
	    //std::cout << "ptr_gSAIGEobj->m_varRatioVa null_eg " << ptr_gSAIGEobj->m_varRatioVal << std::endl;
	    //
	   
	    unified_get_marker_pval_gxe(
                    t_ge_vec,
                          false, // bool t_isOnlyOutputNonZero,
	                          index_non_zero_vec_arma, index_zero_vec_arma, beta_ge, se_beta_ge, pval_ge, pval_no_spa_ge, tstat_ge, gy_ge, var_t_ge, alt_freq_ge, is_spa_converge_ge, gtilde_vec_ge, is_gtilde_ge, is_region_ge, t_p2_vec_ge, true, beta_c_ge, se_beta_c_ge, pval_c_ge, pval_no_spa_c_ge, tstat_c_ge, var_t_c_ge, g1tilde_p_g2tilde_vec_ge, is_firth_ge, is_firth_converge_ge, false, true, false, iswege);
	    }
	//std::cout << "HEREa5" << std::endl;

    char p_value_buf[100];
    sprintf(p_value_buf, "%.6E", pval_c_ge);
    pval_c_ge_double_vec(k) = pval_c_ge;
    //sprintf(pValueBuf, "%.6E", pval_ge);
    //std::string buffAsStdStr_c = pValueBuf;
    //std::string& pval_c_ge_c = buffAsStdStr_c;	
   

	//std::cout << "pval_c_ge first " << pval_c_ge << std::endl;
	//std::cout << "pval_ge " << pval_ge << std::endl;

			g1tilde_p_g2tilde_mat_ge.row(k) = g1tilde_p_g2tilde_vec_ge;
			//pval_c_ge_vec.at(k) = std::to_string(pval_c_ge);
			pval_c_ge_vec.at(k) = p_value_buf;	
			//Beta_c_ge_vec.at(k) = std::to_string(Beta_c_ge);
			beta_c_ge_vec.at(k) = std::to_string(beta_c_ge * (1 - 2*flip));  // flip sign when ALT is major (AF_Allele2>0.5), matching main-effect Beta at L727/735
			//Beta_c_ge_vec.at(k) = std::to_string(Beta_ge);
			//seBeta_c_ge_vec.at(k) = std::to_string(seBeta_c_ge);
			se_beta_c_ge_vec.at(k) = std::to_string(se_beta_c_ge);
			//seBeta_c_ge_vec.at(k) = std::to_string(seBeta_ge);
			 sprintf(p_value_buf, "%.6E", pval_no_spa_c_ge);
			//pval_noSPA_c_ge_vec.at(k) = std::to_string(pval_noSPA_c_ge);
			//pval_noSPA_c_ge_vec.at(k) = std::to_string(pval_noSPA_ge);
			pval_no_spa_c_ge_vec.at(k) = p_value_buf;
			score_c_ge_vec(k) = tstat_c_ge;
			//Score_c_ge_vec(k) = Tstat_ge;
	//if(ne > 1){ 
	//     P1Matge.row(k) = sqrt(ptr_gSAIGEobj->m_varRatioVal)*(gtildeVec_ge.t());
	//     P2Matge.col(k) = sqrt(ptr_gSAIGEobj->m_varRatioVal)*t_P2Vec_ge;
	//}

        }
        //std::cout << "HEREa5c" << std::endl;
	//
	/*
	if(ne > 1){
	VarMatge = P1Matge * P2Matge;
	arma::mat VarMatge_temp = G1tilde_P_G2tilde_Mat_ge * (ptr_gSAIGEobj->m_VarInvMat_cond).cols((ptr_gSAIGEobj->m_startic), (ptr_gSAIGEobj->m_endic)) * ((G1tilde_P_G2tilde_Mat_ge).t());
	arma::mat VarMatge_c = VarMatge - VarMatge_temp;
	arma::vec r_corr = {0.000}; //SKAT test
	double Pvalue_SKATO, Pvalue_Burden, Pvalue_SKAT, BETA_Burden, SE_Burden;
	int error_code;
	get_SKAT_pvalue_cpp(Score_c_ge_vec,
                VarMatge,
                r_corr,
                Pvalue_SKATO,
                Pvalue_Burden,
                Pvalue_SKAT,
                BETA_Burden,
                SE_Burden,
                error_code
                );
	char pValueBuf2[100];
	sprintf(pValueBuf2, "%.6E", Pvalue_SKAT);
	pval_SKAT_ge_cVec.at(j_mt) = pValueBuf2;

	}
	*/

	if(ne > 1){
           arma::uvec non_missing_pval_vec_ind_for_cct = arma::find(pval_c_ge_double_vec >= 0);
           arma::vec non_missing_pval_vec_for_cct = pval_c_ge_double_vec.elem(non_missing_pval_vec_ind_for_cct);
           double cctpval = CCT_cpp(non_missing_pval_vec_for_cct);
           if(!std::isnan(cctpval)){ // no valid p-value: keep "NA"
           char p_value_buf2[100];
           sprintf(p_value_buf2, "%.6E", cctpval);
           pval_skat_ge_c_vec.at(j_mt) = p_value_buf2;
           }
	}
	//arma::vec r_corr = {1.000};
        //std::cout << "HEREa6" << std::endl;
	//Score_c_ge_vec.save("/humgen/atgu1/fin/wzhou/projects/eQTL_method_dev/realdata/oneK1K/AnnaCuomo_Yavar/input_files/step2/score_example.txt", arma::csv_ascii);
	//VarMatge.save("/humgen/atgu1/fin/wzhou/projects/eQTL_method_dev/realdata/oneK1K/AnnaCuomo_Yavar/input_files/step2/VarMat_example.txt", arma::csv_ascii);
	//Rcpp::List groupOutListge = get_SKAT_pvalue_Rcpp(Score_c_ge_vec, VarMatge, r_corr);
        //std::cout << "HEREa7" << std::endl;
	if(ne > 1){     
            //Beta_c_ge_str = join(Beta_c_ge_vec, ",");
	    beta_c_ge_str = boost::algorithm::join(beta_c_ge_vec, ",");
            se_beta_c_ge_str = boost::algorithm::join(se_beta_c_ge_vec, ",");
            pval_c_ge_str = boost::algorithm::join(pval_c_ge_vec, ",");
            pval_no_spa_c_ge_str = boost::algorithm::join(pval_no_spa_c_ge_vec, ",");
	    
	}else{
	    beta_c_ge_str = beta_c_ge_vec.at(0);
	    se_beta_c_ge_str = se_beta_c_ge_vec.at(0);
	    pval_c_ge_str = pval_c_ge_vec.at(0);
	    pval_no_spa_c_ge_str = pval_no_spa_c_ge_vec.at(0);
	}

	//std::cout << "Beta_c_ge_str " << Beta_c_ge_str << std::endl;
	//std::cout << "seBeta_c_ge_str " << seBeta_c_ge_str << std::endl;

	beta_ge_c_str_vec.at(j_mt) = beta_c_ge_str;
	se_beta_ge_c_str_vec.at(j_mt) = se_beta_c_ge_str;
	pval_ge_c_str_vec.at(j_mt) = pval_c_ge_str;
	pval_no_spa_ge_c_str_vec.at(j_mt) = pval_no_spa_c_ge_str;
	//pval_SKATO_ge_cVec.at(i) = Rcpp::as<double>(groupOutListge["Pvalue_SKATO"]);
	//pval_SKAT_ge_cVec.at(j_mt) = Rcpp::as<double>(groupOutListge["Pvalue_SKAT"]);

    }//if(g_isgxe){


}//loop through j_mt

   } //    if((missingRate > g_missingRate_cutoff) || (MAF < g_marker_minMAF_cutoff) || (MAC < g_marker_minMAC_cutoff || imputeInfo < g_marker_minINFO_cutoff)){
 
  
  
    //t_GVec.clear();
  }

for(unsigned int j_mt = 0; j_mt < t_traitType.size(); j_mt++){

  //output
  write_outfile_single(t_isMoreOutput,
      t_isImputation,
      is_condition,
      t_isFirth,
  m_firth,
  m_firth_converge,
  t_traitType,
  chr_vec,
  pos_vec,
  marker_vec,
  ref_vec,
  alt_vec,
  alt_counts_vec,
  alt_freq_vec,
  imputation_info_vec,
  missing_rate_vec,
  beta_vec,
  se_beta_vec,
  tstat_vec,
  var_t_vec,
  pval_vec,
  pval_na_vec,
  is_spa_converge_vec,
  beta_c_vec,
  se_beta_c_vec,
  tstat_c_vec,
  var_t_c_vec,
  pval_c_vec,
  pval_na_c_vec,
  af_case_vec,
  af_ctrl_vec,
  n_case_vec,
  n_ctrl_vec,
  n_case_hom_vec,
  n_ctrl_het_vec,
  n_case_het_vec,
  n_ctrl_hom_vec,
  n_vec,
  g_isgxe,
beta_ge_c_str_vec,
se_beta_ge_c_str_vec,
pval_ge_c_str_vec,
pval_no_spa_ge_c_str_vec,
pval_skat_ge_c_vec,
j_mt,
t_genoIndex.size()
);

} //for(unsigned int j_mt = 0; j_mt < t_traitType.size(); j_mt++){



}




// a unified function to get single marker from genotype file
bool unified_get_one_marker(std::string & t_geno_type,   // "PLINK", "BGEN", "Vcf"
                               uint64_t & t_g_index_prev,        // different meanings for different genoType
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
                               std::vector<uint>& t_index_for_non_zero, //
			       arma::vec & t_g_vec,
			       bool t_is_imputation 
			       )     // the index of non-zero genotype in the all subjects. Only valid if t_isOnlyOutputNonZero == true.
{
  //arma::vec GVec(ptr_gSAIGEobj->m_n);
  bool is_bool_read = true;
  switch(geno_format(t_geno_type)){
  case GenoFormat::plink: {
   bool is_true_genotype = true;
   //t_gIndex_prev is after reading the last marker

   //arma::vec timeoutput1 = getTime();
   g_plink_obj->get_one_marker(t_g_index_prev, t_g_index, t_ref, t_alt, t_marker, t_pd, t_chr, t_alt_freq, t_alt_counts, t_missing_rate, t_impute_info, 
                                       t_is_output_index_for_missing, t_index_for_missing, t_is_only_output_non_zero, t_index_for_non_zero,
                                       is_true_genotype, t_g_vec);   // t_isTrueGenotype, only used for PLINK format.
   //arma::vec timeoutput2 = getTime();
     //   printTime(timeoutput1, timeoutput2, "Unified_getOneMarker a");
   break;
  }
  case GenoFormat::bgen:
    //bool isBoolRead = true;
    g_bgen_obj->get_one_marker(t_g_index_prev, t_g_index, t_ref, t_alt, t_marker, t_pd, t_chr, t_alt_freq, t_alt_counts, t_missing_rate, t_impute_info, 
                                      t_is_output_index_for_missing, t_index_for_missing, t_is_only_output_non_zero, t_index_for_non_zero,
                                      is_bool_read, t_g_vec, t_is_imputation);
    break;
  case GenoFormat::vcf:
    g_vcf_obj->get_one_marker(t_ref, t_alt, t_marker, t_pd, t_chr, t_alt_freq, t_alt_counts, t_missing_rate, t_impute_info,
                                      t_is_output_index_for_missing, t_index_for_missing, t_is_only_output_non_zero, t_index_for_non_zero, is_bool_read, t_g_vec, t_is_imputation);
    g_vcf_obj->move_forward_iterator(1);
    break;
  }
  
  return is_bool_read;
}


// [[Rcpp::export]]
uint32_t Unified_getSampleSizeinGeno(std::string & t_genoType){
    switch(geno_format(t_genoType)){
    case GenoFormat::plink: return g_plink_obj->get_n0();
    case GenoFormat::bgen: return g_bgen_obj->get_n0();
    case GenoFormat::vcf: return g_vcf_obj->get_n0();
    }
    return 0;  // unreachable: geno_format throws on any other string
}	

// [[Rcpp::export]]
uint32_t Unified_getSampleSizeinAnalysis(std::string & t_genoType){
    switch(geno_format(t_genoType)){
    case GenoFormat::plink: return g_plink_obj->get_n();
    case GenoFormat::bgen: return g_bgen_obj->get_n();
    case GenoFormat::vcf: return g_vcf_obj->get_n();
    }
    return 0;  // unreachable: geno_format throws on any other string
}




// a unified function to get marker-level p-value
void unified_get_marker_pval(
                           arma::vec & t_g_vec,
                           bool t_is_only_output_non_zero,
			   arma::uvec & t_index_for_non_zero_vec,
			   arma::uvec & t_index_for_zero_vec,
                           double& t_beta, 
                           double& t_se_beta, 
                           double& t_pval,
			   double& t_pval_no_spa,
                           double& t_tstat,
			   double& t_gy,
                           double& t_var_t,
                           double t_alt_freq, 
			   bool & t_is_spa_converge,
			   arma::vec & t_gtilde,
			   bool & t_is_gtilde,
			   bool  t_is_region,
                           arma::vec & t_p2_vec,
			   bool t_is_condition,
                           double& t_beta_c, 
                           double& t_se_beta_c, 
                           double& t_pval_c,
			   double& t_pval_no_spa_c,
                           double& t_tstat_c,
                           double& t_var_t_c,
			   arma::rowvec & t_g1tilde_p_g2tilde_vec, 
			   bool & t_is_firth,
			   bool & t_is_firth_converge, 
			   bool t_is_er, 
			   bool t_isnoadj_cov,
                           bool t_is_sparse_grm)
{
    if(t_is_only_output_non_zero == true)
      Rcpp::stop("When using SAIGE method to calculate marker-level p-values, 't_isOnlyOutputNonZero' should be false.");   


    g_saige_obj->get_marker_pval(t_g_vec, t_index_for_non_zero_vec, t_index_for_zero_vec, t_beta, t_se_beta, t_pval, t_pval_no_spa, t_alt_freq, t_tstat, t_gy, t_var_t, t_is_spa_converge, t_gtilde, t_is_gtilde, t_is_region, t_p2_vec, t_is_condition, t_beta_c, t_se_beta_c, t_pval_c, t_pval_no_spa_c, t_tstat_c, t_var_t_c, t_g1tilde_p_g2tilde_vec, t_is_firth, t_is_firth_converge, t_is_er, t_isnoadj_cov, t_is_sparse_grm); //SAIGE_new.cpp
    
    //t_indexForNonZero_vec.clear();
  
}


// a unified function to get marker-level p-value
void unified_get_marker_pval_gxe(
                           arma::vec & t_g_vec,
                           bool t_is_only_output_non_zero,
                           arma::uvec & t_index_for_non_zero_vec,
                           arma::uvec & t_index_for_zero_vec,
                           double& t_beta,
                           double& t_se_beta,
                           double& t_pval,
                           double& t_pval_no_spa,
                           double& t_tstat,
                           double& t_gy,
                           double& t_var_t,
                           double t_alt_freq,
                           bool & t_is_spa_converge,
                           arma::vec & t_gtilde,
                           bool & t_is_gtilde,
                           bool  t_is_region,
                           arma::vec & t_p2_vec,
                           bool t_is_condition,
                           double& t_beta_c,
                           double& t_se_beta_c,
                           double& t_pval_c,
                           double& t_pval_no_spa_c,
                           double& t_tstat_c,
                           double& t_var_t_c,
                           arma::rowvec & t_g1tilde_p_g2tilde_vec,
                           bool & t_is_firth,
                           bool & t_is_firth_converge,
                           bool t_is_er,
                           bool t_isnoadj_cov,
                           bool t_is_sparse_grm, 
			   bool t_issw_v)
{
    if(t_is_only_output_non_zero == true)
      Rcpp::stop("When using SAIGE method to calculate marker-level p-values, 't_isOnlyOutputNonZero' should be false.");


    g_saige_obj->get_marker_pval_gxe(t_g_vec, t_index_for_non_zero_vec, t_index_for_zero_vec, t_beta, t_se_beta, t_pval, t_pval_no_spa, t_alt_freq, t_tstat, t_gy, t_var_t, t_is_spa_converge, t_gtilde, t_is_gtilde, t_is_region, t_p2_vec, t_is_condition, t_beta_c, t_se_beta_c, t_pval_c, t_pval_no_spa_c, t_tstat_c, t_var_t_c, t_g1tilde_p_g2tilde_vec, t_is_firth, t_is_firth_converge, t_is_er, t_isnoadj_cov, t_is_sparse_grm, t_issw_v); //SAIGE_new.cpp

    //t_indexForNonZero_vec.clear();

}



//////// ---------- Main functions to set objects for different genotype format --------- ////////////

// [[Rcpp::export]]
void setPLINKobjInCPP(std::string t_bimFile,
                      std::string t_famFile,
                      std::string t_bedFile,
                      std::vector<std::string> & t_SampleInModel,
                      std::string t_AlleleOrder)
{
  // build the new reader fully, then replace (and release) the previous gene's one
  std::unique_ptr<plink::PlinkClass> plink_obj(new plink::PlinkClass(t_bimFile,
                                        t_famFile,
                                        t_bedFile,
                                        //t_SampleInModel,
                                        t_AlleleOrder));
  plink_obj->set_pos_sample_in_plink(t_SampleInModel);
  g_plink_obj = std::move(plink_obj);
  
}

// [[Rcpp::export]]
void setBGENobjInCPP(std::string t_bgenFileName,
                     std::string t_bgenFileIndex,
                     std::vector<std::string> & t_SampleInBgen,
                     std::vector<std::string> & t_SampleInModel,
                     std::string t_AlleleOrder)
{
  std::cout << "t_SampleInBgen " << t_SampleInBgen.size() << std::endl;
  g_bgen_obj.reset(new bgen::BgenClass(t_bgenFileName,
                                     t_bgenFileIndex,
                                     t_SampleInBgen,
                                     t_SampleInModel,
				     false,
				     false,
                                     t_AlleleOrder));
  //int n = ptr_gBGENobj->getN();
}


// [[Rcpp::export]]
void setVCFobjInCPP(std::string t_vcfFileName,
            std::string t_vcfFileIndex,
            std::string t_vcfField,
            std::vector<std::string> & t_SampleInModel)
{
  g_vcf_obj.reset(new vcf::VcfClass(t_vcfFileName,
		  		t_vcfFileIndex,
				t_vcfField,
				false,
				t_SampleInModel));

bool is_end = g_vcf_obj->check_iterator_end();

}



//////// ---------- Main functions to set objects for different analysis methods --------- ////////////

// [[Rcpp::export]]
void setSAIGEobjInCPP(arma::mat & t_XVX,
        arma::mat & t_XXVX_inv,
        arma::mat & t_XV,
        arma::mat & t_XVX_inv_XV,
	arma::mat & t_Sigma_iXXSigma_iX,
        arma::mat & t_X,
        arma::mat &  t_S_a,
        arma::mat & t_res,
        arma::mat & t_mu2,
        arma::mat & t_mu,
        arma::mat & t_varRatio_sparse,
        arma::mat & t_varRatio_null,
        arma::mat & t_varRatio_null_sample,
        arma::mat & t_varRatio_null_noXadj,
        arma::mat & t_varRatio_null_eg,
        arma::mat & t_varRatio_sparse_eg,
	arma::vec & t_cateVarRatioMinMACVecExclude,
        arma::vec & t_cateVarRatioMaxMACVecInclude,
        double t_SPA_Cutoff,
        arma::mat & t_tauvec,
	arma::mat & t_varWeightsvec,
        std::vector<std::string> & t_traitType,
        arma::mat & t_y,
	std::string t_impute_method,
	bool t_flagSparseGRM,
	bool t_isnoadjCov,
	double t_pval_cutoff_for_fastTest,
	bool t_isCondition,
	std::vector<uint32_t> & t_condition_genoIndex,
	bool t_is_Firth_beta,
	double t_pCutoffforFirth,
	arma::mat & t_offset,
	arma::mat & t_resout, 
	arma::sp_mat & t_SigmaMat_sp,
	float t_tauVal_sp,
	arma::sp_mat & t_Ilongmat,
	arma::vec & t_I_longl_vec,
	arma::sp_mat & t_Tlongmat, 
	arma::vec & t_T_longl_vec,
	bool t_is_EmpSPA,
	arma::mat & t_cumul,
	bool t_is_gxe,
        arma::mat &  t_XV_gxe,
        arma::mat &  t_X_gxe,
        arma::mat &  t_XVX_inv_XV_gxe,
        arma::mat &  t_XVX_gxe,
	arma::mat & t_S_a_gxe,
	arma::mat & t_XXVX_inv_gxe,
	arma::mat & t_y_gxe,
	arma::mat & t_res_gxe,
	arma::mat & t_mu2_gxe,
	arma::mat & t_mu_gxe,
	arma::mat & t_varWeights_gxe
	)
{
	//t_SigmaMat_sp.print("t_SigmaMat_sp");
  // check SAIGE.cpp
  delete g_saige_obj; // the previous gene's object (~70 MB of N x p matrices)
  g_saige_obj = new saige::SAIGEClass(
	t_XVX,
        t_XXVX_inv,
        t_XV,
        t_XVX_inv_XV,
	t_Sigma_iXXSigma_iX,
        t_X,
        t_S_a,
        t_res,
        t_mu2,
        t_mu,
	t_varRatio_sparse,
        t_varRatio_null,
	t_varRatio_null_sample,
	t_varRatio_null_noXadj,
	t_varRatio_null_eg,
	t_varRatio_sparse_eg,
	t_cateVarRatioMinMACVecExclude,
	t_cateVarRatioMaxMACVecInclude,
        t_SPA_Cutoff,
        t_tauvec,
	t_varWeightsvec,
        t_traitType,
        t_y,
	t_impute_method,
	t_flagSparseGRM,
	t_isnoadjCov,
	t_pval_cutoff_for_fastTest,
	t_isCondition,
	t_condition_genoIndex,
	t_is_Firth_beta,
        t_pCutoffforFirth,
	t_offset, 
	t_resout, 
	t_SigmaMat_sp,
	t_tauVal_sp,
	t_Ilongmat,
        t_I_longl_vec,
        t_Tlongmat,
        t_T_longl_vec,
	t_is_EmpSPA,
	t_cumul,
	t_is_gxe,
        t_XV_gxe,
        t_X_gxe,
        t_XVX_inv_XV_gxe,
        t_XVX_gxe,
	t_S_a_gxe,
        t_XXVX_inv_gxe,
        t_y_gxe,
        t_res_gxe,
        t_mu2_gxe,
        t_mu_gxe,
        t_varWeights_gxe);
  //ptr_gSAIGEobj->m_flagSparseGRM = false;
}


/*
// [[Rcpp::export]]
void setSparseSigmaInCPP(int r, arma::umat & t_locationMatinR, arma::vec & t_valueVecinR)
{
  ptr_gSAIGEobj->setupSparseMat(r, t_locationMatinR, t_valueVecinR);
  ptr_gSAIGEobj->m_flagSparseGRM = true;
}
*/

// [[Rcpp::export]]
Rcpp::List RegionSetUpConditional_binary_InCPP(arma::vec & t_weight_cond){

	unsigned int q_cond = (g_saige_obj->m_var_inv_mat_cond).n_rows;
  	//boost::math::beta_distribution<> beta_dist(g_weights_beta[0], g_weights_beta[1]);
  	arma::vec w0_g2_vec_cond(q_cond);
  	double w0_g2_cond, maf_g2_cond;
        for(unsigned int ci = 0; ci < q_cond; ci++){
		//if(!(t_weight_cond.is_zero())){
			w0_g2_cond = t_weight_cond(ci);
		//}else{
                //	MAFG2_cond = (ptr_gSAIGEobj->m_MAF_cond)[ci];
                //	w0G2_cond = boost::math::pdf(beta_dist, MAFG2_cond);
		//}
                	w0_g2_vec_cond.at(ci) = w0_g2_cond;
        }
	unsigned int nt = g_saige_obj->m_trait_type_vec.size();
	arma::mat var_mat_weighted_cond_sub;
	arma::mat m_var_mat_weighted_cond(q_cond, q_cond*nt);
	unsigned int startimt, endimt;
	arma::mat wo_g2_mat_cond = w0_g2_vec_cond * (w0_g2_vec_cond.t());
	for(unsigned int i_mt = 0; i_mt < nt; i_mt++){
		startimt = i_mt*q_cond;
		endimt = (i_mt+1)*q_cond - 1;
		var_mat_weighted_cond_sub = wo_g2_mat_cond % ((g_saige_obj->m_var_mat_cond).cols(startimt, endimt));
		m_var_mat_weighted_cond.cols(startimt, endimt) = var_mat_weighted_cond_sub;
	}

	 Rcpp::List out_list = Rcpp::List::create(Rcpp::Named("VarMat_G2_cond") = m_var_mat_weighted_cond,
                                          Rcpp::Named("Score_G2_cond") = g_saige_obj->m_tstat_cond,
                                          Rcpp::Named("pval_G2_cond") = g_saige_obj->m_p_cond,
                                          Rcpp::Named("gsum_G2_cond") = g_saige_obj->m_gsum_cond_mat,
                                          Rcpp::Named("qsum_G2_cond") = g_saige_obj->m_qsum_cond_vec
					  );
	 return(out_list);

}


//////// ---------- Main function for region-level analysis --------- ////////////
// [[Rcpp::export]]
Rcpp::List mainRegionInCPP(
                           std::string t_genoType,     // "PLINK", "BGEN"
                           std::vector<std::string> & t_genoIndex_prev,
                           std::vector<std::string> & t_genoIndex,
			   arma::mat & annoIndicatorMat,
			   std::vector<std::string> & t_weightlistvec,
			   arma::vec & maxMAFVec, 
			   arma::vec & minMAFVec, 
                           std::string t_outputFile,
			   std::vector<std::string> & t_traitType,
                           unsigned int t_n,           // sample size  
                           arma::mat & P1Mat,            // edited on 2021-08-19: to avoid repeated memory allocation of P1Mat and P2Mat
                           arma::mat & P2Mat, 
			   std::string t_regionTestType, 
			   bool t_isImputation,
                           arma::mat & t_Beta_param,            // edited on 2021-08-19: to avoid repeated memory allocation of P1Mat and P2Mat
			   arma::mat & t_weight,
			   arma::mat & t_weight_cond,
			   bool t_isIncludeNoWeights,
			   bool t_isSingleinGroupTest,
			   bool t_isOutputMarkerList, 
			   std::vector<std::string> & annoStringVec,
			   std::string regionName, 
			   bool t_isFastTest,
			   bool t_isMoreOutput) 
{


  std::cout << "mainRegion" << std::endl;
  TempFileGuard chunk_files; // the .bin chunk files below, removed also when this call throws

  //create the output list
  Rcpp::List out_list = Rcpp::List::create();
  //arma::vec timeoutput1 = getTime();

  //set up weights
  bool is_weight_customized = false;
  unsigned int q0 = t_genoIndex.size();                 // number of markers (before QC) in one region
 unsigned int q_weight_customize = 0; 
 if(!(t_weight.is_zero()) && t_weight.n_rows == q0){
        is_weight_customized = true;
        q_weight_customize = t_weight.n_cols;
 }

  unsigned int q_weight_beta = 0;
  bool is_beta_weight = false;
  if(!t_Beta_param.is_zero()){
     	is_beta_weight = true;
	q_weight_beta = t_Beta_param.n_rows;
  }

  unsigned int q_anno = annoIndicatorMat.n_cols;
  unsigned int q_maf = maxMAFVec.n_elem;
  unsigned int q_weight = q_weight_customize + q_weight_beta;
  if(t_isIncludeNoWeights){
	q_weight = q_weight + 1;
  }
  arma::vec w0_vec(q_weight);

  
  unsigned int q_anno_maf = q_anno*q_maf;
  unsigned int q_anno_maf_weight = q_anno*q_maf*q_weight;
  arma::mat geno_ur_mat(t_n, q_anno_maf_weight, arma::fill::zeros);
  unsigned int q = q0 + q_anno_maf_weight;
  unsigned int q_mult_trait = q * t_traitType.size(); 

  arma::imat anno_maf_indicator_mat(q, q_anno_maf_weight, arma::fill::zeros);
  arma::ivec anno_maf_indicator_vec(q_anno_maf_weight);
  anno_maf_indicator_vec.zeros();
  arma::vec max_maf_per_anno(q_anno, arma::fill::zeros);
  arma::vec min_maf_per_anno(q_anno, arma::fill::ones);
  arma::vec MAFIndicatorVec(maxMAFVec.n_elem);
  MAFIndicatorVec.zeros();


  //setting up conditional markers  
  unsigned int q_cond = (g_saige_obj->m_var_inv_mat_cond).n_rows;
  unsigned int nw_cond = t_weight_cond.n_cols;

  arma::rowvec g1tilde_p_g2tilde_vec(q_cond);
  //boost::math::beta_distribution<> beta_dist(g_weights_beta[0], g_weights_beta[1]);
  bool is_condition = g_saige_obj->m_is_condition;
  arma::vec w0_g2_vec_cond(q_cond);
  double w0_g2_cond, maf_g2_cond;
  arma::mat p1_matsub, p2_matsub;


  
  t_weight_cond.print("t_weight_cond");

  //arma::mat t_weight_cond_mat = ptr_gSAIGEobj->m_G2_Weight_cond;
  arma::mat w0_g2_mat_cond(q_cond, q_cond*q_weight);

  if(is_condition){
  /*
	for(unsigned int ci = 0; ci < q_cond; ci++){
		//if(!(t_weight_cond.is_zero())){
			w0G2_cond = t_weight_cond(ci);
		//}else{	
		//	MAFG2_cond = (ptr_gSAIGEobj->m_MAF_cond)[ci];	
  		//	w0G2_cond = boost::math::pdf(beta_dist, MAFG2_cond);
		//}	
		w0G2Vec_cond.at(ci) = w0G2_cond;
	}

  */
   	for(unsigned int ci = 0; ci < q_weight; ci++){    
		w0_g2_vec_cond = (g_saige_obj->m_g2_weight_cond).col(ci);			
		w0_g2_mat_cond.cols(q_cond*ci, q_cond*(ci+1)-1) = w0_g2_vec_cond * (w0_g2_vec_cond.t());
	}
  }


  arma::mat geno_sum_mat(t_n, q_anno_maf_weight, arma::fill::zeros); //for Phi_cc for binary traits and BURDEN test
  arma::vec geno_sumcount_noweight(q_anno_maf_weight, arma::fill::zeros);
  //arma::sp_mat genoSumMat_sp(t_n, q_anno_maf); //for Phi_cc for binary traits and BURDEN test
  std::vector<double> beta_c_vec(q_mult_trait, arma::datum::nan);         // beta value for ALT allele
  std::vector<double> se_beta_c_vec(q_mult_trait, arma::datum::nan);
  std::vector<double> pval_c_vec(q_mult_trait, arma::datum::nan);
  std::vector<double> tstat_c_vec(q_mult_trait, arma::datum::nan);
  std::vector<double> var_t_c_vec(q_mult_trait, arma::datum::nan);
  std::vector<double> pval_na_c_vec(q_mult_trait, arma::datum::nan);
  arma::mat g1tilde_p_g2tilde_weighted_mat(q_mult_trait, q_cond * q_weight);
  //group test output
  //arma::vec MAC_GroupVec = arma::zeros<vec>(q_anno_maf);

  arma::vec mac_group_vec(q_anno_maf_weight);
  mac_group_vec.zeros();
  arma::vec mac_case_group_vec(q_anno_maf_weight);
  mac_case_group_vec.zeros();
  arma::vec mac_control_group_vec(q_anno_maf_weight);
  mac_control_group_vec.zeros();
  arma::vec num_rare_group_vec(q_anno_maf_weight);
  num_rare_group_vec.zeros();
  arma::vec num_ultra_rare_group_vec(q_anno_maf_weight);
  num_ultra_rare_group_vec.zeros();
  arma::vec gtilde_vec;
  double mac_group, mac_casegroup, mac_controlgroup, af_case, af_ctrl, n_case_hom, n_ctrl_het, n_case_het, n_ctrl_hom;
  uint32_t n_case, n_ctrl, N; 

  //single-variant assoc output
  arma::uvec indicator_vec(q, arma::fill::zeros);       // 0: does not pass QC, 1: non-URV, 2: URV
  std::vector<std::string> marker_vec(q);
  std::vector<std::string> chr_vec(q);  // marker IDs
  std::vector<std::string> pos_vec(q);  // marker IDs
  std::vector<std::string> ref_vec(q);  // marker IDs
  std::vector<std::string> alt_vec(q);  // marker IDs
  std::vector<std::string> info_vec(q);    // marker information: CHR:POS:REF:ALT
  std::vector<double> alt_counts_vec(q, arma::datum::nan);    // allele counts of ALT allele.
  std::vector<double> imputation_info_vec(q, arma::datum::nan);    // imputation info of ALT allele.
  std::vector<double> missing_rate_vec(q, arma::datum::nan);
  std::vector<double> alt_freq_vec(q, arma::datum::nan);      // allele frequencies of ALT allele, this is not always < 0.5.
  std::vector<double> mac_vec(q, arma::datum::nan);      // allele frequencies of ALT allele, this is not always < 0.5.
  std::vector<double> maf_vec(q, arma::datum::nan);      // allele frequencies of ALT allele, this is not always < 0.5.
  std::vector<double> af_case_vec(q_mult_trait, arma::datum::nan);      // allele frequencies of ALT allele, this is not always < 0.5.
  std::vector<double> af_ctrl_vec(q_mult_trait, arma::datum::nan);      // allele frequencies of ALT allele, this is not always < 0.5.
  std::vector<uint32_t> n_case_vec(q_mult_trait, arma::datum::nan);      // allele frequencies of ALT allele, this is not always < 0.5.
  std::vector<uint32_t> n_ctrl_vec(q_mult_trait, arma::datum::nan);      // allele frequencies of ALT allele, this is not always < 0.5.
  std::vector<double>  n_case_hom_vec(q_mult_trait, arma::datum::nan);
  std::vector<double>  n_ctrl_het_vec(q_mult_trait, arma::datum::nan);
  std::vector<double>  n_case_het_vec(q_mult_trait, arma::datum::nan);
  std::vector<double>  n_ctrl_hom_vec(q_mult_trait, arma::datum::nan);
  std::vector<uint32_t> n_vec(q_mult_trait, arma::datum::nan);      // allele frequencies of ALT allele, this is not always < 0.5.
  std::vector<double> beta_vec(q_mult_trait, arma::datum::nan);         // beta value for ALT allele
  std::vector<double> se_beta_vec(q_mult_trait, arma::datum::nan);
  std::vector<double> pval_vec(q_mult_trait, arma::datum::nan);
  std::vector<double> tstat_vec(q_mult_trait, arma::datum::nan);
  std::vector<double> tstat_vec_flip(q_mult_trait, arma::datum::nan);
  std::vector<double> gy_vec(q_mult_trait, arma::datum::nan);
  std::vector<double> var_t_vec(q_mult_trait, arma::datum::nan);
  std::vector<double> pval_na_vec(q_mult_trait, arma::datum::nan);  
  std::vector<bool>  is_spa_converge_vec(q_mult_trait);

  unsigned int m1 = g_region_max_markers_cutoff;     // number of markers in all chunks expect for the last chunk
  // P2Mat should be of dimension: t_n * m1 
  // Suppose that 
  // n is the sample size in analysis 
  // m (<q) is the number of markers that pass the marker-level QC (e.g., g_missingRate_cutoff and g_region_maxMAF_cutoff)
  // VarMat (m x m) is the variance matrix of these m markers
  // VarMat = P1Mat %*% P2Mat, where P1Mat is of (m x n) and P2Mat is of (n x m)
  // Added on 09-17-2021: we collapse all ultra-rare variants (URV) to get one "fake" marker. 
  // That part has been moved to function mainRegionURVInCPP()
  
  std::vector<unsigned int> m_pass_cv_vec;
    
  // conduct marker-level analysis
  double beta, se_beta, pval, pval_no_spa, tstat, var_t, gy;
  double beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c;
  bool is_spa_converge, is_gtilde, is_firth, is_firth_converge;
  arma::vec p1_vec(t_n), p2_vec(t_n);
  //arma::vec GVec(t_n);
  //arma::vec GZeroVec(t_n);

  int n = g_saige_obj->m_n;

  if(g_n_unique > 0){
    n = g_n_unique;
  }

  arma::vec g_vec(n);


  std::vector<uint> index_zero_vec;
  std::vector<uint> index_non_zero_vec;

  //variance ratio
  bool has_var_ratio = true;;
  bool is_single_variance_ratio = true;

  if((g_saige_obj->m_var_ratio_null_mt).n_rows > 1){
    is_single_variance_ratio = false;
  }else{
    is_single_variance_ratio = true;
    //ptr_gSAIGEobj->assignSingleVarianceRatio(ptr_gSAIGEobj->m_flagSparseGRM_cur, false);
  }  
  // initiate chunk information
  unsigned int nchunks = 0; //number of chunks
  unsigned int ichunk = 0; //ith chunk
  unsigned int i1_in_chunk = 0; //i1th marker in ith chunk
  unsigned int i1 = 0;    // index of Markers (non-URV)
  unsigned int i2 = 0;    // index of Markers (Ultra-Rare Variants, URV)
  unsigned int jm, jmr; 

  double cctpval;
  double cctpval_cond;


  arma::ivec ichunk_vec(t_traitType.size());
  ichunk_vec.zeros();
  arma::ivec i1_in_chunk_vec(t_traitType.size());
  i1_in_chunk_vec.zeros();
  arma::ivec nchunks_vec(t_traitType.size());
  nchunks_vec.zeros();
  arma::ivec i1_vec(t_traitType.size());
  i1_vec.zeros();
  arma::ivec i2_vec(t_traitType.size());
  i2_vec.zeros();




  // cycle for q0 markers
  for(unsigned int i = 0; i < q0; i++)
  {
    // marker-level information
    double alt_freq, alt_counts, missing_rate, impute_info;
    std::vector<uint32_t> index_for_missing;
    std::string chr, ref, alt, marker;
    uint32_t pd;
    bool flip = false;
    bool is_output_index_for_missing = true;
    bool is_only_output_non_zero = false;

    //GVec.resize(t_n);
    g_vec.zeros();

    uint64_t g_index, g_index_prev;
    parse_genotype_indices(t_genoType, t_genoIndex_prev, t_genoIndex, i, g_index_prev, g_index);


    bool is_read_marker = unified_get_one_marker(t_genoType, g_index_prev, g_index, ref, alt, marker, pd, chr, alt_freq, alt_counts, missing_rate, impute_info,
                                          is_output_index_for_missing, // bool t_isOutputIndexForMissing,
                                          index_for_missing,
                                          is_only_output_non_zero, // bool t_isOnlyOutputNonZero,
                                          index_non_zero_vec,
					  g_vec,
					  t_isImputation);

   //arma::vec timeoutput2a = getTime();
   //printTime(timeoutput1a, timeoutput2a, "Unified_getOneMarker");

   if(!is_read_marker){
      std::cout << "ERROR: Reading " <<  i << "th marker failed." << std::endl;
      break;
    }	    
    std::string pds = std::to_string(pd);
    std::string info = chr+":"+std::to_string(pd)+":"+ref+":"+alt;

    double maf = std::min(alt_freq, 1 - alt_freq);
    double w0;
    //double MAC = MAF * 2 * t_n * (1 - missingRate);   // checked on 08-10-2021
    double mac = maf * 2 * n * (1 - missing_rate);   // checked on 08-10-2021
    flip = impute_geno_and_flip(g_vec, alt_freq, alt_counts, index_for_missing, g_impute_method, g_dosage_zerod_cutoff, g_dosage_zerod_mac_cutoff, mac, index_zero_vec, index_non_zero_vec);
    maf = std::min(alt_freq, 1 - alt_freq);
    arma::uvec index_zero_vec_arma, index_non_zero_vec_arma, index_non_zero_vec_arma0;
    arma::vec t_g_vec0;
    //std::cout << "g_n_unique " << g_n_unique << std::endl;
    
    
    index_zero_vec_arma = arma::conv_to<arma::uvec>::from(index_zero_vec);
    index_non_zero_vec_arma = arma::conv_to<arma::uvec>::from(index_non_zero_vec);


/*
    if(g_n_unique == 0){
      t_GVec0 = GVec;
      indexNonZeroVec_arma0 = indexNonZeroVec_arma;
    }else{
      //t_GVec0 = GVec.elem(g_dup_sample_Index);
      //t_GVec.set_size(t_GVec0.n_elem);
      //t_GVec = t_GVec0;
      t_GVec0 = g_I_longl_mat * GVec;
      //indexZeroVec_arma0 = arma::find(t_GVec0 == 0.0);
      indexNonZeroVec_arma0 = arma::find(t_GVec0 > 0.0);
      double altCounts_new = arma::sum(t_GVec0);
      gtildeVec.set_size(t_GVec0.n_elem);
      //GVec.resize(t_n);
      //GVec.zeros();
      //GVec = t_GVec0;
      altCounts = arma::accu(t_GVec0);
      altFreq = altCounts/(2*double(t_n));
    }
*/

    //int GVecn = GVec.n_elem;
    //std::cout << "GVecn " << GVecn << std::endl;
    //MAF = std::min(altFreq, 1 - altFreq);
    mac = std::min(alt_counts, t_n *2 - alt_counts);
    chr_vec.at(i) = chr;
    pos_vec.at(i) = pds;
    ref_vec.at(i) = ref;
    alt_vec.at(i) = alt;
    marker_vec.at(i) = marker;             // marker IDs
    info_vec.at(i) = info;                 // marker information: CHR:POS:REF:ALT
    alt_freq_vec.at(i) = alt_freq;           // allele frequencies of ALT allele, this is not always < 0.5.
    missing_rate_vec.at(i) = missing_rate;

    alt_counts_vec.at(i) = alt_counts;
    mac_vec.at(i) = mac;
    maf_vec.at(i) = maf;
    imputation_info_vec.at(i) = impute_info;

  for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
    unsigned int j_mt = i_mt*q+i;
    //arma::vec timeoutput3a = getTime();
    //printTime(timeoutput2a, timeoutput3a, "Unified_getOneMarker 2");
   if((missing_rate > g_missing_rate_cutoff) || (maf > g_max_maf_limit) || (maf < g_marker_min_maf_cutoff) || (mac < g_marker_min_mac_cutoff) || (impute_info < g_marker_min_info_cutoff)){
      continue;
   }else{
     if(i_mt == 0){	
	 for(unsigned int w = 0; w < q_weight_customize; w++){
		w0_vec(w) = t_weight(i,w); 
	 }
   	for(unsigned int w = 0; w < q_weight_beta; w++){
		boost::math::beta_distribution<> beta_dist(t_Beta_param(w,0), t_Beta_param(w,1));
	        w0_vec(w+q_weight_customize) = boost::math::pdf(beta_dist, maf);;
	}
	
	if(t_isIncludeNoWeights){
		w0_vec(q_weight_customize+q_weight_beta) = 1;
	}
     } //if(i_mt == 0){

    uint n_non_zero = index_non_zero_vec_arma.n_elem;
    g_saige_obj->assign_for_itrait(i_mt);

    if(mac > g_region_min_mac_cutoff){  // not Ultra-Rare Variants

      indicator_vec.at(i) = 1;      
      if(i1_in_chunk_vec(i_mt) == 0 && i_mt == 0){
        std::cout << "Start analyzing chunk " << ichunk << "....." << std::endl;
      }


      //double MAC, bool issparseforVR, bool isnoXadj, bool issample

      if(t_regionTestType != "BURDEN" || t_isSingleinGroupTest){ //perform single-variant assoc tests 
   
   
   
        //set_varianceRatio(MAC, isSingleVarianceRatio);
        if(mac > g_mac_cutoff_for_er || t_traitType.at(i_mt) != "binary"){
   
    if(g_saige_obj->m_pval_cutoff_for_fast_test < 1.0){

      g_saige_obj->set_flag_sparse_grm_cur(false);
      if(is_single_variance_ratio){
        //ptr_gSAIGEobj->assignSingleVarianceRatio(ptr_gSAIGEobj->m_flagSparseGRM_cur,  ptr_gSAIGEobj->m_isnoadjCov);
        g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur,  false, true);
      }else{
        //hasVarRatio = ptr_gSAIGEobj->assignVarianceRatio(MAC, ptr_gSAIGEobj->m_flagSparseGRM_cur,  ptr_gSAIGEobj->m_isnoadjCov);
        has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, false, true);
      }
	  //ptr_gSAIGEobj->set_flagSparseGRM_cur(false);
	  bool is_sparse_grm_b =  g_saige_obj->m_flag_sparse_grm_cur;
          unified_get_marker_pval(
                    g_vec,
                    false, // bool t_isOnlyOutputNonZero,
          index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, tstat, gy, var_t, alt_freq, is_spa_converge, gtilde_vec, is_gtilde, true, p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, false, true, is_sparse_grm_b);
//   bool t_isER,
//                              bool t_isnoadjCov,
//                             bool t_isSparseGRM)


	if(pval < (g_saige_obj->m_pval_cutoff_for_fast_test)){
	  g_saige_obj->set_flag_sparse_grm_cur(true);
	  if(!is_gtilde){
             g_saige_obj->get_adj_g_fast(g_vec, gtilde_vec, index_non_zero_vec_arma);
	  }
	  if(!is_single_variance_ratio){
            has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, false, true);
          }else{
            g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, false, true);
          }	

	  unified_get_marker_pval(
                    g_vec,
                    false, // bool t_isOnlyOutputNonZero,
          index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, tstat, gy, var_t, alt_freq, is_spa_converge, gtilde_vec, is_gtilde, true, p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, false, false, g_saige_obj->m_flag_sparse_grm_cur);
	}

 }else{//if(ptr_gSAIGEobj->m_pval_cutoff_for_fastTest < 1){
	g_saige_obj->set_flag_sparse_grm_cur(true);
          if(!is_gtilde){
             g_saige_obj->get_adj_g_fast(g_vec, gtilde_vec, index_non_zero_vec_arma);
          }
          if(!is_single_variance_ratio){
            has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, false, true);
          }else{
            g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, false, true);
          }

          unified_get_marker_pval(
                    g_vec,
                    false, // bool t_isOnlyOutputNonZero,
          index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, tstat, gy, var_t, alt_freq, is_spa_converge, gtilde_vec, is_gtilde, true, p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, false, false, g_saige_obj->m_flag_sparse_grm_cur);		

 }//else ptr_gSAIGEobj->m_pval_cutoff_for_fastTest < 1 

	}else{	
          unified_get_marker_pval(
                    g_vec,
                    false, // bool t_isOnlyOutputNonZero,
          index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, tstat, gy, var_t, alt_freq, is_spa_converge, gtilde_vec, is_gtilde, true, p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, true, false, false);
	}

	beta_vec.at(j_mt) = beta * (1 - 2*flip);  // Beta if flip = false, -1 * Beta is flip = true       
        se_beta_vec.at(j_mt) = se_beta;       
        pval_vec.at(j_mt) = pval;
        pval_na_vec.at(j_mt) = pval_no_spa;
        tstat_vec.at(j_mt) = tstat * (1 - 2*flip);
        tstat_vec_flip.at(j_mt) = tstat;
        gy_vec.at(j_mt) = gy;
        var_t_vec.at(j_mt) = var_t;
        is_spa_converge_vec.at(j_mt) = is_spa_converge;

        if(is_condition){ 	
      	  beta_c_vec.at(j_mt) = beta_c * (1 - 2*flip);  // Beta if flip = false, -1 * Beta is flip = true
      	  se_beta_c_vec.at(j_mt) = se_beta_c;
      	  pval_c_vec.at(j_mt) = pval_c;
      	  pval_na_c_vec.at(j_mt) = pval_no_spa_c;
      	  tstat_c_vec.at(j_mt) = tstat_c * (1 - 2*flip);
      	  var_t_c_vec.at(j_mt) = var_t_c;
	  arma::vec g1tilde_p_g2tilde_weighted_vec_sub(q_cond * q_weight); 
	  g1tilde_p_g2tilde_weighted_vec_sub.zeros();
	   for(unsigned int j_wc = 0; j_wc < q_weight; j_wc++){
	       w0_g2_vec_cond = (g_saige_obj->m_g2_weight_cond).col(j_wc);
		//(w0G2Vec_cond).print("w0G2Vec_cond");
		//G1tilde_P_G2tilde_Vec.print("G1tilde_P_G2tilde_Vec");

		g1tilde_p_g2tilde_weighted_vec_sub.subvec(j_wc*q_cond, (j_wc+1)*q_cond-1) = (g1tilde_p_g2tilde_vec % (w0_g2_vec_cond.t()) * (w0_vec(j_wc))).t();
	         //std::cout << "w0 " << w0_vec(j_wc) << std::endl;

	   }		
	       g1tilde_p_g2tilde_weighted_mat.row(j_mt) = g1tilde_p_g2tilde_weighted_vec_sub.t();

        }

        if(t_regionTestType != "BURDEN"){

	  //std::cout << "P1Mat.n_rows " << P1Mat.n_rows << " P1Mat.n_cols " << P1Mat.n_cols << std::endl;
	  //std::cout << "i_mt*q + i1InChunk " << i_mt*q + i1InChunk << std::endl;
	  //std::cout << "i_mt " << i_mt << std::endl;
	  //std::cout << "q " << q << std::endl;
	  //std::cout << "i1InChunk " << i1InChunk << std::endl;
          //P1Mat.row(i1InChunk) = sqrt(ptr_gSAIGEobj->m_varRatioVal)*gtildeVec.t();
          P1Mat.row(i_mt*m1 + i1_in_chunk_vec(i_mt)) = sqrt(g_saige_obj->m_var_ratio_val)*gtilde_vec.t();
	  //std::cout << "P2Mat.n_rows " << P2Mat.n_rows << " P2Mat.n_cols " << P2Mat.n_cols << std::endl;
          //P2Mat.col(i1InChunk) = sqrt(ptr_gSAIGEobj->m_varRatioVal)*P2Vec;
          P2Mat.col(i_mt*m1 + i1_in_chunk_vec(i_mt)) = sqrt(g_saige_obj->m_var_ratio_val)*p2_vec;
	}
     }//if(t_regionTestType != "BURDEN" || t_isSingleinGroupTest){ 

    //if(i_mt == (t_traitType.size()-1)){
    //i1 += 1;
    //}
    //i1InChunk += 1;
    //
    i1_vec(i_mt) = i1_vec(i_mt) + 1;
    i1_in_chunk_vec(i_mt) = i1_in_chunk_vec(i_mt) + 1;
     //arma::vec timeoutput3aa = getTime();
     //printTime(timeoutput3a, timeoutput3aa, "Unified_getOneMarker 3a");
     arma::vec dosage_case, dosage_ctrl;
     if(t_traitType.at(i_mt) == "binary"){
       if(t_traitType.size() > 1){
        g_saige_obj->assign_for_itrait_binaryindices(i_mt);
       }	
        dosage_case = g_vec.elem(g_saige_obj->m_case_indices);
        dosage_ctrl = g_vec.elem(g_saige_obj->m_ctrl_indices);
        mac_casegroup = arma::accu(dosage_case);
        mac_controlgroup = arma::accu(dosage_ctrl);	
    }
      //arma::vec timeoutput3ab = getTime();
      //printTime(timeoutput3aa, timeoutput3ab, "Unified_getOneMarker 3b");
      //arma::vec MAFIndicatorVec(maxMAFVec.n_elem);
   //std::cout << "i_mt first loop a " << i_mt << std::endl; 
   if(i_mt == 0){
      MAFIndicatorVec.zeros();
      MAFIndicatorVec.elem( find(maxMAFVec >= maf && minMAFVec < maf) ).ones();	
      anno_maf_indicator_vec.zeros();
    for(unsigned int r = 0; r < q_weight; r++){
      for(unsigned int j = 0; j < q_anno; j++){
        if(annoIndicatorMat(i,j) == 1){
		max_maf_per_anno(j) = std::max(max_maf_per_anno(j), maf);
		min_maf_per_anno(j) = std::min(min_maf_per_anno(j), maf);
		for(unsigned int m = 0; m < q_maf; m++){
			if(MAFIndicatorVec(m) == 1){
			
			   //arma::vec timeoutput3ab0 = getTime();
					jm = j*q_maf + m;	
					jmr = r*q_maf*q_anno + j*q_maf + m;
					anno_maf_indicator_vec(jmr) = 1;
					mac_group_vec(jmr) = mac_group_vec(jmr) + mac;
					if(t_traitType.at(i_mt) == "binary"){
						mac_case_group_vec(jmr) = mac_case_group_vec(jmr) + mac_casegroup;
						mac_control_group_vec(jmr) = mac_control_group_vec(jmr) + mac_controlgroup;
						//genoSumMat.col(jm) = genoSumMat.col(jm) + w0*GVec;
					}
					w0 = w0_vec(r);
					for(unsigned int k = 0; k < n_non_zero; k++){

					//std::cout << "genoSumMat.n_rows " << genoSumMat.n_rows << std::endl;
					//std::cout << "genoSumMat.n_cols " << genoSumMat.n_cols << std::endl;
					//indexNonZeroVec_arma0.print("indexNonZeroVec_arma0");
					//std::cout << "t_GVec0.n_elem " << t_GVec0.n_elem << std::endl;
					geno_sumcount_noweight(jmr) = geno_sumcount_noweight(jmr) + g_vec(index_non_zero_vec_arma(k));

					
					//genoSumMat(indexNonZeroVec_arma(k), jm) = genoSumMat(indexNonZeroVec_arma(k), jm) + w0*t_GVec0(indexNonZeroVec_arma0(k));
					geno_sum_mat(index_non_zero_vec_arma(k), jmr) = geno_sum_mat(index_non_zero_vec_arma(k), jmr) + w0*g_vec(index_non_zero_vec_arma(k));
					//std::cout << "genoSumcount_noweight.n_elem " << genoSumcount_noweight.n_elem << std::endl;

					//genoSumcount_noweight(jm) = genoSumcount_noweight(jm) + t_GVec0(indexNonZeroVec_arma0(k));
					}
					num_rare_group_vec(jmr) = num_rare_group_vec(jmr) + 1;					
			}//if(MAFIndicatorVec(m) == 1){ 

			//std::cout << "jm " << jm << std::endl;
	
  //arma::vec timeoutput3ab2 = getTime();
  //printTime(timeoutput3ab1, timeoutput3ab2, "Unified_getOneMarker 3b2");
			}

		}	
        }
      }
  //arma::vec timeoutput3ac = getTime();
   //    printTime(timeoutput3ab, timeoutput3ac, "Unified_getOneMarker 3c");
     anno_maf_indicator_mat.row(i) = anno_maf_indicator_vec.t();

   }//   if(i_mt == 0){

     if(t_regionTestType != "BURDEN" || t_isSingleinGroupTest){
      if(t_traitType.at(i_mt) == "binary"){
        af_case = arma::mean(dosage_case) /2;
        af_ctrl = arma::mean(dosage_ctrl) /2;
        if(flip){
          af_case = 1-af_case;
           af_ctrl = 1-af_ctrl;
        }
        af_case_vec.at(j_mt) = af_case;
        af_ctrl_vec.at(j_mt) = af_ctrl;
	n_case = dosage_case.n_elem;
	n_ctrl = dosage_ctrl.n_elem;
        n_case_vec.at(j_mt) = n_case;
        n_ctrl_vec.at(j_mt) = n_ctrl;


        arma::uvec n_case_ctrl_het_hom0;
        if(t_isMoreOutput){
          n_case_ctrl_het_hom0 = arma::find(dosage_case <= 2 && dosage_case >=1.5);
          n_case_hom_vec.at(j_mt)  = n_case_ctrl_het_hom0.n_elem;
          n_case_ctrl_het_hom0 = arma::find(dosage_case < 1.5 && dosage_case >= 0.5);
          n_case_het_vec.at(j_mt) = n_case_ctrl_het_hom0.n_elem;
          n_case_ctrl_het_hom0 = arma::find(dosage_ctrl <= 2 && dosage_ctrl >=1.5);
          n_ctrl_hom_vec.at(j_mt) = n_case_ctrl_het_hom0.n_elem;
          n_case_ctrl_het_hom0 = arma::find(dosage_ctrl < 1.5 && dosage_ctrl >= 0.5);
          n_ctrl_het_vec.at(j_mt) = n_case_ctrl_het_hom0.n_elem;
          if(flip){
                n_case_hom_vec.at(j_mt) = n_case - n_case_het_vec.at(j_mt) -  n_case_hom_vec.at(j_mt);
                n_ctrl_hom_vec.at(j_mt) = n_ctrl - n_ctrl_het_vec.at(j_mt) - n_ctrl_hom_vec.at(j_mt);
          }
        }
      }else if(t_traitType.at(i_mt) == "quantitative" || t_traitType.at(i_mt) == "count"){
        n_vec.at(j_mt) = t_n;
      }      
     } //if(t_regionTestType != "BURDEN" || t_isSingleinGroupTest){

      //arma::vec timeoutput4a = getTime();
      //printTime(timeoutput3ab, timeoutput4a, "Unified_getOneMarker 3");

    }else{   // Ultra-Rare Variants (URV)
     if(i_mt == 0){

      indicator_vec.at(i) = 2;
      arma::vec maf_indicator_vec(maxMAFVec.n_elem);
      maf_indicator_vec.zeros();
      maf_indicator_vec.elem( find(maxMAFVec >= maf && minMAFVec < maf) ).ones();
      anno_maf_indicator_vec.zeros();
for(unsigned int r = 0; r < q_weight; r++){
      for(unsigned int j = 0; j < q_anno; j++){
        if(annoIndicatorMat(i,j) == 1){
		max_maf_per_anno(j) = std::max(max_maf_per_anno(j), maf);
		min_maf_per_anno(j) = std::min(min_maf_per_anno(j), maf);
		for(unsigned int m = 0; m < q_maf; m++){
                        if(maf_indicator_vec(m) == 1){
					jm = j*q_maf + m;	
					jmr = r*q_maf*q_anno + j*q_maf + m;
					anno_maf_indicator_vec(jmr) = 2;
					w0 = w0_vec(r);
					if(q_weight_beta > 0 && r >= q_weight_customize){
						w0 = 1;
					}
				//if(!isWeightCustomized){
				//  for(unsigned int k = 0; k < nNonZero; k++){
				//	genoURMat(indexNonZeroVec_arma(k), jm) = std::max(genoURMat(indexNonZeroVec_arma(k), jm), t_GVec0(indexNonZeroVec_arma(k)));
				//  }
					//genoURMat.col(jm) = arma::max(genoURMat.col(jm), GVec);
				//}else{
                                  	for(unsigned int k = 0; k < n_non_zero; k++){

						geno_ur_mat(index_non_zero_vec_arma(k), jmr) = std::max(geno_ur_mat(index_non_zero_vec_arma(k), jmr) , w0 * (g_vec(index_non_zero_vec_arma(k))));
					//weightURMat_cnt(indexNonZeroVec_arma(k), jm) = weightURMat_cnt(indexNonZeroVec_arma(k), jm) + 1;
				  	}
				  	num_ultra_rare_group_vec(jmr) = num_ultra_rare_group_vec(jmr) + 1;
				//}
				}
			}
		}
	}
      }
      anno_maf_indicator_mat.row(i) = anno_maf_indicator_vec.t();

      i2 += 1;
     }//if(i_mt == 0){
    }//else{   // Ultra-Rare Variants (URV)


 //}//else if((missingRate > g_missingRate_cutoff) || (MAF > g_maxMAFLimit) || (MAF < g_marker_minMAF_cutoff) || (MAC < g_marker_minMAC_cutoff) || (imputeInfo < g_marker_minINFO_cutoff)){
//
   
    //std::cout << "i_mt first loop " << i_mt << std::endl; 

    if(i1_in_chunk_vec(i_mt) == m1){
      //std::cout << "In chunks 0-" << ichunk << ", " << i2 << " markers are ultra-rare and " << i1 << " markers are not ultra-rare." << std::endl;
      if(i_mt == 0){
      std::cout << "In chunks 0-" << ichunk_vec(i_mt) << ", " << i2 << " markers are ultra-rare and " << i1_vec(i_mt) << " markers are not ultra-rare." << std::endl;
	}
	if(t_regionTestType != "BURDEN"){
        p1_matsub = P1Mat.rows(i_mt*m1, i_mt*m1 + i1_in_chunk_vec(i_mt) -1);
	p2_matsub = P2Mat.cols(i_mt*m1, i_mt*m1 + i1_in_chunk_vec(i_mt) -1);
        //std::cout << "ichunk " << ichunk << "i_mt " << i_mt << std::endl;
	save_temp_matrix(p1_matsub, t_outputFile + "_P1Mat_Chunk_" + std::to_string(ichunk_vec(i_mt)) + "_trait_"+std::to_string(i_mt)+".bin", chunk_files);
	save_temp_matrix(p2_matsub, t_outputFile + "_P2Mat_Chunk_" + std::to_string(ichunk_vec(i_mt))  + "_trait_"+std::to_string(i_mt) + ".bin", chunk_files);
        //P1Mat.save(t_outputFile + "_P1Mat_Chunk_" + std::to_string(ichunk) + ".bin");
        //P2Mat.save(t_outputFile + "_P2Mat_Chunk_" + std::to_string(ichunk) + ".bin");
        //P1Mat.rows(i_mt*q_multTrait, i_mt*q_multTrait + i1InChunk -1).save(t_outputFile + "_P1Mat_Chunk_" + std::to_string(ichunk) + "_trait_"+std::to_string(i_mt)+".bin");
        //P2Mat.cols(i_mt*q_multTrait, i_mt*q_multTrait + i1InChunk -1).save(t_outputFile + "_P2Mat_Chunk_" + std::to_string(ichunk)  + "_trait_"+std::to_string(i_mt) + ".bin");
      }
      if(i_mt == 0){
      	m_pass_cv_vec.push_back(m1);
      }
      //ichunk += 1;
	ichunk_vec(i_mt) = ichunk_vec(i_mt) + 1;
	//i1InChunk = 0;
	i1_in_chunk_vec(i_mt) = 0;
      	//nchunks = nchunks + 1;
        nchunks_vec(i_mt) = nchunks_vec(i_mt) + 1;
    }
    Rcpp::checkUserInterrupt();

 }//if((missingRate > g_missingRate_cutoff) || (MAF > g_maxMAFLimit) || (MAF < g_marker_minMAF_cutoff) || (MAC < g_marker_minMAC_cutoff) || (imputeInfo < g_marker_minINFO_cutoff)){, else{
  }//for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
  //    int j_mt = i_mt*t_genoIndex.size()+i;

} //  for(unsigned int i = 0; i < q0; i++)



//the second last chunk
 for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
  if(i1_in_chunk_vec(i_mt) != 0){
    //std::cout << "In chunks 0-" << ichunk << ", " << i2 << " markers are ultra-rare and " << i1 << " markers are not ultra-rare." << std::endl;
    if(t_regionTestType != "BURDEN"){	  
      //P1Mat = P1Mat.rows(0, i1InChunk - 1);
      //P2Mat = P2Mat.cols(0, i1InChunk - 1);
      if(i_mt == 0){	
	std::cout << "In chunks 0-" << ichunk_vec(i_mt) << ", " << i2 << " markers are ultra-rare and " << i1_vec(i_mt) << " markers are not ultra-rare." << std::endl;
	}

	p1_matsub = P1Mat.rows(i_mt*m1, i_mt*m1 + i1_in_chunk_vec(i_mt) -1);
        //std::cout << "ichunk " << ichunk_vec(i_mt) << "i_mt " << i_mt << std::endl;
        save_temp_matrix(p1_matsub, t_outputFile + "_P1Mat_Chunk_" + std::to_string(ichunk_vec(i_mt)) + "_trait_"+std::to_string(i_mt) + ".bin", chunk_files);
        //P1Mat.rows(i_mt*q_multTrait, i_mt*q_multTrait + i1InChunk -1).save(t_outputFile + "_P1Mat_Chunk_" + std::to_string(ichunk) + "_trait_"+std::to_string(i_mt) + ".bin");
	p2_matsub = P2Mat.cols(i_mt*m1, i_mt*m1 + i1_in_chunk_vec(i_mt) -1);
	save_temp_matrix(p2_matsub, t_outputFile + "_P2Mat_Chunk_" + std::to_string(ichunk_vec(i_mt)) + "_trait_"+std::to_string(i_mt) + ".bin", chunk_files);
	//P2Mat.cols(i_mt*q_multTrait, i_mt*q_multTrait + i1InChunk -1).save(t_outputFile + "_P2Mat_Chunk_" + std::to_string(ichunk) + "_trait_"+std::to_string(i_mt) + ".bin");
    if(i_mt == 0){
    	m_pass_cv_vec.push_back(i1_in_chunk_vec(0));
    }
        ichunk_vec(i_mt) = ichunk_vec(i_mt) + 1;
        nchunks_vec(i_mt) = nchunks_vec(i_mt) + 1; 
        i1_in_chunk_vec(i_mt) = 0;
     //} 

    }else{
    if(i_mt == 0){
      //for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
        std::cout << "In chunks 0-" << ichunk_vec(i_mt) << ", " << i2 << " markers are ultra-rare and " << i1_vec(i_mt) << " markers are not ultra-rare." << std::endl;
    	m_pass_cv_vec.push_back(i1_in_chunk_vec(0));
    }
	ichunk_vec(i_mt) = ichunk_vec(i_mt) + 1;
	nchunks_vec(i_mt) = nchunks_vec(i_mt) + 1;
	i1_in_chunk_vec(i_mt) = 0;
      //}	

    }
    //}
  }
}

//for all UR variants
if(i2 > 0){
  //int m1new = std::max(m1, q_anno_maf);
  int m1new = std::max(m1, q_anno_maf_weight);

  //genoURMat.print("genoURMat");
  //std::cout << "m1new " << m1new << std::endl;


  if(t_regionTestType != "BURDEN"){
    P1Mat.resize(m1new * t_traitType.size(), P1Mat.n_cols);
    P2Mat.resize(P2Mat.n_rows,m1new * t_traitType.size());
  }
  arma::mat xv, xxvx_inv;
  g_saige_obj->extract_xv_xxvx_inv(xv, xxvx_inv);
  //the last chunk for UR
  unsigned int i_ur, i_i_mt;
 for(unsigned int r = 0; r < q_weight; r++){
  for(unsigned int j = 0; j < q_anno; j++){
   for(unsigned int m = 0; m < q_maf; m++){
   	jm = j*q_maf + m;
	jmr = r*q_anno*q_maf + j*q_maf + m;
	arma::vec geno_ur_vec = geno_ur_mat.col(jmr);

	//std::cout << "jmr " << jmr << std::endl;
	//genoURVec.print("genoURVec");
		



	int n = geno_ur_vec.size();
	arma::uvec index_for_non_zero = arma::find(geno_ur_vec != 0); 
	i_ur = q0 + jmr;
	marker_vec.at(i_ur) = "UR";             // marker IDs
	if(index_for_non_zero.n_elem > 0){
	  double alt_freq = arma::mean(geno_ur_vec)/2;
	  double alt_counts = arma::accu(geno_ur_vec);
	  double missing_rate = 0;
	  double impute_info = 1;
    	  std::string chr, ref, alt, marker;
    	  bool flip = false;
	  std::string info = "UR";	
    	  double maf = std::min(alt_freq, 1 - alt_freq);
	  double w0 = w0_vec(r);
	  double mac = maf * 2 * t_n * (1 - missing_rate);
	  //std::cout << "MAC a " << MAC << std::endl;
	  std::vector<uint32_t> index_for_missing;
    	  flip = impute_geno_and_flip(geno_ur_vec, alt_freq, alt_counts, index_for_missing, g_impute_method, g_dosage_zerod_cutoff, g_dosage_zerod_mac_cutoff, mac, index_zero_vec, index_non_zero_vec);
       	  for(unsigned int k = 0; k < index_for_non_zero.n_elem; k++){
                geno_sum_mat(index_for_non_zero(k), jmr) = geno_sum_mat(index_for_non_zero(k), jmr) + geno_ur_vec(index_for_non_zero(k)) * w0;
                geno_sumcount_noweight(jmr) = geno_sumcount_noweight(jmr) + geno_ur_vec(index_for_non_zero(k));
          }
	//genoURVec.print("genoURVec 2");
	//MAC = arma::accu(genoURVec);
	//std::cout << "MAC bb " << MAC << std::endl;



  	 if(t_regionTestType != "BURDEN"){
	    arma::vec geno_sum_matvec1 = geno_sum_mat.col(jmr);
	    arma::vec geno_sum_matvec2 = xv * geno_sum_matvec1;
	    arma::vec geno_sum_matvec3 = geno_sum_matvec1 - xxvx_inv * geno_sum_matvec2;
	    geno_sum_mat.col(jmr) = geno_sum_matvec3;
          }//if(t_regionTestType != "BURDEN"){

	  mac = maf * 2 * t_n * (1 - missing_rate);   // checked on 08-10-2021
	  //std::cout << "MAC b " << MAC << std::endl;
          arma::uvec index_zero_vec_arma, index_non_zero_vec_arma;
    for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
	 if(t_regionTestType != "BURDEN" || t_isSingleinGroupTest){

	if(i_mt == 0){
	    anno_maf_indicator_vec.zeros();
	    anno_maf_indicator_vec(jmr) = 1;
	    anno_maf_indicator_mat.row(i_ur) = anno_maf_indicator_vec.t();
    	    info_vec.at(i_ur) = info;                 // marker information: CHR:POS:REF:ALT
    	    alt_freq_vec.at(i_ur) = alt_freq;	// allele frequencies of ALT allele, this is not always < 0.5.
	    alt_counts_vec.at(i_ur) = alt_counts;
	    missing_rate_vec.at(i_ur) = missing_rate;
    	    mac_vec.at(i_ur) = mac;
    	    maf_vec.at(i_ur) = maf;
            index_zero_vec_arma = arma::conv_to<arma::uvec>::from(index_zero_vec);
            index_non_zero_vec_arma = arma::conv_to<arma::uvec>::from(index_non_zero_vec);
	}


         i_i_mt = q*i_mt + q0 + jmr;
         g_saige_obj->assign_for_itrait(i_mt);

	    if(mac <= g_mac_cutoff_for_er && t_traitType.at(i_mt) == "binary"){	

              g_saige_obj->get_marker_pval(geno_ur_vec, index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, alt_freq, tstat, gy, var_t, is_spa_converge, gtilde_vec, is_gtilde, true, p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, true, false, g_saige_obj->m_flag_sparse_grm_cur);
	    }else{
	 if(g_saige_obj->m_pval_cutoff_for_fast_test < 1.0){


	 g_saige_obj->set_flag_sparse_grm_cur(false);
         if(!is_single_variance_ratio){
            has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, false, true);
         }else{
            g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, false, true);
         }

              g_saige_obj->get_marker_pval(geno_ur_vec, index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, alt_freq, tstat, gy, var_t, is_spa_converge, gtilde_vec, is_gtilde, true, p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, false, false, g_saige_obj->m_flag_sparse_grm_cur);
	    if(pval < (g_saige_obj->m_pval_cutoff_for_fast_test)){
	    	g_saige_obj->set_flag_sparse_grm_cur(true);
            	if(!is_gtilde){
               		g_saige_obj->get_adj_g_fast(geno_ur_vec, gtilde_vec, index_non_zero_vec_arma);
            	}
	    	if(!is_single_variance_ratio){
              		has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, false, true);
            	}else{
              		g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, false, true);
            	}

		g_saige_obj->get_marker_pval(geno_ur_vec, index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, alt_freq, tstat, gy, var_t, is_spa_converge, gtilde_vec, is_gtilde, true, p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, false, false, g_saige_obj->m_flag_sparse_grm_cur);
	
	     }//if(pval < (ptr_gSAIGEobj->m_pval_cutoff_for_fastTest))

	    }else{//if(ptr_gSAIGEobj->m_pval_cutoff_for_fastTest < 1.0)
		g_saige_obj->set_flag_sparse_grm_cur(true);
                if(!is_gtilde){
                        g_saige_obj->get_adj_g_fast(geno_ur_vec, gtilde_vec, index_non_zero_vec_arma);
                }
                if(!is_single_variance_ratio){
                        has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, false, true);
                }else{
                        g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, false, true);
                }

                g_saige_obj->get_marker_pval(geno_ur_vec, index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, alt_freq, tstat, gy, var_t, is_spa_converge, gtilde_vec, is_gtilde, true, p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, false, false, g_saige_obj->m_flag_sparse_grm_cur);

	    }

        }


            beta_vec.at(i_i_mt) = beta* (1 - 2*flip);
            se_beta_vec.at(i_i_mt) = se_beta;
            pval_vec.at(i_i_mt) = pval;
            pval_na_vec.at(i_i_mt) = pval_no_spa;
            tstat_vec.at(i_i_mt) = tstat * (1 - 2*flip);
            tstat_vec_flip.at(i_i_mt) = tstat;
            gy_vec.at(i_i_mt) = gy;
            var_t_vec.at(i_i_mt) = var_t;
            is_spa_converge_vec.at(i_i_mt) = is_spa_converge;
            if(is_condition){
              beta_c_vec.at(i_i_mt) = beta_c * (1 - 2*flip);  // Beta if flip = false, -1 * Beta is flip = true
              se_beta_c_vec.at(i_i_mt) = se_beta_c;
              pval_c_vec.at(i_i_mt) = pval_c;
              pval_na_c_vec.at(i_i_mt) = pval_no_spa_c;
              tstat_c_vec.at(i_i_mt) = tstat_c * (1 - 2*flip);
              var_t_c_vec.at(i_i_mt) = var_t_c;

	       arma::vec g1tilde_p_g2tilde_weighted_vec_sub(q_cond * q_weight);
		for(unsigned int j_wc = 0; j_wc < q_weight; j_wc++){
               		w0_g2_vec_cond = (g_saige_obj->m_g2_weight_cond).col(j_wc);
                	//(w0G2Vec_cond).print("w0G2Vec_cond");
                	//G1tilde_P_G2tilde_Vec.print("G1tilde_P_G2tilde_Vec");
                	g1tilde_p_g2tilde_weighted_vec_sub.subvec(j_wc*q_cond, (j_wc+1)*q_cond-1) = (g1tilde_p_g2tilde_vec % (w0_g2_vec_cond.t()) * (w0_vec(j_wc))).t();
               		//std::cout << "w0 " << w0_vec(j_wc) << std::endl;

           	}	
		g1tilde_p_g2tilde_weighted_mat.row(i_i_mt) = g1tilde_p_g2tilde_weighted_vec_sub.t();
              //G1tilde_P_G2tilde_Weighted_Mat.row(i_i_mt) = G1tilde_P_G2tilde_Vec % w0G2Vec_cond.t() * w0;
	      //check cond
            }
        arma::vec dosage_case, dosage_ctrl;

	if(i_mt == 0){
    	    chr_vec.at(i_ur) = "UR";
    	    pos_vec.at(i_ur) = "UR";
    	    ref_vec.at(i_ur) = "UR";
    	    alt_vec.at(i_ur) = "UR";

	    std::string str = std::to_string(maxMAFVec.at(m));
	    str.erase ( str.find_last_not_of('0') + 1, std::string::npos );
	    std::string strmin = std::to_string(minMAFVec.at(m));
	    strmin.erase ( strmin.find_last_not_of('0') + 1, std::string::npos );
    	    marker_vec.at(i_ur) = regionName + ":" + annoStringVec.at(j) + ":" + strmin+":"+str ;
            mac_group_vec(jmr) = mac_group_vec(jmr) + mac;
	} //if(i_mt == 0){
            if(t_traitType.at(i_mt) == "binary"){
	           if(t_traitType.size() > 1){
		              g_saige_obj->assign_for_itrait_binaryindices(i_mt);
		    }
                        dosage_case = geno_ur_vec.elem(g_saige_obj->m_case_indices);
                        dosage_ctrl = geno_ur_vec.elem(g_saige_obj->m_ctrl_indices);
                        mac_casegroup = arma::accu(dosage_case);
                        mac_controlgroup = arma::accu(dosage_ctrl);
                        mac_case_group_vec(jmr) = mac_case_group_vec(jmr) + mac_casegroup;
                        mac_control_group_vec(jmr) = mac_control_group_vec(jmr) + mac_controlgroup;
            //}
          //if(t_traitType.at(i_mt) == "binary"){
            af_case = arma::mean(dosage_case) /2;
            af_ctrl = arma::mean(dosage_ctrl) /2;
            if(flip){
              af_case = 1-af_case;
              af_ctrl = 1-af_ctrl;
            }
            af_case_vec.at(i_i_mt) = af_case;
            af_ctrl_vec.at(i_i_mt) = af_ctrl;
            n_case_vec.at(i_i_mt) = dosage_case.n_elem;
            n_ctrl_vec.at(i_i_mt) = dosage_ctrl.n_elem;
            arma::uvec n_case_ctrl_het_hom0;
            if(t_isMoreOutput){
          	n_case_ctrl_het_hom0 = arma::find(dosage_case <= 2 && dosage_case >=1.5);
          	n_case_hom_vec.at(i_i_mt)  = n_case_ctrl_het_hom0.n_elem;
          	n_case_ctrl_het_hom0 = arma::find(dosage_case < 1.5 && dosage_case >= 0.5);
          	n_case_het_vec.at(i_i_mt) = n_case_ctrl_het_hom0.n_elem;
          	n_case_ctrl_het_hom0 = arma::find(dosage_ctrl <= 2 && dosage_ctrl >=1.5);
          	n_ctrl_hom_vec.at(i_i_mt) = n_case_ctrl_het_hom0.n_elem;
          	n_case_ctrl_het_hom0 = arma::find(dosage_ctrl < 1.5 && dosage_ctrl >= 0.5);
          	n_ctrl_het_vec.at(i_i_mt) = n_case_ctrl_het_hom0.n_elem;
          	if(flip){
                	n_case_hom_vec.at(i_i_mt) = n_case - n_case_het_vec.at(i_i_mt) -  n_case_hom_vec.at(i_i_mt);
                	n_ctrl_hom_vec.at(i_i_mt) = n_ctrl - n_ctrl_het_vec.at(i_i_mt) - n_ctrl_hom_vec.at(i_i_mt);
          	}
            }//if(t_isMoreOutput){

        }else if(t_traitType.at(i_mt) == "quantitative" || t_traitType.at(i_mt) == "count"){
          	n_vec.at(i_i_mt) = n;
        }

      if(t_regionTestType != "BURDEN"){	

	  //std::cout << "ptr_gSAIGEobj->m_varRatioVal " << ptr_gSAIGEobj->m_varRatioVal << std::endl; 
	  //P2Vec.print("P2Vec");
	  P1Mat.row(i_mt*m1new + i1_in_chunk_vec(i_mt)) = sqrt(g_saige_obj->m_var_ratio_val)*gtilde_vec.t();
          //P2Mat.col(i1InChunk) = sqrt(ptr_gSAIGEobj->m_varRatioVal)*P2Vec;
          P2Mat.col(i_mt*m1new + i1_in_chunk_vec(i_mt)) = sqrt(g_saige_obj->m_var_ratio_val)*p2_vec;


        //P1Mat.row(i1InChunk) = sqrt(ptr_gSAIGEobj->m_varRatioVal)*gtildeVec.t();
	//gtildeVec.print("gtildeVec");
        //P2Mat.col(i1InChunk) = sqrt(ptr_gSAIGEobj->m_varRatioVal)*P2Vec;
	//P2Vec.print("P2Vec");

      } //if(t_regionTestType != "BURDEN"){


    }else{//if(t_regionTestType != "BURDEN" || t_isSingleinGroupTest){	
	if(i_mt == 0){
            mac_group_vec(jmr) = mac_group_vec(jmr) + mac;
	}

	    arma::vec dosage_case, dosage_ctrl;
            if(t_traitType.at(i_mt) == "binary"){
		if(t_traitType.size() > 1){
	     		g_saige_obj->assign_for_itrait_binaryindices(i_mt);
		}

                        dosage_case = geno_ur_vec.elem(g_saige_obj->m_case_indices);
                        dosage_ctrl = geno_ur_vec.elem(g_saige_obj->m_ctrl_indices);
                        mac_casegroup = arma::accu(dosage_case);
                        mac_controlgroup = arma::accu(dosage_ctrl);
                        mac_case_group_vec(jmr) = mac_case_group_vec(jmr) + mac_casegroup;
                        mac_control_group_vec(jmr) = mac_control_group_vec(jmr) + mac_controlgroup;
            }
    }
  //}
   	//if(i_mt == (t_traitType.size()-1)){
    		i1_in_chunk_vec(i_mt) = i1_in_chunk_vec(i_mt) + 1;
    		i1_vec(i_mt) = i1_vec(i_mt) + 1;
   	//}

    }//    }//for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){

    }
   }  
  }
 }

  if(i1_in_chunk_vec(0) != 0){
    //nchunks = nchunks + 1;
    if(t_regionTestType != "BURDEN"){
      //P1Mat = P1Mat.rows(0, i1InChunk - 1);
      //P2Mat = P2Mat.cols(0, i1InChunk - 1);
//if(nchunks != 1){
      //P1Mat.save(t_outputFile + "_P1Mat_Chunk_" + std::to_string(ichunk) + ".bin");
      //P2Mat.save(t_outputFile + "_P2Mat_Chunk_" + std::to_string(ichunk) + ".bin");

     for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
      p1_matsub = P1Mat.rows(i_mt*m1new, i_mt*m1new + i1_in_chunk_vec(i_mt) -1);
      p2_matsub = P2Mat.cols(i_mt*m1new, i_mt*m1new + i1_in_chunk_vec(i_mt) -1);
      //std::cout << "ichunk " << ichunk << "i_mt " << i_mt << std::endl;
      save_temp_matrix(p1_matsub, t_outputFile + "_P1Mat_Chunk_" + std::to_string(ichunk_vec(i_mt)) + "_trait_"+std::to_string(i_mt) + ".bin", chunk_files);
      save_temp_matrix(p2_matsub, t_outputFile + "_P2Mat_Chunk_" + std::to_string(ichunk_vec(i_mt)) + "_trait_"+std::to_string(i_mt) + ".bin", chunk_files);
      //P1Mat.rows(i_mt*m1new, i_mt*m1new + i1InChunk -1).save(t_outputFile + "_P1Mat_Chunk_" + std::to_string(ichunk) + "_trait_"+std::to_string(i_mt) + ".bin");
      //P2Mat.col(i_mt*m1new, i_mt*m1new + i1InChunk -1).save(t_outputFile + "_P2Mat_Chunk_" + std::to_string(ichunk) + "_trait_"+std::to_string(i_mt) + ".bin");
	nchunks_vec(i_mt) = nchunks_vec(i_mt) + 1;
	ichunk_vec(i_mt) = ichunk_vec(i_mt) + 1;
	}
    }else{
	for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
		nchunks_vec(i_mt) = nchunks_vec(i_mt) + 1;
		ichunk_vec(i_mt) = ichunk_vec(i_mt) + 1;	
	}	
    }
      //ichunk = ichunk + 1;
//    }
    m_pass_cv_vec.push_back(i1_in_chunk_vec(0));
  }
   //std::cout << "P1Mat.n_rows ok2 " << P1Mat.n_rows << std::endl; 

  }// if(i2 > 0)   


  //std::cout << "HERERERE" << std::endl;

  int m_pass_cv_vecsize = m_pass_cv_vec.size();
  for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
   nchunks_vec(i_mt) = m_pass_cv_vecsize;
  }

arma::mat var_mat, var_matsub;
//(i1, i1);

i1=i1_vec(0);

if(t_regionTestType != "BURDEN"){
  var_mat.resize(i1, i1*t_traitType.size());
  var_matsub.resize(i1, i1);
  //std::cout << "HERERERE b " << std::endl;
  for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){

  //std::cout << "HERERERE c 0" << std::endl;
  //VarMatsub.clear();
  if(nchunks_vec(i_mt) == 1){
    arma::mat var_mat_sub_0 = P1Mat.rows(i_mt*i1, (i_mt+1)*i1-1) * P2Mat.cols(i_mt*i1, (i_mt+1)*i1-1);
    //arma::vec VarMat_sub = VarMat_sub_0.col(0);
    //P1Mat.rows(i_mt*i1, (i_mt+1)*i1-1) * P2Mat.cols(i_mt*i1, (i_mt+1)*i1-1);
  //std::cout << "HERERERE c 0a" << std::endl;
  //
    var_mat.submat(0, i_mt*i1, i1-1, ((i_mt+1)*i1-1)) = var_mat_sub_0; 
  }

  // the region includes more markers than limitation, so P1Mat and P2Mat have been put in hard drive
  //
  //
  //std::cout << "nchunks_vec(i_mt) " << nchunks_vec(i_mt) << std::endl;
  //nchunks_vec.print("nchunks_vec");
  
  //for(unsigned int mp = 0; mp <   mPassCVVec.size(); mp++){
  //	 std::cout << "mp " << mp << "   mPassCVVec.at(mp) " << mPassCVVec.at(mp) << std::endl; 
  //}
  
  //std::cout << "HERERERE c 1" << std::endl;
  if(nchunks_vec(i_mt) > 1)
  {
    int first_row = 0, first_col = 0, last_row = 0, last_col = 0;
    
    for(unsigned int index1 = 0; index1 < nchunks_vec(i_mt); index1++)
    {
      last_row = first_row + m_pass_cv_vec.at(index1) - 1;
      
      std::string p1_mat_file = t_outputFile + "_P1Mat_Chunk_" + std::to_string(index1) + "_trait_"+std::to_string(i_mt) + ".bin";
      
      P1Mat.load(p1_mat_file);
   
       //P1Mat.print("P1Mat");

      if(P1Mat.n_cols == 0) continue;
      
      // off-diagonal sub-matrix
      for(unsigned int index2 = 0; index2 < index1; index2++)
      {
        std::cout << "Analyzing chunks (" << index1 << "/" << nchunks_vec(i_mt) - 1 << ", " << index2 << "/" << nchunks_vec(i_mt) - 1 << ")........" << std::endl;
       
        P2Mat.load(t_outputFile + "_P2Mat_Chunk_" + std::to_string(index2) + "_trait_"+std::to_string(i_mt) + ".bin");
       //P2Mat.print("P2Mat");
        
        if(P2Mat.n_cols == 0) continue;
        arma::mat off_var_mat = P1Mat * P2Mat;
        last_col = first_col + m_pass_cv_vec.at(index2) - 1;
        
        var_matsub.submat(first_row, first_col, last_row, last_col) = off_var_mat;
        var_matsub.submat(first_col, first_row, last_col, last_row) = off_var_mat.t();
        first_col = last_col + 1;
      }
      
      // diagonal sub-matrix
      last_col = first_col + m_pass_cv_vec.at(index1) - 1;
      std::cout << "Analyzing chunks (" << index1 << "/" << nchunks_vec(i_mt) - 1 << ", " << index1 << "/" << nchunks_vec(i_mt) - 1 << ")........" << std::endl;
      //std::cout << "P2Mat.n_cols " << P2Mat.n_cols << std::endl;
      P2Mat.load(t_outputFile + "_P2Mat_Chunk_" + std::to_string(index1)  + "_trait_"+std::to_string(i_mt) + ".bin");
	//P2Mat.print("P2Mat");
	//P1Mat.print("P1Mat");

      //std::cout << "P1Mat.n_rows " << P1Mat.n_rows << " P1Mat.n_cols " << P1Mat.n_cols << std::endl;
      //std::cout << "P2Mat.n_rows " << P2Mat.n_rows << " P2Mat.n_cols " << P2Mat.n_cols << std::endl;
	
      
      arma::mat diag_var_mat = P1Mat * P2Mat;
    
      var_matsub.submat(first_row, first_col, last_row, last_col) = diag_var_mat;
      //diagVarMat.print("diagVarMat") ;
      
      first_row = last_row + 1;
      first_col = 0;
      Rcpp::checkUserInterrupt();
    }
     
    for(unsigned int index1 = 0; index1 < nchunks_vec(i_mt); index1++)
    {
      std::string p1_mat_file = t_outputFile + "_P1Mat_Chunk_" + std::to_string(index1) + "_trait_"+std::to_string(i_mt) + ".bin";
      std::string p2_mat_file = t_outputFile + "_P2Mat_Chunk_" + std::to_string(index1) + "_trait_"+std::to_string(i_mt) + ".bin";
      remove_temp_file(p1_mat_file);
      remove_temp_file(p2_mat_file);
    }
    
    var_mat.submat(0, i_mt*i1, i1-1, ((i_mt+1)*i1-1)) = var_matsub;	
 
//VarMatsub.print("VarMatsub");


    }//if(nchunks > 1)

    //std::cout << "HERERERE c " << std::endl;

  } //    for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){

}  //if(t_regionTestType != "BURDEN"){
//std::cout << "HERERERE a " << std::endl;
//}
//std::cout << "VarMat.n_rows " << VarMat.n_rows << " " << VarMat.n_cols << std::endl;
//VarMat.print("VarMat");
//read and test single markers done
//arma::vec timeoutput2 = getTime();
//printTime(timeoutput1, timeoutput2, "read and test single markers done");
//check the max MAF of all markers
//if there are sets containing the same markers
//arma::uvec q_maf_for_anno(q_anno);
arma::umat q_maf_for_anno(q_anno, q_maf);
q_maf_for_anno.zeros();
arma::uvec uniqmax_ind;
arma::uvec uniqmin_ind;
arma::uvec uniq_ind, uniq_ct;
arma::vec min_maf_sub, max_maf_sub, uniqmax, uniqmin;
arma::uvec min_maf_subind, max_maf_subind;
for(unsigned int j = 0; j < q_anno; j++){
	//maxMAFperAnno.print("maxMAFperAnno");
	//minMAFperAnno.print("minMAFperAnno");
	//maxMAFVec.print("maxMAFVec");
	//minMAFVec.print("minMAFVec");
	arma::uvec jtemp = find(maxMAFVec >= max_maf_per_anno(j) && minMAFVec < min_maf_per_anno(j));
	if(jtemp.n_elem > 1){
		for(unsigned int jt = 1; jt < jtemp.n_elem; jt++){
			q_maf_for_anno(j,jtemp(jt)) = 1;
			//q_maf_for_anno(j) = jtemp.min();
			//q_maf_for_anno.rows() = jtemp.min();
		}
	}

	uniqmax = arma::unique(maxMAFVec);

	for(unsigned int id = 0; id < uniqmax.n_elem; id++){
		uniq_ct = arma::find(maxMAFVec == uniqmax(id));
		//uniq_ct = arma::find(maxMAFVec == maxMAFVec(uniqmax_ind(id)));
		if(uniq_ct.n_elem > 1){
			min_maf_sub = minMAFVec(uniq_ct);
			if(min_maf_sub(0) <  min_maf_per_anno(j)){
				for(unsigned int im = 1; im < uniq_ct.n_elem; im++){
					q_maf_for_anno(j,uniq_ct(im)) = 1;
				}
			}
		}
	}

	uniqmin = arma::unique(minMAFVec);
	for(unsigned int id = 0; id < uniqmin_ind.n_elem; id++){
		uniq_ct = arma::find(minMAFVec == uniqmin(id));
		if(uniq_ct.n_elem > 1){
			max_maf_sub = maxMAFVec(uniq_ct);
			if(max_maf_sub(0) >  max_maf_per_anno(j)){
				for(unsigned int im = 1; im < uniq_ct.n_elem; im++){
					q_maf_for_anno(j,uniq_ct(im)) = 1;
				}
			}
		}	
	}
}


//If only conduct Burden test
arma::vec burden_pval_vec(q_anno_maf_weight * (t_traitType.size()));
burden_pval_vec.fill(-1.0);
arma::vec burden_pval_c_vec(q_anno_maf_weight * (t_traitType.size()));
burden_pval_c_vec.fill(-1.0);
std::vector<std::string> burden_anno_name_vec(q_anno_maf_weight * (t_traitType.size()));
std::vector<std::string> burden_max_maf_name_vec(q_anno_maf_weight * (t_traitType.size()));
std::vector<double> burden_beta_vec(q_anno_maf_weight * (t_traitType.size()));
std::vector<double> burden_se_beta_vec(q_anno_maf_weight * (t_traitType.size()));
//std::vector<double> BURDEN_pval_cVec(q_anno_maf);
std::vector<double> burden_beta_c_vec(q_anno_maf_weight * (t_traitType.size()));
std::vector<double> burden_se_beta_c_vec(q_anno_maf_weight * (t_traitType.size()));



bool iswrite_output = false;
bool isregion = true;
if(!g_saige_obj->m_flag_sparse_grm){
	isregion = false;
}
//Rcpp::DataFrame OUT_BURDEN = Rcpp::DataFrame::create();
unsigned int i_b= 0;
unsigned int q_maf_m;
bool is_poly_marker = true;
std::string anno_name;
double max_maf_name;
unsigned int startt, endt;
//std::cout << "If only conduct Burden test b " << std::endl;
//std::cout << "HERERERE 2" << std::endl;

if(t_regionTestType == "BURDEN"){
for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
  g_saige_obj->assign_for_itrait(i_mt);
  startt = i_mt*q_anno*q_maf*q_weight;
  endt = (i_mt+1)*q_anno*q_maf*q_weight - 1;

     for(unsigned int r = 0; r < q_weight; r++){
     for(unsigned int j = 0; j < q_anno; j++){
       anno_name = annoStringVec[j];
       is_poly_marker = true;	
       for(unsigned int m = 0; m < q_maf; m++){
        q_maf_m = q_maf_for_anno(j,m);
	max_maf_name = maxMAFVec(m); 
	jm = j*q_maf+m;
	//i = jm;
       //if(m <= q_maf_m){
       if(q_maf_m != 1){

	jmr = r*q_anno*q_maf + j*q_maf + m;
	i_b = i_mt*q_anno*q_maf*q_weight + jmr;

        arma::vec geno_sum_vec = geno_sum_mat.col(jmr);
        int n = geno_sum_vec.size();
        arma::uvec index_non_zero_vec_arma = arma::find(geno_sum_vec != 0);
	arma::uvec index_zero_vec_arma = arma::find(geno_sum_vec == 0);
	double alt_counts =  geno_sumcount_noweight(jmr);
	double alt_freq = alt_counts/(2*t_n);
	double mac, maf;
	if(alt_freq > 1){
		maf = 1;
		mac = t_n;
	}else{
		maf = std::min(alt_freq, 1 - alt_freq);
		mac = maf*2*t_n;
	}
	//std::cout << "altCounts " << altCounts << std::endl;
	//std::cout << "altFreq " << altCounts << std::endl;
        double missing_rate = 0;
        double impute_info = 1;
        std::string chr, ref, alt, marker;
        bool flip = false;
        std::string info = "UR";
        //double MAF = std::min(altFreq, 1 - altFreq);
        double w0;
        //double MAC = MAF * 2 * t_n * (1 - missingRate);
        if(index_non_zero_vec_arma.n_elem > 0 && mac >= g_min_gourpmac_for_burdenonly){
	  //if(MAC >= g_min_gourpmac_for_burdenonly){
          is_poly_marker = true;   
	  std::vector<uint32_t> index_for_missing;
			
    	if(is_single_variance_ratio){
       		g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, true);
    	}else{
       		has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, true);
    	}	
	  //arma::vec timeoutput_getp = getTime();
	  if(mac <= g_mac_cutoff_for_er && t_traitType.at(i_mt) == "binary"){
          g_saige_obj->get_marker_pval(geno_sum_vec, index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, alt_freq, tstat, gy, var_t, is_spa_converge, gtilde_vec, is_gtilde, isregion, p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, true, false, g_saige_obj->m_flag_sparse_grm_cur);
	  }else{
		if(g_saige_obj->m_pval_cutoff_for_fast_test < 1.0){
			g_saige_obj->set_flag_sparse_grm_cur(false);
			if(!is_single_variance_ratio){
           			has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, false, true);
         		}else{
            			g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, false, true);
         		}
          		g_saige_obj->get_marker_pval(geno_sum_vec, index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, alt_freq, tstat, gy, var_t, is_spa_converge, gtilde_vec, is_gtilde, isregion, p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, false, false, g_saige_obj->m_flag_sparse_grm_cur);
			if(pval < (g_saige_obj->m_pval_cutoff_for_fast_test)){
                		g_saige_obj->set_flag_sparse_grm_cur(true);
                		if(!is_gtilde){
                        		g_saige_obj->get_adj_g_fast(geno_sum_vec, gtilde_vec, index_non_zero_vec_arma);
                		}
                		if(!is_single_variance_ratio){
                        		has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, false, true);
                		}else{
                        		g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, false, true);
                		}
				g_saige_obj->get_marker_pval(geno_sum_vec, index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, alt_freq, tstat, gy, var_t, is_spa_converge, gtilde_vec, is_gtilde, isregion, p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, false, false, g_saige_obj->m_flag_sparse_grm_cur);
			

			}	


		}else{
			g_saige_obj->set_flag_sparse_grm_cur(true);
                        if(!is_gtilde){
                        	g_saige_obj->get_adj_g_fast(geno_sum_vec, gtilde_vec, index_non_zero_vec_arma);
                        }
                        if(!is_single_variance_ratio){
                        	has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, false, true);
                        }else{
                        	g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, false, true);
                        }
                        g_saige_obj->get_marker_pval(geno_sum_vec, index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, alt_freq, tstat, gy, var_t, is_spa_converge, gtilde_vec, is_gtilde, isregion, p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, false, false, g_saige_obj->m_flag_sparse_grm_cur);	

		}


	  }	  
	  //arma::vec timeoutput_getp2 = getTime();
	  //printTime(timeoutput_getp, timeoutput_getp2, "get p  done");
	  
	  if(is_condition){
	    burden_pval_c_vec(i_b) = pval_c;
	    burden_beta_c_vec.at(i_b) = beta_c;
	    burden_se_beta_c_vec.at(i_b) = se_beta_c;
          }

	   burden_anno_name_vec.at(i_b) = anno_name;
	   std::string str = std::to_string(max_maf_name);
	   str.erase ( str.find_last_not_of('0') + 1, std::string::npos );
	   burden_max_maf_name_vec.at(i_b) = str;
	   burden_pval_vec(i_b) = pval;
	   burden_beta_vec.at(i_b) = beta;
	   burden_se_beta_vec.at(i_b) = se_beta;

        }else{ //if(indexNonZeroVec_arma.n_elem > 0 && MAC >= g_min_gourpmac_for_burdenonly){
	   is_poly_marker = false;	 
	}
     }else{
	if(is_poly_marker){
	  if(is_condition){
            burden_pval_c_vec(i_b) = pval_c;
            burden_beta_c_vec.at(i_b) = beta_c;
            burden_se_beta_c_vec.at(i_b) = se_beta_c;
          }

           burden_anno_name_vec.at(i_b) = anno_name;
           burden_max_maf_name_vec.at(i_b) = std::to_string(max_maf_name);
           burden_pval_vec(i_b) = pval;
           burden_beta_vec.at(i_b) = beta;
           burden_se_beta_vec.at(i_b) = se_beta; 
	 }
     }//else{  //if(q_maf_m != 1){	     
    

      }//for(unsigned int r = 0; r < q_weight; r++){	
     }
   }

//std::cout << "If only conduct Burden test c " << std::endl;
//}//for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
//}
	arma::vec burden_pval_vec_onetrait = burden_pval_vec.subvec(startt, endt);
	   arma::uvec non_missing_pval_vec_ind = arma::find(burden_pval_vec_onetrait >= 0);
	   arma::vec non_missing_pval_vec = burden_pval_vec_onetrait.elem(non_missing_pval_vec_ind);

	   cctpval = CCT_cpp(non_missing_pval_vec);
           if(is_condition){
	   arma::vec burden_pval_c_vec_onetrait = burden_pval_c_vec.subvec(startt, endt);
	   arma::vec non_missing_pval_vec_cond = burden_pval_c_vec_onetrait.elem(non_missing_pval_vec_ind);
	   cctpval_cond = CCT_cpp(non_missing_pval_vec_cond);	   
           }

	   if(!t_isFastTest){
		iswrite_output = true;
	   }else{
		if(g_saige_obj->m_flag_sparse_grm_cur){
			iswrite_output = true;
		}else{
		  if(std::isnan(cctpval) || cctpval >= 0.1){ // empty set is written now, as before
			iswrite_output = true;
		  } 	
		}
	   }
	
	   if(iswrite_output){

//for(unsigned int j_mt = 0; j_mt < t_traitType.size(); j_mt++){

		write_outfile_burden(regionName,
			burden_anno_name_vec,
			burden_max_maf_name_vec,
			burden_pval_vec,
			burden_beta_vec,
			burden_se_beta_vec,
			burden_pval_c_vec,
			burden_beta_c_vec,
			burden_se_beta_c_vec,
			mac_group_vec,
			mac_case_group_vec,
			mac_control_group_vec,
			num_rare_group_vec,
			num_ultra_rare_group_vec,
			cctpval,
			cctpval_cond,
			q_weight,
			q_anno,
			q_maf,
			is_condition,
			i_mt);
	   }else{
	     out_list.push_back(iswrite_output, "iswriteOutput");
	   }

 //arma::vec timeoutput3 = getTime();
 //printTime(timeoutput2, timeoutput3, "burden test done");
 //
 }//for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
 }else{//if(t_regionTestType == "BURDEN"){
  //q_maf_for_anno = q_maf_for_anno + 1;
  out_list.push_back(mac_group_vec, "MAC_GroupVec");
  //OutList.push_back(q_maf_for_anno, "q_maf_for_annoVec");
  out_list.push_back(q_maf_for_anno, "q_maf_for_annoMat");
  if(t_traitType.at(0) == "binary"){
    out_list.push_back(mac_case_group_vec, "MACCase_GroupVec");
    out_list.push_back(mac_control_group_vec, "MACCtrl_GroupVec");
    out_list.push_back(geno_sum_mat, "genoSumMat");
    out_list.push_back(gy_vec, "gyVec");
  }

    out_list.push_back(var_mat, "VarMat");	
    out_list.push_back(maf_vec, "MAFVec");	
    out_list.push_back(tstat_vec_flip, "TstatVec_flip");
  //arma::mat scaled_m_VarInvMat_cond;
    if(is_condition){
 /*  std::cout << "G1tilde_P_G2tilde_Weighted_Mat.n_rows " << G1tilde_P_G2tilde_Weighted_Mat.n_rows << std::endl;	
   std::cout << "G1tilde_P_G2tilde_Weighted_Mat.n_cols " << G1tilde_P_G2tilde_Weighted_Mat.n_cols << std::endl;	
   std::cout << "(ptr_gSAIGEobj->m_VarInvMat_cond).n_rows " << (ptr_gSAIGEobj->m_VarInvMat_cond).n_rows  << std::endl;
   std::cout << "(ptr_gSAIGEobj->m_VarInvMat_cond).n_cols " << (ptr_gSAIGEobj->m_VarInvMat_cond).n_cols  << std::endl;
*/
   arma::mat adj_cond_mat(q_mult_trait, q_cond * q_weight);
   arma::mat var_mat_adj_cond(q_mult_trait, q * q_weight);
   arma::mat var_mat_adj_cond_sub0(q, q * q_weight);
   arma::mat tstat_adj_cond(q_mult_trait, q_weight);
   arma::mat adj_cond_mat_sub(q, q_cond);
   arma::mat var_inv_mat_cond_sub(q_cond, q_cond * q_weight);
   arma::mat var_mat_adj_cond_sub(q,q);
   arma::vec tstat_adj_cond_sub(q);
   arma::vec tstat_cond_sub(q_cond);
   arma::mat g1tilde_p_g2tilde_weighted_mat_sub(q, q_cond);
   arma::mat g1tilde_p_g2tilde_weighted_mat_sub0(q, q_cond * q_weight);
unsigned int startt_qcond, endt_qcond;
   arma::mat w0_g2_mat_cond_sub(q_cond, q_cond);

   for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
  	startt = i_mt*q;
  	endt = (i_mt+1)*q - 1;
	startt_qcond = i_mt*q_cond;
	endt_qcond = (i_mt+1)*q_cond - 1;
	var_inv_mat_cond_sub = (g_saige_obj->m_var_inv_mat_cond).cols(startt_qcond, endt_qcond);
   	tstat_cond_sub = (g_saige_obj->m_tstat_cond).subvec(startt_qcond,endt_qcond);

	//std::cout << "okk6a" << std::endl;

	//std::cout << "G1tilde_P_G2tilde_Weighted_Mat " << G1tilde_P_G2tilde_Weighted_Mat.n_cols << " " << G1tilde_P_G2tilde_Weighted_Mat.n_rows << std::endl;

	for(unsigned int j_wc = 0; j_wc < q_weight; j_wc++){
		//w0G2Mat_cond = (ptr_gSAIGEobj->m_G2_Weight_cond).cols(j_wc*q_cond, (j_wc+1)*q_cond-1);

		//w0G2Mat_cond.print("w0G2Mat_cond");

		w0_g2_mat_cond_sub = w0_g2_mat_cond.cols(j_wc*q_cond, (j_wc+1)*q_cond-1);

		g1tilde_p_g2tilde_weighted_mat_sub0 = g1tilde_p_g2tilde_weighted_mat.rows(startt,endt);
		g1tilde_p_g2tilde_weighted_mat_sub =  g1tilde_p_g2tilde_weighted_mat_sub0.cols(j_wc*q_cond, (j_wc+1)*q_cond-1);
	  	//std::cout << "okk6a 1" << std::endl;
		//VarInvMat_cond_sub.print("VarInvMat_cond_sub");
		//G1tilde_P_G2tilde_Weighted_Mat_sub.print("G1tilde_P_G2tilde_Weighted_Mat_sub");
		//std::cout << "okk6a 1c" << std::endl;
		
		//arma::mat VarInvMat_cond_sub0 = VarInvMat_cond_sub / (w0G2Mat_cond_sub);
		//std::cout << "okk6a 1d" << std::endl;
		//VarInvMat_cond_sub0.print("VarInvMat_cond_sub0");
		//std::cout << "okk6a 1a" << std::endl;

		adj_cond_mat_sub = g1tilde_p_g2tilde_weighted_mat_sub * (var_inv_mat_cond_sub / (w0_g2_mat_cond_sub));
	  //std::cout << "okk6a 1b" << std::endl;
	//w0G2Mat_cond.print("w0G2Mat_cond");
	//(ptr_gSAIGEobj->m_VarInvMat_cond).print("ptr_gSAIGEobj->m_VarInvMat_cond");
	//AdjCondMat_sub.print("AdjCondMat_sub");
	//G1tilde_P_G2tilde_Weighted_Mat_sub.print("G1tilde_P_G2tilde_Weighted_Mat_sub");
		adj_cond_mat.rows(startt,endt).cols(j_wc*q_cond, (j_wc+1)*q_cond-1) = adj_cond_mat_sub;
   //std::cout << "G1tilde_P_G2tilde_Weighted_Mat.n_rows " << G1tilde_P_G2tilde_Weighted_Mat.n_rows << std::endl;	
	  //std::cout << "okk6a 2" << std::endl;
		var_mat_adj_cond_sub = adj_cond_mat_sub * (g1tilde_p_g2tilde_weighted_mat_sub.t());
	//VarMatAdjCond_sub.print("VarMatAdjCond_sub");
		//VarMatAdjCond_sub0.cols(j_wc*q, (j_wc+1)*q-1) = VarMatAdjCond_sub;

		var_mat_adj_cond.rows(startt,endt).cols(j_wc*q, (j_wc+1)*q-1) = var_mat_adj_cond_sub;
	  //std::cout << "okk6a 3" << std::endl;
   	//std::cout << "G1tilde_P_G2tilde_Weighted_Mat.n_rows " << G1tilde_P_G2tilde_Weighted_Mat.n_rows << std::endl;
	//
	
		w0_g2_vec_cond = (g_saige_obj->m_g2_weight_cond).col(j_wc);
		tstat_adj_cond_sub = adj_cond_mat_sub * (tstat_cond_sub % w0_g2_vec_cond);
		tstat_adj_cond.col(j_wc).subvec(startt, endt) = tstat_adj_cond_sub;
	  //std::cout << "okk6a 4" << std::endl;
	}
	//VarMatAdjCond.rows(startt,endt) = VarMatAdjCond_sub0;
   //std::cout << "G1tilde_P_G2tilde_Weighted_Mat.n_rows " << G1tilde_P_G2tilde_Weighted_Mat.n_rows << std::endl;	
   }

  //std::cout << "okk6" << std::endl;


      //arma::mat AdjCondMat = G1tilde_P_G2tilde_Weighted_Mat * (ptr_gSAIGEobj->m_VarInvMat_cond / (w0G2Mat_cond));
      //arma::mat VarMatAdjCond = AdjCondMat * (G1tilde_P_G2tilde_Weighted_Mat.t());
      //arma::vec TstatAdjCond = AdjCondMat * (ptr_gSAIGEobj->m_Tstat_cond % w0G2Vec_cond ); 
      out_list.push_back(g1tilde_p_g2tilde_weighted_mat, "G1tilde_P_G2tilde_Weighted_Mat"); 
      out_list.push_back(g_saige_obj->m_scalefactor_g2_cond, "scalefactor_G2_cond");
      out_list.push_back(g_saige_obj->m_var_inv_mat_cond_scaled_weighted, "VarInvMat_G2_cond_scaled"); 
      out_list.push_back(g_saige_obj->m_tstat_cond, "Tstat_G2_cond"); //m_Tstat_cond is weighted
      out_list.push_back(g_saige_obj->m_g2_weight_cond, "G2_Weight_cond");
      out_list.push_back(tstat_adj_cond, "TstatAdjCond");
      out_list.push_back(var_mat_adj_cond, "VarMatAdjCond"); 

     

    }

    // this pass is final: R never reruns a non-BURDEN region or copies its temp file
    iswrite_output = true;

  //}//for(unsigned int i_mt = 0; i_mt < t_traitType.size(); i_mt++){
   
}//if(t_regionTestType == "BURDEN"){


//}


//std::cout << "If only conduct Burden test d " << std::endl;
 int num_of_ur = q_anno_maf_weight;
 int num_of_ur0;
 int m_firth = 0;
if(t_isSingleinGroupTest){
  out_list.push_back(pval_vec, "pvalVec");
if(iswrite_output){

for(unsigned int j_mt = 0; j_mt < t_traitType.size(); j_mt++){  
  std::ofstream & t_out_file_single_in_group = g_single_in_group_outfiles.stream(j_mt);
  //std::cout << "If only conduct Burden test e " << std::endl;
  num_of_ur0 = write_outfile_single_in_group(t_isMoreOutput,
      t_isImputation,
      is_condition,
      is_firth,
      m_firth,
      is_firth_converge,
      t_traitType,
      chr_vec,
      pos_vec,
      marker_vec,
      ref_vec,
      alt_vec,
      alt_counts_vec,
      alt_freq_vec,
      imputation_info_vec,
      missing_rate_vec,
      beta_vec,
      se_beta_vec,
      tstat_vec,
      var_t_vec,
      pval_vec,
      pval_na_vec,
      is_spa_converge_vec,
      beta_c_vec,
      se_beta_c_vec,
      tstat_c_vec,
      var_t_c_vec,
      pval_c_vec,
      pval_na_c_vec,
      af_case_vec,
      af_ctrl_vec,
      n_case_vec,
      n_ctrl_vec,
      n_case_hom_vec,
      n_ctrl_het_vec,
      n_case_het_vec,
      n_ctrl_hom_vec,
      n_vec,
      t_out_file_single_in_group,
      j_mt,
      q);

}//for(unsigned int j_mt = 0; j_mt < t_traitType.size(); j_mt++){

}else{
  //OutFile_singleInGroup_temp.open(g_outputFilePrefixSingleInGroup_temp.c_str(), std::ofstream::out);

for(unsigned int j_mt = 0; j_mt < t_traitType.size(); j_mt++){
    std::ofstream & t_out_file_single_in_group_temp = g_single_in_group_temp_outfiles.stream(j_mt);
  num_of_ur0 = write_outfile_single_in_group(t_isMoreOutput,
      t_isImputation,
      is_condition,
      is_firth,
      m_firth,
      is_firth_converge,
      t_traitType,
      chr_vec,
      pos_vec,
      marker_vec,
      ref_vec,
      alt_vec,
      alt_counts_vec,
      alt_freq_vec,
      imputation_info_vec,
      missing_rate_vec,
      beta_vec,
      se_beta_vec,
      tstat_vec,
      var_t_vec,
      pval_vec,
      pval_na_vec,
      is_spa_converge_vec,
      beta_c_vec,
      se_beta_c_vec,
      tstat_c_vec,
      var_t_c_vec,
      pval_c_vec,
      pval_na_c_vec,
      af_case_vec,
      af_ctrl_vec,
      n_case_vec,
      n_ctrl_vec,
      n_case_hom_vec,
      n_ctrl_het_vec,
      n_case_het_vec,
      n_ctrl_hom_vec,
      n_vec,
      t_out_file_single_in_group_temp,
      j_mt,
      q);
      t_out_file_single_in_group_temp.close();
   }//for(unsigned int j_mt = 0; j_mt < t_traitType.size(); j_mt++){
 }//iswriteOutput
 out_list.push_back(num_of_ur0, "numofUR");
}//if(t_isSingleinGroupTest){

 out_list.push_back(iswrite_output, "iswriteOutput");

 if(t_isOutputMarkerList){
	out_list.push_back(indicator_vec, "markerIndcatorVec");
 }

 
  out_list.push_back(num_rare_group_vec, "NumRare_GroupVec");
  out_list.push_back(num_ultra_rare_group_vec, "NumUltraRare_GroupVec");


 if(t_regionTestType != "BURDEN" || t_isOutputMarkerList){
  out_list.push_back(anno_maf_indicator_mat, "annoMAFIndicatorMat");
 }

 out_list.push_back(q_weight, "q_weight");
  //std::cout << "If only conduct Burden test g " << std::endl;

return out_list;
}



// [[Rcpp::export]]
void assign_conditionMarkers_factors(
                           std::string t_genoType,     // "plink", "bgen", "vcf"
			   std::vector<std::string> & t_genoIndex_prev,
                           std::vector<std::string> & t_genoIndex,
                           unsigned int t_n, 
			   arma::mat & t_weight_cond,
			   arma::mat & t_Beta_param,
			   bool is_equal_weight_in_groupTest
			   )           // sample size
{
  g_saige_obj->set_flag_sparse_grm_cur(g_saige_obj->m_flag_sparse_grm);
  bool is_impute = false;	
  unsigned int q = t_genoIndex.size();

  std::cout << "q " << q << std::endl;


  unsigned int nt = g_saige_obj->m_trait_type_vec.size();
  arma::mat p1_mat(q*nt, t_n);
  arma::mat p2_mat(t_n, q*nt);
  arma::mat var_inv_mat(q, q*nt);
  arma::vec tstat_vec(q*nt);
  arma::vec p_vec(q*nt);
  arma::vec maf_vec(q*nt);
  arma::vec gy_vec(q*nt);
  arma::vec w0_g2_cond_vec(q*nt);

  unsigned int nw_cond = 0;
  if(arma::accu(t_weight_cond) != 0.0){
	nw_cond = t_weight_cond.n_cols;
  }
  unsigned int nw_beta = 0;
  if(arma::accu(t_Beta_param) != 0.0){
	nw_beta = t_Beta_param.n_rows;
  }
  unsigned int nw = nw_cond + nw_beta;
  
  if(is_equal_weight_in_groupTest){
	nw = nw + 1;
  }
  
  std::cout << "nw " << nw << std::endl;


  arma::vec w0_beta_vec(t_Beta_param.n_rows);

  arma::mat w0_g2_cond_mat(q*nt, nw);
  arma::mat gy_mat(q*nt, nw);
  arma::vec gsum_vec(t_n, arma::fill::zeros);
  arma::mat gsum_mat(t_n, nw, arma::fill::zeros);
  //boost::math::beta_distribution<> beta_dist(g_weights_beta[0], g_weights_beta[1]);
  arma::vec g_vec(t_n);
  double beta, se_beta, pval, pval_no_spa, tstat, var_t, gy, w0_g2_cond;
  bool is_spa_converge, is_gtilde, is_firth, is_firth_converge;
  arma::vec p2_vec(t_n);

  //std::vector<uint> indexZeroVec;
  //std::vector<uint> indexNonZeroVec;
  double beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c;
  arma::rowvec g1tilde_p_g2tilde_vec;
  bool is_condition = false;
  for(unsigned int i = 0; i < q; i++)
  {
    // marker-level information
    double alt_freq, alt_counts, missing_rate, impute_info;
    std::vector<uint32_t> index_for_missing;
    std::vector<uint> index_zero_vec;
    std::vector<uint> index_non_zero_vec;
    std::string chr, ref, alt, marker;
    uint32_t pd;
    bool flip = false;

    bool is_output_index_for_missing = true;
    bool is_only_output_non_zero = false; 




    uint64_t g_index, g_index_prev;
    parse_genotype_indices(t_genoType, t_genoIndex_prev, t_genoIndex, i, g_index_prev, g_index);

    bool is_read_marker = unified_get_one_marker(t_genoType, g_index_prev, g_index, ref, alt, marker, pd, chr, alt_freq, alt_counts, missing_rate, impute_info,
                                          is_output_index_for_missing, // bool t_isOutputIndexForMissing,
                                          index_for_missing,
                                          is_only_output_non_zero, // bool t_isOnlyOutputNonZero,
                                          index_non_zero_vec, g_vec, is_impute);
     //arma::vec GVec(GVec0);
     //GVec0.clear();
    if(!is_read_marker){
      break;
    }

    std::string info = chr+":"+std::to_string(pd)+"_"+ref+"/"+alt;

  double maf = std::min(alt_freq, 1 - alt_freq);
  double mac = maf * 2 * t_n * (1 - missing_rate);

  bool has_var_ratio;
 
  flip = impute_geno_and_flip(g_vec, alt_freq, alt_counts, index_for_missing, g_impute_method, g_dosage_zerod_cutoff, g_dosage_zerod_mac_cutoff, mac, index_zero_vec, index_non_zero_vec);


       arma::uvec index_zero_vec_arma, index_non_zero_vec_arma;
       index_zero_vec_arma = arma::conv_to<arma::uvec>::from(index_zero_vec);
       index_non_zero_vec_arma = arma::conv_to<arma::uvec>::from(index_non_zero_vec);


  maf = std::min(alt_freq, 1 - alt_freq);
  mac = std::min(alt_counts, 2*t_n-alt_counts);

  arma::vec gtilde_vec;

  bool is_single_variance_ratio;
  if(g_saige_obj->m_var_ratio_null_mt.n_rows == 1){
        //ptr_gSAIGEobj->assignSingleVarianceRatio(ptr_gSAIGEobj->m_flagSparseGRM_cur, true);
        //ptr_gSAIGEobj->assignSingleVarianceRatio(false);
        is_single_variance_ratio = true;
  }else{
        is_single_variance_ratio = false;
  }


 if(nw_beta > 0){
  for(unsigned int iwb = 0; iwb < t_Beta_param.n_rows; iwb++){
       boost::math::beta_distribution<> beta_dist(t_Beta_param(iwb,0), t_Beta_param(iwb,1));
       w0_beta_vec(iwb) = boost::math::pdf(beta_dist, maf);
   }
  }

  for(unsigned int i_mt = 0; i_mt < nt; i_mt++){

     g_saige_obj->assign_for_itrait(i_mt);
     unsigned int j_mt = i_mt*q+i;
 
     g_saige_obj->set_flag_sparse_grm_cur(true);
     if(is_single_variance_ratio){
       g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, false, true); //adj X and in sample
     }else{
       has_var_ratio = g_saige_obj->assign_variance_ratio(mac, g_saige_obj->m_flag_sparse_grm_cur, false, true);
     }

  //std::cout << "j_mt " << j_mt << std::endl;

  if(mac > g_mac_cutoff_for_er){
     unified_get_marker_pval(
                    g_vec,
                    false, // bool t_isOnlyOutputNonZero,
                    index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, tstat, gy, var_t, alt_freq, is_spa_converge, gtilde_vec, is_gtilde, true, p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, false, true, g_saige_obj->m_flag_sparse_grm_cur);
  }else{
     unified_get_marker_pval(
                    g_vec,
                    false, // bool t_isOnlyOutputNonZero,
                    index_non_zero_vec_arma, index_zero_vec_arma, beta, se_beta, pval, pval_no_spa, tstat, gy, var_t, alt_freq, is_spa_converge, gtilde_vec, is_gtilde, true, p2_vec, is_condition, beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c, g1tilde_p_g2tilde_vec, is_firth, is_firth_converge, true, false, false);

  }

      g_saige_obj->get_adj_g(g_vec, gtilde_vec);
      p1_mat.row(j_mt) = sqrt(g_saige_obj->m_var_ratio_val)*gtilde_vec.t();
      p2_mat.col(j_mt) = sqrt(g_saige_obj->m_var_ratio_val)*p2_vec;
      //P1Mat.row(i) = gtildeVec.t();
      //P2Mat.col(i) = P2Vec;
      maf_vec(j_mt) = maf;
      //w0G2_cond = boost::math::pdf(beta_dist, MAF);
      t_weight_cond.print("t_weight_cond");
      if(maf == 0.0){
	std::cerr << "ERROR: Conditioning marker is monomorphic\n";
      }	      

     //if(!t_weight_cond.is_zero()){
     
  for(unsigned int i_w = 0; i_w < nw; i_w++){
    if(i_w < nw_cond){
     w0_g2_cond = t_weight_cond(i, i_w);
    }else if(i_w >= nw_cond && i_w < nw_cond + nw_beta){
     w0_g2_cond = w0_beta_vec(i_w-nw_cond);
    }else{
     w0_g2_cond = 1;	
    }

     w0_g2_cond_mat(j_mt, i_w) = w0_g2_cond; 
     gy_mat(j_mt,i_w) = gy * w0_g2_cond; 
     //gyVec(j_mt) = gy * w0G2_cond;
   //if(is_groupTest){
    if(i_mt == 0){
     	//gsumVec = gsumVec + GVec * w0G2_cond;
     	gsum_mat.col(i_w) = gsum_mat.col(i_w) + g_vec * w0_g2_cond;
     }
    //}
  }//for(unsigned int i_w = 0; i_w < nw; i_w++){   

     //std::cout << "after p value 3" << std::endl;
     //gsumMat.col(i_mt) = gsumMat.col(i_mt) + GVec * w0G2_cond;
     tstat_vec(j_mt) = tstat;
     p_vec(j_mt) = pval;

     }
  }

 	arma::mat var_matsub, p1_matsub, p2_matsub;
 	arma::vec qsum_vec(nt*q);
 	arma::mat qsum_mat(nt*q, nw);
 	arma::mat gsumtilde_mat((gsum_mat.n_rows), nt*nw); 
 	arma::vec gsumtilde_vec;
 	arma::mat var_mat(q, q*nt);
 //gyVec.print("gyVec");
 for(unsigned int i_mt = 0; i_mt < nt; i_mt++){
     //std::cout << "after p value 4" << std::endl;
     g_saige_obj->assign_for_itrait(i_mt);
     p1_matsub = p1_mat.rows(i_mt*q, (i_mt+1)*q - 1);
     p2_matsub = p2_mat.cols(i_mt*q, (i_mt+1)*q - 1);
	//P1Matsub.print("P1Matsub");
	//P2Matsub.print("P2Matsub");	
     //std::cout << "P1Matsub.n_rows " << P1Matsub.n_rows << std::endl;
     //std::cout << "P1Matsub.n_cols " << P1Matsub.n_cols << std::endl;
     //std::cout << "P2Matsub.n_rows " << P2Matsub.n_rows << std::endl;
     //std::cout << "P2Matsub.n_cols " << P2Matsub.n_cols << std::endl;

     var_matsub = p1_matsub * p2_matsub;
     var_mat.cols(i_mt*q, (i_mt+1)*q - 1) = var_matsub;
     var_inv_mat.cols(i_mt*q, (i_mt+1)*q - 1) = var_matsub.i();
     

   //if(is_groupTest){
     for(unsigned int i_w = 0; i_w < nw; i_w++){
        gy_vec  = gy_mat.col(i_w);
     	//qsumVec(i_mt) = arma::accu(gyVec.subvec(i_mt*q, (i_mt+1)*q - 1));
     	qsum_mat(i_mt, i_w) = arma::accu(gy_vec.subvec(i_mt*q, (i_mt+1)*q - 1));
	gsum_vec = gsum_mat.col(i_w);
     	g_saige_obj->get_adj_g(gsum_vec, gsumtilde_vec);
     	gsumtilde_mat.col(i_mt*nw+i_w) = gsumtilde_vec;
     //}
}

}

  //double qsum = arma::accu(gyVec);

  g_saige_obj->assign_condition_factors(
		   			p2_mat,
					var_inv_mat,
					var_mat,
					tstat_vec,
				        w0_g2_cond_mat,	
					maf_vec,
					qsum_mat,
					gsumtilde_mat,
					p_vec);
	
  g_saige_obj->m_var_inv_mat_cond_scaled_weighted.resize(q, q*nt);					
}

// [[Rcpp::export]]
void assign_conditionMarkers_factors_binary_region(
			   arma::vec & scalefactor_G2_cond){
	//std::cout << "assign_conditionMarkers_factors_binary_region" << std::endl;
	g_saige_obj->assign_condition_factors_scalefactor(scalefactor_G2_cond);
}

// [[Rcpp::export]]
void assign_conditionMarkers_factors_binary_region_multiTrait(
                           arma::mat & scalefactor_G2_cond,
			   unsigned int oml){
        //std::cout << "assign_conditionMarkers_factors_binary_region" << std::endl;
        g_saige_obj->assign_condition_factors_scalefactor_multi_trait(scalefactor_G2_cond, oml);
}



// [[Rcpp::export]]
void set_iterator_inVcf(std::string & variantList, std::string & chrom, int & beg_pd, int & end_pd){
   if(!variantList.empty()){
	g_vcf_obj->set_iterator(variantList);	
   }else{
	g_vcf_obj->set_iterator(chrom, beg_pd, end_pd);
   }	   
}	

// [[Rcpp::export]]
bool check_Vcf_end(){
	bool is_end = false;
	is_end = g_vcf_obj->check_iterator_end();
	return(is_end);
}


// [[Rcpp::export]]
void move_forward_iterator_Vcf(int i){
	g_vcf_obj->move_forward_iterator(i);
}



// [[Rcpp::export]]
arma::vec fast_logistf_fit(arma::mat & x,
		arma::vec & y,
		arma::vec & weight,
		arma::vec & offset,
		bool firth,
		arma::uvec & col_fit,
    	arma::vec init, 
	int maxit, 
	int maxstep, 
	int maxhs, 
	double lconv, 
	double gconv, 
	double xconv, 
	bool & isfirthconverge){
  int n = x.n_rows;
  int k = x.n_cols;
  arma::vec beta = init;
  int iter = 0;
  arma::vec pi_0 = -x * beta - offset; 
  pi_0 = arma::exp(pi_0) + 1;
  arma::vec pi_1 = 1/pi_0;
  int evals = 1;
  arma::vec beta_old;
  arma::mat one_vec(k, 1 , arma::fill::ones);
  arma::mat xx_covs(k, k, arma::fill::zeros);
  isfirthconverge = false;
  while(iter <= maxit){
	beta_old = beta;
	arma::vec wpi = weight % pi_1 % (1 - pi_1);
	arma::vec wpi_sqrt = arma::sqrt(wpi);
	arma::vec w2 = weight % wpi_sqrt;
	arma::mat xw2(n, k, arma::fill::zeros);
	for(int j = 0; j < k; j++){
                xw2.col(j) = x.col(j) % w2;
        }       

	arma::mat q;
	arma::mat r;
	arma::qr_econ(q, r, xw2);
	arma::vec h = q % q * one_vec;
	arma::vec u_star(2, arma::fill::zeros);
	arma::vec ypih;
	if(firth){
		ypih = (weight % (y - pi_1)) + (h % (0.5 - pi_1));
	}else{
		ypih = (weight % (y - pi_1));
	}
	//ypih.print();
	arma::vec xcol(n, arma::fill::zeros);
	u_star = x.t() * ypih;
	
	arma::mat xx_xw2(n, k, arma::fill::zeros);
	for(int j = 0; j < k; j++){
		xcol = x.col(j);
		xx_xw2.col(j) = xcol % wpi_sqrt; 	
	}
	arma::mat xx_fisher = xx_xw2.t() * (xx_xw2);
	bool isinv = arma::inv_sympd (xx_covs, xx_fisher); 
	if(!isinv){
		break;
	}	
	//}
	arma::vec delta = xx_covs * u_star;
	delta.replace(arma::datum::nan, 0);	

	double mx = arma::max(arma::abs(delta))/maxstep;
	if(mx > 1){
		delta = delta/mx;
	}
	evals = evals + 1;
	iter = iter + 1;
	beta = beta + delta;
	pi_0 = -x * beta - offset;
  	pi_0 = arma::exp(pi_0) + 1;
  	pi_1 = 1/pi_0;
	if((iter == maxit) || ( (arma::max(arma::abs(delta)) <= xconv) & (abs(u_star).is_zero(gconv)))){
		isfirthconverge = true;
		break;
	}
  }
	arma::mat var;
	if(xx_covs.has_nan()){
		var = xx_covs;
		beta = arma::datum::nan;
	}
	return beta;
}

// [[Rcpp::export]]
void closeGenoFile(std::string & t_genoType)
{
  switch(geno_format(t_genoType)){
  case GenoFormat::bgen: g_bgen_obj.reset(); break;
  case GenoFormat::vcf: g_vcf_obj.reset(); break;
  case GenoFormat::plink: g_plink_obj.reset(); break;
  }
}

// [[Rcpp::export]]
bool openOutfile(std::string t_traitType, bool isappend){
	bool isopen;
	std::ofstream & out_file = g_region_outfiles.open(g_output_file_prefix_group, isappend);
	if(!isappend){
	isopen = out_file.is_open();
	if(isopen){
		out_file << "Region\tGroup\tmax_MAF\tPvalue_Burden\tBETA_Burden\tSE_Burden\t";
		if(g_saige_obj->m_is_condition){
			out_file << "Pvalue_Burden_c\tBeta_Burden_c\tseBeta_Burden_c\t";
		}
		out_file << "MAC\t";
		if(t_traitType == "binary"){	
			out_file << "MAC_case\tMAC_control\t";
		}
		out_file << "Number_rare\tNumber_ultra_rare\n";
	}
     }else{
	isopen = out_file.is_open();
     }

     return(isopen);
}

// [[Rcpp::export]]
bool openOutfile_singleinGroup(std::string t_traitType, bool t_isImputation, bool isappend, bool t_isMoreOutput){
     bool isopen;
     std::ofstream & out_file_single_in_group = g_single_in_group_outfiles.open(g_output_file_prefix_single_in_group, isappend);
     if(!isappend){
        g_single_in_group_temp_outfiles.open(g_output_file_prefix_single_in_group_temp, false);
	isopen = out_file_single_in_group.is_open();
        if(isopen){
                out_file_single_in_group << "CHR\tPOS\tMarkerID\tAllele1\tAllele2\tAC_Allele2\tAF_Allele2\t";
		if(t_isImputation){
			out_file_single_in_group << "imputationInfo\t";
		}else{
			
			out_file_single_in_group << "MissingRate\t";
		}
		out_file_single_in_group << "BETA\tSE\tTstat\tvar\tp.value\t";
	        if(t_traitType == "binary" || t_traitType == "count"){
                        out_file_single_in_group << "p.value.NA\tIs.SPA\t";
                }	

                if(g_saige_obj->m_is_condition){
                        out_file_single_in_group << "BETA_c\tSE_c\tTstat_c\tvar_c\tp.value_c\t";
			if(t_traitType == "binary" || t_traitType == "count"){
				out_file_single_in_group << "p.value.NA_c\t";		
			}
                }
		
	        if(t_traitType == "binary"){
                        out_file_single_in_group << "AF_case\tAF_ctrl\tN_case\tN_ctrl";
 			if(t_isMoreOutput){
                                out_file_single_in_group << "\tN_case_hom\tN_case_het\tN_ctrl_hom\tN_ctrl_het";
                        }
			out_file_single_in_group << "\n";
                }else if(t_traitType == "quantitative" || t_traitType == "count"){
			out_file_single_in_group << "N\n";	
			
		}	

        }
    }else{
       isopen = out_file_single_in_group.is_open();
       g_single_in_group_temp_outfiles.add_closed(g_output_file_prefix_single_in_group_temp);
    }

    //if(t_testType != "BURDEN" && t_isfastTest){
    //  OutFile_singleInGroup_temp.open(g_outputFilePrefixSingleInGroup_temp.c_str(), std::ofstream::out | std::ofstream::app);
    //}
    return(isopen);
}


// [[Rcpp::export]]
void removeOutfile_singleinGroup_temp(){
	remove_temp_file(g_output_file_prefix_single_in_group_temp);
	std::cout << "remove temp file " << g_output_file_prefix_single_in_group_temp << std::endl;
}


// [[Rcpp::export]]
void removeOutfile_inGroup(){
	remove_temp_file(g_output_file_prefix_group);
}

// [[Rcpp::export]]
void removeOutfile_inSingle(){
	 std::cout << "remove empty file " << g_output_file_prefix0 << std::endl;
	remove_temp_file(g_output_file_prefix0);
}



// [[Rcpp::export]]
bool openOutfile_single(std::string t_traitType, bool t_isImputation, bool isappend, bool t_isMoreOutput,  bool t_isGbyE){
      bool isopen;
      std::ofstream & out_file_single = g_single_outfiles.open(g_output_file_prefix_single, isappend);
      if(!isappend){
        isopen = out_file_single.is_open();
        if(isopen){
                out_file_single << "CHR\tPOS\tMarkerID\tAllele1\tAllele2\tAC_Allele2\tAF_Allele2\t";
                if(t_isImputation){
                        out_file_single << "imputationInfo\t";
                }else{

                        out_file_single << "MissingRate\t";
                }
                out_file_single << "BETA\tSE\tTstat\tvar\tp.value\t";
                if(t_traitType == "binary" || t_traitType == "count"){
                        out_file_single << "p.value.NA\tIs.SPA\t";
                }

                if(g_saige_obj->m_is_condition){
                        out_file_single << "BETA_c\tSE_c\tTstat_c\tvar_c\tp.value_c\t";
			if(t_traitType == "binary" || t_traitType == "count"){
				out_file_single << "p.value.NA_c\t";
			}
                }
		

                if(t_traitType == "binary"){
                        out_file_single << "AF_case\tAF_ctrl\tN_case\tN_ctrl";

			if(t_isMoreOutput){	
				out_file_single << "\tN_case_hom\tN_case_het\tN_ctrl_hom\tN_ctrl_het";
			}
			//OutFile_single << "\n";

                }else if(t_traitType == "quantitative" || t_traitType == "count" || t_traitType == "count_nb"){
                        out_file_single << "N";

                }

		if(t_isGbyE){

                        out_file_single << "\tBeta_ge\tseBeta_ge\tpval_ge\tpval_noSPA_ge\tpval_ge_CCT";
                }

                out_file_single << "\n";

	
        }
     }else{
        isopen = out_file_single.is_open();
     }
     return(isopen);
}


// [[Rcpp::export]]
void closeOutfile_single(bool t_commit = false){
     // Step 2 keeps one stream per trait open while processing chunks.  Close
     // them explicitly before R validates the text output or converts it to
     // Parquet.  Clearing the vector also prevents a later SAIGE.Marker call
     // in the same R session from writing through stale stream entries.
     std::string failed = g_single_outfiles.close();
     // only the success close (t_commit) raises: a close on failure must not replace the error that caused it
     if(t_commit && !failed.empty()) Rcpp::stop("Could not write the output file " + failed);
}


// [[Rcpp::export]]
void close_region_outfiles(bool t_commit = false){
     // Region streams, closed and cleared like closeOutfile_single so a later SAIGE.Region opens its own.
     std::string failed = g_region_outfiles.close();
     std::string failed_single = g_single_in_group_outfiles.close();
     g_single_in_group_temp_outfiles.close();  // not checked: the temp stream is closed after its first write
     if(failed.empty()) failed = failed_single;
     if(t_commit && !failed.empty()) Rcpp::stop("Could not write the output file " + failed);
}


// [[Rcpp::export]]
void flush_region_outfiles(){
     // a chunk's rows must be on disk before R records the chunk as done in the index
     g_region_outfiles.flush();
     g_single_in_group_outfiles.flush();
}


void write_outfile_single(bool t_is_more_output,
			bool t_is_imputation,
			bool t_is_condition,
			bool t_is_firth,
                         int t_m_firth,
                         int t_m_firth_converge,
                        std::vector<std::string> & t_trait_type,
                        std::vector<std::string> & t_chr_vec,
                        std::vector<std::string> & t_pos_vec,
                        std::vector<std::string> & t_marker_vec,
                        std::vector<std::string> & t_ref_vec,
                        std::vector<std::string> & t_alt_vec,
                        std::vector<double> & t_alt_counts_vec,
                        std::vector<double> & t_alt_freq_vec,
                        std::vector<double> & t_imputation_info_vec,
                        std::vector<double> & t_missing_rate_vec,
                        std::vector<double> & t_beta_vec,
                        std::vector<double> & t_se_beta_vec,
                        std::vector<double> & t_tstat_vec,
                        std::vector<double> & t_var_t_vec,
                        std::vector<double> & t_pval_vec,
                        std::vector<double> & t_pval_na_vec,
                        std::vector<bool>  & t_is_spa_converge_vec,
                        std::vector<double> & t_beta_c_vec,
                        std::vector<double> & t_se_beta_c_vec,
                        std::vector<double> & t_tstat_c_vec,
                        std::vector<double> & t_var_t_c_vec,
                        std::vector<double> & t_pval_c_vec,
                        std::vector<double> & t_pval_na_c_vec,
                        std::vector<double> & t_af_case_vec,
                        std::vector<double> & t_af_ctrl_vec,
                        std::vector<uint32_t> & t_n_case_vec,
                        std::vector<uint32_t> & t_n_ctrl_vec,
                        std::vector<double>  & t_n_case_hom_vec,
                        std::vector<double>  & t_n_ctrl_het_vec,
                        std::vector<double>  & t_n_case_het_vec,
                        std::vector<double>  & t_n_ctrl_hom_vec,
                        std::vector<uint32_t> & t_n_vec,
			bool t_is_gby_e,
			std::vector<std::string> & t_beta_ge_c_str_vec,
			std::vector<std::string> & t_se_beta_ge_c_str_vec,
			std::vector<std::string> & t_pval_ge_c_str_vec,
			std::vector<std::string> & t_pval_no_spa_ge_c_str_vec,
			std::vector<std::string> & t_pval_skat_ge_c_vec,
			unsigned int t_itt,
			unsigned int t_nmarkers
){
  int numtest = 0;
  //unsigned int nmarkers = pvalVec.size()/(t_traitType.size());
  unsigned int k;
  //std::cout << "nmarkers " << nmarkers << std::endl; 
  //std::cout << "t_traitType.size() " << t_traitType.size() << std::endl; 
  //for(unsigned int k = 0; k < pvalVec.size(); k++){
//for(unsigned int i = 0; i < t_traitType.size(); i++){

//std::cout << "i " << i << std::endl;
  std::ofstream & out_file_single = g_single_outfiles.stream(t_itt);
  numtest = 0;
     for(unsigned int j = 0; j < t_nmarkers; j++){
  	k = t_itt*t_nmarkers + j;
        if(!std::isnan(t_pval_vec.at(k))){
                numtest = numtest + 1;
		//OutFile_single << std::to_string(i);
		//OutFile_single << "\t";
                out_file_single << t_chr_vec.at(k);
                out_file_single << "\t";
                out_file_single << t_pos_vec.at(k);
                out_file_single << "\t";
                out_file_single << t_marker_vec.at(k);
                out_file_single << "\t";
                out_file_single << t_ref_vec.at(k);
                out_file_single << "\t";
                out_file_single << t_alt_vec.at(k);
                out_file_single << "\t";
                out_file_single << t_alt_counts_vec.at(k);
                out_file_single << "\t";
                out_file_single << t_alt_freq_vec.at(k);
                out_file_single << "\t";

                if(t_is_imputation){
                        out_file_single << t_imputation_info_vec.at(k);
                        out_file_single << "\t";
                }else{
                        out_file_single << t_missing_rate_vec.at(k);
                        out_file_single << "\t";

                }
                out_file_single << t_beta_vec.at(k);
                out_file_single << "\t";
                out_file_single << t_se_beta_vec.at(k);
                out_file_single << "\t";
                out_file_single << t_tstat_vec.at(k);
                out_file_single << "\t";
                out_file_single << t_var_t_vec.at(k);
                out_file_single << "\t";
                out_file_single << t_pval_vec.at(k);
                out_file_single << "\t";

                if(t_trait_type.at(t_itt) == "binary" || t_trait_type.at(t_itt) == "count"){
                        out_file_single << t_pval_na_vec.at(k);
                        out_file_single << "\t";
                        out_file_single << std::boolalpha << t_is_spa_converge_vec.at(k);
                        out_file_single << "\t";
                }
                if(t_is_condition){
                        out_file_single << t_beta_c_vec.at(k);
                        out_file_single << "\t";
                        out_file_single << t_se_beta_c_vec.at(k);
                        out_file_single << "\t";
                        out_file_single << t_tstat_c_vec.at(k);
                        out_file_single << "\t";
                        out_file_single << t_var_t_c_vec.at(k);
                        out_file_single << "\t";
                        out_file_single << t_pval_c_vec.at(k);
                        out_file_single << "\t";
			if(t_trait_type.at(t_itt) == "binary" || t_trait_type.at(t_itt) == "count"){	
                        	out_file_single << t_pval_na_c_vec.at(k);
                        	out_file_single << "\t";
			}	
                }
                if(t_trait_type.at(t_itt) == "binary"){
                        out_file_single << t_af_case_vec.at(k);
                        out_file_single << "\t";
                        out_file_single << t_af_ctrl_vec.at(k);
                        out_file_single << "\t";
                        out_file_single << t_n_case_vec.at(k);
                        out_file_single << "\t";
                        out_file_single << t_n_ctrl_vec.at(k);

                        if(t_is_more_output){
                                out_file_single << "\t";
                                out_file_single << t_n_case_hom_vec.at(k);
                                out_file_single << "\t";
                                out_file_single << t_n_case_het_vec.at(k);
                                out_file_single << "\t";
                                out_file_single << t_n_ctrl_hom_vec.at(k);
                                out_file_single << "\t";
                                out_file_single << t_n_ctrl_het_vec.at(k);
                        }
                        //OutFile_single << "\n";
                }else if(t_trait_type.at(t_itt) == "quantitative" || t_trait_type.at(t_itt) == "count" || t_trait_type.at(t_itt) == "count_nb"){
                        out_file_single << t_n_vec.at(k);
                        //OutFile_single << "\n";

                }


		if(t_is_gby_e){

			out_file_single << "\t";
			out_file_single << t_beta_ge_c_str_vec.at(k);
			out_file_single << "\t";
			out_file_single << t_se_beta_ge_c_str_vec.at(k);
			out_file_single << "\t";
			out_file_single << t_pval_ge_c_str_vec.at(k);
			out_file_single << "\t";
			out_file_single << t_pval_no_spa_ge_c_str_vec.at(k);
			out_file_single << "\t";
			out_file_single << t_pval_skat_ge_c_vec.at(k);
		}

		out_file_single << "\n";

        }
  }

  if(t_itt == 0){
  std::cout << numtest << " markers were tested." << std::endl;
  }
  if(t_trait_type.at(t_itt) == "binary"){
      if(t_is_firth){
        std::cout << "Firth approx was applied to " << t_m_firth << " markers. " << t_m_firth_converge << " sucessfully converged." <<std::endl;
      }
   }

  // Make the completed chunk visible to R immediately.  The output stream is
  // kept open across chunks, so a small result (especially a single marker)
  // can otherwise remain entirely in the C++ buffer when the Step 2 wrapper
  // calls fread() for validation or Parquet conversion.
  out_file_single.flush();
  // stop before R records the chunk as done in the index
  if(out_file_single.fail()) Rcpp::stop("Could not write the output file " + g_single_outfiles.name(t_itt));


  //}  
}


// [[Rcpp::export]]
void set_flagSparseGRM_cur_SAIGE(bool t_flagSparseGRM_cur){
	g_saige_obj->set_flag_sparse_grm_cur(t_flagSparseGRM_cur);
}

// [[Rcpp::export]]
void set_flagSparseGRM_cur_SAIGE_org(){
	g_saige_obj->set_flag_sparse_grm_cur(g_saige_obj->m_flag_sparse_grm);
}



void set_variance_ratio(double t_mac, bool t_is_single_variance_ratio, bool t_isno_xadj){
    bool has_var_ratio;
    if(!g_saige_obj->m_is_fast_test){
       g_saige_obj->set_flag_sparse_grm_cur(g_saige_obj->m_flag_sparse_grm);
       if(!t_is_single_variance_ratio){
         has_var_ratio = g_saige_obj->assign_variance_ratio(t_mac, g_saige_obj->m_flag_sparse_grm, t_isno_xadj);
       }else{
         g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm, t_isno_xadj);
       }
     }else{
       g_saige_obj->set_flag_sparse_grm_cur(false);
       if(!t_is_single_variance_ratio){
         has_var_ratio = g_saige_obj->assign_variance_ratio(t_mac, false, t_isno_xadj);
       }else{
         g_saige_obj->assign_single_variance_ratio(false, t_isno_xadj);
       }
     }
}




void write_outfile_burden(std::string t_region_name,
			std::vector<std::string>  & t_burden_anno_name_vec,
			std::vector<std::string> & t_burden_max_maf_name_vec,
			arma::vec & t_burden_pval_vec,
			std::vector<double> & t_burden_beta_vec,
			std::vector<double> & t_burden_se_beta_vec,
			arma::vec & t_burden_pval_c_vec,
			std::vector<double> & t_burden_beta_c_vec,
			std::vector<double> & t_burden_se_beta_c_vec,
			arma::vec & t_mac_group_vec,
			arma::vec & t_mac_case_group_vec,
			arma::vec & t_mac_control_group_vec,
			arma::vec & t_num_rare_group_vec,
			arma::vec & t_num_ultra_rare_group_vec,
			double t_cctpval,
			double t_cctpval_cond,
			unsigned int  t_q_weight,
			unsigned int t_q_anno,
			unsigned int t_q_maf,
			bool t_is_condition,
			unsigned int t_itt){
     std::ofstream & out_file = g_region_outfiles.stream(t_itt); 			
     unsigned int i, q;
   for(unsigned int r = 0; r < t_q_weight; r++){  
     for(unsigned int j = 0; j < t_q_anno; j++){
       for(unsigned int m = 0; m < t_q_maf; m++){
           //i = j*q_maf+m;
	   q = j*t_q_anno + m; 
	   i = t_itt*t_q_anno*t_q_maf*t_q_weight + j*t_q_weight*t_q_anno+m;
	   if(t_burden_pval_vec(i) != -1){
           out_file << t_region_name;
           out_file << "\t";
           out_file << t_burden_anno_name_vec.at(i);
           out_file << "\t";
           out_file << t_burden_max_maf_name_vec.at(i);
           out_file << "\t";
           out_file << t_burden_pval_vec(i);
           out_file << "\t";
           out_file << t_burden_beta_vec.at(i);
           out_file << "\t";
           out_file << t_burden_se_beta_vec.at(i);
           out_file << "\t";
           if(t_is_condition){
               out_file << t_burden_pval_c_vec(i);
               out_file << "\t";
               out_file << t_burden_beta_c_vec.at(i);
               out_file << "\t";
               out_file << t_burden_se_beta_c_vec.at(i);
               out_file << "\t";
	   }
	   out_file << t_mac_group_vec(i);
           out_file << "\t";
           if(g_saige_obj->m_trait_type_vec.at(t_itt) == "binary"){
               out_file << t_mac_case_group_vec(i);
               out_file << "\t";
               out_file << t_mac_control_group_vec(i);
               out_file << "\t";
           }
           out_file << t_num_rare_group_vec(i);
           out_file << "\t";
           out_file << t_num_ultra_rare_group_vec(i);
           out_file << "\n";
	}
     }
   }
  } 
     out_file << t_region_name;
     out_file << "\tCauchy\tNA\t";
     if(std::isnan(t_cctpval)) out_file << "NA"; else out_file << t_cctpval;
     out_file << "\tNA\tNA\t";	
     if(t_is_condition){
	if(std::isnan(t_cctpval_cond)) out_file << "NA"; else out_file << t_cctpval_cond;
	out_file << "\tNA\tNA\t";
     }
     out_file << "NA\t";
     if(g_saige_obj->m_trait_type_vec.at(t_itt) == "binary"){
        out_file << "NA\t";
        out_file << "NA\t";
     }
     out_file << "NA\t";
     out_file << "NA\n";	
}


int write_outfile_single_in_group(bool t_is_more_output,
                        bool t_is_imputation,
                        bool t_is_condition,
                        bool t_is_firth,
                         int t_m_firth,
                         int t_m_firth_converge,
                        std::vector<std::string> & t_trait_type,
                        std::vector<std::string> & t_chr_vec,
                        std::vector<std::string> & t_pos_vec,
                        std::vector<std::string> & t_marker_vec,
                        std::vector<std::string> & t_ref_vec,
                        std::vector<std::string> & t_alt_vec,
                        std::vector<double> & t_alt_counts_vec,
                        std::vector<double> & t_alt_freq_vec,
                        std::vector<double> & t_imputation_info_vec,
                        std::vector<double> & t_missing_rate_vec,
                        std::vector<double> & t_beta_vec,
                        std::vector<double> & t_se_beta_vec,
                        std::vector<double> & t_tstat_vec,
                        std::vector<double> & t_var_t_vec,
                        std::vector<double> & t_pval_vec,
                        std::vector<double> & t_pval_na_vec,
                        std::vector<bool>  & t_is_spa_converge_vec,
                        std::vector<double> & t_beta_c_vec,
                        std::vector<double> & t_se_beta_c_vec,
                        std::vector<double> & t_tstat_c_vec,
                        std::vector<double> & t_var_t_c_vec,
                        std::vector<double> & t_pval_c_vec,
                        std::vector<double> & t_pval_na_c_vec,
                        std::vector<double> & t_af_case_vec,
                        std::vector<double> & t_af_ctrl_vec,
                        std::vector<uint32_t> & t_n_case_vec,
                        std::vector<uint32_t> & t_n_ctrl_vec,
                        std::vector<double>  & t_n_case_hom_vec,
                        std::vector<double>  & t_n_ctrl_het_vec,
                        std::vector<double>  & t_n_case_het_vec,
                        std::vector<double>  & t_n_ctrl_hom_vec,
                        std::vector<uint32_t> & t_n_vec,
                        std::ofstream & t_out_file_single_in_group, 
			unsigned int t_itt,
                        unsigned int t_nmarkers){
  int num_of_ur = 0;
  unsigned int k;
  //for(unsigned int k = 0; k < pvalVec.size(); k++){
  //for(unsigned int k = 0; k < nmarkers; k++){
  //std::ofstream & OutFile_single = OutFile_single_vec.at(itt);
     //numtest = 0;
     //std::cout << "If only conduct Burden test f " << std::endl;
     for(unsigned int j = 0; j < t_nmarkers; j++){
        k = t_itt*t_nmarkers + j;    
	//std::cout << "k " << k << std::endl;
    //if(std::isfinite(pvalVec.at(k))){
        if(!std::isnan(t_pval_vec.at(k))){
		if(t_chr_vec.at(j) == "UR"){
                        num_of_ur = num_of_ur + 1;
                }
                t_out_file_single_in_group << t_chr_vec.at(j);
                t_out_file_single_in_group << "\t";
                t_out_file_single_in_group << t_pos_vec.at(j);
                t_out_file_single_in_group << "\t";
                t_out_file_single_in_group << t_marker_vec.at(j);
                t_out_file_single_in_group << "\t";
                t_out_file_single_in_group << t_ref_vec.at(j);
                t_out_file_single_in_group << "\t";
                t_out_file_single_in_group << t_alt_vec.at(j);
                t_out_file_single_in_group << "\t";
                t_out_file_single_in_group << t_alt_counts_vec.at(j);
                t_out_file_single_in_group << "\t";
                t_out_file_single_in_group << t_alt_freq_vec.at(j);
                t_out_file_single_in_group << "\t";

                if(t_is_imputation){
                        t_out_file_single_in_group << t_imputation_info_vec.at(j);
                        t_out_file_single_in_group << "\t";
                }else{
                        t_out_file_single_in_group << t_missing_rate_vec.at(j);
                        t_out_file_single_in_group << "\t";

                }
                t_out_file_single_in_group << t_beta_vec.at(k);
                t_out_file_single_in_group << "\t";
                t_out_file_single_in_group << t_se_beta_vec.at(k);
                t_out_file_single_in_group << "\t";
                t_out_file_single_in_group << t_tstat_vec.at(k);
                t_out_file_single_in_group << "\t";
                t_out_file_single_in_group << t_var_t_vec.at(k);
                t_out_file_single_in_group << "\t";
                t_out_file_single_in_group << t_pval_vec.at(k);
                t_out_file_single_in_group << "\t";
	//std::cout << "k c " << k << std::endl;

                if(t_trait_type.at(t_itt) == "binary" || t_trait_type.at(t_itt) == "count"){
                        t_out_file_single_in_group << t_pval_na_vec.at(k);
                        t_out_file_single_in_group << "\t";
                        t_out_file_single_in_group << std::boolalpha << t_is_spa_converge_vec.at(k);
                        t_out_file_single_in_group << "\t";
                }
	//std::cout << "k b " << k << std::endl;
                if(t_is_condition){
                        t_out_file_single_in_group << t_beta_c_vec.at(k);
                        t_out_file_single_in_group << "\t";
                        t_out_file_single_in_group << t_se_beta_c_vec.at(k);
                        t_out_file_single_in_group << "\t";
                        t_out_file_single_in_group << t_tstat_c_vec.at(k);
                        t_out_file_single_in_group << "\t";
                        t_out_file_single_in_group << t_var_t_c_vec.at(k);
                        t_out_file_single_in_group << "\t";
                        t_out_file_single_in_group << t_pval_c_vec.at(k);
                        t_out_file_single_in_group << "\t";
			if(t_trait_type.at(t_itt) == "binary" || t_trait_type.at(t_itt) == "count"){
                        	t_out_file_single_in_group << t_pval_na_c_vec.at(k);
                        	t_out_file_single_in_group << "\t";
			}
                }
                if(t_trait_type.at(t_itt) == "binary"){
                        t_out_file_single_in_group << t_af_case_vec.at(k);
                        t_out_file_single_in_group << "\t";
                        t_out_file_single_in_group << t_af_ctrl_vec.at(k);
                        t_out_file_single_in_group << "\t";
                        t_out_file_single_in_group << t_n_case_vec.at(k);
                        t_out_file_single_in_group << "\t";
                        t_out_file_single_in_group << t_n_ctrl_vec.at(k);

                        if(t_is_more_output){
                                t_out_file_single_in_group << "\t";
                                t_out_file_single_in_group << t_n_case_hom_vec.at(k);
                                t_out_file_single_in_group << "\t";
                                t_out_file_single_in_group << t_n_case_het_vec.at(k);
                                t_out_file_single_in_group << "\t";
                                t_out_file_single_in_group << t_n_ctrl_hom_vec.at(k);
                                t_out_file_single_in_group << "\t";
                                t_out_file_single_in_group << t_n_ctrl_het_vec.at(k);
                        }
                        t_out_file_single_in_group << "\n";
                }else if(t_trait_type.at(t_itt) == "quantitative" || t_trait_type.at(t_itt) == "count"){
                        t_out_file_single_in_group << t_n_vec.at(k);
                        t_out_file_single_in_group << "\n";

                }
        }
  }
  return(num_of_ur);

}

// [[Rcpp::export]]
void copy_singleInGroup(){

  for(unsigned int j_mt = 0; j_mt < g_saige_obj->m_trait_type_vec.size(); j_mt++){

  std::ifstream ini_file;
  std::ofstream & t_out_file_single_in_group = g_single_in_group_outfiles.stream(j_mt);
  std::string t_output_file_prefix_single_in_group_temp = g_output_file_prefix0+"_"+std::to_string(j_mt)+".singleAssoc.txt_temp";
  ini_file.open(t_output_file_prefix_single_in_group_temp.c_str());
  if (!ini_file)
  {
    std::cout << "Error in Opening the temp file!" << std::endl;
  }
  std::string str;
  while (getline(ini_file, str))
  {
    t_out_file_single_in_group << str << "\n"; 	
  }
  ini_file.close();

  }
}



// [[Rcpp::export]]
void set_dup_sample_index(arma::uvec & t_dup_sample_Index){
        g_dup_sample_index = t_dup_sample_Index;
        arma::uvec uniq_sample_inddex  = arma::find_unique(g_dup_sample_index);
        g_n_unique = uniq_sample_inddex.n_elem;
}


// [[Rcpp::export]]
void setupSparseGRM_new(arma::sp_mat & t_spGRM){
        arma::sp_mat t_sp_grm_1 = t_spGRM;
        arma::sp_fmat g_sp_grm_f = arma::conv_to<arma::sp_fmat>::from(t_sp_grm_1);
        g_sp_grm = g_sp_grm_f;
}


// [[Rcpp::export]]
arma::sp_mat getSparseSigma_new(){
	arma::sp_mat g_sp_grm_double = arma::conv_to<arma::sp_mat>::from(g_sp_grm);
	return(g_sp_grm_double);
}	


// [[Rcpp::export]]
void set_I_longl_mat(arma::sp_mat & t_Ilongmat, arma::vec & t_I_longl_vec){
        arma::sp_fmat t_kmat_new = arma::conv_to< arma::sp_fmat >::from(t_Ilongmat);
        g_i_longl_mat = t_kmat_new;
        g_i_longl_mat_t = g_i_longl_mat.t();
        arma::uvec t_i_longl_vec_new = arma::conv_to< arma::uvec >::from(t_I_longl_vec);
        g_i_longl_vec = t_i_longl_vec_new;
    	arma::uvec unique_vals = arma::unique(g_i_longl_vec); // Automatically sorted
        g_i_start_indices.set_size(unique_vals.n_elem); // Storage for start indices

    	// Find start indices for each unique value
    	for (size_t i = 0; i < unique_vals.n_elem; ++i) {
        	g_i_start_indices(i) = arma::as_scalar(arma::find(g_i_longl_vec == unique_vals(i), 1, "first"));
    	}
	g_i_start_indices.insert_rows(g_i_start_indices.n_elem, 1);
    	g_i_start_indices[g_i_start_indices.n_elem-1] = g_i_longl_mat.n_rows;
	//g_I_start_indices.print("g_I_start_indices");

}

// [[Rcpp::export]]
void set_I_longl_mat_SAIGEtest(arma::sp_mat & t_Ilongmat, arma::vec & t_I_longl_vec){
        //arma::sp_fmat t_Kmat_new = arma::conv_to< arma::sp_fmat >::from(t_Ilongmat);
	std::cout << "ok1 " << std::endl;
	int n = (g_saige_obj->m_i_longl_mat).n_rows;
	std::cout << "n " << n << std::endl;
	g_saige_obj->m_i_longl_mat = t_Ilongmat;
	std::cout << "ok2 " << std::endl;
        arma::uvec t_i_longl_vec_new = arma::conv_to< arma::uvec >::from(t_I_longl_vec);
        g_saige_obj->m_i_longl_vec = t_i_longl_vec_new;
	std::cout << "ok3 " << std::endl;

}


// [[Rcpp::export]]
void set_T_longl_mat(arma::sp_mat & t_Tlongmat, arma::vec & t_T_longl_vec){
        arma::sp_fmat t_kmat_new = arma::conv_to< arma::sp_fmat >::from(t_Tlongmat);
        g_t_longl_mat = t_kmat_new;
        arma::fvec t_t_longl_vec_new = arma::conv_to< arma::fvec >::from(t_T_longl_vec);
        g_t_longl_vec = t_t_longl_vec_new;
}


// [[Rcpp::export]]
void set_T_longl_mat_SAIGEtest(arma::sp_mat & t_Tlongmat, arma::vec & t_T_longl_vec){
        //arma::sp_fmat t_Kmat_new = arma::conv_to< arma::sp_fmat >::from(t_Tlongmat);
        g_saige_obj->m_t_longl_mat = t_Tlongmat;
        //arma::fvec t_T_longl_vec_new = arma::conv_to< arma::fvec >::from(t_T_longl_vec);
        g_saige_obj->m_t_longl_vec = t_T_longl_vec;
}


// [[Rcpp::export]]
void set_EMat(arma::mat & t_EMat){
        g_e_mat = arma::conv_to< arma::fmat >::from(t_EMat);
    // Perform Singular Value Decomposition (SVD)
    	arma::mat u;
    	arma::vec s;
    	arma::mat v;
    	arma::svd_econ(u, s, v, t_EMat, "left");
	g_eet_eigenval_vec = arma::conv_to< arma::fvec >::from(arma::square(s));
	g_eet_eigenval_vec.print("g_EEt_eigenvalVec");
	g_eet_eigenvec_mat = arma::conv_to< arma::fmat >::from(u);
	g_eet_diag_vec.set_size(g_e_mat.n_rows);
	g_eet_diag_vec = arma::conv_to< arma::fvec >::from(arma::sum(arma::square(t_EMat), 1));
	g_eet_sqrt_eigen_mat.set_size(arma::size(g_eet_eigenvec_mat));
	for(unsigned int i = 0; i < g_eet_eigenval_vec.n_elem; i++){
		arma::fcolvec sqrt_eigen_vec = std::sqrt(g_eet_eigenval_vec(i)) * (g_eet_eigenvec_mat.col(i));
		g_eet_sqrt_eigen_mat.col(i) = sqrt_eigen_vec;
	}

	g_r_eet_diag_vec.set_size(g_e_mat.n_rows);
	g_r_eet_diag_vec.zeros();
        for(unsigned int i = 0; i < g_eet_eigenval_vec.n_elem; i++){
                 arma::fvec eigenvec = g_eet_eigenvec_mat.col(i);
		 double eigenval = g_eet_eigenval_vec(i);
		g_r_eet_diag_vec = g_r_eet_diag_vec + eigenval*arma::square(eigenvec);
	}
}

// [[Rcpp::export]]
void set_perContextTau(bool t_perContextTau){
	g_per_context_tau = t_perContextTau;
}

// Slope variance of each E column: tau(2) shared by all, or tau(2..1+k) with perContextTau
arma::fvec slope_tau_vec(arma::fvec & t_tau_vec){
	unsigned int k = g_e_mat.n_cols;
	if(g_per_context_tau) return t_tau_vec.subvec(2, 1 + k);
	arma::fvec v(k);
	v.fill(t_tau_vec(2));
	return v;
}

// [[Rcpp::export]]
void set_activeSetAI(bool t_activeSetAI){
	g_active_set_ai = t_activeSetAI;
}

// AI-REML step Dtau = AI^-1 score over the free components. With activeSetAI, components at 0 whose score
// points below 0 leave the system and stay at 0, so their scores do not pull the others away from the
// constrained REML optimum (scores 0 for components > 0, <= 0 for components at 0).
arma::fvec ai_step(arma::fmat& t_ai1, arma::fvec& t_score1, arma::fvec t_tau0_free){
	arma::fvec dtau(t_ai1.n_cols, arma::fill::zeros);
	arma::uvec act = arma::regspace<arma::uvec>(0, t_ai1.n_cols - 1);
	if(g_active_set_ai) act = arma::find((t_tau0_free > 0) + (t_score1 > 0));
	if(act.n_elem == 0) return dtau;
	try{
		dtau.elem(act) = arma::solve(t_ai1.submat(act, act), t_score1.elem(act), arma::solve_opts::allow_ugly);
	}
	catch(std::runtime_error&){
		std::cout << "arma::solve(AI, score): AI seems singular, using less variant components matrix is suggested." << std::endl;
		dtau.zeros();
	}
	return dtau;
}

// Donor-blocked kernel of E column j: e_j % (I I^T (e_j % b))
arma::fvec e_kernel(arma::fvec & t_b_vec, unsigned int t_j){
	arma::fvec e = g_e_mat.col(t_j);
	arma::fvec eb = e % t_b_vec;
	return e % getprodImatImattbVec(eb);
}



// [[Rcpp::export]]
arma::fvec getCrossprodMatAndKin(arma::fcolvec& bVec, bool LOCO){
    arma::fvec cross_prod_vec;
    if(g_is_sparse_grm){
        cross_prod_vec = g_sp_grm * bVec;
    }else{
	if(!LOCO){    
          cross_prod_vec = parallelCrossProd(bVec);
	}else{
	  cross_prod_vec = parallelCrossProd_LOCO(bVec);
	}	
    }
    return(cross_prod_vec);
}




// [[Rcpp::export]]
arma::fcolvec getCrossprod_multiV(arma::fcolvec& bVec, arma::fvec& wVec, arma::fvec& tauVec, bool LOCO){

        arma::fcolvec cross_prod_vec;
        // Added by SLEE, 04/16/2017
        if(tauVec(1) == 0 && tauVec.n_elem == 2){
                cross_prod_vec = tauVec(0)*(bVec % (1/wVec));
                return(cross_prod_vec);
        }
        //
        arma::fvec cross_prod1, grm_i_bvec, ibvec, tbvec, grm_t_bvec, cross_prod_grm_tg_ib, cross_prod_grm_ig_tb, v_i_bvec, v_t_bvec, cross_prod_v_tg_ib, cross_prod_v_ig_tb, cross_prod_grm_t_ib, cross_prod_grm_i_tb;

        unsigned int tau_ind = 0;
        if(g_i_longl_mat.n_rows == 0 && g_t_longl_mat.n_rows == 0){ //it must have specified GRM
		if(g_is_grm){
                  cross_prod1 = getCrossprodMatAndKin(bVec, LOCO);
                  cross_prod_vec = tauVec(0)*(bVec % (1/wVec)) + tauVec(1)*cross_prod1;
                  tau_ind = tau_ind + 2;
		}else{
                  cross_prod_vec = tauVec(0)*(bVec % (1/wVec));
		  tau_ind = tau_ind + 1;
	        }		
        }else{
                //Ibvec = g_I_longl_mat.t() * bVec;
                ibvec = g_i_longl_mat_t * bVec;
		if(g_is_grm){
                  grm_i_bvec = getCrossprodMatAndKin(ibvec, LOCO);
                  cross_prod1 = g_i_longl_mat * grm_i_bvec;
                  cross_prod_vec = tauVec(0)*(bVec % (1/wVec)) + tauVec(1)*cross_prod1;
                  tau_ind = tau_ind + 2;
		}else{
                  cross_prod_vec = tauVec(0)*(bVec % (1/wVec));
		  tau_ind = tau_ind + 1;
		}	


                if(g_t_longl_mat.n_rows > 0){
                        tbvec = g_t_longl_mat.t() * bVec;
			if(g_is_grm){
                          grm_t_bvec = getCrossprodMatAndKin(tbvec, LOCO);
                          cross_prod_grm_tg_ib = g_t_longl_mat * grm_i_bvec;
                          cross_prod_grm_ig_tb = g_i_longl_mat * grm_t_bvec;
                          cross_prod_vec = cross_prod_vec + tauVec(tau_ind) * (cross_prod_grm_tg_ib + cross_prod_grm_ig_tb);
                          tau_ind = tau_ind + 1;
                          cross_prod_vec = cross_prod_vec + tauVec(tau_ind) * (g_t_longl_mat * grm_t_bvec);
                          tau_ind = tau_ind + 1;
			}
                }

        }


        if(g_t_longl_mat.n_rows == 0 && g_i_longl_mat.n_rows == 0){

                if(g_kmat_vec.size() > 0){
                        for(unsigned int i = 0; i < g_kmat_vec.size(); i++){
                                cross_prod_vec  = cross_prod_vec + tauVec(tau_ind)*(g_kmat_vec[i] * bVec);
                                tau_ind = tau_ind + 1;
                        }
                }

        }else{ //if(g_T_longl_mat.n_rows == 0 && g_I_longl_mat.n_rows == 0){
                cross_prod_vec  = cross_prod_vec + tauVec(tau_ind) * (g_i_longl_mat * ibvec);
                tau_ind = tau_ind + 1;

                if(g_t_longl_mat.n_rows > 0){
                        cross_prod_grm_t_ib = g_t_longl_mat * ibvec;
                        cross_prod_grm_i_tb = g_i_longl_mat * tbvec;
                        cross_prod_vec = cross_prod_vec + tauVec(tau_ind) * (cross_prod_grm_t_ib + cross_prod_grm_i_tb);
                        tau_ind = tau_ind + 1;
                        cross_prod_vec = cross_prod_vec + tauVec(tau_ind) * (g_t_longl_mat * tbvec);
                        tau_ind = tau_ind + 1;
                        //crossProdGRM_TGIb = g_T_longl_mat * GRM_I_bvec;
                        //crossProdGRM_IGTb = g_I_longl_mat * GRM_T_bvec;
                }


                if(g_kmat_vec.size() > 0){
                        for(unsigned int i = 0; i < g_kmat_vec.size(); i++){
                                v_i_bvec = g_kmat_vec[i] * ibvec;
                                cross_prod_vec  = cross_prod_vec + tauVec(tau_ind) * (g_i_longl_mat * v_i_bvec);
                                tau_ind = tau_ind + 1;
                                if(g_t_longl_mat.n_rows > 0){
                                        v_t_bvec = g_kmat_vec[i] * tbvec;
                                        cross_prod_v_tg_ib = g_t_longl_mat * v_i_bvec;
                                        cross_prod_v_ig_tb = g_i_longl_mat * v_t_bvec;
                                        cross_prod_vec = cross_prod_vec + tauVec(tau_ind) * (cross_prod_v_tg_ib + cross_prod_v_ig_tb);
                                        tau_ind = tau_ind + 1;
                                        cross_prod_vec = cross_prod_vec + tauVec(tau_ind) * (g_t_longl_mat * v_t_bvec);
                                        tau_ind = tau_ind + 1;
                                }
                        }
                }

        }
        return(cross_prod_vec);
}





// [[Rcpp::export]]
arma::fvec getDiagOfSigma_multiV(arma::fvec& wVec, arma::fvec& tauVec, bool LOCO){
        int nnomissing = wVec.n_elem;
        arma::fvec diag_vec(nnomissing);
        arma::sp_fvec diag_vec_v0;
        arma::fvec diag_vec_g, diag_vec_v, diag_vec_g_i, diag_vec_g_t, diag_vec_g_it,diag_vec_v_i, diag_vec_v_t, diag_vec_v_it;
        unsigned int tauind = 0;
        
	if(g_i_longl_mat.n_rows == 0 && g_t_longl_mat.n_rows == 0){

         if(g_is_grm){		
          if(!(g_null_geno_obj->m_set_kin_diag_to_one)){
           if(!g_is_sparse_grm){		  
            if(!LOCO){
              int mmin_maf = g_null_geno_obj->get_number_of_markers_with_maf_ge_min_maf_to_construct_grm();
              diag_vec = tauVec(1)* (*g_null_geno_obj->get_diag_of_std_geno()) /mmin_maf + tauVec(0)/wVec;
            }else{
              diag_vec = tauVec(1)* (*g_null_geno_obj->get_diag_of_std_geno_loco());
              int msub_maf_ge_min_maf_to_construct_grm_in_b = g_null_geno_obj->get_msub_maf_ge_min_maf_to_construct_grm_in();
              int msub_maf_ge_min_maf_to_construct_grm_single_var_b = g_null_geno_obj->get_msub_maf_ge_min_maf_to_construct_grm_single_chr_in();
              diag_vec = diag_vec/(msub_maf_ge_min_maf_to_construct_grm_in_b - msub_maf_ge_min_maf_to_construct_grm_single_var_b) + tauVec(0)/wVec;
            }
	    tauind = tauind + 2;
	   }else{
	     diag_vec = tauVec(0)/wVec;
	     tauind = tauind + 1;
	     diag_vec_g = g_sp_grm.diag();
	     diag_vec = diag_vec + tauVec(tauind) * diag_vec_g;
             tauind = tauind + 1;
	
	   }		   
          }else{ //if(!(ptr_gNULLGENOobj->setKinDiagtoOne)){
            diag_vec = tauVec(1) + tauVec(0)/wVec;
	    tauind = tauind + 2;
          }
	}else{//if(g_isGRM){
          diag_vec = tauVec(0)/wVec;
	  tauind = tauind + 1;
	}	


          if(g_kmat_vec.size() > 0){
            for(unsigned int i = 0; i < g_kmat_vec.size(); i++){
              diag_vec = diag_vec + (g_kmat_vec[i]).diag() * tauVec(tauind);
            }
          }

        }else{ //if(g_I_longl_mat.n_rows == 0 && g_T_longl_mat.n_rows == 0){
                diag_vec = tauVec(0)/wVec;
                tauind = tauind + 1;
		//std::cout << "if(g_I_longl_mat.n_rows == 0 && g_T_longl_mat.n_rows == 0)" << std::endl;

	  if(g_is_grm && g_is_sparse_grm){
		//std::cout << "if(g_isGRM && g_isSparseGRM){" << std::endl;
                diag_vec_g = g_sp_grm.diag();
                diag_vec_g_i = diag_vec_g.elem(g_i_longl_vec);
                diag_vec = diag_vec + tauVec(tauind) * diag_vec_g_i;
                tauind = tauind + 1;
                if(g_t_longl_mat.n_rows > 0){
		//std::cout << "getDiagOfSigma_multiV Here1" << std::endl;
		//diagVecG_I.print("diagVecG_I");
                  diag_vec_g_it = diag_vec_g_i % g_t_longl_vec;
		//std::cout << "getDiagOfSigma_multiV Here2" << std::endl;
                  diag_vec_g_t = diag_vec_g_it % g_t_longl_vec;
		//std::cout << "getDiagOfSigma_multiV Here3" << std::endl;
                  diag_vec_g_it = 2 * diag_vec_g_it;
                  diag_vec = diag_vec + tauVec(tauind) * diag_vec_g_it;
                  tauind = tauind + 1;
                  diag_vec = diag_vec + tauVec(tauind) * diag_vec_g_t;
                  tauind = tauind + 1;
                }
	    }else{
		//std::cout << "else(g_isGRM && g_isSparseGRM){" << std::endl;
		diag_vec_g.ones(g_n_unique);
		//std::cout << "g_n_unique "  <<  g_n_unique << std::endl;
		//std::cout << "2 else(g_isGRM && g_isSparseGRM){" << std::endl;
		diag_vec_g_i = diag_vec_g.elem(g_i_longl_vec);
		//diagVecG_I = diagVecG * g_I_longl_mat;

		//std::cout << "tauind " << tauind << std::endl;
                diag_vec = diag_vec + tauVec(tauind) * diag_vec_g_i;
		tauind = tauind + 1;
		//std::cout << "getDiagOfSigma_multiV Here0" << std::endl;
		if(g_t_longl_mat.n_rows > 0){
                  //std::cout << "getDiagOfSigma_multiV Here1" << std::endl;
                  diag_vec_g_it = diag_vec_g_i % g_t_longl_vec;
                  //std::cout << "getDiagOfSigma_multiV Here2" << std::endl;
                  diag_vec_g_t = diag_vec_g_it % g_t_longl_vec;
                  //std::cout << "getDiagOfSigma_multiV Here3" << std::endl;
                  diag_vec_g_it = 2 * diag_vec_g_it;
                  diag_vec = diag_vec + tauVec(tauind) * diag_vec_g_it;
                  tauind = tauind + 1;
                  diag_vec = diag_vec + tauVec(tauind) * diag_vec_g_t;
                  tauind = tauind + 1;
                  //std::cout << "getDiagOfSigma_multiV Here4" << std::endl;
                }

           } 		    

	

                if(g_kmat_vec.size() > 0){
                  for(unsigned int i = 0; i < g_kmat_vec.size(); i++){
                    diag_vec_v0 = g_kmat_vec[i].diag();
                    arma::fvec diag_vec_vtemp(diag_vec_v0);
                    diag_vec_v = diag_vec_vtemp;
                    diag_vec_v_i = diag_vec_v.elem(g_i_longl_vec);
                    diag_vec = diag_vec + tauVec(tauind) * diag_vec_v_i;
                    tauind = tauind + 1;
                    if(g_t_longl_mat.n_rows > 0){
                      diag_vec_v_it = diag_vec_v_i % g_t_longl_vec;
                      diag_vec_v_t = diag_vec_v_it % g_t_longl_vec;
                      diag_vec_v_it = 2 * diag_vec_v_it;
                      diag_vec = diag_vec + tauVec(tauind) * diag_vec_v_it;
                      tauind = tauind + 1;
                      diag_vec = diag_vec + tauVec(tauind) * diag_vec_v_t;
                      tauind = tauind + 1;
                    }
                  }
                }

        }

        for(unsigned int i=0; i< nnomissing; i++){
                if(diag_vec(i) < 1e-4){
                        diag_vec(i) = 1e-4 ;
                }
        }

        return(diag_vec);
}



// [[Rcpp::export]]
void gen_sp_Sigma_multiV(arma::fvec& wVec,  arma::fvec& tauVec){
   arma::fvec dt_vec = (1/wVec) * (tauVec(0));
   arma::sp_fmat grm_imat, grm_tmat;
   arma::fvec cross_prod1, grm_i_bvec, ibvec, tbvec, grm_t_bvec, cross_prod_grm_tg_ib, cross_prod_grm_ig_tb, v_i_bvec, v_t_bvec, cross_prod_v_tg_ib, cross_prod_v_ig_tb, cross_prod_grm_t_ib, cross_prod_grm_i_tb;
   unsigned int tau_ind = 0;
   //arma::sp_fmat g_spGRM_f = arma::conv_to< arma::sp_fmat >::from(g_spGRM);

   if(g_i_longl_mat.n_rows == 0 && g_t_longl_mat.n_rows == 0){

       if(g_is_grm && g_is_sparse_grm){ 
         g_sp_sigma = g_sp_grm * tauVec(1);
         g_sp_sigma.diag() = g_sp_sigma.diag() + dt_vec;
         tau_ind = tau_ind + 2;
	}else{
          g_sp_sigma.zeros(wVec.n_elem, wVec.n_elem);
          g_sp_sigma.diag() = g_sp_sigma.diag() + dt_vec;
	  tau_ind = tau_ind + 1;	  
	}	
   }else{
       if(g_is_grm && g_is_sparse_grm){	   
         //GRM_Imat = g_spGRM * (g_I_longl_mat.t());
         grm_imat = g_sp_grm * (g_i_longl_mat_t);
         g_sp_sigma = g_i_longl_mat * grm_imat;
         g_sp_sigma = g_sp_sigma * tauVec(1);
	 g_sp_sigma.diag() = g_sp_sigma.diag() + dt_vec;
	 tau_ind = tau_ind + 2;
         if(g_t_longl_mat.n_rows > 0){
           grm_tmat = g_sp_grm * (g_t_longl_mat.t());
           g_sp_sigma = g_sp_sigma + tauVec(tau_ind) * (g_t_longl_mat * grm_imat + g_i_longl_mat * grm_tmat);
           tau_ind = tau_ind + 1;
           g_sp_sigma = g_sp_sigma + tauVec(tau_ind) * (g_t_longl_mat * grm_tmat);
           tau_ind = tau_ind + 1;
         }
       }else{
	 g_sp_sigma.zeros(wVec.n_elem, wVec.n_elem);      
         g_sp_sigma.diag() = g_sp_sigma.diag() + dt_vec;
         tau_ind = tau_ind + 1;
	}
   }


   if(g_t_longl_mat.n_rows == 0 && g_i_longl_mat.n_rows == 0){
        if(g_kmat_vec.size() > 0){
             for(unsigned int i = 0; i < g_kmat_vec.size(); i++){
                     g_sp_sigma = g_sp_sigma + tauVec(tau_ind)*(g_kmat_vec[i]);
                     tau_ind = tau_ind + 1;
             }
         }
   }else{
       g_sp_sigma = g_sp_sigma + tauVec(tau_ind) * g_i_longl_mat * (g_i_longl_mat.t());
       tau_ind = tau_ind + 1;

       if(g_t_longl_mat.n_rows > 0){

           g_sp_sigma = g_sp_sigma + tauVec(tau_ind) * (g_t_longl_mat * (g_i_longl_mat.t()) + g_i_longl_mat * (g_t_longl_mat.t()));
           tau_ind = tau_ind + 1;
           g_sp_sigma = g_sp_sigma + tauVec(tau_ind) * (g_t_longl_mat * (g_t_longl_mat.t()));
           tau_ind = tau_ind + 1;
                        //crossProdGRM_TGIb = g_T_longl_mat * GRM_I_bvec;
                        //crossProdGRM_IGTb = g_I_longl_mat * GRM_T_bvec;
       }

       if(g_kmat_vec.size() > 0){
           for(unsigned int i = 0; i < g_kmat_vec.size(); i++){
                grm_imat = g_kmat_vec[i] * (g_i_longl_mat.t());
                g_sp_sigma = g_sp_sigma + tauVec(tau_ind) * (g_i_longl_mat * grm_imat);
                tau_ind = tau_ind + 1;
                if(g_t_longl_mat.n_rows > 0){
                        grm_tmat = g_kmat_vec[i] * (g_t_longl_mat.t());
                        g_sp_sigma = g_sp_sigma + tauVec(tau_ind) * ((g_t_longl_mat * grm_imat) + (g_i_longl_mat * grm_tmat));
                        tau_ind = tau_ind + 1;
                        g_sp_sigma = g_sp_sigma + tauVec(tau_ind) * (g_t_longl_mat * grm_tmat);
                        tau_ind = tau_ind + 1;
                }
           }
        }

   }

    //return g_spSigma;
}



// [[Rcpp::export]]
arma::fvec getPCG1ofSigmaAndVector_multiV(arma::fvec& wVec,  arma::fvec& tauVec, arma::fvec& bVec, int maxiterPCG, float tolPCG, bool LOCO){
    //std::cout << "getPCG1ofSigmaAndVector_multiV start" << std::endl;
    // Start Timers
    //double wall0 = get_wall_time();
    //double cpu0  = get_cpu_time();
    int nnomissing = wVec.n_elem;
    arma::fvec x_vec(nnomissing);
    x_vec.zeros();
    //std::cout << "g_isStoreSigma " << g_isStoreSigma << std::endl;
    //std::cout << "Nnomissing " << Nnomissing << std::endl;
    if(g_is_store_sigma){
        //std::cout << " arma::spsolve(g_spSigma, bVec) 0" << std::endl;
        x_vec = arma::spsolve(g_sp_sigma, bVec);
        //std::cout << " arma::spsolve(g_spSigma, bVec) 1" << std::endl;
    }else{
        // Check if we can use the optimized analytical solution
        // Use Case 1 when: no E matrix OR E matrix exists but τ[2] = 0 (E term vanishes)
        // Skip if g_usePCG is set, which forces Case 3 (PCG iteration fallback)
        bool use_base_optimization = !g_use_pcg &&
                                     ((g_e_mat.n_rows == 0) ||
                                      (tauVec.n_elem >= 3 && arma::all(slope_tau_vec(tauVec) == 0)));
        
        if (use_base_optimization) {
            // Case 1: No E matrix, use the original optimized solution
            if (tauVec(1) == 0) {
                x_vec = (wVec / tauVec(0)) % bVec;
            } else {
                auto n = g_i_start_indices.n_elem - 1;
                float inv_tau0 = 1.0f / tauVec(0);
                float tau1 = tauVec(1);

#ifdef _OPENMP
                omp_set_num_threads(g_omp_num_threads);
                #pragma omp parallel for schedule(static)
#endif
                for (size_t j = 0; j < n; j++) {
                    size_t start = g_i_start_indices[j];
                    size_t end = g_i_start_indices[j+1];

                    float sum_s = 0;
                    float sum_delta_b = 0;

                    for (size_t k = start; k < end; k++){
                        sum_s += wVec(k);
                        sum_delta_b += wVec(k) * bVec(k);
                    }

                    sum_s = 1 + tau1 * (sum_s * inv_tau0);
                    sum_delta_b *= inv_tau0;

                    for (size_t k = start; k < end; k++){
                        float w_inv_tau0 = wVec(k) * inv_tau0;
                        x_vec(k) = w_inv_tau0 * bVec(k) -
                                  (tau1 * (w_inv_tau0 * sum_delta_b)) / sum_s;
                    }
                }
            }
        } else if (!g_use_pcg && g_e_mat.n_rows > 0 && tauVec.n_elem >= 3 && arma::any(slope_tau_vec(tauVec) != 0)) {
            // Case 2: E matrix present with non-zero τ[2], use Woodbury formula for low-rank update
            // Debug and fix E matrix dimensions
            int k_raw = g_e_mat.n_rows;
            int k_cols = g_e_mat.n_cols;
            //std::cout << "Debug: E matrix raw dimensions: " << k_raw << " x " << k_cols << " (should be k x N)" << std::endl;
            //std::cout << "Debug: N (Nnomissing): " << Nnomissing << std::endl;
            
            // Detect if E matrix is transposed and fix it
            int k;
            arma::fmat e_corrected;
            if (k_cols == nnomissing) {
                // Correct orientation: k × N
                k = k_raw;
                e_corrected = g_e_mat;
                //std::cout << "E matrix has correct orientation: " << k << " covariates x " << Nnomissing << " cells" << std::endl;
            } else if (k_raw == nnomissing) {
                // Transposed: N × k, need to transpose
                k = k_cols;
                e_corrected = g_e_mat.t();  // Transpose to get k × N
                //std::cout << "E matrix was transposed! Corrected to: " << k << " covariates x " << Nnomissing << " cells" << std::endl;
            } else {
                // Neither dimension matches - this is an error
                Rcpp::stop("E matrix dimensions don't match expected. Raw: %d x %d, Expected: k x %d or %d x k", 
                          k_raw, k_cols, nnomissing, nnomissing);
            }
            
            double memory_factor = static_cast<double>(k) * static_cast<double>(nnomissing);
            double memory_mb = memory_factor * 4 * 3 / (1024 * 1024);  // 3 matrices, 4 bytes per float
            //std::cout << "Debug: Required memory for global Woodbury: " << memory_mb << " MB" << std::endl;
            
            // Use more sophisticated memory strategy
            bool use_global_woodbury = (memory_mb < 500);  // 500MB threshold
            bool use_individual_woodbury = (k < 100);  // reasonable number of covariates
            
            if (!use_global_woodbury && !use_individual_woodbury) {
                std::cout << "Warning: Both global and individual Woodbury infeasible (k=" 
                          << k << " too large). Implementing streaming rank-1 updates..." << std::endl;
                          
                // Strategy: Apply k rank-1 Woodbury updates sequentially
                // This uses O(N) memory per iteration instead of O(k*N)
                
                // Step 1: Compute base solution (no E matrix)
                arma::fvec x_current(nnomissing);
                x_current.zeros();
                
                if (tauVec(1) == 0) {
                    x_current = (wVec / tauVec(0)) % bVec;
                } else {
                    auto n = g_i_start_indices.n_elem - 1;
                    for (size_t j = 0; j < n; j++) {
                        size_t start = g_i_start_indices[j];
                        size_t end = g_i_start_indices[j+1];

                        float sum_s = 0;
                        float sum_delta_b = 0;

                        for (size_t idx = start; idx < end; idx++){
                            sum_s += wVec(idx);
                            sum_delta_b += wVec(idx) * bVec(idx);
                        }

                        sum_s = 1 + tauVec(1) * (sum_s / tauVec(0));
                        sum_delta_b /= tauVec(0);

                        for (size_t idx = start; idx < end; idx++){
                            x_current(idx) = (wVec(idx) / tauVec(0)) * bVec(idx) -
                                           (tauVec(1) * ((wVec(idx) / tauVec(0)) * sum_delta_b)) / sum_s;
                        }
                    }
                }
                
                // Step 2: Apply rank-1 updates for each covariate
                std::cout << "Applying " << k << " rank-1 Woodbury updates..." << std::endl;
                
                for (int covar = 0; covar < k; covar++) {
                    if (covar % 10 == 0) {
                        std::cout << "Processing covariate " << (covar+1) << "/" << k << std::endl;
                    }
                    
                    // Extract this covariate's values
                    //arma::fvec e_covar = E_corrected.row(covar).t();  // N×1 vector
                    arma::fvec e_covar = g_e_mat.col(covar);  // N×1 vector
                    
                    // Build U and V for this rank-1 update
                    arma::fvec u_vec(nnomissing);
                    arma::fvec v_vec(nnomissing);
                    
                    auto n = g_i_start_indices.n_elem - 1;
                    for (size_t j = 0; j < n; j++) {
                        size_t start = g_i_start_indices[j];
                        size_t end = g_i_start_indices[j+1];
                        
                        // For this individual, use average E value
                        float e_avg = 0;
                        for (size_t idx = start; idx < end; idx++) {
                            e_avg += e_covar(idx);
                        }
                        e_avg /= (end - start);
                        
                        // Fill U and V for this individual
                        for (size_t idx = start; idx < end; idx++) {
                            u_vec(idx) = std::sqrt(tauVec(2)) * e_avg;
                            v_vec(idx) = std::sqrt(tauVec(2)) * e_avg;
                        }
                    }
                    
                    // Compute A^(-1) * u for this covariate
                    arma::fvec a_inv_u(nnomissing);
                    if (tauVec(1) == 0) {
                        a_inv_u = (wVec / tauVec(0)) % u_vec;
                    } else {
                        for (size_t j = 0; j < n; j++) {
                            size_t start = g_i_start_indices[j];
                            size_t end = g_i_start_indices[j+1];

                            float sum_s = 0;
                            float sum_delta_u = 0;

                            for (size_t idx = start; idx < end; idx++){
                                sum_s += wVec(idx);
                                sum_delta_u += wVec(idx) * u_vec(idx);
                            }

                            sum_s = 1 + tauVec(1) * (sum_s / tauVec(0));
                            sum_delta_u /= tauVec(0);

                            for (size_t idx = start; idx < end; idx++){
                                a_inv_u(idx) = (wVec(idx) / tauVec(0)) * u_vec(idx) -
                                             (tauVec(1) * ((wVec(idx) / tauVec(0)) * sum_delta_u)) / sum_s;
                            }
                        }
                    }
                    
                    // Apply rank-1 Woodbury update: (A + u*v^T)^(-1) = A^(-1) - (A^(-1)*u*v^T*A^(-1))/(1 + v^T*A^(-1)*u)
                    float denominator = 1.0 + arma::dot(v_vec, a_inv_u);
                    
                    if (std::abs(denominator) > 1e-12) {  // Avoid division by zero
                        float v_dot_x = arma::dot(v_vec, x_current);
                        x_current = x_current - (v_dot_x / denominator) * a_inv_u;
                    }
                }
                
                x_vec = x_current;
                std::cout << "Completed streaming Woodbury with " << k << " rank-1 updates" << std::endl;
            } else if (use_global_woodbury) {
                //std::cout << "Using global Woodbury optimization (memory=" << memory_mb << " MB)" << std::endl;
                // ... (original global Woodbury code would go here, but it's been replaced)
                // For now, fall through to individual-level approach
                use_individual_woodbury = true;
            }
            
            if (use_individual_woodbury) {
                // Individual-level Woodbury optimization
                // Process each individual separately to minimize memory usage
                auto n_individuals = g_i_start_indices.n_elem - 1;
                float inv_tau0 = 1.0f / tauVec(0);
                float tau1 = tauVec(1);
                arma::frowvec sqrt_tau2 = arma::sqrt(slope_tau_vec(tauVec)).t();

#ifdef _OPENMP
                omp_set_num_threads(g_omp_num_threads);
                #pragma omp parallel for schedule(static)
#endif
                for (size_t j = 0; j < n_individuals; j++) {
                    size_t start = g_i_start_indices[j];
                    size_t end = g_i_start_indices[j+1];
                    int cells_in_individual = end - start;

                    if (cells_in_individual == 0) continue;

                    // Extract data for this individual
                    arma::fvec w_ind = wVec.subvec(start, end-1);
                    arma::fvec b_ind = bVec.subvec(start, end-1);
                    arma::fmat e_ind = g_e_mat.rows(start, end-1).t();  // k × cells_in_individual

                    // Precompute w_ind / tau0
                    arma::fvec w_inv_tau0 = w_ind * inv_tau0;

                    // Step 1: Compute base solution A_ind^(-1) * b_ind
                    arma::fvec x_base_ind(cells_in_individual);
                    if (tau1 == 0) {
                        x_base_ind = w_inv_tau0 % b_ind;
                    } else {
                        float sum_w = arma::sum(w_ind);
                        float sum_wb = arma::sum(w_ind % b_ind);
                        float denominator = 1 + tau1 * (sum_w * inv_tau0);
                        float correction_factor = (tau1 * inv_tau0) * (sum_wb * inv_tau0) / denominator;

                        x_base_ind = w_inv_tau0 % b_ind - correction_factor * w_inv_tau0;
                    }

                    // Step 2: Apply Woodbury correction for E matrix
                    // U = V = sqrt(τ[2]) * E_ind^T  (cells_in_individual × k)
                    arma::fmat u_ind = e_ind.t();
                    u_ind.each_row() %= sqrt_tau2;

                    // Compute A_ind^(-1) * U_ind
                    arma::fmat a_inv_u_ind(cells_in_individual, k);
                    if (tau1 == 0) {
                        for (int covar = 0; covar < k; covar++) {
                            a_inv_u_ind.col(covar) = w_inv_tau0 % u_ind.col(covar);
                        }
                    } else {
                        float sum_w = arma::sum(w_ind);
                        float denominator = 1 + tau1 * (sum_w * inv_tau0);
                        float factor = (tau1 * inv_tau0) * inv_tau0 / denominator;
                        for (int covar = 0; covar < k; covar++) {
                            arma::fvec u_col = u_ind.col(covar);
                            float sum_wu = arma::sum(w_ind % u_col);
                            a_inv_u_ind.col(covar) = w_inv_tau0 % u_col - (factor * sum_wu) * w_inv_tau0;
                        }
                    }

                    // Compute (I + V^T * A^(-1) * U)^(-1) - this is only k×k!
                    arma::fmat vt_a_inv_u = u_ind.t() * a_inv_u_ind;  // V = U (symmetric)
                    arma::fmat i_k = arma::eye<arma::fmat>(k, k);
                    arma::fmat middle_inv;

                    try {
                        middle_inv = arma::inv(i_k + vt_a_inv_u);
                    } catch (...) {
                        middle_inv = arma::pinv(i_k + vt_a_inv_u);
                    }

                    // Apply Woodbury correction
                    arma::fvec correction_ind = a_inv_u_ind * (middle_inv * (u_ind.t() * x_base_ind));
                    arma::fvec x_ind = x_base_ind - correction_ind;

                    // Copy result back to global vector
                    for (size_t idx = start; idx < end; idx++) {
                        x_vec(idx) = x_ind(idx - start);
                    }
                }
            }
            
        } else {
            // Case 3: Fallback to PCG iteration for edge cases
            // Examples: insufficient tau parameters, complex covariance structures not yet optimized
            arma::fvec r_vec = bVec;
            arma::fvec r1_vec;
            arma::fvec cross_prod_vec(nnomissing);
            arma::fvec z_vec(nnomissing);
            arma::fvec minv_vec(nnomissing);
            
            if(g_e_mat.n_rows > 0){
                minv_vec = 1/getDiagOfSigma_multiV_eMat(wVec, tauVec, LOCO);
            }else{	
                minv_vec = 1/getDiagOfSigma_multiV(wVec, tauVec, LOCO);
            }

            z_vec = minv_vec % r_vec;
            float sumr2 = sum(r_vec % r_vec);
            arma::fvec z1_vec(nnomissing);
            arma::fvec p_vec = z_vec;

            int iter = 0;
            arma::fcolvec ap_vec;
            while (sumr2 > tolPCG && iter < maxiterPCG) {
                iter = iter + 1;
                if(g_e_mat.n_rows > 0){
                    ap_vec = getCrossprod_multiV_eMat(p_vec, wVec, tauVec, LOCO);
                }else{
                    ap_vec = getCrossprod_multiV(p_vec, wVec, tauVec, LOCO);
                }
                
                arma::fvec pre_a = (r_vec.t() * z_vec)/(p_vec.t() * ap_vec);
                float a = pre_a(0);
                x_vec = x_vec + a * p_vec;
                r1_vec = r_vec - a * ap_vec;
                z1_vec = minv_vec % r1_vec;

                arma::fvec prebet = (z1_vec.t() * r1_vec)/(z_vec.t() * r_vec);
                float bet = prebet(0);
                p_vec = z1_vec+ bet*p_vec;
                z_vec = z1_vec;
                r_vec = r1_vec;
                sumr2 = sum(r_vec % r_vec);
            }

            if (iter >= maxiterPCG){
                Rcpp::stop("PCG did not converge within the maximum number of iterations (%d). Try increasing maxiterPCG or adjusting tolPCG.", maxiterPCG);
            }
            cout << "iter from getPCG1ofSigmaAndVector " << iter << endl;
        }
} 
        return(x_vec);
}



// [[Rcpp::export]]
void set_seed(unsigned int seed) {
        Rcpp::Environment base_env("package:base");
        Rcpp::Function set_seed_r = base_env["set.seed"];
        set_seed_r(seed);
}

// [[Rcpp::export]]
void set_permute_ginge_indices(std::vector<std::string> sample_ids) {
	g_permute_sample_ids = sample_ids;
	std::cout << "Set custom permutation order with " << sample_ids.size() << " samples" << std::endl;
}

// [[Rcpp::export]]
void set_permute_ginge_indices_direct(arma::ivec indices) {
	g_permute_ginge_indices = arma::conv_to<arma::uvec>::from(indices);
	std::cout << "Set custom permutation indices directly with " << indices.n_elem << " samples" << std::endl;
}

// [[Rcpp::export]]
Rcpp::NumericVector nb(int n) {
        return(rbinom(n,1,0.5));
}

// [[Rcpp::export]]
void setStartEndIndex(int startIndex, int endIndex, int chromIndex){
  g_null_geno_obj->m_start_index = startIndex;
  g_null_geno_obj->m_end_index = endIndex;
  g_null_geno_obj->m_msub = 0;
  g_null_geno_obj->m_chrom_index = chromIndex;

  for(size_t i=0; i< g_null_geno_obj->m_m; i++){
        if(i < startIndex || i > endIndex){
                if(g_null_geno_obj->m_allele_freq_vec[i] >= g_null_geno_obj->m_min_maf_to_construct_grm && g_null_geno_obj->m_allele_freq_vec[i] <= 1-g_null_geno_obj->m_min_maf_to_construct_grm){

                        g_null_geno_obj->m_msub = g_null_geno_obj->m_msub + 1;
                }
        }
  }
}

// [[Rcpp::export]]
void setStartEndIndexVec( arma::ivec & startIndex_vec,  arma::ivec & endIndex_vec){

  startIndex_vec.print("startIndex_vec");

  g_null_geno_obj->set_start_end_index_vec(startIndex_vec, endIndex_vec);
  //ptr_gNULLGENOobj->startIndexVec = startIndex_vec;
  //ptr_gNULLGENOobj->endIndexVec = endIndex_vec;
  //ptr_gNULLGENOobj->Msub = ptr_gNULLGENOobj->M - (endIndex - startIndex + 1);
}

//This function calculates the coefficients of variation for mean of a vector
// [[Rcpp::export]]
float calCV(arma::fvec& xVec){
  int veclen = xVec.n_elem;
  float vec_mean = arma::mean(xVec);
  float vec_sd = arma::stddev(xVec);
  float vec_cv = (vec_sd/vec_mean)/veclen;
  return(vec_cv);
}

// [[Rcpp::export]]
arma::fmat getSigma_X_multiV(arma::fvec& wVec, arma::fvec& tauVec,arma::fmat& Xmat, int maxiterPCG, float tolPCG, bool LOCO){
        int nnomissing = Xmat.n_rows;
        int col_num_x = Xmat.n_cols;
        arma::fmat sigma_i_x1(nnomissing,col_num_x);
        arma::fvec xmat_vec_temp;

        for(int i = 0; i < col_num_x; i++){
                xmat_vec_temp = Xmat.col(i);
                sigma_i_x1.col(i) = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, xmat_vec_temp, maxiterPCG, tolPCG, LOCO);
        }
        return(sigma_i_x1);
}


// [[Rcpp::export]]
arma::sp_fmat gettI_Sigma_I_multiV(arma::fvec& wVec, arma::fvec& tauVec, int maxiterPCG, float tolPCG, bool LOCO){


        int nnomissing = g_i_longl_mat.n_rows;
        //int colNumX = Xmat.n_cols;
	int uniq_n = g_i_longl_mat.n_cols;
        arma::fmat i_sigma_i_i(uniq_n, uniq_n);
        arma::fvec imat_vec_temp;
        arma::sp_mat imat_mat_temp;
        arma::fvec sigma_ivec(nnomissing);
        //std::cout << "colNumX " << colNumX << std::endl;

        for(int i = 0; i < uniq_n; i++){
                imat_vec_temp = arma::vectorise(g_i_longl_mat.col(i));
		sigma_ivec = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, imat_vec_temp, maxiterPCG, tolPCG, LOCO);
                i_sigma_i_i.col(i) = (g_i_longl_mat_t) * sigma_ivec;
        }
	arma::sp_fmat i_sigma_i_i_sp = arma::conv_to < arma::sp_fmat >::from(i_sigma_i_i); 
        return(i_sigma_i_i_sp);
}


// [[Rcpp::export]]
arma::fvec  getSigma_G_multiV(arma::fvec& wVec, arma::fvec& tauVec,arma::fvec& Gvec, int maxiterPCG, float tolPCG, bool LOCO){
        arma::fvec sigma_i_g;
        sigma_i_g = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, Gvec, maxiterPCG, tolPCG, LOCO);
        return(sigma_i_g);
}


// ===========================================================================
// SMW Case 2 cached solver (additive; does not change Cases 1/3 behavior).
//
// `getPCG1ofSigmaAndVector_multiV` Case 2 (individual-level Woodbury, lines
// ~5001-5082) recomputes the per-individual factors (w_inv_tau0, U_ind,
// A_inv_U_ind, middle_inv) on every call, even though they only depend on
// (W, tauVec, EMat, I_start_indices) - all constant across the
// variance-ratio marker loop. We split that into two entry points so
// the setup runs once and the per-RHS apply is cheap:
//
//   prepareSigmaInvSMW_multiV(W, tauVec)  - one-time setup, fills cache;
//                                            returns false if Case 2
//                                            preconditions don't hold
//                                            (caller falls back to PCG path).
//   applySigmaInvSMW_multiV(bVec)         - applies cached factors to one RHS.
//   clearSigmaInvSMWcache()               - drops cached factors.
//
// Bit-for-bit equivalent to `getSigma_G_multiV` Case 2 individual-Woodbury
// path; uses the same Armadillo ops in the same order.
// ===========================================================================

struct SMWIndCache {
    arma::fvec m_w_ind;             // length cells_in_individual
    arma::fvec m_w_inv_tau0;        // length cells_in_individual
    arma::fmat m_u_ind;             // cells_in_individual x k
    arma::fmat m_a_inv_u_ind;       // cells_in_individual x k
    arma::fmat m_middle_inv;        // k x k
    float      m_pre_factor_x_base; // tau1 * inv_tau0^2 / denominator (only if !tau1_zero)
    bool       m_tau1_zero;
};

bool                       g_smw_cache_valid = false;
std::vector<SMWIndCache>   g_smw_cache_ind_cache;

// [[Rcpp::export]]
bool prepareSigmaInvSMW_multiV(arma::fvec& wVec, arma::fvec& tauVec) {
    g_smw_cache_valid = false;
    g_smw_cache_ind_cache.clear();

    // Mirror the Case 2 preconditions in getPCG1ofSigmaAndVector_multiV.
    if (g_is_store_sigma)               return false;
    if (g_use_pcg)                     return false;
    if (g_e_mat.n_rows == 0)           return false;
    if (tauVec.n_elem < 3)            return false;
    if (arma::all(slope_tau_vec(tauVec) == 0)) return false;
    if (g_i_start_indices.n_elem < 2) return false;

    int nnomissing = wVec.n_elem;
    int k_raw  = g_e_mat.n_rows;
    int k_cols = g_e_mat.n_cols;
    int k;
    if (k_cols == nnomissing) {
        k = k_raw;
    } else if (k_raw == nnomissing) {
        k = k_cols;
    } else {
        return false;  // dim mismatch -> caller falls back
    }
    // The streaming-rank-1 path (k >= 100) is rare and not cached here.
    if (k >= 100) return false;

    auto n_individuals = g_i_start_indices.n_elem - 1;
    g_smw_cache_ind_cache.resize(n_individuals);

    float inv_tau0  = 1.0f / tauVec(0);
    float tau1      = tauVec(1);
    arma::frowvec sqrt_tau2 = arma::sqrt(slope_tau_vec(tauVec)).t();

#ifdef _OPENMP
    omp_set_num_threads(g_omp_num_threads);
    #pragma omp parallel for schedule(static)
#endif
    for (size_t j = 0; j < n_individuals; j++) {
        size_t start = g_i_start_indices[j];
        size_t end   = g_i_start_indices[j+1];
        int cells_in_individual = end - start;
        SMWIndCache& c = g_smw_cache_ind_cache[j];
        if (cells_in_individual == 0) continue;

        c.m_w_ind       = wVec.subvec(start, end-1);
        c.m_w_inv_tau0  = c.m_w_ind * inv_tau0;
        // E_ind is k x cells_in_individual; U_ind is cells_in_individual x k.
        arma::fmat e_ind = g_e_mat.rows(start, end-1).t();
        c.m_u_ind       = e_ind.t();
        c.m_u_ind.each_row() %= sqrt_tau2;

        c.m_a_inv_u_ind.set_size(cells_in_individual, k);
        if (tau1 == 0) {
            c.m_tau1_zero = true;
            c.m_pre_factor_x_base = 0.0f;
            for (int covar = 0; covar < k; covar++) {
                c.m_a_inv_u_ind.col(covar) = c.m_w_inv_tau0 % c.m_u_ind.col(covar);
            }
        } else {
            c.m_tau1_zero = false;
            float sum_w        = arma::sum(c.m_w_ind);
            float denominator  = 1.0f + tau1 * (sum_w * inv_tau0);
            float factor_for_au = (tau1 * inv_tau0) * inv_tau0 / denominator;
            c.m_pre_factor_x_base = factor_for_au;
            for (int covar = 0; covar < k; covar++) {
                arma::fvec u_col = c.m_u_ind.col(covar);
                float sum_wu = arma::sum(c.m_w_ind % u_col);
                c.m_a_inv_u_ind.col(covar) =
                    c.m_w_inv_tau0 % u_col - (factor_for_au * sum_wu) * c.m_w_inv_tau0;
            }
        }

        arma::fmat vt_a_inv_u = c.m_u_ind.t() * c.m_a_inv_u_ind;
        arma::fmat i_k = arma::eye<arma::fmat>(k, k);
        try {
            c.m_middle_inv = arma::inv(i_k + vt_a_inv_u);
        } catch (...) {
            c.m_middle_inv = arma::pinv(i_k + vt_a_inv_u);
        }
    }

    g_smw_cache_valid = true;
    return true;
}

// [[Rcpp::export]]
arma::fvec applySigmaInvSMW_multiV(arma::fvec& bVec) {
    if (!g_smw_cache_valid) {
        Rcpp::stop("applySigmaInvSMW_multiV called without a valid cache; "
                   "call prepareSigmaInvSMW_multiV first.");
    }
    int nnomissing = bVec.n_elem;
    arma::fvec x_vec(nnomissing, arma::fill::zeros);

    auto n_individuals = g_i_start_indices.n_elem - 1;

#ifdef _OPENMP
    omp_set_num_threads(g_omp_num_threads);
    #pragma omp parallel for schedule(static)
#endif
    for (size_t j = 0; j < n_individuals; j++) {
        size_t start = g_i_start_indices[j];
        size_t end   = g_i_start_indices[j+1];
        int cells_in_individual = end - start;
        if (cells_in_individual == 0) continue;

        const SMWIndCache& c = g_smw_cache_ind_cache[j];
        arma::fvec b_ind = bVec.subvec(start, end-1);

        arma::fvec x_base_ind;
        if (c.m_tau1_zero) {
            x_base_ind = c.m_w_inv_tau0 % b_ind;
        } else {
            float sum_wb       = arma::sum(c.m_w_ind % b_ind);
            float corr_factor  = c.m_pre_factor_x_base * sum_wb;
            x_base_ind = c.m_w_inv_tau0 % b_ind - corr_factor * c.m_w_inv_tau0;
        }

        arma::fvec correction_ind = c.m_a_inv_u_ind * (c.m_middle_inv * (c.m_u_ind.t() * x_base_ind));
        arma::fvec x_ind = x_base_ind - correction_ind;

        for (size_t idx = start; idx < end; idx++) {
            x_vec(idx) = x_ind(idx - start);
        }
    }

    return x_vec;
}

// Batched matrix-RHS variant: computes Sigma^-1 * Bmat using the cache.
// Used to replace getSigma_X_multiV's per-column loop (which calls
// getPCG1ofSigmaAndVector_multiV once per column = full Case 2 setup per column).
// Here we set up factors once via prepareSigmaInvSMW_multiV and apply to all
// columns from a single OMP region per column (no nested OMP, no repeated setup).
// [[Rcpp::export]]
arma::fmat applySigmaInvSMW_multiV_mat(arma::fmat& Bmat) {
    if (!g_smw_cache_valid) {
        Rcpp::stop("applySigmaInvSMW_multiV_mat called without a valid cache; "
                   "call prepareSigmaInvSMW_multiV first.");
    }
    int nrows = Bmat.n_rows;
    int ncols = Bmat.n_cols;
    arma::fmat xmat(nrows, ncols, arma::fill::zeros);

    auto n_individuals = g_i_start_indices.n_elem - 1;

    for (int c = 0; c < ncols; c++) {
        arma::fvec b_col = Bmat.col(c);
#ifdef _OPENMP
        omp_set_num_threads(g_omp_num_threads);
        #pragma omp parallel for schedule(static)
#endif
        for (size_t j = 0; j < n_individuals; j++) {
            size_t start = g_i_start_indices[j];
            size_t end   = g_i_start_indices[j+1];
            int cells_in_individual = end - start;
            if (cells_in_individual == 0) continue;

            const SMWIndCache& C = g_smw_cache_ind_cache[j];
            arma::fvec b_ind = b_col.subvec(start, end-1);

            arma::fvec x_base_ind;
            if (C.m_tau1_zero) {
                x_base_ind = C.m_w_inv_tau0 % b_ind;
            } else {
                float sum_wb       = arma::sum(C.m_w_ind % b_ind);
                float corr_factor  = C.m_pre_factor_x_base * sum_wb;
                x_base_ind = C.m_w_inv_tau0 % b_ind - corr_factor * C.m_w_inv_tau0;
            }
            arma::fvec correction_ind = C.m_a_inv_u_ind * (C.m_middle_inv * (C.m_u_ind.t() * x_base_ind));
            arma::fvec x_ind = x_base_ind - correction_ind;

            for (size_t idx = start; idx < end; idx++) {
                xmat(idx, c) = x_ind(idx - start);
            }
        }
    }
    return xmat;
}

// Cached variant of gettI_Sigma_I_multiV (Main.cpp:5217): builds the
// donor-summed sparse matrix t(I_mat) * Sigma^-1 * I_mat using the cached
// SMW factors. Sigma is block-diagonal across donors (Case 2), so the result
// is also diagonal: column i has exactly one nonzero entry, at row i.
// We exploit that here — only apply the cache to donor i's own block (the
// rest is multiplied by zero) and emit one diagonal entry per donor.
// Same output as the original gettI_Sigma_I_multiV up to the zero entries
// that are dropped by the sparse conversion.
// [[Rcpp::export]]
arma::sp_fmat gettI_Sigma_I_multiV_cached() {
    if (!g_smw_cache_valid) {
        Rcpp::stop("gettI_Sigma_I_multiV_cached called without a valid cache; "
                   "call prepareSigmaInvSMW_multiV first.");
    }
    int uniq_n = g_i_longl_mat.n_cols;
    arma::fvec diag_vals(uniq_n, arma::fill::zeros);

#ifdef _OPENMP
    omp_set_num_threads(g_omp_num_threads);
    #pragma omp parallel for schedule(static)
#endif
    for (int j = 0; j < uniq_n; j++) {
        size_t start = g_i_start_indices[j];
        size_t end   = g_i_start_indices[j+1];
        int cells_in_individual = end - start;
        if (cells_in_individual == 0) continue;

        const SMWIndCache& c = g_smw_cache_ind_cache[j];
        // b_ind for donor j's indicator is all-ones over donor j's cells.
        // Reproduce x_base_ind / correction_ind / x_ind exactly as
        // applySigmaInvSMW_multiV does, but only for this one block.
        arma::fvec x_base_ind;
        if (c.m_tau1_zero) {
            x_base_ind = c.m_w_inv_tau0;            // w_inv_tau0 % 1 == w_inv_tau0
        } else {
            float sum_wb       = arma::sum(c.m_w_ind);  // sum(w_ind * 1)
            float corr_factor  = c.m_pre_factor_x_base * sum_wb;
            x_base_ind = c.m_w_inv_tau0 - corr_factor * c.m_w_inv_tau0;
        }
        arma::fvec correction_ind = c.m_a_inv_u_ind * (c.m_middle_inv * (c.m_u_ind.t() * x_base_ind));
        arma::fvec x_ind = x_base_ind - correction_ind;

        // ISigma_iI(j, j) = sum over donor j's cells of x_ind (the I_mat^T
        // row for donor j is 1 over those cells, 0 elsewhere). Off-diagonal
        // entries are zero because Sigma^-1 is block-diagonal across donors.
        diag_vals(j) = arma::sum(x_ind);
    }

    // Assemble sparse diagonal output (drop exact zeros to match the
    // sparse-conversion behavior of the original function).
    arma::uvec rows_loc(uniq_n), cols_loc(uniq_n);
    arma::fvec vals(uniq_n);
    arma::uword nnz = 0;
    for (int j = 0; j < uniq_n; j++) {
        if (diag_vals(j) != 0.0f) {
            rows_loc(nnz) = (arma::uword)j;
            cols_loc(nnz) = (arma::uword)j;
            vals(nnz)     = diag_vals(j);
            nnz++;
        }
    }
    arma::umat locations(2, nnz);
    locations.row(0) = rows_loc.head(nnz).t();
    locations.row(1) = cols_loc.head(nnz).t();
    arma::fvec values = vals.head(nnz);
    return arma::sp_fmat(locations, values, uniq_n, uniq_n);
}

// [[Rcpp::export]]
void clearSigmaInvSMWcache() {
    g_smw_cache_valid = false;
    g_smw_cache_ind_cache.clear();
    g_smw_cache_ind_cache.shrink_to_fit();
}


// [[Rcpp::export]]
Rcpp::List fitglmmaiRPCG_multiV(arma::fvec& Yvec, arma::fmat& Xmat, arma::fvec &wVec,  arma::fvec & tauVec, arma::ivec & fixtauVec, arma::fvec& Sigma_iY, arma::fmat & Sigma_iX, arma::fmat & cov,
int nrun, int maxiterPCG, float tolPCG, float tol, float traceCVcutoff, bool LOCO){
        Function warning("warning");

        unsigned int k1 = g_num_kmat;

        int q2 = arma::sum(fixtauVec==0);
        arma::uvec idxtau = arma::find(fixtauVec==0);
        arma::fvec tau0 = tauVec;

        std::cout << "check 1" << std::endl;
        Rcpp::List re = getAIScore_multiV(Yvec, Xmat,wVec,  tauVec, fixtauVec, Sigma_iY, Sigma_iX, cov, nrun, maxiterPCG, tolPCG, traceCVcutoff, LOCO);

        std::cout << "check 2" << std::endl;

        arma::fvec ypapy = re["YPAPY"];
        arma::fvec trace = re["Trace"];
        arma::fvec score1 = ypapy - trace;
        score1.print("score1");
        ypapy.print("YPAPY");
        trace.print("Trace");
        arma::fmat ai1 = re["AI"];
        arma::fvec Dtau(ai1.n_cols);
        score1.print("score");
        Dtau = ai_step(ai1, score1, tauVec.elem(idxtau));
        arma::fvec dtau_k1(k1);
        dtau_k1.zeros();

        // fill dtau using dtau_pre, padding 0
        int i2 = 0;
        for(int i=0; i<k1; i++){
                std::cout << "i " << i << std::endl;
                if(fixtauVec(i)==0){ // not fixed
                        dtau_k1(i) = Dtau(i2);
                        i2++;
                }
        } // end for i
       // Dtau_k1.print("Dtau_k1");
        tau0 = tauVec;
        tauVec = tauVec + dtau_k1;
        arma::fvec tau_vecabs, tau_vec_sub1;
        arma::ivec fixrhoidx0, fixrhoidx, tauupdateidx;
        arma::uvec covariance_idx_vec1, covariance_idx_vec_sub1, covariance_idx_vec2, covariance_idx_vec_sub2,covariance_idx_vec3, covariance_idx_vec_sub3, zeroind_vec1;

        if(g_covariance_idx_mat.n_rows == 0){
                tauVec.elem( arma::find(tauVec < tol && tau0 < tol) ).zeros();
                float step = 1.0;
                while ( arma::any(tauVec < 0.0) ){
                        step = step*0.5;
                        tauVec = tau0 + step*dtau_k1;
                        tauVec.elem( arma::find(tauVec < tol && tau0 < tol) ).zeros();
                } // end while
                tauVec.elem( arma::find(tauVec < tol) ).zeros();
        }else{
                fixrhoidx0 = updatefixrhoidx0(tau0, tol);
                tauVec.elem( arma::find(tauVec < tol && tau0 < tol) ).zeros();
                tauVec.elem(g_covariance_idx_mat_col1) = tauVec.elem(g_covariance_idx_mat_col1);
                fixrhoidx = updatefixrhoidx0(tauVec, tol);
                covariance_idx_vec_sub1 = g_covariance_idx_mat_col1.elem(arma::find(fixrhoidx0 == 1 && fixrhoidx == 1));
                covariance_idx_vec_sub2 = g_covariance_idx_mat_col2.elem(arma::find(fixrhoidx0 == 1 && fixrhoidx == 1));
                covariance_idx_vec_sub3 = g_covariance_idx_mat_col3.elem(arma::find(fixrhoidx0 == 1 && fixrhoidx == 1));

		tau_vec_sub1 = tauVec.elem(covariance_idx_vec_sub1);
                zeroind_vec1 = arma::find(tau_vec_sub1 != 0);
		if(zeroind_vec1.n_elem == tau_vec_sub1.n_elem){
                        tau_vecabs = tauVec.elem(covariance_idx_vec_sub1) / arma::abs(tauVec.elem(covariance_idx_vec_sub1));
                        tauVec.elem(covariance_idx_vec_sub1) = tau_vecabs % (arma::sqrt(tauVec.elem(covariance_idx_vec_sub2) % tauVec.elem(covariance_idx_vec_sub3)));
                }else{
                        tau_vecabs = tau_vec_sub1;
                        tau_vecabs.zeros();
                        tau_vecabs.elem(zeroind_vec1) = tau_vecabs.elem(zeroind_vec1)/arma::abs(tau_vecabs.elem(zeroind_vec1));
                        tauVec.elem(covariance_idx_vec_sub1) = tau_vecabs % (arma::sqrt(tauVec.elem(covariance_idx_vec_sub2) % tauVec.elem(covariance_idx_vec_sub3)));
                }


                tauupdateidx = tau_update_value(tauVec);
                float step = 1.0;
                 while ( arma::any(tauVec.elem(g_covariance_idx_mat_notcol1) < 0.0) || tauVec(0) < 0.0 || arma::any(tauupdateidx == 0)){
                 tauVec.print("tauVec");
                 tauupdateidx.print("tauupdateidx");
                        step = step*0.5;
                        tauVec = tau0 + step*dtau_k1;
                        tauVec.elem( arma::find(tauVec < tol && tau0 < tol) ).zeros();
                        tauVec.elem(g_covariance_idx_mat_col1) = tauVec.elem(g_covariance_idx_mat_col1);
                        fixrhoidx = updatefixrhoidx0(tauVec, tol);
                        covariance_idx_vec_sub1 = g_covariance_idx_mat_col1.elem(arma::find(fixrhoidx0 == 1 && fixrhoidx == 1));
                        covariance_idx_vec_sub2 = g_covariance_idx_mat_col2.elem(arma::find(fixrhoidx0 == 1 && fixrhoidx == 1));
                        covariance_idx_vec_sub3 = g_covariance_idx_mat_col3.elem(arma::find(fixrhoidx0 == 1 && fixrhoidx == 1));
                        tau_vecabs = tauVec.elem(covariance_idx_vec_sub1) / arma::abs(tauVec.elem(covariance_idx_vec_sub1));
                        tauVec.elem(covariance_idx_vec_sub1) = tau_vecabs % (arma::sqrt(tauVec.elem(covariance_idx_vec_sub2) % tauVec.elem(covariance_idx_vec_sub3)));
                        tauupdateidx = tau_update_value(tauVec);
                        Rcpp::checkUserInterrupt();
                } // end while
                tauVec.elem( arma::find(tauVec < tol) ).zeros();
                tauVec.elem(g_covariance_idx_mat_col1) = tauVec.elem(g_covariance_idx_mat_col1);

		tau_vec_sub1 = tauVec.elem(covariance_idx_vec_sub1);
		zeroind_vec1 = arma::find(tau_vec_sub1 != 0);	

		if(zeroind_vec1.n_elem == tau_vec_sub1.n_elem){
                	tau_vecabs = tauVec.elem(covariance_idx_vec_sub1) / arma::abs(tauVec.elem(covariance_idx_vec_sub1));
                	tauVec.elem(covariance_idx_vec_sub1) = tau_vecabs % (arma::sqrt(tauVec.elem(covariance_idx_vec_sub2) % tauVec.elem(covariance_idx_vec_sub3)));
		}else{
			tau_vecabs = tau_vec_sub1;
			tau_vecabs.zeros();
			tau_vecabs.elem(zeroind_vec1) = tau_vecabs.elem(zeroind_vec1)/arma::abs(tau_vecabs.elem(zeroind_vec1));
			tauVec.elem(covariance_idx_vec_sub1) = tau_vecabs % (arma::sqrt(tauVec.elem(covariance_idx_vec_sub2) % tauVec.elem(covariance_idx_vec_sub3)));			
		}	
        }
         return List::create(Named("tau") = tauVec, Named("AI") = ai1, Named("score") = score1);
}



// [[Rcpp::export]]
arma::fvec getMeanDiagofKmat(bool LOCO){

		                  std::cout << "Here3a" << std::endl;	
	arma::fvec mean_diag_kins_vec(g_num_kmat - 1);
		                  std::cout << "Here3b" << std::endl;	

        arma::sp_vec diag_vec_g0;
        arma::sp_fvec diag_vec_v0;
        arma::fvec diag_vec_g, diag_vec_v, diag_vec_g_i, diag_vec_g_t, diag_vec_g_it,diag_vec_v_i, diag_vec_v_t, diag_vec_v_it;
        arma::fvec diag_vec;
        unsigned int tauind = 0;
        if(g_i_longl_mat.n_rows == 0 && g_t_longl_mat.n_rows == 0){

        if(g_is_grm){
           if(!LOCO){
              if(!g_is_sparse_grm){
                int mmin_maf = g_null_geno_obj->get_number_of_markers_with_maf_ge_min_maf_to_construct_grm();
                diag_vec = (*g_null_geno_obj->get_diag_of_std_geno()) /mmin_maf;
              }else{
                diag_vec = arma::diagvec(g_sp_grm);
              }
            }else{
              diag_vec = (*g_null_geno_obj->get_diag_of_std_geno_loco());
              int msub_maf_ge_min_maf_to_construct_grm_in_b = g_null_geno_obj->get_msub_maf_ge_min_maf_to_construct_grm_in();
              int msub_maf_ge_min_maf_to_construct_grm_single_var_b = g_null_geno_obj->get_msub_maf_ge_min_maf_to_construct_grm_single_chr_in();
              diag_vec = diag_vec/(msub_maf_ge_min_maf_to_construct_grm_in_b - msub_maf_ge_min_maf_to_construct_grm_single_var_b);
            }
	   mean_diag_kins_vec(tauind) = arma::mean(diag_vec);
	   tauind = tauind + 1;
	  }

          if(g_kmat_vec.size() > 0){
            for(unsigned int i = 0; i < g_kmat_vec.size(); i++){
              diag_vec = (g_kmat_vec[i]).diag();
              mean_diag_kins_vec(i+tauind) = arma::mean(diag_vec);
	      tauind = tauind + 1;
            }
          }

        }else{ //if(g_I_longl_mat.n_rows == 0 && g_T_longl_mat.n_rows == 0){
	    /*if(g_isGRM && g_isSparseGRM){	
                diagVecG = arma::diagvec(g_spGRM);
                diagVecG_I = diagVecG.elem(g_I_longl_vec);
                diagVec = diagVecG_I;
                mean_diag_kins_vec(0) = arma::mean(diagVec);
                tauind = tauind + 1;
            }*/
            if(g_t_longl_mat.n_rows > 0){
	        if(g_is_grm && g_is_sparse_grm){
		  diag_vec_g = arma::diagvec(g_sp_grm);

                  diag_vec_g_i = diag_vec_g.elem(g_i_longl_vec);
                  diag_vec = diag_vec_g_i;
                  mean_diag_kins_vec(0) = arma::mean(diag_vec);
                  tauind = tauind + 1;

                  diag_vec_g_it = diag_vec_g_i % g_t_longl_vec;
                  diag_vec_g_t = diag_vec_g_it % g_t_longl_vec;
                  diag_vec_g_it = 2 * diag_vec_g_it;
                  diag_vec = diag_vec_g_it;
                  std::cout << "Here1" << std::endl;
                  mean_diag_kins_vec(tauind) = arma::mean(diag_vec);
                  tauind = tauind + 1;
                  std::cout << "Here2" << std::endl;
                  diag_vec = diag_vec_g_t;
		  std::cout << "tauind " << tauind << std::endl;
                  mean_diag_kins_vec(tauind) = arma::mean(diag_vec);
                  std::cout << "Here2" << std::endl;
                  tauind = tauind + 1;
		}  

                  //diagVecV = diagVecG;
		std::cout << "g_n_unique " << g_n_unique << std::endl;
                  diag_vec_v.ones(g_n_unique);
		  //diagVecV.print("diagVecV");
                  diag_vec_v_i = diag_vec_v.elem(g_i_longl_vec);
                  diag_vec = diag_vec_v_i;
                  mean_diag_kins_vec(tauind) = arma::mean(diag_vec);
		  std::cout << "Here2a" << std::endl;
                  tauind = tauind + 1;
                  diag_vec_v_it = diag_vec_v_i % g_t_longl_vec;
                  diag_vec_v_t = diag_vec_v_it % g_t_longl_vec;
                  diag_vec_v_it = 2 * diag_vec_v_it;
                  diag_vec = diag_vec_v_it;
		  std::cout << "Here2b" << std::endl;

                  mean_diag_kins_vec(tauind) = arma::mean(diag_vec);
                  tauind = tauind + 1;
                  std::cout << "Here2" << std::endl;
                  diag_vec = diag_vec_v_t;
                  mean_diag_kins_vec(tauind) = arma::mean(diag_vec);
                  tauind = tauind + 1;


           }else{
		                  std::cout << "Here3d" << std::endl;	
		if(g_is_grm && g_is_sparse_grm){	
		                  std::cout << "Here3e" << std::endl;	
                  diag_vec_g = arma::diagvec(g_sp_grm);
                  diag_vec_g_i = diag_vec_g.elem(g_i_longl_vec);
                  diag_vec = diag_vec_g_i;
                  mean_diag_kins_vec(0) = arma::mean(diag_vec);
                  tauind = tauind + 1;
	  	}
		                  std::cout << "Here3" << std::endl;	
		  diag_vec_v = diag_vec_g;
                  diag_vec_v.ones();
                  diag_vec_v_i = diag_vec_v.elem(g_i_longl_vec);
                  diag_vec = diag_vec_v_i;
                  mean_diag_kins_vec(tauind) = arma::mean(diag_vec);
                  tauind = tauind + 1;		
	   }	   

                if(g_kmat_vec.size() > 0){
                  for(unsigned int i = 0; i < g_kmat_vec.size(); i++){
                    diag_vec_v0 = g_kmat_vec[i].diag();
                    arma::fvec diag_vec_vtemp(diag_vec_v0);
                    diag_vec_v = diag_vec_vtemp;
                    diag_vec_v_i = diag_vec_v.elem(g_i_longl_vec);
                    diag_vec = diag_vec_v_i;
                    mean_diag_kins_vec(tauind) = arma::mean(diag_vec);
                    tauind = tauind + 1;
                    if(g_t_longl_mat.n_rows > 0){
                      diag_vec_v_it = diag_vec_v_i % g_t_longl_vec;
                      diag_vec_v_t = diag_vec_v_it % g_t_longl_vec;
                      diag_vec_v_it = 2 * diag_vec_v_it;
                      diag_vec = diag_vec_v_it;
                      mean_diag_kins_vec(tauind) = arma::mean(diag_vec);
                      tauind = tauind + 1;
                      diag_vec = diag_vec_v_t;
                      mean_diag_kins_vec(tauind) = arma::mean(diag_vec);
                      tauind = tauind + 1;
                    }
                  }
                }

        }

        return(mean_diag_kins_vec);
}


arma::ivec updatefixrhoidx0(arma::fvec & t_tau0_vec, float t_tol){
        arma::ivec fixrhoidx0_vec(g_covariance_idx_mat.n_rows);
        arma::uvec covariance_idx_vec;
        float tau0_x1, tau0_x2, tau0_x3, tau0_x2_x3, tau0temp;
        for(int i=0; i<g_covariance_idx_mat.n_rows; i++){
                covariance_idx_vec = (g_covariance_idx_mat.row(i) - 1).t();
                tau0_x1 = t_tau0_vec((covariance_idx_vec(0)));
                tau0_x2 = t_tau0_vec((covariance_idx_vec(1)));
                tau0_x3 = t_tau0_vec((covariance_idx_vec(2)));
                tau0_x2_x3 = std::sqrt(tau0_x2 * tau0_x3);
                tau0temp = (1 - 1.01 * t_tol) * tau0_x2_x3;
                if(std::abs(tau0_x1) > tau0temp){
                        fixrhoidx0_vec(i) = 1;
                }else{
                        fixrhoidx0_vec(i) = 0;
                }
        }
        return(fixrhoidx0_vec);
}


arma::ivec tau_update_value(arma::fvec & t_tau0_vec){
        arma::ivec fixrhoidx0_vec(g_covariance_idx_mat.n_rows);
        arma::uvec covariance_idx_vec;
        float tau0_x1, tau0_x2, tau0_x3, tau0_x2_x3, tau0temp;
        for(int i=0; i<g_covariance_idx_mat.n_rows; i++){
                covariance_idx_vec = (g_covariance_idx_mat.row(i) - 1).t();
                tau0_x1 = t_tau0_vec((covariance_idx_vec(0)));
                tau0_x2 = t_tau0_vec((covariance_idx_vec(1)));
                tau0_x3 = t_tau0_vec((covariance_idx_vec(2)));
                tau0_x2_x3 = std::sqrt(tau0_x2 * tau0_x3);
                if(std::abs(tau0_x1) > tau0_x2_x3){
                        fixrhoidx0_vec(i) = 0;
                }else{
                        fixrhoidx0_vec(i) = 1;
                }
        }
        return(fixrhoidx0_vec);
}


// [[Rcpp::export]]
Rcpp::List getAIScore_multiV(arma::fvec& Yvec, arma::fmat& Xmat, arma::fvec& wVec,  arma::fvec& tauVec, arma::ivec & fixtauVec,
arma::fvec& Sigma_iY, arma::fmat & Sigma_iX, arma::fmat & cov,
int nrun, int maxiterPCG, float tolPCG, float traceCVcutoff, bool LOCO){
	fixtauVec.print("fixtauVec");

        int q2 = arma::sum(fixtauVec==0);
        arma::uvec idxtau = arma::find(fixtauVec==0);
        arma::fvec tau0;
        unsigned int k1 = g_num_kmat;
        arma::fmat ai(k1,k1);
        arma::fvec ypapy(k1);
        ypapy.zeros();
        arma::fvec trace(k1);
        trace.zeros();
        //std::cout << "k1 " << k1 << std::endl;
        arma::fmat sigma_i_xt = Sigma_iX.t();
        arma::fmat xmatt = Xmat.t();

        //Sigma_iY.print("Sigma_iY");
        //Sigma_iX.print("Sigma_iX");
        //cov.print("cov");
        //Sigma_iXt.print("Sigma_iXt");
        //Yvec.print("Yvec");

        arma::fvec py1 = Sigma_iY - Sigma_iX * (cov * (sigma_i_xt * Yvec));

        //PY1.print("PY1");
        //arma::fvec APY = getCrossprodMatAndKin(PY1);
        //float YPAPY = dot(PY1, APY);
        //arma::fvec A0PY = PY1; ////Quantitative
        //float YPA0PY = dot(PY1, A0PY); ////Quantitative
        //arma::fvec Trace = GetTrace_q(Sigma_iX, Xmat, wVec, tauVec, cov1, nrun, maxiterPCG, tolPCG, traceCVcutoff);
        unsigned int n = py1.n_elem;
        //arma::fvec PA0PY_1 = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, A0PY, maxiterPCG, tolPCG);
        //arma::fvec PA0PY = PA0PY_1 - Sigma_iX * (cov1 * (Sigma_iXt * PA0PY_1));
        arma::fvec papy_1, papy,  apy;
        arma::fmat apy_mat(n, k1);

        //if(q2>0){
        //
	arma::fvec cross_prod1, grm_i_bvec, ibvec, tbvec, grm_t_bvec, cross_prod_grm_tg_ib, cross_prod_grm_ig_tb, v_i_bvec, v_t_bvec, cross_prod_v_tg_ib, cross_prod_v_ig_tb, cross_prod_grm_t_ib, cross_prod_grm_i_tb;


        if(g_i_longl_mat.n_rows == 0 && g_t_longl_mat.n_rows == 0){
                for(int i=0; i<k1; i++){
                    if(fixtauVec(i) == 0){
                        if(i==0){
                                apy = py1;
                        }else if(i==1){
				if(g_is_grm){
                                        apy = getCrossprodMatAndKin(py1, LOCO);
                                }else{
					if(g_kmat_vec.size() > 0){
                                        	apy = g_kmat_vec[0]*py1;
                                 	}			
				}	
                        }else{
				if(g_is_grm){
                                	if(g_kmat_vec.size() > 0){
                                        	apy = g_kmat_vec[i-2]*py1;
                                	}
				}else{
					if(g_kmat_vec.size() > 0){
                                                apy = g_kmat_vec[i-1]*py1;
                                        }	
				}	
                        }
                        apy_mat.col(i) = apy;
                        papy_1 = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, apy, maxiterPCG, tolPCG, LOCO);
                        papy = papy_1 - Sigma_iX * (cov * (sigma_i_xt * papy_1));
                        for(int j=0; j<=i; j++){
                                ai(i,j) = arma::dot(apy_mat.col(j), papy);
                                if(j !=i){
                                        ai(j,i) = ai(i,j);
                                }
                        }
                        ypapy(i) = arma::dot(py1, apy_mat.col(i));
                     }
                }
        }else{
               //Ibvec = g_I_longl_mat.t() * PY1;
               ibvec = g_i_longl_mat_t * py1;
                std::cout << "Ibvec.n_elem " << ibvec.n_elem << std::endl;

                if(g_is_grm){
                        grm_i_bvec = getCrossprodMatAndKin(ibvec, LOCO);
                }

                std::cout << "g_I_longl_mat.n_rows " << g_i_longl_mat.n_rows << std::endl;
               if(g_t_longl_mat.n_rows == 0){
                  for(int i=0; i<k1; i++){
                    if(fixtauVec(i) == 0){
                        if(i==0){
                                apy = py1;
                        }else if(i==1){
				if(g_is_grm){
                                  std::cout << "GRM_I_bvec.n_elem " << grm_i_bvec.n_elem << std::endl;
                                  apy = g_i_longl_mat * grm_i_bvec;
				}else{
				  apy = g_i_longl_mat * ibvec;
				}	
                        }else if (i == 2){
				if(g_is_grm){
                                  apy = g_i_longl_mat * ibvec;
				}else{
				  if(g_kmat_vec.size() > 0){
					v_i_bvec = g_kmat_vec[0]*ibvec;
					apy = g_i_longl_mat * v_i_bvec;
				  }	  
				}	
                                //APY = Kmat_vec[i-2]*PY1;
                        }else{
			     if(g_is_grm){	
                                if(g_kmat_vec.size() > 0){
                                        v_i_bvec = g_kmat_vec[i-3]*ibvec;
                                        apy = g_i_longl_mat * v_i_bvec;
                                }
			     }else{
				if(g_kmat_vec.size() > 0){
                                        v_i_bvec = g_kmat_vec[i-2]*ibvec;
                                        apy = g_i_longl_mat * v_i_bvec;
                                }
			     }		     

                        }
                        apy_mat.col(i) = apy;
			papy_1 = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, apy, maxiterPCG, tolPCG, LOCO);
                        papy = papy_1 - Sigma_iX * (cov * (sigma_i_xt * papy_1));
                        for(int j=0; j<=i; j++){
                                ai(i,j) = arma::dot(apy_mat.col(j), papy);
                                if(j !=i){
                                        ai(j,i) = ai(i,j);
                                }
                        }
                        ypapy(i) = arma::dot(py1, apy_mat.col(i));
                     }
                  }

                }else{
                  tbvec = g_t_longl_mat.t() * py1;
                  if(g_is_grm){
                    grm_t_bvec = getCrossprodMatAndKin(tbvec, LOCO);
                  }

                  unsigned int kmatind = 0;
                  for(int i=0; i<k1; i++){
                    if(fixtauVec(i) == 0){
		     if(g_is_grm){	    
                        if(i==0){
                                apy = py1;
                        }else if(i==1){
                                apy = g_i_longl_mat * grm_i_bvec;
                        }else if(i == 2){
                                apy = (g_t_longl_mat * grm_i_bvec) + (g_i_longl_mat * grm_t_bvec);
                        }else if(i == 3){
                                apy = g_t_longl_mat * grm_t_bvec;

                        }else if(i == 4){
                                apy = g_i_longl_mat * ibvec;
                        }else if(i == 5){

                                apy = (g_t_longl_mat * ibvec) + (g_i_longl_mat * tbvec);

                        }else if(i == 6){
                                apy = g_t_longl_mat * tbvec;

                        }else{
                                if(i % 3 == 1){
                                        v_i_bvec = g_kmat_vec[kmatind] * ibvec;
                                        apy = g_i_longl_mat * v_i_bvec;
                                }else if(i % 3 == 2){
                                        v_t_bvec = g_kmat_vec[kmatind] * tbvec;
                                        apy = (g_t_longl_mat * v_i_bvec) + (g_i_longl_mat * v_t_bvec);
                                }else if(i % 3 == 0){
                                        apy = g_t_longl_mat * v_t_bvec;
                                        kmatind = kmatind + 1;

                                }
                        }
		     }else{ //if(g_isGRM){
			if(i==0){
                                apy = py1;
                        }else if(i==1){
                                apy = g_i_longl_mat * ibvec;
                        }else if(i == 2){
                                apy = (g_t_longl_mat * ibvec) + (g_i_longl_mat * tbvec);
                        }else if(i == 3){
                                apy = g_t_longl_mat * tbvec;

                        }else{
                                if(i % 3 == 1){
                                        v_i_bvec = g_kmat_vec[kmatind] * ibvec;
                                        apy = g_i_longl_mat * v_i_bvec;
                                }else if(i % 3 == 2){
                                        v_t_bvec = g_kmat_vec[kmatind] * tbvec;
                                        apy = (g_t_longl_mat * v_i_bvec) + (g_i_longl_mat * v_t_bvec);
                                }else if(i % 3 == 0){
                                        apy = g_t_longl_mat * v_t_bvec;
                                        kmatind = kmatind + 1;

                                }
                        }     



		     }//else for if(g_isGRM){	     
                        apy_mat.col(i) = apy;
                        papy_1 = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, apy, maxiterPCG, tolPCG, LOCO);
                        papy = papy_1 - Sigma_iX * (cov * (sigma_i_xt * papy_1));
                        for(int j=0; j<=i; j++){
                                ai(i,j) = arma::dot(apy_mat.col(j), papy);
                                if(j !=i){
                                        ai(j,i) = ai(i,j);
                                }
                        }
			                        ypapy(i) = arma::dot(py1, apy_mat.col(i));
                     }
                  }

                }
        }

        ai.print("AI");
	ypapy.print("YPAPY");
        arma::fmat ai_update = ai.submat(idxtau, idxtau);
        arma::fvec ypapy_update = ypapy.elem(idxtau);
	ypapy.print("YPAPY");

        //vector with length=q2
        trace = GetTrace_multiV(Sigma_iX, Xmat, wVec, tauVec, fixtauVec, cov, nrun, maxiterPCG, tolPCG, traceCVcutoff, LOCO);
        //YPAPY_update.print("YPAPY_update");
        trace.print("Trace");
        //arma::fvec PAPY_1 = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, APY, maxiterPCG, tolPCG);
        //arma::fvec PAPY = PAPY_1 - Sigma_iX * (cov1 * (Sigma_iXt * PAPY_1));
        return Rcpp::List::create(Named("YPAPY") = ypapy_update, Named("Trace") = trace,Named("PY") = py1,Named("AI") = ai_update);
}



// [[Rcpp::export]]
arma::fvec GetTrace_multiV(arma::fmat Sigma_iX, arma::fmat& Xmat, arma::fvec& wVec, arma::fvec& tauVec, arma::ivec & fixtauVec, arma::fmat& cov1,  int nrun, int maxiterPCG, float tolPCG, float traceCVcutoff, bool LOCO){

        set_seed(200);

        int q2 = arma::sum(fixtauVec==0);
        arma::uvec idxtau = arma::find(fixtauVec==0);

        idxtau.print("idxtau");

        arma::fmat sigma_i_xt = Sigma_iX.t();
        int nnomissing = wVec.n_elem;;
        //unsigned int k = Kmat_vec.size();
        //unsigned int k1 = k + 2;
        unsigned int  k1 = g_num_kmat;
        arma::fmat temp_mat(nrun, k1);
        arma::fmat temp_mat_update(nrun, q2);
        arma::fvec temp_vec(nrun);
        arma::fvec temp_vec_double(nnomissing);
        temp_mat.zeros();
        temp_mat_update.zeros();

        arma::fvec sigma_iu;
        arma::fvec pu;
        arma::fmat au_mat(nnomissing, k1);
        arma::fvec u_vec;
	Rcpp::NumericVector u_vec0;

        int nrun_trace_start = 0;
        int nrun_trace_end = nrun;
        arma::fvec trace_cv(q2);
        trace_cv.fill(traceCVcutoff + 0.1);

        arma::uvec covariance_idx_vec;
        arma::fvec trace_cv_sub;
        arma::uvec indexsubvec =  { 1, 2 };
        if(g_covariance_idx_mat.n_cols > 0){
             covariance_idx_vec = arma::vectorise(g_covariance_idx_mat.cols(indexsubvec));
             covariance_idx_vec = covariance_idx_vec - 1;
        }
        bool is_converge = false;
	arma::fvec cross_prod1, grm_i_bvec, ibvec, tbvec, grm_t_bvec, cross_prod_grm_tg_ib, cross_prod_grm_ig_tb, v_i_bvec, v_t_bvec, cross_prod_v_tg_ib, cross_prod_v_ig_tb, cross_prod_grm_t_ib, cross_prod_grm_i_tb;
        while( !is_converge ){
                for(int i = nrun_trace_start; i < nrun_trace_end; i++){

                        u_vec0 = nb(nnomissing);
                        u_vec = as<arma::fvec>(u_vec0);
                        u_vec = u_vec*2 - 1;

			//std::cout << "GetTrace_multiV Here 1" << std::endl;
                        sigma_iu = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, u_vec, maxiterPCG, tolPCG, LOCO);
                        pu = sigma_iu - Sigma_iX * (cov1 *  (sigma_i_xt * u_vec));

                        if(fixtauVec(0) == 0)   {
                                au_mat.col(0) = u_vec;
                                temp_mat(i,0) = dot(au_mat.col(0), pu);
                        }
                        // conversion for ops with sp_mat
                     if(g_i_longl_mat.n_rows == 0 && g_t_longl_mat.n_rows == 0){
                        if(fixtauVec(1) == 0){
                                if(g_is_grm){
                                        temp_vec_double = getCrossprodMatAndKin(u_vec, LOCO);
                                }else{
					if(g_kmat_vec.size() > 0){
						temp_vec_double = 0.0+g_kmat_vec[0] * u_vec;
					}	
                                }
                                au_mat.col(1) = temp_vec_double;
                                temp_mat(i,1) = dot(temp_vec_double, pu);
                        }


			if(g_is_grm){
                          for(int j=2; j<k1;j++){
                                if(fixtauVec(j) == 0){
                                        au_mat.col(j) = 0.0+g_kmat_vec[j-2] * u_vec;
                                        temp_mat(i,j) = dot(au_mat.col(j), pu);
                                }
                          } // end for j in 2:k1
			}else{
			  for(int j=2; j<k1;j++){
                                if(fixtauVec(j) == 0){
                                        au_mat.col(j) = 0.0+g_kmat_vec[j-1] * u_vec;
                                        temp_mat(i,j) = dot(au_mat.col(j), pu);
                                }
                          } // end for j in 1:k1	

			}	
                   }else{
                        //Ibvec = g_I_longl_mat.t() * uVec;
                        ibvec = g_i_longl_mat_t * u_vec;
			//std::cout << "GetTrace_multiV Here 2" << std::endl;
                        if(g_is_grm){
                                grm_i_bvec = getCrossprodMatAndKin(ibvec, LOCO);
                        }else{
				grm_i_bvec = ibvec;
			}	
                        if(g_t_longl_mat.n_rows == 0){
			   if(g_is_grm){	
                                if(fixtauVec(1) == 0)   {
                                        temp_vec_double = g_i_longl_mat * grm_i_bvec;
                                        au_mat.col(1) = temp_vec_double;
                                        temp_mat(i,1) = dot(temp_vec_double, pu);
                                }

                                if(fixtauVec(2) == 0){
                                        temp_vec_double = g_i_longl_mat * ibvec;
                                        au_mat.col(2) = temp_vec_double;
                                        temp_mat(i,2) = dot(temp_vec_double, pu);
                                }

                                for(int j=3; j<k1;j++){
                                        if(fixtauVec(j) == 0){
                                                v_i_bvec = g_kmat_vec[j-3] * ibvec;
                                                temp_vec_double = g_i_longl_mat * v_i_bvec;
                                                au_mat.col(j) = temp_vec_double;
                                                temp_mat(i,j) = dot(temp_vec_double, pu);
                                        }
                                }
			   }else{

                                if(fixtauVec(1) == 0){
                                        temp_vec_double = g_i_longl_mat * ibvec;
                                        au_mat.col(1) = temp_vec_double;
                                        temp_mat(i,1) = dot(temp_vec_double, pu);
                                }

                                for(int j=2; j<k1;j++){
                                        if(fixtauVec(j) == 0){
                                                v_i_bvec = g_kmat_vec[j-2] * ibvec;
                                                temp_vec_double = g_i_longl_mat * v_i_bvec;
                                                au_mat.col(j) = temp_vec_double;
                                                temp_mat(i,j) = dot(temp_vec_double, pu);
                                        }
                                }		
			   }	   
                        }else{
                             tbvec = g_t_longl_mat.t() * u_vec;
                             if(g_is_grm){
                                        grm_t_bvec = getCrossprodMatAndKin(tbvec, LOCO);
                                if(fixtauVec(1) == 0)   {
                                        temp_vec_double = g_i_longl_mat * grm_i_bvec;
                                        au_mat.col(1) = temp_vec_double;
                                        temp_mat(i,1) = dot(temp_vec_double, pu);
                                }

                                if(fixtauVec(2) == 0)   {
                                        temp_vec_double = (g_i_longl_mat * grm_t_bvec) + (g_t_longl_mat * grm_i_bvec);
                                        au_mat.col(2) = temp_vec_double;
                                        temp_mat(i,2) = dot(temp_vec_double, pu);
                                }

                                if(fixtauVec(3) == 0)   {
                                        temp_vec_double = g_t_longl_mat * grm_t_bvec;
                                        au_mat.col(3) = temp_vec_double;
                                        temp_mat(i,3) = dot(temp_vec_double, pu);
                                }

                                 if(fixtauVec(4) == 0)   {
                                        temp_vec_double = g_i_longl_mat * ibvec;
                                        au_mat.col(4) = temp_vec_double;
                                        temp_mat(i,4) = dot(temp_vec_double, pu);
                                }

                                if(fixtauVec(5) == 0)   {
                                        temp_vec_double = (g_i_longl_mat * tbvec) + (g_t_longl_mat * ibvec);
                                        au_mat.col(5) = temp_vec_double;
                                        temp_mat(i,5) = dot(temp_vec_double, pu);
                                }

                                if(fixtauVec(6) == 0)   {
                                        temp_vec_double = g_t_longl_mat * tbvec;
                                        au_mat.col(6) = temp_vec_double;
                                        temp_mat(i,6) = dot(temp_vec_double, pu);
                                }


                                int j = 7;
                                while(j < k1){
                                        v_i_bvec = g_kmat_vec[j-7] * ibvec;
                                        v_t_bvec = g_kmat_vec[j-7] * tbvec;
                                //for(int j=7; j<k1;j++){
                                        if(fixtauVec(j) == 0){
                                                temp_vec_double = g_i_longl_mat * v_i_bvec;
                                                au_mat.col(j) = temp_vec_double;
                                                temp_mat(i,j) = dot(temp_vec_double, pu);
                                        }
                                        j = j + 1;
                                        if(fixtauVec(j) == 0){
                                                temp_vec_double = (g_i_longl_mat * v_t_bvec) + (g_t_longl_mat * v_i_bvec);
                                                au_mat.col(j) = temp_vec_double;
                                                temp_mat(i,j) = dot(temp_vec_double, pu);
                                        }
                                        j = j + 1;

                                        if(fixtauVec(j) == 0){
                                                temp_vec_double = g_t_longl_mat * v_t_bvec;
                                                au_mat.col(j) = temp_vec_double;
                                                temp_mat(i,j) = dot(temp_vec_double, pu);

                                        }
                                        j = j + 1;
                                }

                        }else{// if(g_isGRM){


                                 if(fixtauVec(1) == 0)   {
                                        temp_vec_double = g_i_longl_mat * ibvec;
                                        au_mat.col(1) = temp_vec_double;
                                        temp_mat(i,1) = dot(temp_vec_double, pu);
                                }

                                if(fixtauVec(2) == 0)   {
                                        temp_vec_double = (g_i_longl_mat * tbvec) + (g_t_longl_mat * ibvec);
                                        au_mat.col(2) = temp_vec_double;
                                        temp_mat(i,2) = dot(temp_vec_double, pu);
                                }

                                if(fixtauVec(3) == 0)   {
                                        temp_vec_double = g_t_longl_mat * tbvec;
                                        au_mat.col(3) = temp_vec_double;
                                        temp_mat(i,3) = dot(temp_vec_double, pu);
                                }


                                int j = 4;
                                while(j < k1){
                                        v_i_bvec = g_kmat_vec[j-4] * ibvec;
                                        v_t_bvec = g_kmat_vec[j-4] * tbvec;
                                //for(int j=7; j<k1;j++){
                                        if(fixtauVec(j) == 0){
                                                temp_vec_double = g_i_longl_mat * v_i_bvec;
                                                au_mat.col(j) = temp_vec_double;
                                                temp_mat(i,j) = dot(temp_vec_double, pu);
                                        }
                                        j = j + 1;
                                        if(fixtauVec(j) == 0){
                                                temp_vec_double = (g_i_longl_mat * v_t_bvec) + (g_t_longl_mat * v_i_bvec);
                                                au_mat.col(j) = temp_vec_double;
                                                temp_mat(i,j) = dot(temp_vec_double, pu);
                                        }
                                        j = j + 1;

                                        if(fixtauVec(j) == 0){
                                                temp_vec_double = g_t_longl_mat * v_t_bvec;
                                                au_mat.col(j) = temp_vec_double;
                                                temp_mat(i,j) = dot(temp_vec_double, pu);

                                        }
                                        j = j + 1;
                                }



			}//}else{// if(g_isGRM){	
		}		

	}



                        u_vec.clear();
                        pu.clear();
                        sigma_iu.clear();

                } // end for i
                temp_mat_update = temp_mat.cols(idxtau);

                std::cout << "dim temp_mat_update" << temp_mat_update.n_rows << " " << temp_mat_update.n_cols << std::endl;;
                // update trace cv vector
                for(int k=0; k<q2; k++){
                        temp_vec = temp_mat_update.col(k);
                        trace_cv(k) = calCV(temp_vec);
                }

                if(g_covariance_idx_mat.n_cols > 0){
                        trace_cv_sub = trace_cv.elem(covariance_idx_vec);
                        //if(arma::any(traceCVsub > traceCVcutoff)){
                        if(arma::any(trace_cv > traceCVcutoff)){
                                is_converge = false;
                        }else{
                                is_converge = true;
                        }
                }else{
                        if( arma::any(trace_cv > traceCVcutoff) ){
                                is_converge = false;
                        }else{
                                is_converge = true;
                        }
                }



                if( !is_converge){
                        nrun_trace_start = nrun_trace_end;
                        nrun_trace_end = nrun_trace_end + 10;
                        temp_mat.resize(nrun_trace_end,k1);
                        temp_mat_update.resize(nrun_trace_end,q2);
                        //std::cout << "arma::mean(temp_mat0): " << arma::mean(temp_mat0) << std::endl;
                        Rcout << "CV for trace random estimator using "<< nrun_trace_start << " runs is " << trace_cv <<  " > " << traceCVcutoff << std::endl;
                        Rcout << "try " << nrun_trace_end << "runs" << std::endl;
                } // end if arma::any(traceCV > traceCVcutoff)

        } // end while  arma::any(traceCV > traceCVcutoff)
        au_mat.clear();
        pu.clear();
        sigma_iu.clear();
        u_vec.clear();
        temp_vec.clear();

        arma::fvec tra_vec(q2);
        for(int i=0; i<q2; i++){
                tra_vec(i) = arma::mean(temp_mat_update.col(i));
        }
        temp_mat.clear();
        temp_mat_update.clear();
        return(tra_vec);
}



// Sigma^-1 B, column by column, when getPCG1ofSigmaAndVector_multiV would take the individual-level Woodbury
// path (Case 2). The per-donor setup does not depend on the right-hand side, so it is done once for all the
// columns instead of once per column; the per-column arithmetic is that of getPCG1ofSigmaAndVector_multiV, so
// every column is the same to the bit.
static bool sigma_inv_case2_applies(arma::fvec& t_tau_vec, int t_nnomissing) {
  return !g_is_store_sigma && !g_use_pcg && g_e_mat.n_rows == (arma::uword)t_nnomissing &&
         g_e_mat.n_cols != (arma::uword)t_nnomissing && g_e_mat.n_cols < 100 && t_tau_vec.n_elem >= 3 &&
         arma::any(slope_tau_vec(t_tau_vec) != 0);
}

static arma::fmat get_sigma_inv_mat_case2(arma::fvec& t_w_vec, arma::fvec& t_tau_vec, const arma::fmat& t_bmat) {
  int k = g_e_mat.n_cols;
  arma::fmat x_mat(t_bmat.n_rows, t_bmat.n_cols);
  auto n_individuals = g_i_start_indices.n_elem - 1;
  float inv_tau0 = 1.0f / t_tau_vec(0);
  float tau1 = t_tau_vec(1);
  arma::frowvec sqrt_tau2 = arma::sqrt(slope_tau_vec(t_tau_vec)).t();

#ifdef _OPENMP
  omp_set_num_threads(g_omp_num_threads);
  #pragma omp parallel for schedule(static)
#endif
  for (size_t j = 0; j < n_individuals; j++) {
    size_t start = g_i_start_indices[j];
    size_t end = g_i_start_indices[j+1];
    int cells_in_individual = end - start;
    if (cells_in_individual == 0) continue;

    arma::fvec w_ind = t_w_vec.subvec(start, end-1);
    arma::fmat e_ind = g_e_mat.rows(start, end-1).t();
    arma::fvec w_inv_tau0 = w_ind * inv_tau0;
    float sum_w = arma::sum(w_ind);

    arma::fmat u_ind = e_ind.t();
    u_ind.each_row() %= sqrt_tau2;
    arma::fmat a_inv_u_ind(cells_in_individual, k);
    if (tau1 == 0) {
      for (int covar = 0; covar < k; covar++) {
        a_inv_u_ind.col(covar) = w_inv_tau0 % u_ind.col(covar);
      }
    } else {
      float denominator = 1 + tau1 * (sum_w * inv_tau0);
      float factor = (tau1 * inv_tau0) * inv_tau0 / denominator;
      for (int covar = 0; covar < k; covar++) {
        arma::fvec u_col = u_ind.col(covar);
        float sum_wu = arma::sum(w_ind % u_col);
        a_inv_u_ind.col(covar) = w_inv_tau0 % u_col - (factor * sum_wu) * w_inv_tau0;
      }
    }
    arma::fmat vt_a_inv_u = u_ind.t() * a_inv_u_ind;
    arma::fmat i_k = arma::eye<arma::fmat>(k, k);
    arma::fmat middle_inv;
    try {
      middle_inv = arma::inv(i_k + vt_a_inv_u);
    } catch (...) {
      middle_inv = arma::pinv(i_k + vt_a_inv_u);
    }

    for (arma::uword c = 0; c < t_bmat.n_cols; c++) {
      arma::fvec b_ind = t_bmat.col(c).subvec(start, end-1);
      arma::fvec x_base_ind(cells_in_individual);
      if (tau1 == 0) {
        x_base_ind = w_inv_tau0 % b_ind;
      } else {
        float sum_wb = arma::sum(w_ind % b_ind);
        float denominator = 1 + tau1 * (sum_w * inv_tau0);
        float correction_factor = (tau1 * inv_tau0) * (sum_wb * inv_tau0) / denominator;
        x_base_ind = w_inv_tau0 % b_ind - correction_factor * w_inv_tau0;
      }
      arma::fvec correction_ind = a_inv_u_ind * (middle_inv * (u_ind.t() * x_base_ind));
      x_mat.col(c).subvec(start, end-1) = x_base_ind - correction_ind;
    }
  }
  return x_mat;
}


// [[Rcpp::export]]
Rcpp::List getCoefficients_multiV(arma::fvec& Yvec, arma::fmat& Xmat, arma::fvec& wVec,  arma::fvec& tauVec, int maxiterPCG, float tolPCG, bool LOCO){

        int nnomissing = wVec.n_elem;
        arma::fvec sigma_i_y;
	std::cout << "before Sigma_iY" << std::endl;
	std::cout << "Yvec.n_elem " << Yvec.n_elem << std::endl;
        int col_num_x = Xmat.n_cols;
        arma::fmat sigma_i_x(nnomissing,col_num_x);
        if (sigma_inv_case2_applies(tauVec, nnomissing)) { // Sigma^-1 [Y, X] with one Woodbury setup per donor
          arma::fmat sigma_i_yx = get_sigma_inv_mat_case2(wVec, tauVec, arma::join_rows(Yvec, Xmat));
          sigma_i_y = sigma_i_yx.col(0);
          sigma_i_x = sigma_i_yx.cols(1, col_num_x);
          std::cout << "after Sigma_iY" << std::endl;
        } else {
        sigma_i_y = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, Yvec, maxiterPCG, tolPCG, LOCO);
        std::cout << "after Sigma_iY" << std::endl;
        arma::fvec xmat_vec_temp;
        for(int i = 0; i < col_num_x; i++){
                xmat_vec_temp = Xmat.col(i);
                sigma_i_x.col(i) = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, xmat_vec_temp, maxiterPCG, tolPCG, LOCO);

        }
        }
        arma::fmat xmatt = Xmat.t();
        arma::fmat cov;
        try {
          cov = arma::inv_sympd(arma::symmatu(xmatt * sigma_i_x));
        } catch (const std::exception& e) {
          cov = arma::pinv(arma::symmatu(xmatt * sigma_i_x));
          cout << "inv_sympd failed, inverted with pinv" << endl;
        }
        // (the 31 x 31 cov was printed here on every call: ~45 times per gene)
        arma::fmat sigma_i_xt = sigma_i_x.t();
        arma::fvec sigmai_xt_y = sigma_i_xt * Yvec;
        arma::fvec alpha = cov * sigmai_xt_y;
	
        arma::fvec eta = Yvec - tauVec(0) * (sigma_i_y - sigma_i_x * alpha) / wVec;
        return Rcpp::List::create(Named("Sigma_iY") = sigma_i_y, Named("Sigma_iX") = sigma_i_x, Named("cov") = cov, Named("alpha") = alpha, Named("eta") = eta);
}


// [[Rcpp::export]]
void setminMAC_VarianceRatio(float t_minMACVarRatio, float t_maxMACVarRatio, bool t_isVarianceRatioinGeno){
        g_null_geno_obj->m_min_mac_var_ratio = t_minMACVarRatio;
        g_null_geno_obj->m_max_mac_var_ratio = t_maxMACVarRatio;
        g_null_geno_obj->m_is_var_ratio = t_isVarianceRatioinGeno;
        std::cout << "ptr_gNULLGENOobj->g_minMACVarRatio " << g_null_geno_obj->m_min_mac_var_ratio << std::endl;
        std::cout << "ptr_gNULLGENOobj->g_maxMACVarRatio " << g_null_geno_obj->m_max_mac_var_ratio << std::endl;
}


// [[Rcpp::export]]
arma::fvec get_GRMdiagVec(){
  int m_marker = gettotalMarker();
  int mmin_maf = g_null_geno_obj->get_number_of_markers_with_maf_ge_min_maf_to_construct_grm();
        //cout << "MminMAF=" << MminMAF << endl;

  arma::fvec diag_grm_vec = (*g_null_geno_obj->get_diag_of_std_geno())/mmin_maf;
  return(diag_grm_vec);
}

// [[Rcpp::export]]
void setminMAFforGRM(float minMAFforGRM){
  g_null_geno_obj->m_min_maf_to_construct_grm = minMAFforGRM;
}

// [[Rcpp::export]]
void setmaxMissingRateforGRM(float maxMissingforGRM){
  g_null_geno_obj->m_max_missing_rate = maxMissingforGRM;
}


// [[Rcpp::export]]
void set_Diagof_StdGeno_LOCO(){


  int nnomissing = g_null_geno_obj->get_nnomissing();
  int chrlength = g_null_geno_obj->m_start_index_vec.n_elem;
  (g_null_geno_obj->m_mtx_diag_std_loco).zeros(nnomissing, chrlength);
  (g_null_geno_obj->m_msub_maf_ge_min_maf_to_construct_grm_by_chr).zeros(chrlength);
//  std::cout << "debug1" << std::endl;
    int starti, endi;
    arma::fvec * temp = &g_null_geno_obj->m_one_snp_std_geno;
for(size_t k=0; k< chrlength; k++){
   starti = g_null_geno_obj->m_start_index_vec[k];
   endi = g_null_geno_obj->m_end_index_vec[k];
//  std::cout << "debug2" << std::endl;
  if((starti != -1) && (endi != -1)){
        for(int i=starti; i<= endi; i++){
                        g_null_geno_obj->get_one_snp_std_geno(i, temp);
                        (g_null_geno_obj->m_mtx_diag_std_loco).col(k) = (g_null_geno_obj->m_mtx_diag_std_loco).col(k) + (*temp) % (*temp);
                        g_null_geno_obj->m_msub_maf_ge_min_maf_to_construct_grm_by_chr[k] = g_null_geno_obj->m_msub_maf_ge_min_maf_to_construct_grm_by_chr[k] + 1;

        }
  (g_null_geno_obj->m_mtx_diag_std_loco).col(k) = *g_null_geno_obj->get_diag_of_std_geno() -  (g_null_geno_obj->m_mtx_diag_std_loco).col(k);
  }
}
}



// [[Rcpp::export]]
arma::fvec get_DiagofKin(){
    int nnomissing = g_null_geno_obj->get_nnomissing();
    arma::fvec x(nnomissing);

    if(!(g_null_geno_obj->m_set_kin_diag_to_one)){
           x  = (*g_null_geno_obj->get_diag_of_std_geno());
           int mmin_maf = g_null_geno_obj->get_number_of_markers_with_maf_ge_min_maf_to_construct_grm();
           x = x/mmin_maf;
    }else{
           x  = arma::ones<arma::fvec>(nnomissing);
    }
    return(x);
}





//http://gallery.rcpp.org/articles/parallel-inner-product/
struct CorssProdUsingSubMarker : public Worker
{
        // source vectors
        arma::fcolvec & m_b_vec;
        unsigned int m_n;
        unsigned int m_m_submarker;
        unsigned int m_m;
        arma::ivec m_sub_marker_index ;

        // product that I have accumulated
        arma::fvec m_bout;


        // constructors
        CorssProdUsingSubMarker(arma::fcolvec & t_y)
                : m_b_vec(t_y) {

                //m_Msub = ptr_gNULLGENOobj->getMsub();
                m_sub_marker_index = getSubMarkerIndex();
                m_m_submarker = m_sub_marker_index.n_elem;
                m_n = g_null_geno_obj->get_nnomissing();
                m_bout.zeros(m_n);
        }
        CorssProdUsingSubMarker(const CorssProdUsingSubMarker& t_corss_prod_using_sub_marker, Split)
                : m_b_vec(t_corss_prod_using_sub_marker.m_b_vec)
        {

                m_n = t_corss_prod_using_sub_marker.m_n;
                //m_M = CorssProd_usingSubMarker.m_M;
                m_m_submarker = t_corss_prod_using_sub_marker.m_m_submarker;
                m_sub_marker_index = t_corss_prod_using_sub_marker.m_sub_marker_index;
                m_bout.zeros(m_n);

        }

           // process just the elements of the range I've been asked to
        void operator()(std::size_t t_begin, std::size_t t_end) {
                arma::fvec vec;
                float val1;
                int j;
                for(unsigned int i = t_begin; i < t_end; i++){
                        j = m_sub_marker_index[i];
//                      std::cout << "j: " << j << std::endl;
                        g_null_geno_obj->get_one_snp_std_geno(j, &vec);
                        val1 = dot(vec,  m_b_vec);
                        m_bout += val1 * (vec);
                }
        }

        // join my value with that of another InnerProduct
        void join(const  CorssProdUsingSubMarker & t_rhs) {
        m_bout += t_rhs.m_bout;
        }
};



// [[Rcpp::export]]
arma::fvec parallelCrossProd_usingSubMarker(arma::fcolvec & bVec) {

  // declare the InnerProduct instance that takes a pointer to the vector data
        int m_m_submarker = getSubMarkerNum();
        CorssProdUsingSubMarker corss_prod_using_sub_marker(bVec);
        parallelReduce(0, m_m_submarker, corss_prod_using_sub_marker);
        return corss_prod_using_sub_marker.m_bout/m_m_submarker;
}



// [[Rcpp::export]]
arma::fvec getCrossprodMatAndKin_usingSubMarker(arma::fcolvec& bVec){

        arma::fvec cross_prod_vec = parallelCrossProd_usingSubMarker(bVec) ;

        return(cross_prod_vec);
}



//The code below is from http://gallery.rcpp.org/articles/parallel-inner-product/
struct InnerProduct : public Worker
{
   // source vectors
   std::vector<float> m_x;
   std::vector<float> m_y;

   // product that I have accumulated
   float m_product;

   // constructors
   InnerProduct(const std::vector<float> t_x, const std::vector<float> t_y)
      : m_x(t_x), m_y(t_y), m_product(0) {}
   InnerProduct(const InnerProduct& t_inner_product, Split)
      : m_x(t_inner_product.m_x), m_y(t_inner_product.m_y), m_product(0) {}

   // process just the elements of the range I've been asked to
   void operator()(std::size_t t_begin, std::size_t t_end) {
      m_product += std::inner_product(m_x.begin() + t_begin,
                                    m_x.begin() + t_end,
                                    m_y.begin() + t_begin,
                                    0.0);
   }

   // join my value with that of another InnerProduct
   void join(const InnerProduct& t_rhs) {
     m_product += t_rhs.m_product;
   }
};



// [[Rcpp::export]]
float parallelInnerProduct(std::vector<float> &x, std::vector<float> &y) {

   int xsize = x.size();
   // declare the InnerProduct instance that takes a pointer to the vector data
   InnerProduct inner_product(x, y);

   // call paralleReduce to start the work
   parallelReduce(0, x.size(), inner_product);

   // return the computed product
   return inner_product.m_product/xsize;
}

// [[Rcpp::export]]
Rcpp::List createSparseKin(arma::fvec& markerIndexVec, float relatednessCutoff, arma::fvec& wVec,  arma::fvec& tauVec){

        int n_sub_marker = markerIndexVec.n_elem;
        int ntotal = wVec.n_elem;
        std::vector<unsigned int>     i_index_vec;
        std::vector<unsigned int>     i_index_vec2;
        std::vector<unsigned int>     j_index_vec;
        std::vector<unsigned int>     j_index_vec2;
        std::vector<unsigned int>     all_index_vec;
        std::vector<float>     kin_value_vec;
        std::vector<float>     kin_value_vec2;
        std::vector<float> std_geno_multi_markers;
        std_geno_multi_markers.resize(ntotal*n_sub_marker);

        //std::cout << "createSparseKin1" << std::endl;
        size_t size_temp;
        float kin_value;
        float kin_value_temp;

        Get_MultiMarkersBySample_StdGeno(markerIndexVec, std_geno_multi_markers);
        std::cout << "createSparseKin2" << std::endl;
        arma::fmat std_geno_multi_markers_mat(&std_geno_multi_markers.front(), n_sub_marker, ntotal);



        for(unsigned int i=0; i< ntotal; i++){
              for(unsigned int j = i; j < ntotal; j++){
                        //kinValueTemp = arma::dot(stdGenoMultiMarkersMat.row(i), stdGenoMultiMarkersMat.row(j));
                        if(j > i){
                                kin_value_temp = arma::dot(std_geno_multi_markers_mat.col(i), std_geno_multi_markers_mat.col(j));
                                kin_value_temp = kin_value_temp/n_sub_marker;
                                if(kin_value_temp >= relatednessCutoff){
                                        i_index_vec.push_back(i);
                                        j_index_vec.push_back(j);

                                }
                        }else{
                                i_index_vec.push_back(i);
                                j_index_vec.push_back(j);
                        }
                }
        }

        arma::fvec * temp = &(g_null_geno_obj->m_one_snp_std_geno);
        size_t ni = i_index_vec.size();
        kin_value_vec.resize(ni);
        std::fill(kin_value_vec.begin(), kin_value_vec.end(), 0);

        int mmarker = g_null_geno_obj->get_number_of_markers_with_maf_ge_min_maf_to_construct_grm();
                //ptr_gNULLGENOobj->getM();
        for(size_t i=0; i< mmarker; i++){
                g_null_geno_obj->get_one_snp_std_geno(i, temp);
                for(size_t j=0; j < ni; j++){
                        kin_value_vec[j] = kin_value_vec[j] + (((*temp)[i_index_vec[j]])*((*temp)[j_index_vec[j]]))/mmarker;
                }

        }


        for(size_t j=0; j < ni; j++){
                if(kin_value_vec[j] >= relatednessCutoff){
        //      std::cout << "kinValueVec[j]: " << kinValueVec[j] << std::endl;
                        kin_value_vec[j] = tauVec(1)*kin_value_vec[j];
                        i_index_vec2.push_back(i_index_vec[j]+1);
                        j_index_vec2.push_back(j_index_vec[j]+1);
                        if(i_index_vec[j] == j_index_vec[j]){
                                kin_value_vec[j] = kin_value_vec[j] + tauVec(0)/(wVec(i_index_vec[j]));
                        }
                        kin_value_vec2.push_back(kin_value_vec[j]);
                }

        }

        return Rcpp::List::create(Named("iIndex") = i_index_vec2, Named("jIndex") = j_index_vec2, Named("kinValue") = kin_value_vec2);
}




// [[Rcpp::export]]
Rcpp::List refineKin(float relatednessCutoff){
        std::vector<unsigned int>     i_index_vec2;
        std::vector<unsigned int>     j_index_vec2;
//      std::vector<float>     kinValueVec;
        std::vector<float>     kin_value_vec2;
 //       std::vector<float>     kinValueVec_orig; //for test original kinship

        arma::fvec * temp = &(g_null_geno_obj->m_one_snp_std_geno);
        (*temp).clear();
        size_t ni = g_null_geno_obj->m_indice_vec.size();
        std::cout << "ni: " << ni << std::endl;

        init_kin_value_vec_final(ni);

        int mmarker = g_null_geno_obj->get_number_of_markers_with_maf_ge_min_maf_to_construct_grm();

        arma::fvec kin_value_vec_temp2;
        arma::fvec grm_vec;
        grm_vec.set_size(ni);
        for(size_t i=0; i< mmarker; i++){
                float freqv = g_null_geno_obj->m_allele_freq_vec[i];

                g_null_geno_obj->get_one_snp_geno(i);
                float invstdv = g_null_geno_obj->m_invstdv_vec[i];
                g_null_geno_obj->set_sparse_kin_look_up_arr(freqv, invstdv);


                parallelcalsparseGRM(grm_vec);
                parallelsumTwoVec(grm_vec);
                (*temp).clear();
        }



        int a1;
        int a2;
        for(size_t j=0; j < ni; j++){
                g_null_geno_obj->m_kin_value_vec_final[j] = (g_null_geno_obj->m_kin_value_vec_final[j]) /(mmarker);
                if((g_null_geno_obj->m_kin_value_vec_final[j]) >= relatednessCutoff){
                                 a1 = (g_null_geno_obj->m_indice_vec)[j].first + 1;
                                 a2 = (g_null_geno_obj->m_indice_vec)[j].second + 1;
                                 i_index_vec2.push_back(a1);
                                 j_index_vec2.push_back(a2);

                        kin_value_vec2.push_back((g_null_geno_obj->m_kin_value_vec_final)[j]);
                }

        }



        std::cout << "kinValueVec2.size(): " << kin_value_vec2.size() << std::endl;
        return Rcpp::List::create(Named("iIndex") = i_index_vec2, Named("jIndex") = j_index_vec2, Named("kinValue") = kin_value_vec2);
}

// [[Rcpp::export]]
arma::fmat getColfromStdGenoMultiMarkersMat(arma::uvec & a){
        return((g_null_geno_obj->m_std_geno_multi_markers_mat).cols(a));
}

// [[Rcpp::export]]
int getNColStdGenoMultiMarkersMat(){
        return((g_null_geno_obj->m_std_geno_multi_markers_mat).n_cols);
}

// [[Rcpp::export]]
int getNRowStdGenoMultiMarkersMat(){
        return((g_null_geno_obj->m_std_geno_multi_markers_mat).n_rows);
}


// [[Rcpp::export]]
void setSubMarkerIndex(arma::ivec &subMarkerIndexRandom){
        g_null_geno_obj->m_sub_marker_index = subMarkerIndexRandom;
        int nnomissing = g_null_geno_obj->get_nnomissing();
        (g_null_geno_obj->m_std_geno_multi_markers_mat).set_size(subMarkerIndexRandom.n_elem, nnomissing);
}

// [[Rcpp::export]]
void setRelatednessCutoff(float a){
        g_null_geno_obj->m_relatedness_cutoff = a;
}


// [[Rcpp::export]]
double innerProduct(Rcpp::NumericVector x, Rcpp::NumericVector y) {
   return std::inner_product(x.begin(), x.end(), y.begin(), 0.0);
}


// [[Rcpp::export]]
arma::fvec getDiagOfSigma_noV(arma::fvec& wVec, arma::fvec& tauVec, bool LOCO){
        int nnomissing = wVec.n_elem;
        arma::fvec diag_vec(nnomissing);
        arma::sp_fvec diag_vec_v0;
        arma::fvec diag_vec_g, diag_vec_v, diag_vec_g_i, diag_vec_g_t, diag_vec_g_it,diag_vec_v_i, diag_vec_v_t, diag_vec_v_it;
        unsigned int tauind = 0;

        if(g_i_longl_mat.n_rows == 0 && g_t_longl_mat.n_rows == 0){

          if(!(g_null_geno_obj->m_set_kin_diag_to_one)){
             diag_vec = tauVec(0)/wVec;
             tauind = tauind + 1;
             diag_vec_g = g_sp_grm.diag();
             diag_vec = diag_vec + tauVec(tauind) * diag_vec_g;
             tauind = tauind + 1;
          }else{ //if(!(ptr_gNULLGENOobj->setKinDiagtoOne)){
            diag_vec = tauVec(1) + tauVec(0)/wVec;
            tauind = tauind + 2;
          }


        }else{ //if(g_I_longl_mat.n_rows == 0 && g_T_longl_mat.n_rows == 0){
                diag_vec = tauVec(0)/wVec;
                tauind = tauind + 1;
                diag_vec_g = g_sp_grm.diag();
                diag_vec_g_i = diag_vec_g.elem(g_i_longl_vec);
                diag_vec = diag_vec + tauVec(tauind) * diag_vec_g_i;
                tauind = tauind + 1;

                if(g_t_longl_mat.n_rows > 0){
                  diag_vec_g_it = diag_vec_g_i % g_t_longl_vec;
                  diag_vec_g_t = diag_vec_g_it % g_t_longl_vec;
                  diag_vec_g_it = 2 * diag_vec_g_it;
                  diag_vec = diag_vec + tauVec(tauind) * diag_vec_g_it;
                  tauind = tauind + 1;
                  diag_vec = diag_vec + tauVec(tauind) * diag_vec_g_t;
                  tauind = tauind + 1;
                }

        }

        for(unsigned int i=0; i< nnomissing; i++){
                if(diag_vec(i) < 1e-4){
                        diag_vec(i) = 1e-4 ;
                }
        }

        return(diag_vec);
}



// [[Rcpp::export]]
arma::fvec getDiagOfSigma_V(arma::fvec& wVec, float tauVal, float tauVal0){
        int nnomissing = wVec.n_elem;
        arma::fvec diag_vec(nnomissing);
        arma::sp_fvec diag_vec_v0;
        arma::fvec diag_vec_g, diag_vec_v, diag_vec_g_i, diag_vec_g_t, diag_vec_g_it,diag_vec_v_i, diag_vec_v_t, diag_vec_v_it;
        unsigned int tauind = 0;

        if(g_i_longl_mat.n_rows == 0 && g_t_longl_mat.n_rows == 0){

             diag_vec = tauVal0/wVec;
             tauind = tauind + 1;
             //diagVecG = spV.diag();
             diag_vec = diag_vec + tauVal;
             tauind = tauind + 1;


        }else{ //if(g_I_longl_mat.n_rows == 0 && g_T_longl_mat.n_rows == 0){
                diag_vec = tauVal0/wVec;
                //tauind = tauind + 1;
                //diagVecG = spV.diag();
                //diagVecG_I = diagVecG.elem(g_I_longl_vec);
                //diagVec = diagVec + tauVec(indforV) * diagVecG_I;
		diag_vec = diag_vec + tauVal;

		/*
		tauind = tauind + 1 + 3 * (indforV - 1);
                tauind = tauind + 1;

                if(g_T_longl_mat.n_rows > 0){
		  diagVecG_I.ones(Nnomissing);
                  diagVecG_IT = diagVecG_I % g_T_longl_vec;
                  diagVecG_T = diagVecG_IT % g_T_longl_vec;
                  diagVecG_IT = 2 * diagVecG_IT;
                  diagVec = diagVec + tauVec(tauind) * diagVecG_IT;
                  tauind = tauind + 1;
                  diagVec = diagVec + tauVec(tauind) * diagVecG_T;
                  tauind = tauind + 1;
                }
		*/
        }

        for(unsigned int i=0; i< nnomissing; i++){
                if(diag_vec(i) < 1e-4){
                        diag_vec(i) = 1e-4 ;
                }
        }

        return(diag_vec);
}




// [[Rcpp::export]]
arma::fcolvec getCrossprod_noV(arma::fcolvec& bVec, arma::fvec& wVec, arma::fvec& tauVec, bool LOCO){

        arma::fcolvec cross_prod_vec;
        // Added by SLEE, 04/16/2017
        if(tauVec(1) == 0 && tauVec.n_elem == 2){
                cross_prod_vec = tauVec(0)*(bVec % (1/wVec));
                return(cross_prod_vec);
        }
        //
        arma::fvec cross_prod1, grm_i_bvec, ibvec, tbvec, grm_t_bvec, cross_prod_grm_tg_ib, cross_prod_grm_ig_tb, v_i_bvec, v_t_bvec, cross_prod_v_tg_ib, cross_prod_v_ig_tb, cross_prod_grm_t_ib, cross_prod_grm_i_tb;

        unsigned int tau_ind = 0;
        if(g_i_longl_mat.n_rows == 0 && g_t_longl_mat.n_rows == 0){ //it must have specified GRM
                  cross_prod1 = getCrossprodMatAndKin(bVec, LOCO);
                  cross_prod_vec = tauVec(0)*(bVec % (1/wVec)) + tauVec(1)*cross_prod1;
                  tau_ind = tau_ind + 2;
        }else{

                  //Ibvec = g_I_longl_mat.t() * bVec;
                  ibvec = g_i_longl_mat_t * bVec;

                  grm_i_bvec = getCrossprodMatAndKin(ibvec, LOCO);
                  cross_prod1 = g_i_longl_mat * grm_i_bvec;
                  cross_prod_vec = tauVec(0)*(bVec % (1/wVec)) + tauVec(1)*cross_prod1;
                  tau_ind = tau_ind + 2;


                if(g_t_longl_mat.n_rows > 0){
                        tbvec = g_t_longl_mat.t() * bVec;
                        grm_t_bvec = getCrossprodMatAndKin(tbvec, LOCO);
                        cross_prod_grm_tg_ib = g_t_longl_mat * grm_i_bvec;
                        cross_prod_grm_ig_tb = g_i_longl_mat * grm_t_bvec;
                        cross_prod_vec = cross_prod_vec + tauVec(tau_ind) * (cross_prod_grm_tg_ib + cross_prod_grm_ig_tb);
                        tau_ind = tau_ind + 1;
                        cross_prod_vec = cross_prod_vec + tauVec(tau_ind) * (g_t_longl_mat * grm_t_bvec);
                        tau_ind = tau_ind + 1;
                }

        }

        return(cross_prod_vec);
}




// [[Rcpp::export]]
arma::fcolvec getCrossprod_V(arma::fcolvec& bVec, arma::fvec& wVec, float tauVal, float tauVal0){
	//indforV starts from 0
        arma::fcolvec cross_prod_vec;
        arma::fvec cross_prod1, grm_i_bvec, ibvec, tbvec, grm_t_bvec, cross_prod_grm_tg_ib, cross_prod_grm_ig_tb, v_i_bvec, v_t_bvec, cross_prod_v_tg_ib, cross_prod_v_ig_tb, cross_prod_grm_t_ib, cross_prod_grm_i_tb;

        unsigned int tau_ind = 0;
        if(g_i_longl_mat.n_rows == 0 && g_t_longl_mat.n_rows == 0){ //it must have specified GRM
                  cross_prod1 = bVec;
                  cross_prod_vec = tauVal0*(bVec % (1/wVec)) + tauVal*cross_prod1;
                  tau_ind = tau_ind + 2;
        }else{

                  //Ibvec = g_I_longl_mat.t() * bVec;
                  ibvec = g_i_longl_mat_t * bVec;

                  grm_i_bvec = ibvec;
                  cross_prod1 = g_i_longl_mat * grm_i_bvec;
                  cross_prod_vec = tauVal0*(bVec % (1/wVec)) + tauVal*cross_prod1;
		/*  
                  tau_ind = tau_ind + 1 + 3 * (indforV - 1);
		  tau_ind = tau_ind + 1;

                if(g_T_longl_mat.n_rows > 0){
                        Tbvec = g_T_longl_mat.t() * bVec;
                        GRM_T_bvec = spV * Tbvec;
                        crossProdGRM_TGIb = g_T_longl_mat * GRM_I_bvec;
                        crossProdGRM_IGTb = g_I_longl_mat * GRM_T_bvec;
                        crossProdVec = crossProdVec + tauVec(tau_ind) * (crossProdGRM_TGIb + crossProdGRM_IGTb);
                        tau_ind = tau_ind + 1;
                        crossProdVec = crossProdVec + tauVec(tau_ind) * (g_T_longl_mat * GRM_T_bvec);
                        tau_ind = tau_ind + 1;
                }
		*/

        }

        return(cross_prod_vec);
}


// [[Rcpp::export]]
arma::fvec getPCG1ofSigmaAndVector_noV(arma::fvec& wVec,  arma::fvec& tauVec, arma::fvec& bVec, int maxiterPCG, float tolPCG, bool LOCO){
    // Start Timers
    //double wall0 = get_wall_time();
    //double cpu0  = get_cpu_time();
    int nnomissing = wVec.n_elem;
    arma::fvec x_vec(nnomissing);
    x_vec.zeros();

    if(g_is_store_sigma){
        std::cout << " arma::spsolve(g_spSigma, bVec) 0" << std::endl;
        //xVec = arma::spsolve(g_spSigma, bVec);
        x_vec = arma::spsolve(g_sp_sigma_no_v, bVec);
        std::cout << " arma::spsolve(g_spSigma, bVec) 1" << std::endl;
    }else{
        // Use optimized block structure solution instead of PCG iteration
        // This function handles the noV (no dynamic covariates) case
        // The covariance model is similar to the base case: σ = τ[0] * W^(-1) + τ[1] * Z^T * Z
        
        if (tauVec.n_elem < 2 || tauVec(1) == 0) {
            // Simple diagonal case: σ = τ[0] * W^(-1)
            x_vec = (wVec / tauVec(0)) % bVec;
        } else {
            // Block structure optimization using Sherman-Morrison-Woodbury formula
            auto n = g_i_start_indices.n_elem - 1;
            float inv_tau0 = 1.0f / tauVec(0);
            float tau1 = tauVec(1);

#ifdef _OPENMP
            omp_set_num_threads(g_omp_num_threads);
            #pragma omp parallel for schedule(static)
#endif
            for (size_t j = 0; j < n; j++) {
                size_t start = g_i_start_indices[j];
                size_t end = g_i_start_indices[j+1];

                float sum_s = 0;
                float sum_delta_b = 0;

                for (size_t k = start; k < end; k++){
                    sum_s += wVec(k);
                    sum_delta_b += wVec(k) * bVec(k);
                }

                sum_s = 1 + tau1 * (sum_s * inv_tau0);
                sum_delta_b *= inv_tau0;

                for (size_t k = start; k < end; k++){
                    float w_inv_tau0 = wVec(k) * inv_tau0;
                    x_vec(k) = w_inv_tau0 * bVec(k) -
                              (tau1 * (w_inv_tau0 * sum_delta_b)) / sum_s;
                }
            }
        }
}
        return(x_vec);
}




// [[Rcpp::export]]
arma::fvec getPCG1ofSigmaAndVector_V(arma::fvec& wVec,  float tauVal, float tauVal0, arma::fvec& bVec, int maxiterPCG, float tolPCG){
    // Start Timers
    //double wall0 = get_wall_time();
    //double cpu0  = get_cpu_time();
    int nnomissing = wVec.n_elem;
    arma::fvec x_vec(nnomissing);
    x_vec.zeros();

    if(g_is_store_sigma){
        std::cout << " arma::spsolve(g_spSigma, bVec) 0" << std::endl;
        x_vec = arma::spsolve(g_sp_sigma, bVec);
        //xVec = arma::spsolve(g_spSigma_V, bVec);
        std::cout << " arma::spsolve(g_spSigma, bVec) 1" << std::endl;
    }else{
        // Use optimized block structure solution instead of PCG iteration
        // The covariance model is: σ = tauVal0 * W^(-1) + tauVal * Z^T * Z
        // This matches the base case from getPCG1ofSigmaAndVector_multiV
        
        if (tauVal == 0) {
            // Simple diagonal case: σ = tauVal0 * W^(-1)
            x_vec = (wVec / tauVal0) % bVec;
        } else {
            // Block structure optimization using Sherman-Morrison-Woodbury formula
            auto n = g_i_start_indices.n_elem - 1;
            float inv_tau0 = 1.0f / tauVal0;

#ifdef _OPENMP
            omp_set_num_threads(g_omp_num_threads);
            #pragma omp parallel for schedule(static)
#endif
            for (size_t j = 0; j < n; j++) {
                size_t start = g_i_start_indices[j];
                size_t end = g_i_start_indices[j+1];

                float sum_s = 0;
                float sum_delta_b = 0;

                for (size_t k = start; k < end; k++){
                    sum_s += wVec(k);
                    sum_delta_b += wVec(k) * bVec(k);
                }

                sum_s = 1 + tauVal * (sum_s * inv_tau0);
                sum_delta_b *= inv_tau0;

                for (size_t k = start; k < end; k++){
                    float w_inv_tau0 = wVec(k) * inv_tau0;
                    x_vec(k) = w_inv_tau0 * bVec(k) -
                              (tauVal * (w_inv_tau0 * sum_delta_b)) / sum_s;
                }
            }
        }
}
        return(x_vec);
}





// [[Rcpp::export]]
arma::fvec  getSigma_G_V(arma::fvec& wVec, float tauVal, float tauVal0, arma::fvec& Gvec, int maxiterPCG, float tolPCG){
        arma::fvec sigma_i_g;
        sigma_i_g = getPCG1ofSigmaAndVector_V(wVec, tauVal, tauVal0, Gvec, maxiterPCG, tolPCG);
        return(sigma_i_g);
}


// [[Rcpp::export]]
arma::fvec  getSigma_G_noV(arma::fvec& wVec, arma::fvec& tauVec,arma::fvec& Gvec, int maxiterPCG, float tolPCG, bool LOCO){
        arma::fvec sigma_i_g;
        sigma_i_g = getPCG1ofSigmaAndVector_noV(wVec, tauVec, Gvec, maxiterPCG, tolPCG, LOCO);
        return(sigma_i_g);
}




// [[Rcpp::export]]
void set_useGRMtoFitNULL(bool useGRMtoFitNULL){
        g_is_grm = useGRMtoFitNULL;
}


// [[Rcpp::export]]
void set_isSparseGRM(bool t_isSparseGRM){
        g_is_sparse_grm = t_isSparseGRM;
}


// [[Rcpp::export]]
void set_store_sigma(bool isstoreSigma){
        //g_longl_vec = arma::conv_to< arma::fvec >::from(longlVec);
        g_is_store_sigma = isstoreSigma;
}

// [[Rcpp::export]]
void set_num_Kmat(int t_num_Kmat){
        //g_longl_vec = arma::conv_to< arma::fvec >::from(longlVec);
        g_num_kmat = t_num_Kmat;
}


// [[Rcpp::export]]
int get_numofV(){
        int k = g_kmat_vec.size();
        return(k);
}


// [[Rcpp::export]]
arma::umat set_covarianceidx_Mat(){
        //unsigned int k = Kmat_vec.size();
        unsigned int k = g_num_kmat;

        unsigned int q = (k+1)/3;
        g_covariance_idx_mat.set_size(q, 3);
        g_covariance_idx_mat.zeros();
        arma::uvec g_covariance_idx_vec(3);
        for(unsigned int j=0; j < q; j++){
                g_covariance_idx_vec = {j*3+3, j*3+2, j*3+4};
                g_covariance_idx_mat.row(j) = g_covariance_idx_vec.t();
        }
        g_covariance_idx_mat_col1 = g_covariance_idx_mat.col(0) - 1;
        g_covariance_idx_mat_col2 = g_covariance_idx_mat.col(1) - 1;
        g_covariance_idx_mat_col3 = g_covariance_idx_mat.col(2) - 1;

        arma::uvec indexsubvec =  { 1, 2 };
        g_covariance_idx_mat_notcol1 = arma::vectorise(g_covariance_idx_mat.cols(indexsubvec));

        g_covariance_idx_mat_notcol1 = g_covariance_idx_mat_notcol1 - 1;

        return(g_covariance_idx_mat);
}


// [[Rcpp::export]]
void addNewKat( arma::sp_mat & t_Kmat){
        arma::sp_fmat t_kmat_new = arma::conv_to< arma::sp_fmat >::from(t_Kmat);
        g_kmat_vec.push_back(t_kmat_new);
        std::cout << "Kmat_vec.size() " << g_kmat_vec.size() << std::endl;
}



/*
// [[Rcpp::export]]
void set_Vmat_vec_longlVar(){
        std::cout << "here" << std::endl;
        int k  = Kmat_vec.size();
        arma::sp_fmat spGRM_longl_0;
        arma::sp_fmat spGRM_longl;
        for(int j=0; j < 1+k; j++){
          if(j == 0){
            spGRM_longl_0 = g_spGRM;
          }else{
            //spGRM_longl = Kmat_vec[j-1];
            //spGRM_longl_0 = arma::conv_to< arma::sp_mat >::from(Kmat_vec[j-1]);
            spGRM_longl_0 = Kmat_vec[j-1];
          }
          //spGRM_longl_0 = g_longl_vec.t() % (spGRM_longl_0.each_row());
          for(int q=0; q < spGRM_longl_0.n_rows; q++){
          //for(int q=0; q < spGRM_longl.n_rows; q++){
                 spGRM_longl_0.row(q) = g_longl_vec.t() % spGRM_longl_0.row(q);
          }
          //spGRM_longl = arma::conv_to< arma::sp_fmat >::from(spGRM_longl_0);
          //Kmat_vec.push_back(spGRM_longl);
          Kmat_vec.push_back(spGRM_longl_0);

          //spGRM_longl_0 = spGRM_longl_0 % g_longl_vec;
          //spGRM_longl_0 = g_longl_vec.t() % (spGRM_longl_0.t().each_row());
          //spGRM_longl_0 = spGRM_longl_0.t();
          for(int q=0; q < spGRM_longl_0.n_cols; q++){
                 spGRM_longl_0.col(q) = spGRM_longl_0.col(q) % g_longl_vec;
                 //spGRM_longl.col(q) = spGRM_longl.col(q) % g_longl_vec;
          }
          //spGRM_longl = arma::conv_to< arma::sp_fmat >::from(spGRM_longl_0);
          //Kmat_vec.push_back(spGRM_longl);
          Kmat_vec.push_back(spGRM_longl_0);
          //spGRM_longl_0.clear();
          spGRM_longl.clear();
        }
}
i

*/

// [[Rcpp::export]]
void closeGenoFile_plink()
{
    if(g_null_geno_obj){ // the fit and the variance ratios are done: free every genotype buffer
        g_null_geno_obj->m_geno_vec_of_pointers.clear();
        g_null_geno_obj->m_geno_vec_of_pointers_for_var_ratio.clear();
    }
    if(g_is_grm && !g_is_sparse_grm){
  //genoToTest_plainDosage.test_genoGZfile.close();
        //ptr_gNULLGENOobj->genoVec.clear();
        g_null_geno_obj->m_invstdv_vec.clear();
        g_null_geno_obj->m_ptr_sub_sample_in_geno.clear();
        g_null_geno_obj->m_allele_freq_vec.clear();
        g_null_geno_obj->m_one_snp_geno.clear();
        g_null_geno_obj->m_one_snp_std_geno.clear();
        g_null_geno_obj->m_diag_std.clear();
        printf("closed the plinkFile!\n");
    }	
}


// [[Rcpp::export]]
int gettotalMarker(){
        int num_marker = g_null_geno_obj->get_m();
        return(num_marker);
}

// [[Rcpp::export]]
arma::fvec getAlleleFreqVec(){
        return(g_null_geno_obj->m_allele_freq_vec);
}

// [[Rcpp::export]]
arma::ivec getMACVec(){
        return(g_null_geno_obj->m_mac_vec);
}


// [[Rcpp::export]]
arma::ivec getMACVec_forVarRatio(){
        return(g_null_geno_obj->m_mac_vec_for_var_ratio);
}

// [[Rcpp::export]]
arma::ivec getIndexVec_forVarRatio(){
        return(g_null_geno_obj->m_marker_index_vec_for_var_ratio);
}

// [[Rcpp::export]]
bool getIsVarRatioGeno(){
        return(g_null_geno_obj->m_is_var_ratio);
}
// [[Rcpp::export]]
arma::ivec getSubMarkerIndex(){
        return(g_null_geno_obj->m_sub_marker_index);
}

// [[Rcpp::export]]
std::vector<bool> getQCdMarkerIndex(){
        return(g_null_geno_obj->m_markers_with_maf_ge_min_maf_to_construct_grm_ind_vec);
}


// [[Rcpp::export]]
int getSubMarkerNum(){
        return(g_null_geno_obj->m_sub_marker_index.n_elem);
}


void init_kin_value_vec_final(int t_ni){
        g_null_geno_obj->m_kin_value_vec_final.resize(t_ni);
        std::fill(g_null_geno_obj->m_kin_value_vec_final.begin(), g_null_geno_obj->m_kin_value_vec_final.end(), 0);
};

// [[Rcpp::export]]
int getNnomissingOut(){
        return(g_null_geno_obj->get_nnomissing());
}


// [[Rcpp::export]]
int getMsub_MAFge_minMAFtoConstructGRM(){
        return(g_null_geno_obj->get_msub_maf_ge_min_maf_to_construct_grm_in());
}

// [[Rcpp::export]]
int getMsub_MAFge_minMAFtoConstructGRM_singleChr(){
        return(g_null_geno_obj->get_msub_maf_ge_min_maf_to_construct_grm_single_chr_in());
}


// [[Rcpp::export]]
void Get_MultiMarkersBySample_StdGeno_Mat(){
        //ptr_gNULLGENOobj->subMarkerIndex
        //int m_M_Submarker = markerIndexVec.n_elem;
        int m_m_submarker = getSubMarkerNum();
        //arma::fvec stdGenoMultiMarkers;
        int nnomissing = g_null_geno_obj->get_nnomissing();
          //int nSubMarker = markerIndexVec.n_elem;
          //int Ntotal = ptr_gNULLGENOobj->getNnomissing();
        //std::vector<float> stdGenoMultiMarkers;
        //stdGenoMultiMarkers.resize(Nnomissing*m_M_Submarker);

        int index_of_vector_pointer;
        int snp_idx_in_vec;
        size_t start_idx;
        size_t ind= 0;
        size_t indtotal = 0;
        unsigned char geno1;
        float freq;
        float inv_std;
        int flag;
        int snp_idx;

//      std::cout << "createSparseKin1d" << std::endl;
        for(size_t k=0; k< m_m_submarker; k++){
                ind = 0;
                flag = 0;
                //SNPIdx = markerIndexVec[k];
                snp_idx = (g_null_geno_obj->m_sub_marker_index)[k];
                index_of_vector_pointer = snp_idx/(g_null_geno_obj->m_num_markers_of_each_array);
                snp_idx_in_vec = snp_idx % (g_null_geno_obj->m_num_markers_of_each_array);
                start_idx = (g_null_geno_obj->m_size_of_esi) * snp_idx_in_vec;
                freq = (g_null_geno_obj->m_allele_freq_vec)[snp_idx];
                inv_std = (g_null_geno_obj->m_invstdv_vec)[snp_idx];
                if(k == 0){
                        std::cout << "freq: " << freq << " invStd: " << inv_std << "  SNPIdx: " << snp_idx << std::endl;
                }

                while(flag == 0){
//              std::cout << "createSparseKin1e" << std::endl;
                for(size_t i=start_idx; i< start_idx+(g_null_geno_obj->m_size_of_esi); i++){
                        geno1 = (g_null_geno_obj->m_geno_vec_of_pointers)[index_of_vector_pointer]->at(i);
                        //std::cout << "createSparseKin1f" << std::endl;

                        for(int j=0; j<4; j++){
                        int b = geno1 & 1 ;
                        geno1 = geno1 >> 1;
                        int a = geno1 & 1 ;
                        (g_null_geno_obj->m_std_geno_multi_markers_mat)(k, ind) = ((2-(a+b)) - 2*freq)* inv_std;
//                      std::cout << "k,ind " << k << " " << ind << std::endl;
//                      std::cout << "(ptr_gNULLGENOobj->stdGenoMultiMarkersMat)(k, ind) " << (ptr_gNULLGENOobj->stdGenoMultiMarkersMat)(k, ind) << std::endl;

//                        stdGenoMultiMarkers[ind*m_M_Submarker+k] = ((2-(a+b)) - 2*freq)* invStd;;
//                      if(k == 0){
    //                    std::cout << "ind*m_M_Submarker+k: " << ind*m_M_Submarker+k << " stdGenoMultiMarkers[ind*m_M_Submarker+k]: " << stdGenoMultiMarkers[ind*m_M_Submarker+k] <<  std::endl;
  //              }


                        indtotal++;
                        ind++;
                        geno1 = geno1 >> 1;

                                if(ind == nnomissing){
                                        flag = 1;
                                        break;
                                }
                        }// end of for(int j=0; j<4; j++){
                    }// end of for(size_t i=Start_idx
                } //end of while(flag == 0){

        }

        std::cout << "stdGenoMultiMarkersMat.n_rows: " << g_null_geno_obj->m_std_geno_multi_markers_mat.n_rows << std::endl;
        std::cout << "stdGenoMultiMarkersMat.n_cols: " << g_null_geno_obj->m_std_geno_multi_markers_mat.n_cols << std::endl;
//      arma::fmat stdGenoMultiMarkersMat(&stdGenoMultiMarkers.front(), m_M_Submarker, Nnomissing);

//      return(stdGenoMultiMarkersMat);
        //std::cout << "stdGenoMultiMarkers[Nnomissing*m_M_Submarker-1] " << stdGenoMultiMarkers[Nnomissing*m_M_Submarker-1] << std::endl;

}


// [[Rcpp::export]]
void Get_MultiMarkersBySample_StdGeno(arma::fvec& markerIndexVec, std::vector<float> &stdGenoMultiMarkers){

//      std::cout << "createSparseKin1c" << std::endl;
        int index_of_vector_pointer;
        int snp_idx_in_vec;
        size_t start_idx;
        size_t ind= 0;
        size_t indtotal = 0;
        unsigned char geno1;
        float freq;
        float inv_std;
        int flag;
        int snp_idx;

        int m_m_submarker = markerIndexVec.n_elem;
        //arma::fvec stdGenoMultiMarkers;
        int nnomissing = g_null_geno_obj->get_nnomissing();


//      std::cout << "createSparseKin1d" << std::endl;
        for(size_t k=0; k< m_m_submarker; k++){
                ind = 0;
                flag = 0;
                snp_idx = markerIndexVec[k];
                index_of_vector_pointer = snp_idx/(g_null_geno_obj->m_num_markers_of_each_array);
                snp_idx_in_vec = snp_idx % (g_null_geno_obj->m_num_markers_of_each_array);
                start_idx = (g_null_geno_obj->m_size_of_esi) * snp_idx_in_vec;
                freq = (g_null_geno_obj->m_allele_freq_vec)[snp_idx];
                inv_std = (g_null_geno_obj->m_invstdv_vec)[snp_idx];
                //if(k == 0){
                //      std::cout << "freq: " << freq << " invStd: " << invStd << "  SNPIdx: " << SNPIdx << std::endl;
                //}

                while(flag == 0){
//              std::cout << "createSparseKin1e" << std::endl;
                for(size_t i=start_idx; i< start_idx+(g_null_geno_obj->m_size_of_esi); i++){
                        geno1 = (g_null_geno_obj->m_geno_vec_of_pointers)[index_of_vector_pointer]->at(i);
                        //std::cout << "createSparseKin1f" << std::endl;

                        for(int j=0; j<4; j++){
                        int b = geno1 & 1 ;
                        geno1 = geno1 >> 1;
                        int a = geno1 & 1 ;
                        stdGenoMultiMarkers[ind*m_m_submarker+k] = ((2-(a+b)) - 2*freq)* inv_std;;
//                      stdGenoMultiMarkers[ind*m_M_Submarker+k] = 2-(a+b);
//                      if(k == 0){
    //                    std::cout << "ind*m_M_Submarker+k: " << ind*m_M_Submarker+k << " stdGenoMultiMarkers[ind*m_M_Submarker+k]: " << stdGenoMultiMarkers[ind*m_M_Submarker+k] <<  std::endl;
  //              }


                        indtotal++;
                        ind++;
                        geno1 = geno1 >> 1;

                                if(ind == nnomissing){
                                        flag = 1;
                                        break;
                                }
                        }// end of for(int j=0; j<4; j++){
                    }// end of for(size_t i=Start_idx
                } //end of while(flag == 0){

        }

        //std::cout << "stdGenoMultiMarkers[Nnomissing*m_M_Submarker-1] " << stdGenoMultiMarkers[Nnomissing*m_M_Submarker-1] << std::endl;

}




//http://gallery.rcpp.org/articles/parallel-inner-product/
struct CorssProd : public Worker
{
        // source vectors
        arma::fcolvec & m_b_vec;
        unsigned int m_n;
        unsigned int m_m;

        // product that I have accumulated
        arma::fvec m_bout;
        int m_msub_mafge1perc;

        // constructors
        CorssProd(arma::fcolvec & t_y)
                : m_b_vec(t_y) {

                m_m = g_null_geno_obj->get_m();
                m_n = g_null_geno_obj->get_nnomissing();
                m_bout.zeros(m_n);
                m_msub_mafge1perc=0;
                //ptr_gNULLGENOobj->getnumberofMarkerswithMAFge_minMAFtoConstructGRM();
        }
        CorssProd(const CorssProd& t_corss_prod, Split)
                : m_b_vec(t_corss_prod.m_b_vec)
        {

                m_n = t_corss_prod.m_n;
                m_m = t_corss_prod.m_m;
                m_bout.zeros(m_n);
                m_msub_mafge1perc=0;
                //CorssProd.Msub_mafge1perc;

        }
        // process just the elements of the range I've been asked to
        void operator()(std::size_t t_begin, std::size_t t_end) {
                arma::fvec vec;
                for(unsigned int i = t_begin; i < t_end; i++){
                        //if(ptr_gNULLGENOobj->alleleFreqVec[i] >= minMAFtoConstructGRM && ptr_gNULLGENOobj->alleleFreqVec[i] <= 1-minMAFtoConstructGRM){
                                g_null_geno_obj->get_one_snp_std_geno(i, &vec);
                                float val1 = dot(vec,  m_b_vec);
                                m_bout += val1 * (vec) ;
                                m_msub_mafge1perc += 1;
                        //}
                        //std::cout << "i: " << i << std::endl;
                        //for(unsigned int j = 0; j < 10; j++){
                        //      std::cout << "m_bVec[j] " << m_bVec[j] << std::endl;
                        //      std::cout << "vec[j] " << vec[j] << std::endl;
                        //}

                        //m_bout += val1 * (vec) / m_M;
                }
        }

        // join my value with that of another InnerProduct
        void join(const CorssProd & t_rhs) {
                m_bout += t_rhs.m_bout;
                m_msub_mafge1perc += t_rhs.m_msub_mafge1perc;
        }
};



//http://gallery.rcpp.org/articles/parallel-inner-product/
struct CorssProdLoco : public Worker
{
        // source vectors
        arma::fcolvec & m_b_vec;
        unsigned int m_n;
        unsigned int m_msub;
        unsigned int m_m;
        int m_start_index;
        int m_end_index;
        // product that I have accumulated
        arma::fvec m_bout;
        unsigned int m_msub_mafge1perc;

        // constructors
        CorssProdLoco(arma::fcolvec & t_y)
                : m_b_vec(t_y) {

                m_msub = g_null_geno_obj->get_msub(); //LOCO
                m_start_index = g_null_geno_obj->get_start_index();
                m_end_index = g_null_geno_obj->get_end_index();
                m_m = g_null_geno_obj->get_m(); //LOCO
                m_n = g_null_geno_obj->get_nnomissing();
                m_bout.zeros(m_n);
                m_msub_mafge1perc=0;
                //ptr_gNULLGENOobj->getnumberofMarkerswithMAFge_minMAFtoConstructGRM();
        }
        CorssProdLoco(const CorssProdLoco& t_corss_prod_loco, Split)
                : m_b_vec(t_corss_prod_loco.m_b_vec)
        {

                m_n = t_corss_prod_loco.m_n;
                m_m = t_corss_prod_loco.m_m;
                m_msub = t_corss_prod_loco.m_msub;
                m_start_index = g_null_geno_obj->get_start_index();
                m_end_index = g_null_geno_obj->get_end_index();
                m_bout.zeros(m_n);
                m_msub_mafge1perc=0;
                //ptr_gNULLGENOobj->getnumberofMarkers_byChr(uint chr);
        }

           // process just the elements of the range I've been asked to
        void operator()(std::size_t t_begin, std::size_t t_end) {
                arma::fvec vec;
                float val1;
                for(unsigned int i = t_begin; i < t_end; i++){
                        g_null_geno_obj->get_one_snp_std_geno(i, &vec);
                //      if(i >= startIndex && i <= endIndex){
                //              val1 = 0;
                                        //if(endIndex == 4){
                                        //              cout << "i: " << i << endl;
                                        //}
                //      }else{
                        val1 = dot(vec,  m_b_vec);
                        m_msub_mafge1perc += 1;
                //      }
                        m_bout += val1 * (vec);
                }
        }

        // join my value with that of another InnerProduct
        void join(const CorssProdLoco & t_rhs) {
        m_bout += t_rhs.m_bout;
        m_msub_mafge1perc += t_rhs.m_msub_mafge1perc;
        }
};


// [[Rcpp::export]]
arma::fvec parallelCrossProd(arma::fcolvec & bVec) {

  // declare the InnerProduct instance that takes a pointer to the vector data
        //int M = ptr_gNULLGENOobj->getM();
        //int Msub_mafge1perc = ptr_gNULLGENOobj->getMmafge1perc();
        int msub_mafge1perc = g_null_geno_obj->get_number_of_markers_with_maf_ge_min_maf_to_construct_grm();
        CorssProd corss_prod(bVec);

  // call paralleReduce to start the work
        parallelReduce(0, msub_mafge1perc, corss_prod);

        //cout << "print test; M: " << M << endl;
        //for(int i=0; i<10; ++i)
        //{
        //        cout << (CorssProd.m_bout)[i] << ' ' << endl;
        //        cout << bVec[i] << ' ' << endl;
        //        cout << (CorssProd.m_bout/M)[i] << ' ' << endl;
        //}
        ////cout << endl;
  // return the computed product
        //std::cout << "number of markers with maf ge " << minMAFtoConstructGRM << " is " << CorssProd.Msub_mafge1perc << std::endl;
        return corss_prod.m_bout/(corss_prod.m_msub_mafge1perc);
        //return CorssProd.m_bout;
}

// [[Rcpp::export]]
float innerProductFun(std::vector<float> &x, std::vector<float> & y) {
   return std::inner_product(x.begin(), x.end(), y.begin(), 0.0);
}




// [[Rcpp::export]]
arma::fvec parallelCrossProd_full(arma::fcolvec & bVec, int & markerNum) {

  // declare the InnerProduct instance that takes a pointer to the vector data
        //int M = ptr_gNULLGENOobj->getM();
        //
        int msub_mafge1perc = g_null_geno_obj->get_number_of_markers_with_maf_ge_min_maf_to_construct_grm();
        CorssProd corss_prod(bVec);

        //std::cout << "Msub_mafge1perc ok  " << Msub_mafge1perc << std::endl;
  // call paralleReduce to start the work
        parallelReduce(0, msub_mafge1perc, corss_prod);
        markerNum = corss_prod.m_msub_mafge1perc;
        //std::cout << "markerNum " << markerNum << std::endl;

        //cout << "print test; M: " << M << endl;
        //for(int i=0; i<10; ++i)
        //{
        //        cout << (CorssProd.m_bout)[i] << ' ' << endl;
        //        cout << bVec[i] << ' ' << endl;
        //        cout << (CorssProd.m_bout/M)[i] << ' ' << endl;
        //}
        ////cout << endl;
  // return the computed product
        //std::cout << "number of markers with maf ge " << minMAFtoConstructGRM << " is " << CorssProd.Msub_mafge1perc << std::endl;
        return corss_prod.m_bout;
        //return CorssProd.m_bout;
}


// [[Rcpp::export]]
arma::fvec parallelCrossProd_LOCO(arma::fcolvec & bVec) {

  // declare the InnerProduct instance that takes a pointer to the vector data
        //int Msub = ptr_gNULLGENOobj->getMsub();
        //int M = ptr_gNULLGENOobj->getM();
        int number_marker_full = 0;
        arma::fvec outvec = parallelCrossProd_full(bVec, number_marker_full);

        //CorssProd_LOCO CorssProd_LOCO(bVec);
        CorssProd corss_prod(bVec);
  // call paralleReduce to start the work
        int start_index = g_null_geno_obj->get_start_index();
        int end_index = g_null_geno_obj->get_end_index();

        parallelReduce(start_index, end_index+1, corss_prod);



        outvec = outvec - corss_prod.m_bout;

        /*
        for(int i=0; i<10; ++i)
        {
                std::cout << (outvec)[i] << ' ';
        }
        std::cout << std::endl;
*/

        int marker_num = number_marker_full - corss_prod.m_msub_mafge1perc;
        //std::cout << "markerNum: " << markerNum << std::endl;
        // return the computed product
        //cout << "Msub: " << Msub << endl;
        //for(int i=0; i<100; ++i)
        //{
        //      cout << (CorssProd_LOCO.m_bout/Msub)[i] << ' ';
        //}
        //cout << endl;
        //return CorssProd_LOCO.m_bout/Msub;
        //return CorssProd_LOCO.m_bout/(CorssProd_LOCO.m_Msub_mafge1perc);
        return outvec/marker_num;
}

// [[Rcpp::depends(RcppParallel)]]
// [[Rcpp::plugins(cpp11)]]
struct IndicesRelatedSamples : public RcppParallel::Worker {

  int  m_ntotal;
  tbb::concurrent_vector< std::pair<int, int> > &m_output;

  IndicesRelatedSamples(int t_ntotal, tbb::concurrent_vector< std::pair<int, int> > &t_output) :
    m_ntotal(t_ntotal), m_output(t_output) {}


  void operator()(std::size_t t_begin, size_t t_end) {
    int m_m_submarker = getSubMarkerNum();
    for(std::size_t k=t_begin; k < t_end; k++) {
      int i = (int)(k / m_ntotal);
      int j = (int)(k % m_ntotal);
      if((j <= i)){
                        i = m_ntotal - i - 2;
                        j = m_ntotal - j - 1;
      }
      //std::cout << "i,j,k debug: " << i << " " << j << " " << k << std::endl;
      float kin_value_temp = arma::dot((g_null_geno_obj->m_std_geno_multi_markers_mat).col(i), (g_null_geno_obj->m_std_geno_multi_markers_mat).col(j));
      kin_value_temp = kin_value_temp/m_m_submarker;
      if(kin_value_temp >=  g_null_geno_obj->m_relatedness_cutoff) {
        m_output.push_back( std::pair<int, int>(i, j) );
      }
    }
  }

};


// [[Rcpp::export]]
void printComb(int N){
  int x = N*(N-1)/2 - 1;
  for(std::size_t k=0; k < x; k++) {
      int i = k / N;
      int j = k % N;
      if((j < i)){
                        i = N - i - 2;
                        j = N - j - 1;
      }
     std::cout << "i,j " << i << "," << j << std::endl;
  }

}


// [[Rcpp::export]]
void findIndiceRelatedSample(){

  int ntotal = g_null_geno_obj->get_nnomissing();
//  tbb::concurrent_vector< std::pair<float, float> > output;

//  indicesRelatedSamples indicesRelatedSamples(Ntotal,output);
  IndicesRelatedSamples indices_related_samples(ntotal,g_null_geno_obj->m_indice_vec);

  long int ntotal2 = (long int)ntotal;

  long int total_combination = ntotal2*(ntotal2-1)/2 - 1;
  std::cout << "Ntotal: " << ntotal << std::endl;
  std::cout << std::numeric_limits<int>::max() << std::endl;
  std::cout << std::numeric_limits<long int>::max() << std::endl;
  std::cout << std::numeric_limits<long long int>::max() << std::endl;
  std::cout << "totalCombination: " << total_combination << std::endl;
  long int x = 1000001;
  int b = (int)(x / ntotal);
  int a = (int)(x % ntotal);
  std::cout << "a " << a << std::endl;
  std::cout << "b " << b << std::endl;

  parallelFor(0, total_combination, indices_related_samples);

//  arma::fmat xout(output.size()+Ntotal,2);

//  for(int i=0; i<output.size(); i++) {
//    xout(i,0) = output[i].first;
//    xout(i,1) = output[i].second;
//  }
//  for(int i=output.size(); i < output.size()+Ntotal; i++) {
//    xout(i,0) = i - output.size();
//    xout(i,1) = xout(i,0);
//  }

/*
  for(int i=0; i < Ntotal; i++){
    (ptr_gNULLGENOobj->indiceVec).push_back( std::pair<int, int>(i, i) );
  }
*/

//  return(xout);
}


struct SparseGrmUsingOneMarker : public Worker {
   // input matrix to read from
  // arma::imat & iMat;
   // output matrix to write to
   arma::fvec & m_grm_vec;

   //int M = ptr_gNULLGENOobj->getM();
   // initialize from Rcpp input and output matrixes (the RMatrix class
   // can be automatically converted to from the Rcpp matrix type)
//   sparseGRMUsingOneMarker(arma::imat & iMat, arma::fvec &GRMvec)
//      : iMat(iMat), GRMvec(GRMvec) {}


  SparseGrmUsingOneMarker(arma::fvec &t_grm_vec)
      : m_grm_vec(t_grm_vec) {}


   // function call operator that work for the specified range (begin/end)
   void operator()(std::size_t t_begin, std::size_t t_end) {
      for (std::size_t i = t_begin; i < t_end; i++) {
            // rows we will operate on
//            int iint = iMat(i,0);
//            int jint = iMat(i,1);
           int iint = (g_null_geno_obj->m_indice_vec)[i].first;
           int jint = (g_null_geno_obj->m_indice_vec)[i].second;
/*
            float ival = ptr_gNULLGENOobj->m_OneSNP_StdGeno(iint);
            float jval = ptr_gNULLGENOobj->m_OneSNP_StdGeno(jint);
            // write to output matrix
            //rmat(i,j) = sqrt(.5 * (d1 + d2));
            GRMvec(i) = ival*jval/M;
*/
        //use Look-Up table for calucate GRMvec(i)
            int ival = g_null_geno_obj->m_one_snp_geno(iint);
            int jval = g_null_geno_obj->m_one_snp_geno(jint);
            m_grm_vec(i) = g_null_geno_obj->m_s_kin_look_up_arr[ival][jval];

      }
   }
};


// [[Rcpp::export]]
void parallelcalsparseGRM(arma::fvec &GRMvec) {

//  int n1 = ptr_gNULLGENOobj->indiceVec.size();
  // allocate the output matrix
  //GRMvec.set_size(n1);
//  std::cout << "OKKK3: "  << std::endl;
//  sparseGRMUsingOneMarker sparseGRMUsingOneMarker(iMat, GRMvec);
  SparseGrmUsingOneMarker sparse_grm_using_one_marker(GRMvec);
//  std::cout << "OKKK4: "  << std::endl;

//  std::cout << "n1 " << n1 << std::endl;
//  std::cout << "iMat.n_cols " << iMat.n_cols << std::endl;
  // call parallelFor to do the work
//  parallelFor(0, iMat.n_rows, sparseGRMUsingOneMarker);
  parallelFor(0, (g_null_geno_obj->m_indice_vec).size(), sparse_grm_using_one_marker);

  // return the output matrix
  // return GRMvec;
}

struct SumTwoVec : public Worker
{
   // source vectors
   arma::fvec &m_x;

   arma::fvec &m_sum_vec;

   //int M = ptr_gNULLGENOobj->getM();
   // constructors
   SumTwoVec(arma::fvec &t_x,arma::fvec &t_sum_vec)
      : m_x(t_x), m_sum_vec(t_sum_vec) {}

     // function call operator that work for the specified range (begin/end)
   void operator()(std::size_t t_begin, std::size_t t_end) {
      for (std::size_t i = t_begin; i < t_end; i++) {
            // rows we will operate on
            m_sum_vec(i) = m_x(i)+(g_null_geno_obj->m_kin_value_vec_final)[i];
            (g_null_geno_obj->m_kin_value_vec_final)[i] = m_sum_vec(i);
      }
   }

};

// [[Rcpp::export]]
void  parallelsumTwoVec(arma::fvec &x) {
  int n1 = x.n_elem;
  // allocate the output matrix
  arma::fvec sum_vec;
  sum_vec.set_size(n1);

  SumTwoVec sum_two_vec(x, sum_vec);

  // call parallelFor to do the work
  parallelFor(0, x.n_elem, sum_two_vec);

}



// [[Rcpp::export]]
void setgenoNULL(){
	delete g_null_geno_obj; // the previous gene's object
	g_null_geno_obj = new null_geno::NullGenoClass();
}
// [[Rcpp::export]]
void setgeno(std::string bedfile, std::string bimfile, std::string famfile, std::vector<int> & subSampleInGeno, std::vector<bool> & indicatorGenoSamplesWithPheno, float memoryChunk, bool isDiagofKinSetAsOne)
{
        int start_s=clock();

	//ptr_gNULLGENOobj = new NullGENO::NullGenoClass(bedfile, bimfile, famfile, subSampleInGeno, indicatorGenoSamplesWithPheno, memoryChunk, isDiagofKinSetAsOne
//			);


        g_null_geno_obj->set_geno_obj(bedfile, bimfile, famfile, subSampleInGeno, indicatorGenoSamplesWithPheno, memoryChunk, isDiagofKinSetAsOne);
        //ptr_gNULLGENOobj->printAlleleFreqVec();
        //ptr_gNULLGENOobj->printGenoVec();
        int stop_s=clock();
        cout << "time: " << (stop_s-start_s)/double(CLOCKS_PER_SEC)*1000 << endl;
}




// [[Rcpp::export]]
arma::ivec Get_OneSNP_Geno(int SNPIdx)
{

        arma::ivec temp = * g_null_geno_obj->get_one_snp_geno(SNPIdx);
        return(temp);

}

// [[Rcpp::export]]
arma::ivec Get_OneSNP_Geno_forVarRatio(int SNPIdx)
{

        arma::ivec temp = * g_null_geno_obj->get_one_snp_geno_for_var_ratio(SNPIdx);
        return(temp);

}
// [[Rcpp::export]]
arma::fvec Get_OneSNP_StdGeno(int SNPIdx)
{
        arma::fvec temp;
        g_null_geno_obj->get_one_snp_std_geno(SNPIdx, & temp);
        return(temp);

}

// [[Rcpp::export]]
void print_g_n_unique(){
	std::cout << "g_n_unique print " << g_n_unique << std::endl;
}


/*
// [[Rcpp::export]]
void set_var_weights(arma::vec & t_var_weights){
	arma::fvec t_var_weights_f = arma::conv_to< arma::fvec >::from(t_var_weights); 
	g_var_weights = t_var_weights_f;
}
*/

void  get_index_in_another_vector(std::vector<uint> & t_nonzero_ind_orig, arma::uvec & t_dup_ind, arma::uvec &  t_nonzero_ind_new_arma){
   std::vector<uint> nonzero_ind_new;
   arma::uvec new_indfori;
   for (unsigned int i = 0; i < t_nonzero_ind_orig.size(); i++) {
	new_indfori = arma::find(t_dup_ind == t_nonzero_ind_orig.at(i));
	if(new_indfori.n_elem > 0){
		for (unsigned int j = 0; j < new_indfori.n_elem; j++){
			nonzero_ind_new.push_back(new_indfori(j));
		}
	}
	new_indfori.clear();	
   }
   t_nonzero_ind_new_arma =  arma::conv_to< arma::uvec >::from(nonzero_ind_new);
  nonzero_ind_new.clear(); 
}

// [[Rcpp::export]]
arma::sp_fmat get_sp_Sigma_to_R(){
	return(g_sp_sigma);
}



std::string join(std::vector<std::string> const &t_strings, std::string t_delim)
{
    std::stringstream ss;
    std::copy(t_strings.begin(), t_strings.end(),
        std::ostream_iterator<std::string>(ss, t_delim.c_str()));
    return ss.str();
}



/*
// [[Rcpp::export]]
Rcpp::List get_SKAT_pvalue_Rcpp(arma::vec & Score, arma::mat &  Phi, arma::vec & r_corr) {
  //std::cout << "get_SKAT_pvalue_Rcpp0" << std::endl;
  
  // Call SKAT:::Met_SKAT_Get_Pvalue with specified arguments
  Rcpp::List out_SKAT_List;
  arma::vec Pvalue(3); 


std::string method = "optimal.adj";
//std::cout << "get_SKAT_pvalue_Rcpp2a0" << std::endl;
arma::mat Score_Resampling;
out_SKAT_List = Met_SKAT_Get_Pvalue_Rcpp(Score, Phi, r_corr, method, Score_Resampling);


//    out_SKAT_List = skatGetPvalue(_["Score"] = Score,
//                                  _["Phi"] = Phi,
 //                                 _["r.corr"] = r_corr,
 //                                 _["method"] = "optimal.adj",
 //                                 _["Score.Resampling"] = R_NilValue);
//std::cout << "get_SKAT_pvalue_Rcpp2a" << std::endl;
//  } catch (std::exception& e) {

//std::cout << "get_SKAT_pvalue_Rcpp2b" << std::endl;

//    Pvalue[0] = arma::datum::nan;
//    Pvalue[1] = arma::datum::nan;
//    Pvalue[2] = arma::datum::nan;
//    return List::create(Named("Pvalue_SKATO") = Pvalue[0],
//                      Named("Pvalue_Burden") = Pvalue[2],
//                      Named("Pvalue_SKAT") = Pvalue[1]);
//  }

  Rcpp::List paramList = out_SKAT_List["param"];
  //std::cout << "get_SKAT_pvalue_Rcpp2b" << std::endl;
  arma::vec rho;
  if(paramList.containsElementNamed("rho")){
      rho = Rcpp::as<arma::vec>(paramList["rho"]);
  }else{
      rho = r_corr;
  }

  //rho.print("rho");
  //std::cout << "get_SKAT_pvalue_Rcpp2c" << std::endl;
  arma::vec pvalueout = Rcpp::as<arma::vec>(out_SKAT_List["p_value"]); 
  //pvalueout.print("pvalueout");
  Rcpp::List pvaleachList;
  if(paramList.containsElementNamed("p_val_each")){
	pvaleachList = paramList["p_val_each"];
  }
  
  if(!(any(rho == 0.0)) && !(any(rho == 1.0)) && !arma::is_finite(pvalueout)){
      Pvalue[0] = pvalueout[0];
      Pvalue[1] = pvalueout[0];
      Pvalue[2] = pvalueout[0];
      int error_code = 0;
  }else{    
      arma::uvec pos00 = arma::find(rho == 0.0);
      arma::uvec pos01 = arma::find(rho == 1.0);
      Pvalue[0] = out_SKAT_List["p_value"];
     if(pos00.n_elem > 0 && paramList.containsElementNamed("p_val_each")){
      Pvalue[1] = pvaleachList[pos00[0]];
     }else{
	Pvalue[1] = out_SKAT_List["p_value"];
     }
     if(pos01.n_elem > 0 && paramList.containsElementNamed("p_val_each")){
      Pvalue[2] = pvaleachList[pos01[0]];
     }else{
	Pvalue[2]  = out_SKAT_List["p_value"];
     }
  }

  return Rcpp::List::create(Named("Pvalue_SKATO") = Pvalue[0],
                      Named("Pvalue_Burden") = Pvalue[2],
                      Named("Pvalue_SKAT") = Pvalue[1]);
}


*/
//////// ---------- Main function for marker-level analysis - vectorize--------- ////////////


// [[Rcpp::export]]
void mainMarkerInCPP_multi(
                           std::string & t_genoType,     // "PLINK", "BGEN"
                           std::vector<std::string> & t_traitType,
                           std::vector<std::string> & t_genoIndex_prev,
                           std::vector<std::string> & t_genoIndex,
                           bool & t_isMoreOutput,
                           bool & t_isImputation,
                           bool & t_isFirth)
{

  //std::cout << "ptr_gSAIGEobj->m_flagSparseGRM_cur " << ptr_gSAIGEobj->m_flagSparseGRM_cur << std::endl;
  //std::cout << "ptr_gSAIGEobj->m_flagSparseGRM " << ptr_gSAIGEobj->m_flagSparseGRM << std::endl;


  int q = t_genoIndex.size();  // number of markers
  // set up output
  std::vector<std::string> marker_vec(q);  // marker IDs
  std::vector<std::string> chr_vec(q);  // marker IDs
  std::vector<std::string> pos_vec(q);  // marker IDs
  std::vector<std::string> ref_vec(q);  // marker IDs
  std::vector<std::string> alt_vec(q);  // marker IDs

  std::vector<std::string> info_vec(q);    // marker information: CHR:POS:REF:ALT
  std::vector<double> alt_freq_vec(q);      // allele frequencies of ALT allele, this is not always < 0.5.
  arma::vec maf_vec(q);
  arma::vec mac_vec(q);
  arma::vec mean_g_vec(q);

  std::vector<double> alt_counts_vec(q);    // allele counts of ALT allele.
  std::vector<double> imputation_info_vec(q);    // imputation info of ALT allele.
  std::vector<double> missing_rate_vec(q);

/*
  std::vector<double> BetaVec(q, arma::datum::nan);         // beta value for ALT allele
  std::vector<double> seBetaVec(q, arma::datum::nan);
  std::vector<double> pvalVec(q, arma::datum::nan);
  std::vector<double> TstatVec(q, arma::datum::nan);
  std::vector<double> varTVec(q, arma::datum::nan);
  std::vector<double> pvalNAVec(q, arma::datum::nan);
*/
  std::vector<double> beta_vec;
  std::vector<double> se_beta_vec;
  std::vector<double> pval_vec;
  std::vector<double> tstat_vec;
  std::vector<double> var_t_vec;
  std::vector<double> pval_na_vec;



  bool is_condition = g_saige_obj->m_is_condition;
  //if(isCondition){
  std::vector<double> beta_c_vec(q, arma::datum::nan);         // beta value for ALT allele
  std::vector<double> se_beta_c_vec(q, arma::datum::nan);
  std::vector<double> pval_c_vec(q, arma::datum::nan);
  std::vector<double> tstat_c_vec(q, arma::datum::nan);
  std::vector<double> var_t_c_vec(q, arma::datum::nan);
  std::vector<double> pval_na_c_vec(q, arma::datum::nan);
  //}

  std::vector<std::string> beta_ge_c_str_vec(q, "NA");         // beta value for ALT allele
  std::vector<std::string> se_beta_ge_c_str_vec(q, "NA");
  std::vector<std::string> pval_ge_c_str_vec(q, "NA");
  std::vector<std::string> pval_no_spa_ge_c_str_vec(q, "NA");
  std::vector<double> pval_skato_ge_c_vec(q, arma::datum::nan);
  std::vector<std::string> pval_skat_ge_c_vec(q, "NA");
  //std::vector<std::string> Tstat_ge_cStrVec(q, arma::datum::nan);
  //std::vector<std::string> varT_ge_cStrVec(q, arma::datum::nan);



  arma::rowvec g1tilde_p_g2tilde_vec(g_saige_obj->m_num_marker_cond);

  std::vector<bool>  is_spa_converge_vec(q);
  std::vector<double>  af_case_vec(q);
  std::vector<double>  af_ctrl_vec(q);
  std::vector<uint32_t>  n_case_vec(q);
  std::vector<uint32_t>  n_ctrl_vec(q);
    //if(t_isMoreOutput){
  std::vector<double>  n_case_hom_vec(q);
  std::vector<double>  n_ctrl_het_vec(q);
  std::vector<double>  n_case_het_vec(q);
  std::vector<double>  n_ctrl_hom_vec(q);
  std::vector<uint32_t>  n_vec(q);
  std::vector<uint> index_zero_vec;
  std::vector<uint> index_non_zero_vec;
  std::vector<uint> index_non_zero_vec_multi;
  std::vector<uint> index_for_missing;

  //int n = ptr_gSAIGEobj->m_n;
  int n = g_saige_obj->m_n;
  arma::vec t_g_vec_cell(n);

  

  if(g_n_unique > 0){
    n = g_n_unique;
  }
  arma::vec t_g_vec(n);
  arma::mat t_g_mat(n, q);

  arma::ivec t_skip_score_idx(q);
  t_skip_score_idx.zeros();
  


  arma::vec gtilde_vec(n);
  arma::vec t_p2_vec;
  if(g_saige_obj->m_is_fast_test){
    g_saige_obj->set_flag_sparse_grm_cur(false);
  }else{
    g_saige_obj->set_flag_sparse_grm_cur(g_saige_obj->m_flag_sparse_grm);
  }

  bool has_var_ratio = true;;
  bool is_single_variance_ratio = true;
  if((g_saige_obj->m_var_ratio_null).n_elem == 1){
        g_saige_obj->assign_single_variance_ratio(g_saige_obj->m_flag_sparse_grm_cur, true);
        //ptr_gSAIGEobj->assignSingleVarianceRatio(false);
  }else{
        is_single_variance_ratio = false;
  }


  int m_firth = 0;
  int m_firth_converge = 0;
  int passj = 0;


  for(int i = 0; i < q; i++){
    if((i+1) % g_marker_chunksize == 0){
      std::cout << "Completed " << (i+1) << "/" << q << " markers in the chunk." << std::endl;
    }
    // information of marker
    double alt_freq, alt_counts, missing_rate, impute_info, af_case, af_ctrl, n_case_hom, n_ctrl_het, n_case_het, n_ctrl_hom;
    std::string chr, ref, alt, marker;
    uint32_t pd, n_case, n_ctrl, N;

    //free(end);

    bool flip = false;
    uint64_t g_index, g_index_prev;
    parse_genotype_indices(t_genoType, t_genoIndex_prev, t_genoIndex, i, g_index_prev, g_index);
    //Main.cpp
    //PLINK or BGEN
    //uint32_t gIndex_temp = gIndex;
    bool is_output_index_for_missing = true;
    bool is_only_output_non_zero = false;

   //clear vectors
   index_zero_vec.clear();
   index_non_zero_vec.clear();
   index_for_missing.clear();
   bool is_read_marker = unified_get_one_marker(t_genoType, g_index_prev, g_index, ref, alt, marker, pd, chr, alt_freq, alt_counts, missing_rate, impute_info,
                                          is_output_index_for_missing, // bool t_isOutputIndexForMissing,
                                          index_for_missing,
                                          is_only_output_non_zero, // bool t_isOnlyOutputNonZero,
                                          index_non_zero_vec, t_g_vec, t_isImputation);
   if(!is_read_marker){
      //std::cout << "isReadMarker " << isReadMarker << std::endl;
      g_marker_test_end = true;
      bool is_end_file = check_Vcf_end();
      break;
    }

    std::string pds = std::to_string(pd);
    std::string info = chr+":"+pds+":"+ref+":"+alt;
    // MAF and MAC are for Quality Control (QC)
    double maf = std::min(alt_freq, 1 - alt_freq);
    int n_g = t_g_vec.n_elem;
    double mac = maf * n * (1 - missing_rate) *2;
    // Quality Control (QC) based on missing rate, MAF, and MAC
    if((missing_rate > g_missing_rate_cutoff) || (maf < g_marker_min_maf_cutoff) || (mac < g_marker_min_mac_cutoff || impute_info < g_marker_min_info_cutoff)){
      t_skip_score_idx(i) = 1;
      continue;
    }else{

    // Check UTIL.cpp
    //
    //
    //arma::vec timeoutput3 = getTime();
    index_zero_vec.clear();
    index_non_zero_vec.clear();
    
    
    chr_vec.at(passj) = chr;
    pos_vec.at(passj) = pds;
    ref_vec.at(passj) = ref;
    alt_vec.at(passj) = alt;
    marker_vec.at(passj) = marker;               // marker IDs
    info_vec.at(passj) = info;    // marker information: CHR:POS:REF:ALT
    alt_freq_vec.at(passj) = alt_freq;         // allele frequencies of ALT allele, this is not always < 0.5.
    missing_rate_vec.at(passj) = missing_rate;
    imputation_info_vec.at(passj) = impute_info;


    flip = impute_geno_and_flip(t_g_vec, alt_freq, alt_counts,index_for_missing, g_impute_method, g_dosage_zerod_cutoff, g_dosage_zerod_mac_cutoff, mac, index_zero_vec, index_non_zero_vec);

    alt_freq_vec.at(passj) = alt_freq;         // allele frequencies of ALT allele, this is not always < 0.5.
    alt_counts_vec.at(passj) = alt_counts;         // allele frequencies of ALT allele, this is not always < 0.5.
    mac = std::min(alt_counts, 2*n-alt_counts);

    // analysis results for single-marker
    double beta, se_beta, pval, pval_no_spa, tstat, var_t, gy;
    double beta_c, se_beta_c, pval_c, pval_no_spa_c, tstat_c, var_t_c;

    bool is_spa_converge, is_gtilde, is_firth, is_firth_converge;
    //t_GMat.col(passj) = t_GVec;

    //if(g_n_unique >  0){
//	t_GVec_cell = g_I_longl_mat * t_GVec;
//	meanGVec(passj) = arma::mean(t_GVec_cell);
//    }else{
	mean_g_vec(passj) = arma::mean(t_g_vec);
//    }
   
    //std::cout << "hererere" << t_GVec_cell.n_elem << " " << t_GMat.n_rows << std::endl;

    t_g_mat.col(passj) = t_g_vec;

    maf_vec(passj) = maf;
    mac_vec(passj) = mac;
    //meanGVec(passj) = arma::mean(t_GVec);
    //std::cout << "t_GMat here1 " << std::endl;
    arma::uvec index_zero_vec_arma, index_non_zero_vec_arma;
    index_zero_vec_arma = arma::conv_to<arma::uvec>::from(index_zero_vec);
    index_non_zero_vec_arma = arma::conv_to<arma::uvec>::from(index_non_zero_vec);
    index_zero_vec.clear();
    index_non_zero_vec.clear();
    passj = passj + 1;
   }

}

    t_g_mat.resize(n, passj);
    maf_vec.resize(passj);     
    mac_vec.resize(passj);     
    beta_vec.resize(passj);     
    se_beta_vec.resize(passj);     
    pval_vec.resize(passj);     
    pval_na_vec.resize(passj);     
    tstat_vec.resize(passj);     
    var_t_vec.resize(passj);     
    mean_g_vec.resize(passj);

    //std::cout << "t_GMat here2 " << std::endl;
    //std::cout << "t_GMat(0,0) " << t_GMat(0,0) << std::endl;
    g_saige_obj->set_flag_sparse_grm_cur(false);
    //double MACforvr = 20.5;
    //if(isSingleVarianceRatio){
    //   ptr_gSAIGEobj->assignSingleVarianceRatio(ptr_gSAIGEobj->m_flagSparseGRM_cur, true);
    //}else{
    //   hasVarRatio = ptr_gSAIGEobj->assignVarianceRatio(MACforvr, ptr_gSAIGEobj->m_flagSparseGRM_cur, true);
    //}

    std::vector <std::string> t_pval_str_vec;
    
    g_saige_obj->get_marker_pval_multi(t_g_mat, mean_g_vec, mac_vec, beta_vec, se_beta_vec, pval_vec, pval_na_vec, tstat_vec, var_t_vec, t_pval_str_vec);

    
    //std::cout << "t_GMat here3 " << std::endl;

    //output
unsigned int itt = 0;

write_outfile_single(t_isMoreOutput,
      t_isImputation,
      is_condition,
      t_isFirth,
  m_firth,
  m_firth_converge,
  t_traitType,
  chr_vec,
  pos_vec,
  marker_vec,
  ref_vec,
  alt_vec,
  alt_counts_vec,
  alt_freq_vec,
  imputation_info_vec,
  missing_rate_vec,
  beta_vec,
  se_beta_vec,
  tstat_vec,
  var_t_vec,
  pval_vec,
  pval_na_vec,
  is_spa_converge_vec,
  beta_c_vec,
  se_beta_c_vec,
  tstat_c_vec,
  var_t_c_vec,
  pval_c_vec,
  pval_na_c_vec,
  af_case_vec,
  af_ctrl_vec,
  n_case_vec,
  n_ctrl_vec,
  n_case_hom_vec,
  n_ctrl_het_vec,
  n_case_het_vec,
  n_ctrl_hom_vec,
  n_vec,
  g_isgxe,
  beta_ge_c_str_vec,
  se_beta_ge_c_str_vec,
  pval_ge_c_str_vec,
  pval_no_spa_ge_c_str_vec,
  pval_skat_ge_c_vec,
  itt,
  q
);

}





// [[Rcpp::export]]
Rcpp::List  getOneMarkerID_VCF(
                               std::string & t_ref,       // REF allele
                               std::string & t_alt,       // ALT allele (should probably be minor allele, otherwise, computation time will increase)
                               std::string & t_marker,    // marker ID extracted from genotype file
                               uint32_t & t_pd,           // base position
                               std::string & t_chr       // chromosome
                               )     // the index of non-zero genotype in the all subjects. Only valid if t_isOnlyOutputNonZero == true.
{
     
    bool is_read_variant = g_vcf_obj->get_one_marker_id(t_ref, t_alt, t_marker, t_pd, t_chr);
    g_vcf_obj->move_forward_iterator(1);
    Rcpp::List out_list = Rcpp::List::create(Rcpp::Named("REF") = t_ref,
                                          Rcpp::Named("ALT") = t_alt,
                                          Rcpp::Named("ID") = t_marker, 
                                          Rcpp::Named("POS") = t_pd,
                                          Rcpp::Named("CHROM") = t_chr,
					  Rcpp::Named("isReadVariant") = is_read_variant
                                          );


    return(out_list);
}

// [[Rcpp::export]]
void assign_g_outputFilePrefixSingle( std::string t_outputFilePrefixSingle){
	g_output_file_prefix_single = t_outputFilePrefixSingle;
}


// [[Rcpp::export]]
void assign_g_outputFilePrefix( std::string t_outputFilePrefix){
	g_output_file_prefix_group = t_outputFilePrefix;
	g_output_file_prefix_single_in_group = t_outputFilePrefix + ".singleAssoc.txt";
	g_output_file_prefix_single_in_group_temp = t_outputFilePrefix + ".singleAssoc.txt_temp";
}

// [[Rcpp::export]]
void assign_g_outputFilePrefix0( std::string t_outputFilePrefix){
	g_output_file_prefix0 = t_outputFilePrefix;
}

//1 R REtE

// [[Rcpp::export]]
arma::fcolvec getCrossprod_multiV_eMat(arma::fcolvec& bVec, arma::fvec& wVec, arma::fvec& tauVec, bool LOCO){

        arma::fcolvec cross_prod_vec;
        arma::fvec cross_prod1, grm_i_bvec, ibvec, tbvec, grm_t_bvec, cross_prod_grm_tg_ib, cross_prod_grm_ig_tb, v_i_bvec, v_t_bvec, cross_prod_v_tg_ib, cross_prod_v_ig_tb, cross_prod_grm_t_ib, cross_prod_grm_i_tb;

        unsigned int tau_ind = 0;
        cross_prod_vec = tauVec(0)*(bVec % (1/wVec));
        tau_ind = tau_ind + 1;

        if(g_i_longl_mat.n_rows == 0){ //it must have specified GRM
                if(g_is_grm){
                  cross_prod1 = getCrossprodMatAndKin(bVec, LOCO);
                  cross_prod_vec = cross_prod_vec + tauVec(1)*cross_prod1;
                }
		//else{
                //  crossProdVec = tauVec(0)*(bVec % (1/wVec));
                //}
        }else{
                //Ibvec = g_I_longl_mat.t() * bVec;
                if(g_is_grm){
                  ibvec = g_i_longl_mat_t * bVec;
                  grm_i_bvec = getCrossprodMatAndKin(ibvec, LOCO);
                  cross_prod1 = g_i_longl_mat * grm_i_bvec;
                  cross_prod_vec = cross_prod_vec  + tauVec(1)*cross_prod1;
                }else{
                  //crossProdVec = tauVec(0)*(bVec % (1/wVec));
		  cross_prod1 = getprodImatImattbVec(bVec); 
		 /*
		 //auto g_omp_num_threads = omp_get_num_threads();
		 omp_set_num_threads(g_omp_num_threads);
		 auto n = g_I_start_indices.n_elem - 1;
	crossProd1.zeros(bVec.n_elem);	
	#pragma omp parallel
	{
	    auto thread_idx = omp_get_thread_num();
            for(int j = thread_idx; j < n; j += g_omp_num_threads) {
                float sum = 0;
                size_t start = g_I_start_indices[j];
                size_t end = g_I_start_indices[j + 1];
                for(size_t k = start; k < end; k++) {
                    sum += bVec[k];
                }
                for(size_t k = start; k < end; k++) {
                    crossProd1[k] += sum;
                }
            }	
	}
	*/
                  //crossProd1 = g_I_longl_mat * Ibvec;
                  cross_prod_vec = cross_prod_vec + tauVec(1)*cross_prod1;
                }
        }


        tau_ind = tau_ind + 1;



        if(g_i_longl_mat.n_rows == 0){
                if(g_is_grm){
                  cross_prod1 = getCrossprodMatAndKin_eMat(bVec, LOCO);
                }else{
                  cross_prod1 = getCrossprodMatAndI_eMat(bVec, LOCO);
                }
        }else{
                //Ibvec = g_I_longl_mat.t() * bVec;
                if(g_is_grm){
                  cross_prod1 = getCrossprodMatAndKin_eMat_Imat(bVec, LOCO);
                }else if(g_per_context_tau){
                  for(unsigned int j = 0; j < g_e_mat.n_cols; j++){
                    cross_prod_vec = cross_prod_vec + tauVec(tau_ind + j)*e_kernel(bVec, j);
                  }
                  return(cross_prod_vec);
                }else{
                  cross_prod1 = getCrossprodMatAndI_eMat_Imat(bVec, LOCO);
                }
        }

        cross_prod_vec = cross_prod_vec + tauVec(tau_ind)*cross_prod1;
        tau_ind = tau_ind + 1;
        return(cross_prod_vec);
}


/*
// [[Rcpp::export]]
arma::fcolvec getCrossprod_multiV_eMat(arma::fcolvec& bVec, arma::fvec& wVec, arma::fvec& tauVec, bool LOCO){

        arma::fcolvec crossProdVec;
        // Added by SLEE, 04/16/2017
        if(tauVec(1) == 0 && tauVec.n_elem == 2){
                crossProdVec = tauVec(0)*(bVec % (1/wVec));
                return(crossProdVec);
        }
        //
        arma::fvec crossProd1, GRM_I_bvec, Ibvec, Tbvec, GRM_T_bvec, crossProdGRM_TGIb, crossProdGRM_IGTb, V_I_bvec, V_T_bvec, crossProdV_TGIb, crossProdV_IGTb, crossProdGRM_TIb, crossProdGRM_ITb;

        unsigned int tau_ind = 0;
        if(g_I_longl_mat.n_rows == 0 && g_T_longl_mat.n_rows == 0){ //it must have specified GRM
                if(g_isGRM){
                  crossProd1 = getCrossprodMatAndKin(bVec, LOCO);
                  crossProdVec = tauVec(0)*(bVec % (1/wVec)) + tauVec(1)*crossProd1;
                  tau_ind = tau_ind + 2;
                }else{
                  crossProdVec = tauVec(0)*(bVec % (1/wVec));
                  tau_ind = tau_ind + 1;
                }
        }else{
                Ibvec = g_I_longl_mat.t() * bVec;
                if(g_isGRM){
                  GRM_I_bvec = getCrossprodMatAndKin(Ibvec, LOCO);
                  crossProd1 = g_I_longl_mat * GRM_I_bvec;
                  crossProdVec = tauVec(0)*(bVec % (1/wVec)) + tauVec(1)*crossProd1;
                  tau_ind = tau_ind + 2;
                }else{
                  //crossProdVec = tauVec(0)*(bVec % (1/wVec));
                  crossProd1 = g_I_longl_mat * Ibvec;
                  crossProdVec = tauVec(0)*(bVec % (1/wVec)) + tauVec(1)*crossProd1;
                  tau_ind = tau_ind + 2;
                }


        }
        arma::fvec Etb = (g_EMat.t()) * bVec;
        arma::fvec EEtb = g_EMat  * Etb;
        crossProdVec  = crossProdVec + tauVec(tau_ind) * EEtb;
        tau_ind = tau_ind + 1;


        return(crossProdVec);
}

*/

/*
// [[Rcpp::export]]
arma::fcolvec getCrossprod_multiV_eMat(arma::fcolvec& bVec, arma::fvec& wVec, arma::fvec& tauVec, bool LOCO){

        arma::fcolvec crossProdVec;
        // Added by SLEE, 04/16/2017
        if(tauVec(1) == 0 && tauVec(2) == 0  && tauVec(3) == 0 && tauVec.n_elem == 4){
                crossProdVec = tauVec(0)*(bVec % (1/wVec));
                return(crossProdVec);
        }
        //
        arma::fvec crossProd1, GRM_I_bvec, Ibvec, Tbvec, GRM_T_bvec, crossProdGRM_TGIb, crossProdGRM_IGTb, V_I_bvec, V_T_bvec, crossProdV_TGIb, crossProdV_IGTb, crossProdGRM_TIb, crossProdGRM_ITb;
        unsigned int tau_ind = 0;

        if(g_I_longl_mat.n_rows == 0){
		if(g_isGRM){
                  crossProd1 = getCrossprodMatAndKin(bVec, LOCO);
		  crossProdVec = tauVec(0)*(bVec % (1/wVec)) + tauVec(1)*crossProd1;
		  tau_ind = tau_ind + 2;
		}else{
		  crossProdVec = tauVec(0)*(bVec % (1/wVec));
		  tau_ind = tau_ind + 1;
		}
	}else{
		Ibvec = g_I_longl_mat.t() * bVec;
                if(g_isGRM){
                  GRM_I_bvec = getCrossprodMatAndKin(Ibvec, LOCO);
                  crossProd1 = g_I_longl_mat * GRM_I_bvec;
                  crossProdVec = tauVec(0)*(bVec % (1/wVec)) + tauVec(1)*crossProd1;
                  tau_ind = tau_ind + 2;
                }else{
		  //crossProd1 = tauVec(1) * (g_I_longl_mat * Ibvec);
                  //crossProdVec = tauVec(0)*(bVec % (1/wVec)) + tauVec(1)*crossProd1;
                  //tau_ind = tau_ind + 2;
 		  crossProdVec = tauVec(0)*(bVec % (1/wVec));
                  tau_ind = tau_ind + 1;
                }
	}


        if(g_I_longl_mat.n_rows == 0){ //it must have specified GRM
                if(g_isGRM){
                  crossProd1 = getCrossprodMatAndKin_eMat(bVec, LOCO);
                }else{
                  crossProd1 = getCrossprodMatAndI_eMat(bVec, LOCO);
                }
        }else{
		crossProdVec  = crossProdVec + tauVec(tau_ind) * (g_I_longl_mat * Ibvec);
		tau_ind = tau_ind + 1;
                Ibvec = g_I_longl_mat.t() * bVec;
                if(g_isGRM){
		  crossProd1 = getCrossprodMatAndKin_eMat_Imat(bVec, LOCO);
                }else{
		  crossProd1 = getCrossprodMatAndI_eMat_Imat(bVec, LOCO);
                }
	
        }

        //crossProdVec = crossProdVec + tauVec(tau_ind)*crossProd1;
        //tau_ind = tau_ind + 1;

	arma::fvec Etb = (g_EMat.t()) * bVec;
	arma::fvec EEtb = g_EMat  * Etb;
	
	crossProdVec  = crossProdVec + tauVec(tau_ind) * EEtb;
	tau_ind = tau_ind + 1;
        return(crossProdVec);
}
*/


// [[Rcpp::export]]
arma::fvec getCrossprodMatAndKin_eMat(arma::fcolvec& bVec, bool LOCO){
	arma::fcolvec b_vec_1, cross_prod_vec_grm_1, cross_prod_vec_grm, cross_prod_vec;
	cross_prod_vec.zeros(bVec.n_elem);
	for(unsigned int i = 0; i < g_eet_eigenval_vec.n_elem; i++){
		b_vec_1 = std::sqrt(g_eet_eigenval_vec(i)) * (g_eet_eigenvec_mat.col(i)) % bVec;		
		cross_prod_vec_grm = getCrossprodMatAndKin(b_vec_1, LOCO);
		cross_prod_vec_grm_1 = std::sqrt(g_eet_eigenval_vec(i)) * (g_eet_eigenvec_mat.col(i)) % cross_prod_vec_grm;
		cross_prod_vec = cross_prod_vec + cross_prod_vec_grm_1;
		cross_prod_vec_grm.zeros();
		cross_prod_vec_grm_1.zeros();	 
	}
	return(cross_prod_vec);
}



// [[Rcpp::export]]
arma::fvec getCrossprodMatAndKin_eMat_Imat(arma::fcolvec& bVec, bool LOCO){
        arma::fcolvec b_vec_1, cross_prod_vec_grm_1, ib_vec, grm_i_bvec, ross_prod_vec_grm_1, cross_prod_vec_grm, cross_prod_vec;
        cross_prod_vec.zeros(bVec.n_elem);
        for(unsigned int i = 0; i < g_eet_eigenval_vec.n_elem; i++){
                b_vec_1 = std::sqrt(g_eet_eigenval_vec(i)) * (g_eet_eigenvec_mat.col(i)) % bVec;
		//IbVec = g_I_longl_mat.t() * bVec_1;
		ib_vec = g_i_longl_mat_t * b_vec_1;
                grm_i_bvec = getCrossprodMatAndKin(ib_vec, LOCO);
		cross_prod_vec_grm = g_i_longl_mat * grm_i_bvec;
                cross_prod_vec_grm_1 = std::sqrt(g_eet_eigenval_vec(i)) * (g_eet_eigenvec_mat.col(i)) % cross_prod_vec_grm;
                cross_prod_vec = cross_prod_vec + cross_prod_vec_grm_1;
                cross_prod_vec_grm.zeros();
                cross_prod_vec_grm_1.zeros();
        }
        return(cross_prod_vec);
}


//No GRM is specified
// [[Rcpp::export]]
arma::fvec getCrossprodMatAndI_eMat(arma::fcolvec& bVec, bool LOCO){
        arma::fcolvec b_vec_1, cross_prod_vec_grm_1, cross_prod_vec_grm, cross_prod_vec;
        cross_prod_vec.zeros(bVec.n_elem);
        for(unsigned int i = 0; i < g_eet_eigenval_vec.n_elem; i++){
		arma::fcolvec sqrt_eigen_vec = std::sqrt(g_eet_eigenval_vec(i)) * (g_eet_eigenvec_mat.col(i));
                b_vec_1 = sqrt_eigen_vec % bVec;
                cross_prod_vec_grm = b_vec_1;
                cross_prod_vec_grm_1 = sqrt_eigen_vec % cross_prod_vec_grm;
                cross_prod_vec = cross_prod_vec + cross_prod_vec_grm_1;
                //crossProdVecGRM.zeros();
                //crossProdVecGRM_1.zeros();
        }
        return(cross_prod_vec);
}

/*
// [[Rcpp::export]]
arma::fvec getCrossprodMatAndI_eMat_Imat(arma::fcolvec& bVec, bool LOCO){
	//for(int j = 0; j < 10; j++){
        	//std::cout << "bVec[j] " << bVec[j] << std::endl;
        //}
	arma::fcolvec bVec_1, IbVec, GRM_I_bvec, rossProdVecGRM_1, crossProdVecGRM, crossProdVecGRM_1, crossProdVec;
        crossProdVec.zeros(bVec.n_elem);
	omp_set_num_threads(g_omp_num_threads);
   //std::cout << "g_omp_num_threads " << g_omp_num_threads << std::endl;
   //arma::vec timeoutput1 = getTime();
      //printTime(timeoutput1, timeoutput2, "Unified_getOneMarker");

#pragma omp parallel
{
	// Create a temporary accumulator vector for each thread
	arma::fcolvec crossProdVec_temp = arma::zeros<arma::fcolvec>(crossProdVec.n_elem);

	#pragma omp for
        for(unsigned int i = 0; i < g_EEt_eigenvalVec.n_elem; i++){
		arma::fcolvec sqrtEigenVec = g_EEt_sqrtEigenMat.col(i);
		arma::fcolvec bVec_1 = sqrtEigenVec % bVec;	
        	arma::fcolvec IbVec = g_I_longl_mat_t * bVec_1;
        	// Cross-product calculation
        	arma::fcolvec crossProdVecGRM = g_I_longl_mat * IbVec;
 		arma::fcolvec temp = sqrtEigenVec % crossProdVecGRM;
        	// Accumulate into the private temporary vector
        	crossProdVec_temp += temp;
        }
	// After the parallel section, add the temporary vector into the main vector
    	
	#pragma omp critical
    	crossProdVec += crossProdVec_temp;

}

   //arma::vec timeoutput2 = getTime();
   //printTime(timeoutput1, timeoutput2, "getCrossprodMatAndI_eMat_Imat");
   //for(int j = 0; j < 10; j++){
   //     std::cout << "crossProdVec[j] " << crossProdVec[j] << std::endl;
   // 	}
        return(crossProdVec);
}

*/



// [[Rcpp::export]]
arma::fvec getCrossprodMatAndI_eMat_Imat(arma::fcolvec& bVec, bool LOCO) {
	arma::fcolvec cross_prod_vec(bVec.n_elem, arma::fill::zeros);
	auto n = g_i_start_indices.n_elem - 1;
	unsigned int m = g_eet_eigenval_vec.n_elem;
	const float* b_ptr = bVec.memptr();
	float* r_ptr = cross_prod_vec.memptr();

#ifdef _OPENMP
	omp_set_num_threads(g_omp_num_threads);
	#pragma omp parallel for schedule(static)
#endif
	for(size_t j = 0; j < n; j++) {
		size_t start = g_i_start_indices[j];
		size_t end = g_i_start_indices[j + 1];
		size_t block_size = end - start;

		// Process all eigenvalues for this individual (better cache locality)
		for(unsigned int i = 0; i < m; i++) {
			const float* e_ptr = g_eet_sqrt_eigen_mat.colptr(i) + start;
			const float* b_local = b_ptr + start;
			float* r_local = r_ptr + start;

			float sum = 0;
			for(size_t k = 0; k < block_size; k++) {
				sum += e_ptr[k] * b_local[k];
			}
			for(size_t k = 0; k < block_size; k++) {
				r_local[k] += e_ptr[k] * sum;
			}
		}
	}
	return cross_prod_vec;
}



//1 R REEt
// [[Rcpp::export]]
arma::fvec getDiagOfSigma_multiV_eMat(arma::fvec& wVec, arma::fvec& tauVec, bool LOCO){
        int nnomissing = wVec.n_elem;
        arma::fvec diag_vec(nnomissing);
        arma::fvec diag_vec0(nnomissing);
        diag_vec0.zeros();
        arma::sp_fvec diag_vec_v0;
        arma::fvec diag_vec_g, diag_vec_v, diag_vec_g_i, diag_vec_g_t, diag_vec_g_it,diag_vec_v_i, diag_vec_v_t, diag_vec_v_it;
        unsigned int tauind = 0;

        if(g_i_longl_mat.n_rows == 0 && g_t_longl_mat.n_rows == 0){

         if(g_is_grm){
          if(!(g_null_geno_obj->m_set_kin_diag_to_one)){
           if(!g_is_sparse_grm){
            if(!LOCO){
              int mmin_maf = g_null_geno_obj->get_number_of_markers_with_maf_ge_min_maf_to_construct_grm();
              diag_vec = tauVec(1)* (*g_null_geno_obj->get_diag_of_std_geno()) /mmin_maf + tauVec(0)/wVec;
            }else{
              diag_vec = tauVec(1)* (*g_null_geno_obj->get_diag_of_std_geno_loco());
              int msub_maf_ge_min_maf_to_construct_grm_in_b = g_null_geno_obj->get_msub_maf_ge_min_maf_to_construct_grm_in();
              int msub_maf_ge_min_maf_to_construct_grm_single_var_b = g_null_geno_obj->get_msub_maf_ge_min_maf_to_construct_grm_single_chr_in();
              diag_vec = diag_vec/(msub_maf_ge_min_maf_to_construct_grm_in_b - msub_maf_ge_min_maf_to_construct_grm_single_var_b) + tauVec(0)/wVec;
            }
            tauind = tauind + 2;
           }else{
             diag_vec = tauVec(0)/wVec;
             tauind = tauind + 1;
             diag_vec_g = g_sp_grm.diag();
             diag_vec = diag_vec + tauVec(tauind) * diag_vec_g;
             tauind = tauind + 1;

           }
          }else{ //if(!(ptr_gNULLGENOobj->setKinDiagtoOne)){
            diag_vec = tauVec(1) + tauVec(0)/wVec;
            tauind = tauind + 2;
          }
        }else{//if(g_isGRM){
          diag_vec = tauVec(0)/wVec;
          tauind = tauind + 1;
        }

        }else{ //if(g_I_longl_mat.n_rows == 0 && g_T_longl_mat.n_rows == 0){
                diag_vec = tauVec(0)/wVec;
                tauind = tauind + 1;
                //std::cout << "if(g_I_longl_mat.n_rows == 0 && g_T_longl_mat.n_rows == 0)" << std::endl;

          if(g_is_grm && g_is_sparse_grm){
                //std::cout << "if(g_isGRM && g_isSparseGRM){" << std::endl;
                diag_vec_g = g_sp_grm.diag();
                diag_vec_g_i = diag_vec_g.elem(g_i_longl_vec);
                diag_vec = diag_vec + tauVec(tauind) * diag_vec_g_i;
                tauind = tauind + 1;
                if(g_t_longl_mat.n_rows > 0){
                //std::cout << "getDiagOfSigma_multiV Here1" << std::endl;
                //diagVecG_I.print("diagVecG_I");
                  diag_vec_g_it = diag_vec_g_i % g_t_longl_vec;
                //std::cout << "getDiagOfSigma_multiV Here2" << std::endl;
                  diag_vec_g_t = diag_vec_g_it % g_t_longl_vec;
                //std::cout << "getDiagOfSigma_multiV Here3" << std::endl;
                  diag_vec_g_it = 2 * diag_vec_g_it;
                  diag_vec = diag_vec + tauVec(tauind) * diag_vec_g_it;
                  tauind = tauind + 1;
                  diag_vec = diag_vec + tauVec(tauind) * diag_vec_g_t;
                  tauind = tauind + 1;
                }
            }else{
                //std::cout << "else(g_isGRM && g_isSparseGRM){" << std::endl;
                //std::cout << "g_n_unique "  <<  g_n_unique << std::endl;
                //std::cout << "2 else(g_isGRM && g_isSparseGRM){" << std::endl;
                //diagVecG_I = diagVecG * g_I_longl_mat;
                //std::cout << "tauind " << tauind << std::endl;
                //diagVec = diagVec + tauVec(tauind) * diagVecG_I;
                diag_vec = diag_vec + tauVec(tauind);
                tauind = tauind + 1;
                //std::cout << "getDiagOfSigma_multiV Here0" << std::endl;
                if(g_t_longl_mat.n_rows > 0){
                  diag_vec_g.ones(g_n_unique);
                  diag_vec_g_i = diag_vec_g.elem(g_i_longl_vec);
                  //std::cout << "getDiagOfSigma_multiV Here1" << std::endl;
                  diag_vec_g_it = diag_vec_g_i % g_t_longl_vec;
                  //std::cout << "getDiagOfSigma_multiV Here2" << std::endl;
                  diag_vec_g_t = diag_vec_g_it % g_t_longl_vec;
                  //std::cout << "getDiagOfSigma_multiV Here3" << std::endl;
                  diag_vec_g_it = 2 * diag_vec_g_it;
                  diag_vec = diag_vec + tauVec(tauind) * diag_vec_g_it;
                  tauind = tauind + 1;
                  diag_vec = diag_vec + tauVec(tauind) * diag_vec_g_t;
                  tauind = tauind + 1;
                  //std::cout << "getDiagOfSigma_multiV Here4" << std::endl;
                }

           }

        }





        //REEt

        if(g_i_longl_mat.n_rows == 0){

         if(g_is_grm){
          if(!(g_null_geno_obj->m_set_kin_diag_to_one)){
           if(!g_is_sparse_grm){
            if(!LOCO){
              int mmin_maf = g_null_geno_obj->get_number_of_markers_with_maf_ge_min_maf_to_construct_grm();
                diag_vec0.zeros();
                for(unsigned int i = 0; i < g_eet_eigenval_vec.n_elem; i++){
                        diag_vec0 = diag_vec0 + (g_eet_eigenval_vec(i)) * ((*g_null_geno_obj->get_diag_of_std_geno()) /mmin_maf) % arma::square(g_eet_eigenvec_mat.col(i));
                }
            }else{
              int msub_maf_ge_min_maf_to_construct_grm_in_b = g_null_geno_obj->get_msub_maf_ge_min_maf_to_construct_grm_in();
              int msub_maf_ge_min_maf_to_construct_grm_single_var_b = g_null_geno_obj->get_msub_maf_ge_min_maf_to_construct_grm_single_chr_in();
                diag_vec0.zeros();
                for(unsigned int i = 0; i < g_eet_eigenval_vec.n_elem; i++){
                        diag_vec0 = diag_vec0 + (g_eet_eigenval_vec(i)) * ((*g_null_geno_obj->get_diag_of_std_geno_loco()) /(msub_maf_ge_min_maf_to_construct_grm_in_b - msub_maf_ge_min_maf_to_construct_grm_single_var_b)) % arma::square(g_eet_eigenvec_mat.col(i));
                }
            }

           }else{
                diag_vec0.zeros();
                for(unsigned int i = 0; i < g_eet_eigenval_vec.n_elem; i++){
                        diag_vec0 = diag_vec0 + (g_eet_eigenval_vec(i)) * (g_sp_grm.diag()) % arma::square(g_eet_eigenvec_mat.col(i));
                }
           }
            diag_vec = diag_vec + tauVec(tauind) * diag_vec0;
          }else{ //if(!(ptr_gNULLGENOobj->setKinDiagtoOne)){
            diag_vec = tauVec(1) + tauVec(0)/wVec;
            tauind = tauind + 2;
            diag_vec0.zeros();
            for(unsigned int i = 0; i < g_eet_eigenval_vec.n_elem; i++){
                diag_vec0 = diag_vec0 + (g_eet_eigenval_vec(i)) * arma::square(g_eet_eigenvec_mat.col(i));
            }
           diag_vec = diag_vec + tauVec(tauind) * diag_vec0;
           //tauind = tauind + 1;

           }

        }
        tauind = tauind + 1;
        }else{ //if(g_I_longl_mat.n_rows == 0){
          if(g_is_grm && g_is_sparse_grm){
                //std::cout << "if(g_isGRM && g_isSparseGRM){" << std::endl;
                diag_vec_g = g_sp_grm.diag();
                diag_vec_g_i = diag_vec_g.elem(g_i_longl_vec);
                //diagVec = diagVec + tauVec(tauind) * diagVecG_I;
                diag_vec0.zeros();
                for(unsigned int i = 0; i < g_eet_eigenval_vec.n_elem; i++){
                        diag_vec0 = diag_vec0 + (g_eet_eigenval_vec(i)) * diag_vec_g_i % arma::square(g_eet_eigenvec_mat.col(i));
                }


                diag_vec = diag_vec + tauVec(tauind) * diag_vec0;
                //tauind = tauind + 1;
            }else{
                //diagVecG.ones(g_n_unique);
                //diagVecG_I = diagVecG.elem(g_I_longl_vec);
                //diagVec0.zeros();
                //for(unsigned int i = 0; i < g_EEt_eigenvalVec.n_elem; i++){
                //         double eigenval = g_EEt_eigenvalVec(i);
                //         arma::fvec eigenvec = g_EEt_eigenvecMat.col(i);
                //         diagVec0 += eigenval * diagVecG_I % arma::square(eigenvec);
                //
		//}

               if(g_per_context_tau){
                 diag_vec = diag_vec + arma::square(g_e_mat) * slope_tau_vec(tauVec);
               }else{
                 diag_vec = diag_vec + tauVec(tauind) * g_r_eet_diag_vec;
               }

           }
           tauind = tauind + 1;

        }

        for(unsigned int i=0; i< nnomissing; i++){
                if(diag_vec(i) < 1e-4){
                        diag_vec(i) = 1e-4 ;
                }
        }

        return(diag_vec);
}



/*
//1 R, EEt, REEt
// [[Rcpp::export]]
arma::fvec getDiagOfSigma_multiV_eMat(arma::fvec& wVec, arma::fvec& tauVec, bool LOCO){
        int Nnomissing = wVec.n_elem;
        arma::fvec diagVec(Nnomissing);
        arma::fvec diagVec0(Nnomissing);
        diagVec0.zeros();
        arma::sp_fvec diagVecV0;
        arma::fvec diagVecG, diagVecV, diagVecG_I, diagVecG_T, diagVecG_IT,diagVecV_I, diagVecV_T, diagVecV_IT;
        unsigned int tauind = 0;

        if(g_I_longl_mat.n_rows == 0){

         if(g_isGRM){
          if(!(ptr_gNULLGENOobj->setKinDiagtoOne)){
           if(!g_isSparseGRM){
            if(!LOCO){
              int MminMAF = ptr_gNULLGENOobj->getnumberofMarkerswithMAFge_minMAFtoConstructGRM();
              diagVec = tauVec(1)* (*ptr_gNULLGENOobj->Get_Diagof_StdGeno()) /MminMAF + tauVec(0)/wVec;
            }else{
              diagVec = tauVec(1)* (*ptr_gNULLGENOobj->Get_Diagof_StdGeno_LOCO());
              int Msub_MAFge_minMAFtoConstructGRM_in_b = ptr_gNULLGENOobj->getMsub_MAFge_minMAFtoConstructGRM_in();
              int Msub_MAFge_minMAFtoConstructGRM_singleVar_b = ptr_gNULLGENOobj->getMsub_MAFge_minMAFtoConstructGRM_singleChr_in();
              diagVec = diagVec/(Msub_MAFge_minMAFtoConstructGRM_in_b - Msub_MAFge_minMAFtoConstructGRM_singleVar_b) + tauVec(0)/wVec;
            }
            tauind = tauind + 2;
           }else{
             diagVec = tauVec(0)/wVec;
             tauind = tauind + 1;
             diagVecG = g_spGRM.diag();
             diagVec = diagVec + tauVec(tauind) * diagVecG;
             tauind = tauind + 1;

           }
          }else{ //if(!(ptr_gNULLGENOobj->setKinDiagtoOne)){
            diagVec = tauVec(1) + tauVec(0)/wVec;
            tauind = tauind + 2;
          }
        }else{//if(g_isGRM){
          diagVec = tauVec(0)/wVec;
          tauind = tauind + 1;
        }

        }else{ //if(g_I_longl_mat.n_rows == 0){
                diagVec = tauVec(0)/wVec;
                tauind = tauind + 1;
                //std::cout << "if(g_I_longl_mat.n_rows == 0 && g_T_longl_mat.n_rows == 0)" << std::endl;
          if(g_isGRM && g_isSparseGRM){
                //std::cout << "if(g_isGRM && g_isSparseGRM){" << std::endl;
                diagVecG = g_spGRM.diag();
                diagVecG_I = diagVecG.elem(g_I_longl_vec);
                diagVec = diagVec + tauVec(tauind) * diagVecG_I;
                tauind = tauind + 1;
            }else{
                //std::cout << "else(g_isGRM && g_isSparseGRM){" << std::endl;
                diagVecG.ones(g_n_unique);
                //std::cout << "g_n_unique "  <<  g_n_unique << std::endl;
                //std::cout << "2 else(g_isGRM && g_isSparseGRM){" << std::endl;
                diagVecG_I = diagVecG.elem(g_I_longl_vec);
                //diagVecG_I = diagVecG * g_I_longl_mat;
                //std::cout << "tauind " << tauind << std::endl;
                diagVec = diagVec + tauVec(tauind) * diagVecG_I;
                tauind = tauind + 1;
                //std::cout << "getDiagOfSigma_multiV Here0" << std::endl;

           }


        }



        //EEt
        diagVec = diagVec + tauVec(tauind) * g_EEt_diagVec;
        tauind = tauind + 1;

        for(unsigned int i=0; i< Nnomissing; i++){
                if(diagVec(i) < 1e-4){
                        diagVec(i) = 1e-4 ;
                }
        }

        return(diagVec);
}

*/

// [[Rcpp::export]]
arma::fvec getprod_eMat(arma::fvec& bVec){
	arma::fvec etb = (g_e_mat.t()) * bVec;
	//Etb.print("Etb");
	arma::fvec eetb = g_e_mat  * etb;
	return(eetb);
	/*
        arma::fcolvec bVec_1, IbVec, GRM_I_bvec, rossProdVecGRM_1, crossProdVecGRM, crossProdVecGRM_1, crossProdVec;
        crossProdVec.zeros(bVec.n_elem);
	double bVal_0, bVal_1;
        for(unsigned int i = 0; i < g_EEt_eigenvalVec.n_elem; i++){
		bVal_0 = arma::dot(g_EEt_eigenvecMat.col(i),  bVec);
		bVal_1 = std::sqrt(g_EEt_eigenvalVec(i)) * bVal_0;
                //bVal_1 = std::sqrt(g_EEt_eigenvalVec(i)) * (g_EEt_eigenvecMat.col(i).t() * bVec);
                //IbVec = bVec_1;
                //GRM_I_bvec = getCrossprodMatAndKin(Ibvec, LOCO);
                //GRM_I_bvec = IbVec;
                //crossProdVecGRM = GRM_I_bvec;
                //crossProdVecGRM_1 = std::sqrt(g_EEt_eigenvalVec(i)) * (g_EEt_eigenvecMat.col(i)) % crossProdVecGRM;
                crossProdVecGRM_1 = std::sqrt(g_EEt_eigenvalVec(i)) * (g_EEt_eigenvecMat.col(i)) * bVal_1;
                crossProdVec = crossProdVec + crossProdVecGRM_1;
                crossProdVecGRM.zeros();
                crossProdVecGRM_1.zeros();
        }
        return(crossProdVec);
	*/
}



// [[Rcpp::export]]
Rcpp::List fitglmmaiRPCG_multiV_eMat(arma::fvec& Yvec, arma::fmat& Xmat, arma::fvec &wVec,  arma::fvec & tauVec, arma::ivec & fixtauVec, arma::fvec& Sigma_iY, arma::fmat & Sigma_iX, arma::fmat & cov,
int nrun, int maxiterPCG, float tolPCG, float tol, float traceCVcutoff, bool LOCO){
        Function warning("warning");

        unsigned int k1 = g_num_kmat;

        int q2 = arma::sum(fixtauVec==0);
        arma::uvec idxtau = arma::find(fixtauVec==0);
        arma::fvec tau0 = tauVec;

        Rcpp::List re = getAIScore_multiV_eMat(Yvec, Xmat,wVec,  tauVec, fixtauVec, Sigma_iY, Sigma_iX, cov, nrun, maxiterPCG, tolPCG, traceCVcutoff, LOCO);

        arma::fvec ypapy = re["YPAPY"];
        arma::fvec trace = re["Trace"];
        arma::fvec score1 = ypapy - trace;
        score1.print("score1");
        ypapy.print("YPAPY");
        trace.print("Trace");
        arma::fmat ai1 = re["AI"];
        arma::fvec Dtau(ai1.n_cols);
        score1.print("score");
        Dtau = ai_step(ai1, score1, tauVec.elem(idxtau));
        arma::fvec dtau_k1(k1);
        dtau_k1.zeros();

        // fill dtau using dtau_pre, padding 0
        int i2 = 0;
        for(int i=0; i<k1; i++){
                std::cout << "i " << i << std::endl;
                if(fixtauVec(i)==0){ // not fixed
                        dtau_k1(i) = Dtau(i2);
                        i2++;
                }
        } // end for i
       // Dtau_k1.print("Dtau_k1");
        tau0 = tauVec;
        tauVec = tauVec + dtau_k1;
        arma::fvec tau_vecabs, tau_vec_sub1;
        arma::ivec fixrhoidx0, fixrhoidx, tauupdateidx;
        arma::uvec covariance_idx_vec1, covariance_idx_vec_sub1, covariance_idx_vec2, covariance_idx_vec_sub2,covariance_idx_vec3, covariance_idx_vec_sub3, zeroind_vec1;

        if(g_covariance_idx_mat.n_rows == 0){
                tauVec.elem( arma::find(tauVec < tol && tau0 < tol) ).zeros();
                float step = 1.0;
                while ( arma::any(tauVec < 0.0) ){
                        step = step*0.5;
                        tauVec = tau0 + step*dtau_k1;
                        tauVec.elem( arma::find(tauVec < tol && tau0 < tol) ).zeros();
                } // end while
                tauVec.elem( arma::find(tauVec < tol) ).zeros();
        }else{
                fixrhoidx0 = updatefixrhoidx0(tau0, tol);
                tauVec.elem( arma::find(tauVec < tol && tau0 < tol) ).zeros();
                tauVec.elem(g_covariance_idx_mat_col1) = tauVec.elem(g_covariance_idx_mat_col1);
                fixrhoidx = updatefixrhoidx0(tauVec, tol);
                covariance_idx_vec_sub1 = g_covariance_idx_mat_col1.elem(arma::find(fixrhoidx0 == 1 && fixrhoidx == 1));
                covariance_idx_vec_sub2 = g_covariance_idx_mat_col2.elem(arma::find(fixrhoidx0 == 1 && fixrhoidx == 1));
                covariance_idx_vec_sub3 = g_covariance_idx_mat_col3.elem(arma::find(fixrhoidx0 == 1 && fixrhoidx == 1));

                tau_vec_sub1 = tauVec.elem(covariance_idx_vec_sub1);
                zeroind_vec1 = arma::find(tau_vec_sub1 != 0);
                if(zeroind_vec1.n_elem == tau_vec_sub1.n_elem){
                        tau_vecabs = tauVec.elem(covariance_idx_vec_sub1) / arma::abs(tauVec.elem(covariance_idx_vec_sub1));
                        tauVec.elem(covariance_idx_vec_sub1) = tau_vecabs % (arma::sqrt(tauVec.elem(covariance_idx_vec_sub2) % tauVec.elem(covariance_idx_vec_sub3)));
                }else{
                        tau_vecabs = tau_vec_sub1;
                        tau_vecabs.zeros();
                        tau_vecabs.elem(zeroind_vec1) = tau_vecabs.elem(zeroind_vec1)/arma::abs(tau_vecabs.elem(zeroind_vec1));
                        tauVec.elem(covariance_idx_vec_sub1) = tau_vecabs % (arma::sqrt(tauVec.elem(covariance_idx_vec_sub2) % tauVec.elem(covariance_idx_vec_sub3)));
                }



                //tauVecabs = tauVec.elem(covarianceidxVec_sub1) / arma::abs(tauVec.elem(covarianceidxVec_sub1));
                //tauVec.elem(covarianceidxVec_sub1) = tauVecabs % (arma::sqrt(tauVec.elem(covarianceidxVec_sub2) % tauVec.elem(covarianceidxVec_sub3)));
                tauupdateidx = tau_update_value(tauVec);
                float step = 1.0;
                 while ( arma::any(tauVec.elem(g_covariance_idx_mat_notcol1) < 0.0) || tauVec(0) < 0.0 || arma::any(tauupdateidx == 0)){
                 tauVec.print("tauVec");
                 tauupdateidx.print("tauupdateidx");
                        step = step*0.5;
                        tauVec = tau0 + step*dtau_k1;
                        tauVec.elem( arma::find(tauVec < tol && tau0 < tol) ).zeros();
                        tauVec.elem(g_covariance_idx_mat_col1) = tauVec.elem(g_covariance_idx_mat_col1);
                        fixrhoidx = updatefixrhoidx0(tauVec, tol);
                        covariance_idx_vec_sub1 = g_covariance_idx_mat_col1.elem(arma::find(fixrhoidx0 == 1 && fixrhoidx == 1));
                        covariance_idx_vec_sub2 = g_covariance_idx_mat_col2.elem(arma::find(fixrhoidx0 == 1 && fixrhoidx == 1));
                        covariance_idx_vec_sub3 = g_covariance_idx_mat_col3.elem(arma::find(fixrhoidx0 == 1 && fixrhoidx == 1));
                        tau_vecabs = tauVec.elem(covariance_idx_vec_sub1) / arma::abs(tauVec.elem(covariance_idx_vec_sub1));
                        tauVec.elem(covariance_idx_vec_sub1) = tau_vecabs % (arma::sqrt(tauVec.elem(covariance_idx_vec_sub2) % tauVec.elem(covariance_idx_vec_sub3)));
                        tauupdateidx = tau_update_value(tauVec);
                        Rcpp::checkUserInterrupt();
                } // end while
                tauVec.elem( arma::find(tauVec < tol) ).zeros();
                tauVec.elem(g_covariance_idx_mat_col1) = tauVec.elem(g_covariance_idx_mat_col1);

                tau_vec_sub1 = tauVec.elem(covariance_idx_vec_sub1);
                zeroind_vec1 = arma::find(tau_vec_sub1 != 0);

                if(zeroind_vec1.n_elem == tau_vec_sub1.n_elem){
                        tau_vecabs = tauVec.elem(covariance_idx_vec_sub1) / arma::abs(tauVec.elem(covariance_idx_vec_sub1));
                        tauVec.elem(covariance_idx_vec_sub1) = tau_vecabs % (arma::sqrt(tauVec.elem(covariance_idx_vec_sub2) % tauVec.elem(covariance_idx_vec_sub3)));
                }else{
                        tau_vecabs = tau_vec_sub1;
                        tau_vecabs.zeros();
                        tau_vecabs.elem(zeroind_vec1) = tau_vecabs.elem(zeroind_vec1)/arma::abs(tau_vecabs.elem(zeroind_vec1));
                        tauVec.elem(covariance_idx_vec_sub1) = tau_vecabs % (arma::sqrt(tauVec.elem(covariance_idx_vec_sub2) % tauVec.elem(covariance_idx_vec_sub3)));
                }
        }
         return List::create(Named("tau") = tauVec, Named("AI") = ai1, Named("score") = score1);
}

/*
// [[Rcpp::export]]
Rcpp::List getAIScore_multiV_eMat(arma::fvec& Yvec, arma::fmat& Xmat, arma::fvec& wVec,  arma::fvec& tauVec, arma::ivec & fixtauVec,
arma::fvec& Sigma_iY, arma::fmat & Sigma_iX, arma::fmat & cov,
int nrun, int maxiterPCG, float tolPCG, float traceCVcutoff, bool LOCO){
        fixtauVec.print("fixtauVec");

        int q2 = arma::sum(fixtauVec==0);
        arma::uvec idxtau = arma::find(fixtauVec==0);
        arma::fvec tau0;
        unsigned int k1 = g_num_Kmat;
        arma::fmat AI(k1,k1);
        arma::fvec YPAPY(k1);
        YPAPY.zeros();
        arma::fvec Trace(k1);
        Trace.zeros();
        arma::fmat Sigma_iXt = Sigma_iX.t();
        arma::fmat Xmatt = Xmat.t();


        arma::fvec PY1 = Sigma_iY - Sigma_iX * (cov * (Sigma_iXt * Yvec));

        unsigned int n = PY1.n_elem;
        arma::fvec PAPY_1, PAPY,  APY;
        arma::fmat APYmat(n, k1);

        arma::fvec crossProd1, GRM_I_bvec, Ibvec, Tbvec, GRM_T_bvec, crossProdGRM_TGIb, crossProdGRM_IGTb, V_I_bvec, V_T_bvec, crossProdV_TGIb, crossProdV_IGTb, crossProdGRM_TIb, crossProdGRM_ITb;


        if(g_I_longl_mat.n_rows == 0){
                for(int i=0; i<k1; i++){
                    if(fixtauVec(i) == 0){
                        if(i==0){
                                APY = PY1;
                        }else if(i==1){
                                if(g_isGRM){
                                        APY = getCrossprodMatAndKin(PY1, LOCO);
                                }else{
                                        APY = getprod_eMat(PY1);
                                }
                        }else if(i==2){
                                if(g_isGRM){
                                        APY = getprod_eMat(PY1);
                                }
                        }

                        APYmat.col(i) = APY;
                        PAPY_1 = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, APY, maxiterPCG, tolPCG, LOCO);
                        PAPY = PAPY_1 - Sigma_iX * (cov * (Sigma_iXt * PAPY_1));
                        for(int j=0; j<=i; j++){
                                AI(i,j) = arma::dot(APYmat.col(j), PAPY);
                                if(j !=i){
                                        AI(j,i) = AI(i,j);
                                }
                        }
                        YPAPY(i) = arma::dot(PY1, APYmat.col(i));
                     }
                }
        }else{
               Ibvec = g_I_longl_mat.t() * PY1;
                std::cout << "Ibvec.n_elem " << Ibvec.n_elem << std::endl;

                if(g_isGRM){
                        GRM_I_bvec = getCrossprodMatAndKin(Ibvec, LOCO);
                }

                std::cout << "g_I_longl_mat.n_rows " << g_I_longl_mat.n_rows << std::endl;
               if(g_T_longl_mat.n_rows == 0){
                  for(int i=0; i<k1; i++){
                    if(fixtauVec(i) == 0){
                        if(i==0){
                                APY = PY1;
                        }else if(i==1){
                                if(g_isGRM){
                                  std::cout << "GRM_I_bvec.n_elem " << GRM_I_bvec.n_elem << std::endl;
                                  APY = g_I_longl_mat * GRM_I_bvec;
                                }else{
                                  APY = g_I_longl_mat * Ibvec;
                                }
                        }else if (i == 2){
                                APY = getprod_eMat(PY1);
                        }
                        APYmat.col(i) = APY;
                        PAPY_1 = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, APY, maxiterPCG, tolPCG, LOCO);
                        PAPY = PAPY_1 - Sigma_iX * (cov * (Sigma_iXt * PAPY_1));
                        for(int j=0; j<=i; j++){
                                AI(i,j) = arma::dot(APYmat.col(j), PAPY);
                                if(j !=i){
                                        AI(j,i) = AI(i,j);
                                }
                        }
                        YPAPY(i) = arma::dot(PY1, APYmat.col(i));
                     }
                  }

                }//if(g_T_longl_mat.n_rows == 0){

        }

        AI.print("AI");
        YPAPY.print("YPAPY");
        arma::fmat AI_update = AI.submat(idxtau, idxtau);
        arma::fvec YPAPY_update = YPAPY.elem(idxtau);
        YPAPY.print("YPAPY");

        Trace = GetTrace_multiV_eMat(Sigma_iX, Xmat, wVec, tauVec, fixtauVec, cov, nrun, maxiterPCG, tolPCG, traceCVcutoff, LOCO);
        Trace.print("Trace");
        return Rcpp::List::create(Named("YPAPY") = YPAPY_update, Named("Trace") = Trace,Named("PY") = PY1,Named("AI") = AI_update);
}
*/


// [[Rcpp::export]]
Rcpp::List getAIScore_multiV_eMat(arma::fvec& Yvec, arma::fmat& Xmat, arma::fvec& wVec,  arma::fvec& tauVec, arma::ivec & fixtauVec,
arma::fvec& Sigma_iY, arma::fmat & Sigma_iX, arma::fmat & cov,
int nrun, int maxiterPCG, float tolPCG, float traceCVcutoff, bool LOCO){
        fixtauVec.print("fixtauVec");

        int q2 = arma::sum(fixtauVec==0);
        arma::uvec idxtau = arma::find(fixtauVec==0);
        arma::fvec tau0;
        unsigned int k1 = g_num_kmat;
        arma::fmat ai(k1,k1);
        arma::fvec ypapy(k1);
        ypapy.zeros();
        arma::fvec trace(k1);
        trace.zeros();
        //std::cout << "k1 " << k1 << std::endl;
        arma::fmat sigma_i_xt = Sigma_iX.t();
        arma::fmat xmatt = Xmat.t();

        //Sigma_iY.print("Sigma_iY");
        //Sigma_iX.print("Sigma_iX");
        //cov.print("cov");
        //Sigma_iXt.print("Sigma_iXt");
        //Yvec.print("Yvec");

        arma::fvec py1 = Sigma_iY - Sigma_iX * (cov * (sigma_i_xt * Yvec));

        //PY1.print("PY1");
        //arma::fvec APY = getCrossprodMatAndKin(PY1);
        //float YPAPY = dot(PY1, APY);
        //arma::fvec A0PY = PY1; ////Quantitative
        //float YPA0PY = dot(PY1, A0PY); ////Quantitative
        //arma::fvec Trace = GetTrace_q(Sigma_iX, Xmat, wVec, tauVec, cov1, nrun, maxiterPCG, tolPCG, traceCVcutoff);
        unsigned int n = py1.n_elem;
        //arma::fvec PA0PY_1 = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, A0PY, maxiterPCG, tolPCG);
        //arma::fvec PA0PY = PA0PY_1 - Sigma_iX * (cov1 * (Sigma_iXt * PA0PY_1));
        arma::fvec papy_1, papy,  apy;
        arma::fmat apy_mat(n, k1);

        //if(q2>0){
        //
        arma::fvec cross_prod1, grm_i_bvec, ibvec, tbvec, grm_t_bvec, cross_prod_grm_tg_ib, cross_prod_grm_ig_tb, v_i_bvec, v_t_bvec, cross_prod_v_tg_ib, cross_prod_v_ig_tb, cross_prod_grm_t_ib, cross_prod_grm_i_tb;


        if(g_i_longl_mat.n_rows == 0){
                for(int i=0; i<k1; i++){
                    if(fixtauVec(i) == 0){
                        if(i==0){
                                apy = py1;
                        }else if(i==1){
				 if(g_is_grm){
                                        apy = getCrossprodMatAndKin(py1, LOCO);
                                }else{
                                        if(g_kmat_vec.size() > 0){
                                                apy = g_kmat_vec[0]*py1;
                                        }
                                }
                                
                                
                        }else if(i==2){
                                if(g_is_grm){
                                        apy = getCrossprodMatAndKin_eMat(py1, LOCO);
                                }else{
                                        apy = getCrossprodMatAndI_eMat(py1, LOCO);
                                }
                        }
                        /*else{
                                if(g_isGRM){
                                        APY = getCrossprodMatAndKin_eMat(PY1, LOCO);
                                }
                        }
                        */

                        apy_mat.col(i) = apy;
                        papy_1 = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, apy, maxiterPCG, tolPCG, LOCO);
                        papy = papy_1 - Sigma_iX * (cov * (sigma_i_xt * papy_1));
                        for(int j=0; j<=i; j++){
                                ai(i,j) = arma::dot(apy_mat.col(j), papy);
                                if(j !=i){
                                        ai(j,i) = ai(i,j);
                                }
                        }
                        ypapy(i) = arma::dot(py1, apy_mat.col(i));
                     }
                }
        }else{
               //Ibvec = g_I_longl_mat.t() * PY1;
                //Ibvec = g_I_longl_mat_t * PY1;
                std::cout << "Ibvec.n_elem " << ibvec.n_elem << std::endl;

                if(g_is_grm){
                        grm_i_bvec = getCrossprodMatAndKin(ibvec, LOCO);
                }

                std::cout << "g_I_longl_mat.n_rows " << g_i_longl_mat.n_rows << std::endl;
               if(g_t_longl_mat.n_rows == 0){
                  for(int i=0; i<k1; i++){
                    if(fixtauVec(i) == 0){
                        if(i==0){
                                apy = py1;
                        }else if(i==1){
                                
                                if(g_is_grm){
                                  std::cout << "GRM_I_bvec.n_elem " << grm_i_bvec.n_elem << std::endl;
                                  apy = g_i_longl_mat * grm_i_bvec;
                                }else{
                                  //APY = g_I_longl_mat * Ibvec;
				  apy = getprodImatImattbVec(py1);  
                                }
                        }else if (i == 2 || g_per_context_tau){
                             if(g_is_grm){
                                 apy = getCrossprodMatAndKin_eMat_Imat(py1, LOCO);
                             }else if(g_per_context_tau){
                                apy = e_kernel(py1, i - 2);
                             }else{
                                apy = getCrossprodMatAndI_eMat_Imat(py1, LOCO);
                             }
                             //   APY = getprod_eMat(PY1);
                        }
                        /*else{
                             if(g_isGRM){
                                 APY = getCrossprodMatAndKin_eMat_Imat(PY1, LOCO);
                             }else{
                                APY = getCrossprodMatAndI_eMat_Imat(PY1, LOCO);
                             }

                        }*/
                        apy_mat.col(i) = apy;
                        papy_1 = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, apy, maxiterPCG, tolPCG, LOCO);
                        papy = papy_1 - Sigma_iX * (cov * (sigma_i_xt * papy_1));
                        for(int j=0; j<=i; j++){
                                ai(i,j) = arma::dot(apy_mat.col(j), papy);
                                if(j !=i){
                                        ai(j,i) = ai(i,j);
                                }
                        }
                        ypapy(i) = arma::dot(py1, apy_mat.col(i));
                     }
                  }

                }//if(g_T_longl_mat.n_rows == 0){

        }

        //AI.print("AI");
        //YPAPY.print("YPAPY");
        arma::fmat ai_update = ai.submat(idxtau, idxtau);
        arma::fvec ypapy_update = ypapy.elem(idxtau);
        //YPAPY.print("YPAPY");

        //vector with length=q2
        trace = GetTrace_multiV_eMat(Sigma_iX, Xmat, wVec, tauVec, fixtauVec, cov, nrun, maxiterPCG, tolPCG, traceCVcutoff, LOCO);

        //YPAPY_update.print("YPAPY_update");
        //Trace.print("Trace");
        //arma::fvec PAPY_1 = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, APY, maxiterPCG, tolPCG);
        //arma::fvec PAPY = PAPY_1 - Sigma_iX * (cov1 * (Sigma_iXt * PAPY_1));
        return Rcpp::List::create(Named("YPAPY") = ypapy_update, Named("Trace") = trace,Named("PY") = py1,Named("AI") = ai_update);
}


/*
double trace_EE_P() {
  // Perform SVD of E
  //arma::mat U, V;
  //arma::vec s; // Singular values
  //arma::svd(U, s, V, E); // E = U * diagmat(s) * V.t()

  // Compute P_U = U^T * P * U implicitly
  arma::fmat P_U(g_EEt_eigenvecMat.n_cols, g_EEt_eigenvecMat.n_cols, arma::fill::zeros); // Result is 3x3
  for (size_t i = 0; i < g_EEt_eigenvecMat.n_cols; ++i) {
    // Extract column vector of U
    arma::fvec u_i = U.col(i);

    // Compute Pb using the external function
    arma::fvec Sigma_iu = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, u_i, maxiterPCG, tolPCG, LOCO);
    arma::fvec Pu = Sigma_iu - Sigma_iX * (cov1 *  (Sigma_iXt * u_i));


    // Compute u_i^T (Pb) and store in P_U(i, i)
    for (size_t j = 0; j < U.n_cols; ++j) {
      arma::vec u_j = U.col(j);
      P_U(i, j) = arma::dot(u_j, Pu);
    }
  }

  // Compute trace: sum over sigma^2 * P_U diagonal
  double trace_value = 0.0;
  for (size_t i = 0; i < g_EEt_eigenvalVec.n_elem; ++i) {
    trace_value += g_EEt_eigenvalVec(i) * P_U(i, i);
  }
  return trace_value;
}*/


// [[Rcpp::export]]
void set_exactTrace(bool t_exactTrace){
	g_exact_trace = t_exactTrace;
}

// Exact tr(P K_k) for the donor-blocked kernels of a model without GRM: K_1 = I I^T (donor intercept) and
// diag(e_j) I I^T diag(e_j) per E column (eKernel; summed when one slope variance is shared).
// Within donor d, Sigma_d = diag(tau0 / w) + U_d G U_d^T with U = [1, E], G = diag(tau1, slope taus).
// With A_d = U_d^T W_d U_d (W = w / tau0): tr(Sigma^-1 Z_a Z_a^T) = sum_d [A_d (I + G A_d)^-1]_aa, valid
// also when some taus are 0; tr(P Z_a Z_a^T) subtracts tr(M_a cov M_a^T), M_a = Z_a^T Sigma^-1 X.
arma::fvec exact_trace_multi_v_e_mat(arma::fmat& t_sigma_i_x, arma::fvec& t_w_vec, arma::fvec& t_tau_vec, arma::ivec& t_fixtau_vec, arma::fmat& t_cov1){
	if(g_is_grm || g_i_longl_mat.n_rows == 0 || g_t_longl_mat.n_rows > 0 || g_covariance_idx_mat.n_rows > 0 || t_fixtau_vec(0) == 0){
		Rcpp::stop("exactTrace needs repeated samples (I_longl) without GRM, longlCol or covariance terms, and a fixed tau0");
	}
	unsigned int n = t_w_vec.n_elem, c = g_e_mat.n_cols, k = 1 + c, D = g_i_longl_mat.n_cols;
	arma::uvec donor(n);
	for(arma::sp_fmat::const_iterator it = g_i_longl_mat.begin(); it != g_i_longl_mat.end(); ++it) donor(it.row()) = it.col();
	arma::mat u(n, k);
	u.col(0).ones();
	u.cols(1, c) = arma::conv_to<arma::mat>::from(g_e_mat);
	arma::vec w = arma::conv_to<arma::vec>::from(t_w_vec) / t_tau_vec(0);
	arma::vec g(k);
	g(0) = t_tau_vec(1);
	g.subvec(1, c) = arma::conv_to<arma::vec>::from(slope_tau_vec(t_tau_vec));

	arma::cube A(k, k, D, arma::fill::zeros);
	for(unsigned int i = 0; i < n; i++) A.slice(donor(i)) += w(i) * (u.row(i).t() * u.row(i));
	arma::vec t(k, arma::fill::zeros);
	arma::mat G = arma::diagmat(g), ik = arma::eye(k, k);
	for(unsigned int d = 0; d < D; d++) t += arma::diagvec(A.slice(d) * arma::inv(ik + G * A.slice(d)));

	arma::mat sx = arma::conv_to<arma::mat>::from(t_sigma_i_x), cv = arma::conv_to<arma::mat>::from(t_cov1);
	for(unsigned int a = 0; a < k; a++){
		arma::mat m(D, sx.n_cols, arma::fill::zeros);
		for(unsigned int i = 0; i < n; i++) m.row(donor(i)) += u(i, a) * sx.row(i);
		t(a) -= arma::accu((m * cv) % m);
	}

	arma::fvec full(g_num_kmat, arma::fill::zeros);
	full(1) = t(0);
	if(g_per_context_tau){
		for(unsigned int j = 0; j < c; j++) full(2 + j) = t(1 + j);
	}else{
		full(2) = arma::accu(t.subvec(1, c));
	}
	return full.elem(arma::find(t_fixtau_vec == 0));
}

// [[Rcpp::export]]
arma::fvec GetTrace_multiV_eMat(arma::fmat Sigma_iX, arma::fmat& Xmat, arma::fvec& wVec, arma::fvec& tauVec, arma::ivec & fixtauVec, arma::fmat& cov1,  int nrun, int maxiterPCG, float tolPCG, float traceCVcutoff, bool LOCO){

        if(g_exact_trace) return exact_trace_multi_v_e_mat(Sigma_iX, wVec, tauVec, fixtauVec, cov1);

        set_seed(200);

        int q2 = arma::sum(fixtauVec==0);
        arma::uvec idxtau = arma::find(fixtauVec==0);

        idxtau.print("idxtau");

        arma::fmat sigma_i_xt = Sigma_iX.t();
        int nnomissing = wVec.n_elem;;
        //unsigned int k = Kmat_vec.size();
        //unsigned int k1 = k + 2;
        unsigned int  k1 = g_num_kmat;
        arma::fmat temp_mat(nrun, k1);
        arma::fmat temp_mat_update(nrun, q2);
        arma::fvec temp_vec(nrun);
        arma::fvec temp_vec_double(nnomissing);
        temp_mat.zeros();
        temp_mat_update.zeros();

        arma::fvec sigma_iu;
        arma::fvec pu;
        arma::fmat au_mat(nnomissing, k1);
        arma::fvec u_vec;
        Rcpp::NumericVector u_vec0;

        int nrun_trace_start = 0;
        int nrun_trace_end = nrun;
        arma::fvec trace_cv(q2);
        trace_cv.fill(traceCVcutoff + 0.1);

        arma::uvec covariance_idx_vec;
        arma::fvec trace_cv_sub;
        arma::uvec indexsubvec =  { 1, 2 };
        if(g_covariance_idx_mat.n_cols > 0){
             covariance_idx_vec = arma::vectorise(g_covariance_idx_mat.cols(indexsubvec));
             covariance_idx_vec = covariance_idx_vec - 1;
        }
        bool is_converge = false;
        //while((traceCV > cutoff_trace) | (traceCV0 > cutoff_trace)){
        //while( arma::any(traceCV > traceCVcutoff) ){
        //
        //
        arma::fvec cross_prod1, grm_i_bvec, ibvec, tbvec, grm_t_bvec, cross_prod_grm_tg_ib, cross_prod_grm_ig_tb, v_i_bvec, v_t_bvec, cross_prod_v_tg_ib, cross_prod_v_ig_tb, cross_prod_grm_t_ib, cross_prod_grm_i_tb;
        while( !is_converge ){
                for(int i = nrun_trace_start; i < nrun_trace_end; i++){

                        u_vec0 = nb(nnomissing);
                        u_vec = as<arma::fvec>(u_vec0);
                        u_vec = u_vec*2 - 1;

                        //std::cout << "GetTrace_multiV Here 1" << std::endl;
                        sigma_iu = getPCG1ofSigmaAndVector_multiV(wVec, tauVec, u_vec, maxiterPCG, tolPCG, LOCO);
                        pu = sigma_iu - Sigma_iX * (cov1 *  (sigma_i_xt * u_vec));

                        if(fixtauVec(0) == 0)   {
                                au_mat.col(0) = u_vec;
                                temp_mat(i,0) = dot(au_mat.col(0), pu);
                        }
                        // conversion for ops with sp_mat
                     if(g_i_longl_mat.n_rows == 0 && g_t_longl_mat.n_rows == 0){
                        if(fixtauVec(1) == 0){
                                if(g_is_grm){
                                        temp_vec_double = getCrossprodMatAndKin(u_vec, LOCO);
                                }else{
                                        if(g_kmat_vec.size() > 0){
                                                temp_vec_double = 0.0+g_kmat_vec[0] * u_vec;
                                        }
                                }
                                au_mat.col(1) = temp_vec_double;
                                temp_mat(i,1) = dot(temp_vec_double, pu);
                        }

			if(fixtauVec(2)  == 0){
                                if(g_is_grm){
                                        temp_vec_double = getCrossprodMatAndKin_eMat(u_vec, LOCO);
                                }else{
                                        temp_vec_double = getCrossprodMatAndI_eMat(u_vec, LOCO);
                                }
                                au_mat.col(2) = temp_vec_double;
                                temp_mat(i,2) = dot(temp_vec_double, pu);
                        }

                   }else{
                        //Ibvec = g_I_longl_mat.t() * uVec;
                        //std::cout << "GetTrace_multiV Here 2" << std::endl;
                        if(g_is_grm){
                        	ibvec = g_i_longl_mat_t * u_vec;
                                grm_i_bvec = getCrossprodMatAndKin(ibvec, LOCO);
                        }
			//else{
                        //        GRM_I_bvec = Ibvec;
                        //}
                           if(g_is_grm){
                                if(fixtauVec(1) == 0)   {
                                        temp_vec_double = g_i_longl_mat * grm_i_bvec;
                                        au_mat.col(1) = temp_vec_double;
                                        temp_mat(i,1) = dot(temp_vec_double, pu);
                                }


                                if(fixtauVec(2) == 0) {
                                        temp_vec_double = getCrossprodMatAndKin_eMat_Imat(u_vec, LOCO);
                                        //temp_vec_double = getCrossprodMatAndKin(uVec, LOCO);
                                        au_mat.col(2) = temp_vec_double;
                                        temp_mat(i,2) = dot(temp_vec_double, pu);
                                }

                           }else{

                                if(fixtauVec(1) == 0){
                        		//Ibvec = g_I_longl_mat_t * uVec;
                                        //temp_vec_double = g_I_longl_mat * Ibvec;
					temp_vec_double = getprodImatImattbVec(u_vec); 
                                        au_mat.col(1) = temp_vec_double;
                                        temp_mat(i,1) = dot(temp_vec_double, pu);
                                }
				if(g_per_context_tau){
                                        for(unsigned int c = 2; c < k1; c++){
                                                if(fixtauVec(c) == 0){
                                                        temp_vec_double = e_kernel(u_vec, c - 2);
                                                        au_mat.col(c) = temp_vec_double;
                                                        temp_mat(i,c) = dot(temp_vec_double, pu);
                                                }
                                        }
                                }else if(fixtauVec(2) == 0)   {
                                        temp_vec_double = getCrossprodMatAndI_eMat_Imat(u_vec, LOCO);
                                        //temp_vec_double = g_I_longl_mat * Ibvec;
                                        au_mat.col(2) = temp_vec_double;
                                        temp_mat(i,2) = dot(temp_vec_double, pu);
                                }



                           }

                }




                        u_vec.clear();
                        pu.clear();
                        sigma_iu.clear();

       } // end for i
                temp_mat_update = temp_mat.cols(idxtau);

                std::cout << "dim temp_mat_update" << temp_mat_update.n_rows << " " << temp_mat_update.n_cols << std::endl;;
                // update trace cv vector
                for(int k=0; k<q2; k++){
                        temp_vec = temp_mat_update.col(k);
                        trace_cv(k) = calCV(temp_vec);
                }

                if(g_covariance_idx_mat.n_cols > 0){
                        trace_cv_sub = trace_cv.elem(covariance_idx_vec);
                        if(arma::any(trace_cv > traceCVcutoff)){
                                is_converge = false;
                        }else{
                                is_converge = true;
                        }
                }else{
                        if( arma::any(trace_cv > traceCVcutoff) ){
                                is_converge = false;
                        }else{
                                is_converge = true;
                        }
                }



                if( !is_converge){
                        nrun_trace_start = nrun_trace_end;
                        nrun_trace_end = nrun_trace_end + 10;
                        temp_mat.resize(nrun_trace_end,k1);
                        temp_mat_update.resize(nrun_trace_end,q2);
                        Rcout << "CV for trace random estimator using "<< nrun_trace_start << " runs is " << trace_cv <<  " > " << traceCVcutoff << std::endl;
                        Rcout << "try " << nrun_trace_end << "runs" << std::endl;
                } // end if arma::any(traceCV > traceCVcutoff)

        } // end while  arma::any(traceCV > traceCVcutoff)
        au_mat.clear();
        pu.clear();
        sigma_iu.clear();
        u_vec.clear();
        temp_vec.clear();

	arma::fvec tra_vec = arma::mean(temp_mat_update, 0).t();
	tra_vec.print("traVec");
        temp_mat.clear();
        temp_mat_update.clear();
        return(tra_vec);
}

// [[Rcpp::export]]
void set_g_omp_num_threads(unsigned int t_omp_num_threads){
g_omp_num_threads = t_omp_num_threads;
}

// [[Rcpp::export]]
arma::fvec getprodImatImattbVec(arma::fvec & bVec){
	auto n = g_i_start_indices.n_elem - 1;
	arma::fvec result_vec(bVec.n_elem, arma::fill::zeros);
	const float* b_ptr = bVec.memptr();
	float* r_ptr = result_vec.memptr();

#ifdef _OPENMP
	omp_set_num_threads(g_omp_num_threads);
	#pragma omp parallel for schedule(static)
#endif
	for(size_t j = 0; j < n; j++) {
		size_t start = g_i_start_indices[j];
		size_t end = g_i_start_indices[j + 1];
		float sum = 0;
		for(size_t k = start; k < end; k++) {
			sum += b_ptr[k];
		}
		for(size_t k = start; k < end; k++) {
			r_ptr[k] = sum;
		}
	}
	return(result_vec);
}
