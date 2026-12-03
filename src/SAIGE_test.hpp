
#ifndef SAIGE_HPP
#define SAIGE_HPP

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

#include "approxfun.hpp"

namespace saige{

class SAIGEClass
{
    private:
      arma::mat m_xvx;
      arma::mat m_xvx_inv_xv;
      arma::mat m_x;
      arma::mat m_sigma_i_xx_sigma_i_x;
      arma::vec m_res;
      arma::vec m_res_sample;
      arma::vec m_resout;
      arma::vec m_mu;
      arma::vec m_mu_sample;
      arma::vec  m_s_a;
      std::string m_trait_type; 
      std::string m_impute_method;

    public:
      std::vector<uint32_t> m_condition_geno_index;
      arma::vec m_mu2;
      arma::vec m_mu2_sample;
      arma::vec m_tauvec;
      int m_tauvec_each_length;
      arma::vec m_var_weightsvec; 
      arma::mat m_xxvx_inv;
      arma::mat m_xv;
      int m_n, m_p, m_p_gxe, m_n_gxe; //MAIN Dimensions: sample size, number of covariates
		
      unsigned int m_itrait, m_startip, m_startin, m_startic, m_endip, m_endin, m_endic, m_startip_gxe, m_endip_gxe, m_startin_gxe, m_endin_gxe;

      double m_var_ratio_val;
      arma::vec m_var_ratio_sparse;
      arma::vec m_var_ratio_null;
      arma::vec m_var_ratio_null_sample;
      arma::vec m_var_ratio_null_no_xadj;
      arma::vec m_var_ratio_null_eg;
      arma::vec m_var_ratio_sparse_eg;
      arma::vec m_y;
      bool m_is_output_af_in_case_ctrl;
      bool m_is_output_nin_case_ctrl;
      bool m_is_output_het_hom_countsin_case_ctrl;
      std::vector<std::string> m_trait_type_vec; 
      arma::uvec m_case_indices;
      arma::uvec m_ctrl_indices;
      arma::uvec m_case_hom_indices;
      arma::uvec m_case_het_indices;
      arma::uvec m_ctrl_hom_indices;
      arma::uvec m_ctrl_het_indices;
      int m_n_case;
      int m_n_ctrl;
      //arma::sp_mat m_SigmaMat_sp;
      bool m_flag_sparse_grm;
      bool m_flag_sparse_grm_cur;
      bool m_is_fast_test;
      bool m_isnoadj_cov;      
      bool m_is_emp_spa;

      double m_pval_cutoff_for_fast_test;
      double m_spa_cutoff;
      arma::umat m_location_mat;
      arma::vec m_value_vec;
      int m_dim_num;	
      arma::vec m_cate_var_ratio_min_mac_vec_exclude; 
      arma::vec m_cate_var_ratio_max_mac_vec_include;
      arma::mat m_p2_mat_cond;
      int m_num_marker_cond;
      arma::mat m_var_inv_mat_cond;
      arma::mat m_var_mat_cond;
      arma::vec m_tstat_cond;
      //arma::vec m_G2_Weight_cond;
      arma::mat m_g2_weight_cond;
      arma::vec m_maf_cond;
      double  m_qsum_cond;
     arma::vec  m_qsum_cond_vec;
     arma::mat  m_qsum_cond_mat;
      arma::vec m_gsum_cond;
      arma::mat m_gsum_cond_mat;
      arma::vec m_p_cond;
      arma::vec m_scalefactor_g2_cond;
      arma::mat m_scalefactor_g2_cond_mat;
      arma::mat m_var_inv_mat_cond_scaled_weighted;
      //arma::mat m_VarInvMat_cond_region_binary;
      bool m_is_condition;
      bool m_is_firth_beta = false;
      double m_p_cutoff_for_firth = 0;
     arma::vec  m_offset;	
      bool m_is_var_psadj;

     int m_number_of_traits;
      arma::vec m_sigmainv_g_no_v;	
      arma::sp_mat m_sigma_mat_sp;
      arma::sp_mat m_i_longl_mat;
      arma::sp_mat m_t_longl_mat;
      arma::uvec m_i_longl_vec;
      arma::vec m_t_longl_vec;
      double m_tau_val_sp;	
      //arma::m_var2m;
  ////////////////////// -------------------- functions ---------------------------------- //////////////////////

      approxfun::ApproxfunClass m_k_0_emp;
      approxfun::ApproxfunClass m_k_1_emp;
      approxfun::ApproxfunClass m_k_2_emp;
      arma::mat m_cumul;
      double m_var_resid;


arma::mat m_xv_gxe_mt;
   arma::mat m_x_gxe_mt;
        arma::mat m_xvx_inv_xv_gxe_mt;
        arma::mat m_xvx_gxe_mt;
arma::mat m_s_a_gxe_mt;
arma::mat m_xxvx_inv_gxe_mt;
arma::mat m_y_gxe_mt;
arma::mat m_res_gxe_mt;
arma::mat m_mu2_gxe_mt;
arma::mat m_mu_gxe_mt;
arma::mat m_var_weights_gxe_mt;

// Model-based conditioning of the GxE score on the marginal G score.
// Var(T_G), Cov(T_GE, T_G), Var(T_GE) are computed as u' P v with
// P = Sigma^-1 - Sigma^-1 X (X' Sigma^-1 X)^-1 X' Sigma^-1 and the null-model
// Sigma_d = tau0 W_d^-1 + tau1 11' + tau2 E_d E_d' (donor-block-diagonal, no GRM),
// so Sigma^-1 v has a closed form (per-donor Woodbury) instead of the
// sqrt(VR_eg * VR_g) variance-ratio approximation of the cross term.
bool m_gxe_modelcond = false;
bool m_gxe_donorcond = false;
arma::mat m_x_cell_gxe_mt;   // cell-level fixed-effect design, traits stacked by rows (like m_XXVX_inv_gxe_mt)
arma::mat m_w_gxe_mt;        // cell-level working weights of the null model, one column per trait
struct GxECondCache {
	bool m_valid = false;
	double m_tau0 = 1, m_tau1 = 0, m_tau2 = 0;
	unsigned int m_q = 1;      // 1 (intercept) + number of random-slope contexts
	arma::mat m_z;             // N x q: [1, E]
	arma::vec m_wt;            // W / tau0
	arma::cube m_h;            // q x q x n_donors: T^1/2 (I + T^1/2 Z_d' Wt_d Z_d T^1/2)^-1 T^1/2
	arma::mat m_si_x;           // Sigma^-1 X  (N x p)
	arma::mat m_x_si_x_inv;      // (X' Sigma^-1 X)^-1  (p x p)

	// Donor-level sufficient statistics for the exact-conditioning engine.
	// Dimensions use D donors, K contexts and p nuisance covariates.
	bool m_donor_valid = false;
	unsigned int m_ne = 0;
	arma::vec m_info_11_d;       // D: 1' Sigma_d^-1 1
	arma::mat m_info_1c_d;       // D x K: 1' Sigma_d^-1 c_k
	arma::mat m_info_cc_d;       // D x K: c_k' Sigma_d^-1 c_k
	arma::mat m_proj_1_d;        // p x D: X_d' Sigma_d^-1 1
	arma::cube m_proj_c_d;       // p x D x K: X_d' Sigma_d^-1 c_k
	arma::vec m_score_1_d;       // D: sum residual score weights
	arma::mat m_score_c_d;       // D x K: sum residual score weights * c_k
	arma::mat m_adj_1_d;         // p x D: X'V contribution for donor-level 1
	arma::cube m_adj_c_d;        // p x D x K: X'V contribution for c_k
	arma::mat m_residual_adj_d;  // p x D: donor sum of residual * X(X'VX)^-1 rows
	arma::vec m_residual_adj_total; // p: sum of residual_adj_d over donors
};
std::vector<GxECondCache> m_gxe_cache;
arma::vec m_gxe_gtilde_g;    // X-adjusted cell-level G of the current marker
arma::vec m_gxe_si_g;         // Sigma^-1 gtilde_G
arma::vec m_gxe_a_g;          // X' Sigma^-1 gtilde_G
double m_gxe_i11 = 0;        // gtilde_G' P gtilde_G
double m_gxe_tg = 0;         // marginal G score, cell level
arma::vec m_gxe_donor_g;      // raw donor dosage for the current marker
arma::vec m_gxe_alpha_g;       // nuisance adjustment coefficient for donor G

bool m_is_gxe;

arma::mat    m_xvx_mt;
arma::mat    m_xv_mt;
arma::mat    m_xxvx_inv_mt;
arma::mat    m_xvx_inv_xv_mt;
arma::mat    m_sigma_i_xx_sigma_i_x_mt;
arma::mat    m_x_mt;
arma::mat    m_s_a_mt;
arma::mat    m_res_mt;
arma::mat    m_resout_mt;
arma::mat    m_mu2_mt;
arma::mat    m_mu_mt;
arma::mat    m_var_ratio_sparse_mt;
arma::mat    m_var_ratio_null_mt;
arma::mat    m_var_ratio_null_sample_mt;
arma::mat    m_var_ratio_null_no_xadj_mt;
arma::mat    m_var_ratio_null_eg_mt;
arma::mat    m_var_ratio_sparse_eg_mt;
arma::mat    m_tauvec_mt;
arma::mat    m_var_weightsvec_mt;
arma::mat    m_y_mt;
arma::mat    m_offset_mt;
std::vector<std::ofstream> m_out_file_single_vec;

    SAIGEClass(
        arma::mat & t_xvx,
        arma::mat & t_xxvx_inv,
        arma::mat & t_xv,
        arma::mat & t_xvx_inv_xv,
        arma::mat & t_sigma_i_xx_sigma_i_x,
        arma::mat & t_x,
        arma::mat &  t_s_a,
        arma::mat & t_res,
        arma::mat & t_mu2,
        arma::mat & t_mu,
        arma::mat & t_var_ratio_sparse,
        arma::mat & t_var_ratio_null,
        arma::mat & t_var_ratio_null_sample,
        arma::mat & t_var_ratio_null_no_xadj,
        arma::mat & t_var_ratio_null_eg,
        arma::mat & t_var_ratio_sparse_eg,
        arma::vec & t_cate_var_ratio_min_mac_vec_exclude,
        arma::vec & t_cate_var_ratio_max_mac_vec_include,
        double t_spa_cutoff,
        arma::mat & t_tauvec,
        arma::mat & t_var_weightsvec,
        std::vector<std::string> & t_trait_type,
        arma::mat & t_y,
        std::string t_impute_method,
        bool t_flag_sparse_grm,
        bool t_isnoadj_cov,
        double t_pval_cutoff_for_fast_test,
        bool t_is_condition,
        std::vector<uint32_t> & t_condition_geno_index,
        bool t_is_firth_beta,
        double t_p_cutoff_for_firth,
        arma::mat & t_offset,
        arma::mat & t_resout,
        arma::sp_mat & t_sigma_mat_sp,
        float t_tau_val_sp,
         arma::sp_mat & t_ilongmat,
        arma::vec & t_i_longl_vec,
        arma::sp_mat & t_tlongmat,
        arma::vec & t_t_longl_vec,
        bool t_is_emp_spa,
        arma::mat & t_cumul,
	  bool t_is_gxe,
	  arma::mat &  t_xv_gxe,

        arma::mat &  t_x_gxe,
        arma::mat &  t_xvx_inv_xv_gxe,
        arma::mat &  t_xvx_gxe,
	arma::mat & t_s_a_gxe,
        arma::mat & t_xxvx_inv_gxe,
        arma::mat & t_y_gxe,
        arma::mat & t_res_gxe,
        arma::mat & t_mu2_gxe,
        arma::mat & t_mu_gxe,
        arma::mat & t_var_weights_gxe);


   void set_seed(unsigned int t_seed);

   void score_test(arma::vec & t_g_vec,
                     double& t_beta,
                     double& t_se_beta,
                     std::string& t_pval_str,
                     double t_alt_freq,
                     double &t_tstat,
                     double &t_var1,
                     double &t_var2,
                     arma::vec & t_gtilde,
                     arma::vec & t_p2_vec,
		     double& t_gy,
                     bool t_is_region,
		     arma::uvec & t_index_for_non_zero,
		     double & t_pval);

    void score_test_fast(arma::vec & t_g_vec,
                     arma::uvec & t_index_for_non_zero,
                     double& t_beta,
                     double& t_se_beta,
                     std::string& t_pval_str,
                     double t_alt_freq,
                     double &t_tstat,
                     double &t_var1,
                     double &t_var2,
		     double & t_pval);

    void score_test_fast_noadj_cov(arma::vec & t_g_vec,
                     arma::uvec & t_index_for_non_zero,
                     double& t_beta,
                     double& t_se_beta,
                     std::string& t_pval_str,
                     double t_alt_freq,
                     double &t_tstat,
                     double &t_var1,
                     double &t_var2);	

     void set_flag_sparse_grm_cur(bool t_flag_sparse_grm_cur);

     void get_mu(arma::vec & t_mu);

     void get_adj_g(arma::vec & t_g_vec, arma::vec & t_g);
     void get_adj_g_fast(arma::vec & t_g_vec, arma::vec & t_g,  arma::uvec & t_i_index);

     void get_marker_pval(arma::vec & t_g_vec,
			        arma::uvec & t_i_index,
                               arma::uvec & t_i_index_com_vec,
                               double& t_beta,
                               double& t_se_beta,
                               double& t_pval,
                               double& t_pval_no_spa,
                               double t_alt_freq,
                               double& t_tstat,
				double& t_gy,
                               double& t_var1,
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
                                arma::rowvec & t_g1tilde_p_g2tilde,
				 bool & t_is_firth,
                                bool & t_is_firth_converge, 
				bool t_is_er, 
				bool t_isnoadj_cov,
				bool t_is_sparse_grm);


    void getindices(arma::uvec & t_case_indices,
      arma::uvec & t_ctrl_indices);


    void setup_sparse_mat(int t_r, arma::umat & t_location_matin_r, arma::vec & t_value_vecin_r);

    arma::sp_mat gen_sp_sigma_mat();


    bool assign_variance_ratio(double t_mac, bool t_is_sparse_for_vr, bool t_isno_xadj);

    void assign_single_variance_ratio(bool t_is_sparse_for_vr, bool t_isno_xadj);


    void assign_single_variance_ratio_withinput(double t_var_ratio_val);


    void assign_condition_factors(
      arma::mat & t_p2_mat_cond,
      arma::mat & t_var_inv_mat_cond,
            arma::mat & t_var_mat_cond,
      arma::vec & t_tstat_cond,
       arma::mat & t_g2_weight_cond,
      arma::vec & t_maf_cond,
        arma::mat & t_qsum_cond,
	arma::mat & t_gsum_cond,
      arma::vec & t_p_cond);

     void assign_condition_factors_scalefactor(
        arma::vec & t_scalefactor_g2_cond);	


     void assign_condition_factors_scalefactor_multi_trait(
        arma::mat & t_scalefactor_g2_cond
	                );

    void extract_xv_xxvx_inv(arma::mat & t_xv, arma::mat & t_xxvx_inv);

    void fast_logistf_fit_simple(arma::mat & t_x,
                arma::vec & t_y,
                arma::vec & t_offset,
                bool t_firth,
        arma::vec t_init,
        int t_maxit,
        int t_maxstep,
        int t_maxhs,
        double t_lconv,
        double t_gconv,
        double t_xconv,
        double & t_beta_g,
        double & t_sebeta_g,
	bool & t_isfirthconverge);	

     arma::vec get_sigma_g_v(arma::vec & t_b_vec, int t_maxiter_pcg, double t_tol_pcg);
     arma::vec get_pcg1_of_sigma_and_vector_v(arma::vec & t_b_vec, int t_maxiter_pcg, double t_tol_pcg);

     arma::vec get_crossprod_v(arma::vec& t_b_vec);

     arma::vec get_diag_of_sigma_v();

     double emp_spa_k_0(double t_t,
             int t_n0,
             double t_adj_g0,
             arma::vec & t_adj_g1); 	


     double emp_spa_k_1(double t_t,
             int t_n0,
             double t_adj_g0,
             arma::vec & t_adj_g1,        // adjusted Genotype
             double t_q2);


     double emp_spa_k_2(double t_t,
             int t_n0,
             double t_adj_g0,
             arma::vec & t_adj_g1);


     Rcpp::List emp_spa_fastgetroot_k1(double t_init_x,
                            int t_n0,
                            double t_adj_g0,
                            arma::vec & t_adj_g1,        // adjusted Genotype
                            double t_q2);

     double emp_spa_get_prob_spa(double t_adj_g0,
                     arma::vec & t_adj_g1,
                     int t_n0,
                     double t_q2,
                     bool t_lower_tail);


     double emp_spa_get_marker_pval(arma::vec & t_g,
                       double t_tstat,
		       double t_g_alt_freq_new,
                       int t_g_n);

    arma::vec assign_variance_ratioi_multi(arma::vec & t_mac_vec, bool t_is_sparse_for_vr, bool t_isno_xadj);

     void get_marker_pval_multi(arma::mat & t_g_mat_center,
			      arma::vec & t_maf_vec,
			      arma::vec & t_mac_vec,
                               std::vector <double> & t_beta,
                               std::vector <double> & t_se_beta,
                               std::vector <double> & t_pval,
                               std::vector <double> & t_pval_no_spa,
                               std::vector <double> & t_tstat,
                               std::vector <double> & t_var1,
                               std::vector <std::string> & t_pval_str_vec);

     void score_test_fast_noadj_cov_multi(arma::mat & t_g_mat,
                     arma::vec & t_maf_vec,
                     arma::vec & t_beta,
                     arma::vec & t_se_beta,
                     std::vector <std::string> & t_pval_str,
                     arma::vec &t_tstat,
                     arma::vec &t_var1,
                     arma::vec &t_var2,
                     arma::vec & t_pval_noadj_vec,
                     arma::vec & t_var_ratio_multi_vec);
	void score_test_fast_noadj_cov_multi_trait(arma::vec & t_g_vec,
                     arma::uvec & t_index_for_non_zero,
                     double& t_beta,
                     double& t_se_beta,
                     std::string& t_pval_str,
                     double t_alt_freq,
                     double &t_tstat,
                     double &t_var1,
                     double &t_var2);

     void get_adj_g_fast_multi(arma::mat & t_g_mat, arma::mat & t_g_mat_tilde);


     void score_test_multi(arma::mat & t_g_mat_tilde,
                     arma::vec & t_beta_vec,
                     arma::vec & t_se_beta_vec,
                     std::vector <std::string> & t_pval_str_vec,
                     arma::vec & t_pval_vec,
                     arma::vec & t_tstat_vec,
                     arma::vec & t_var1_vec,
                     arma::vec & t_var2_vec,
                     arma::mat & t_p2_mat,
                     arma::vec & t_gy_vec,
                     arma::vec & t_var_ratio_vec,
                     bool t_is_region);

     void assign_for_trait_i(unsigned int t_itrait);
     void assign_for_trait_i_2(unsigned int t_itrait);
     void assign_for_itrait(unsigned int t_itrait);
     void assign_for_itrait_binaryindices(unsigned int t_itrait);
     void assign_condition_factors_scalefactor_multi_trait( arma::mat & t_scalefactor_g2_cond,
             unsigned int t_oml);


void get_marker_pval_gxe(arma::vec & t_g_vec,
                               arma::uvec & t_i_index,
                               arma::uvec & t_i_index_com_vec,
                               double& t_beta,
                               double& t_se_beta,
                               double& t_pval,
                               double& t_pval_no_spa,
                               double t_alt_freq,
                               double& t_tstat,
                               double& t_gy,
                               double& t_var1,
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
                                arma::rowvec & t_g1tilde_p_g2tilde,
                                bool & t_is_firth,
                                bool & t_is_firth_converge,
                                bool t_is_er,
                                bool t_isnoadj_cov,
                                bool t_is_sparse_grm,
				bool t_issw_v);

void get_adj_g_fast_gxe(arma::vec & t_g_vec, arma::vec & t_g, arma::uvec & t_i_index);

void score_test_gxe(arma::vec & t_g_vec,
                     double& t_beta,
                     double& t_se_beta,
                     std::string& t_pval_str,
                     double t_alt_freq,
                     double &t_tstat,
                     double &t_var1,
                     double &t_var2,
                     arma::vec & t_gtilde,
                     arma::vec & t_p2_vec,
                     double& t_gy,
                     bool t_is_region,
                     arma::uvec & t_index_for_non_zero,
                     double & t_pval);


void score_test_fast_gxe(arma::vec & t_g_vec,
                     arma::uvec & t_index_for_non_zero,
                     double& t_beta,
                     double& t_se_beta,
                     std::string& t_pval_str,
                     double t_alt_freq,
                     double &t_tstat,
                     double &t_var1,
                     double &t_var2,
                     double & t_pval);


void assign_single_variance_ratio(bool t_is_sparse_for_vr, bool t_isno_xadj, bool t_issample);
bool assign_variance_ratio(double t_mac, bool t_is_sparse_for_vr, bool t_isno_xadj, bool t_issample);

void set_gxe_modelcond(arma::mat & t_x_cell_gxe, arma::mat & t_w_gxe, bool t_enable, bool t_donor_engine);
void build_gxe_cache(const arma::mat & t_emat, unsigned int t_ne);
arma::vec gxe_sigma_inv(const arma::vec & t_v);
void prepare_gxe_cond_g(arma::vec & t_gtilde_g, const arma::mat & t_emat, unsigned int t_ne);
void prepare_gxe_cond_g_donor(const arma::vec & t_donor_g, const arma::mat & t_emat, unsigned int t_ne);
void get_marker_pval_gxe_donor(unsigned int t_context_index,
                             bool t_issw_v,
                             double& t_beta_c,
                             double& t_se_beta_c,
                             double& t_pval_c,
                             double& t_pval_no_spa_c,
                             double& t_tstat_c,
                             double& t_var_t_c,
                             arma::rowvec & t_g1tilde_p_g2tilde);
};
}
#endif
