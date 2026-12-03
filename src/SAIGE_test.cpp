#define ARMA_USE_SUPERLU 1

// [[Rcpp::depends(BH)]]

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>



#include "SAIGE_test.hpp"
#include "SPA.hpp"
#include "UTIL.hpp"
#include "approxfun.hpp"
#include <thread>         // std::this_thread::sleep_for
#include <chrono>         // std::chrono::seconds
#include <boost/iostreams/filter/zstd.hpp>
#include <boost/date_time.hpp>
#include <boost/math/distributions/normal.hpp>
#include <boost/math/distributions/chi_squared.hpp>
#include <R.h>
#include <Rmath.h>



namespace saige {

SAIGEClass::SAIGEClass(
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
        arma::mat & t_var_weights_gxe){


m_is_gxe = t_is_gxe;
    m_y_mt = t_y;
    m_xv_mt = t_xv;
    m_xxvx_inv_mt = t_xxvx_inv;
    m_xvx_mt = t_xvx;

    m_xvx_inv_xv_mt = t_xvx_inv_xv;
    m_sigma_i_xx_sigma_i_x_mt = t_sigma_i_xx_sigma_i_x;
    m_is_var_psadj = false;
    m_x_mt = t_x;
    m_s_a_mt = t_s_a;
    m_res_mt = t_res;
    m_resout_mt = t_resout;
    m_mu2_mt = t_mu2 % t_var_weightsvec;
    m_mu_mt = t_mu;
    m_var_ratio_sparse_mt = t_var_ratio_sparse;
    m_var_ratio_null_mt = t_var_ratio_null;
    m_var_ratio_null_sample_mt = t_var_ratio_null_sample;
    m_var_ratio_null_no_xadj_mt = t_var_ratio_null_no_xadj;
    m_var_ratio_null_eg_mt = t_var_ratio_null_eg;
    m_var_ratio_sparse_eg_mt = t_var_ratio_sparse_eg;
    m_tauvec_mt = t_tauvec;
    m_var_weightsvec_mt = t_var_weightsvec;
    
    
    m_number_of_traits = t_ilongmat.n_rows;
    m_n = m_res_mt.n_rows;
    m_tauvec_each_length = t_tauvec.n_rows;

/*
    if(m_Sigma_iXXSigma_iX.n_cols == 1 && m_Sigma_iXXSigma_iX.n_rows == 1){
	m_isVarPsadj = false;
    }else{
	m_isVarPsadj = true;
    }
*/


    m_cate_var_ratio_min_mac_vec_exclude = t_cate_var_ratio_min_mac_vec_exclude;
    m_cate_var_ratio_max_mac_vec_include = t_cate_var_ratio_max_mac_vec_include;
    m_trait_type_vec = t_trait_type;

    //m_case_indices = arma::find(m_y == 1);
    //m_ctrl_indices = arma::find(m_y == 0);
    m_p = t_x.n_cols;
    m_spa_cutoff = t_spa_cutoff;
    m_impute_method =  t_impute_method;
    m_is_condition = t_is_condition;
    m_condition_geno_index = t_condition_geno_index;
    if(m_is_condition){	
	        m_num_marker_cond = t_condition_geno_index.size();      
    }else{
		m_num_marker_cond = 0;
    }	    
    //m_p = t_X.nrow();

    if(m_trait_type_vec.at(0) == "binary"){  // m_trait_type is set per trait later, by assign_for_itrait
      //if(m_isOutputAFinCaseCtrl){
      if(m_y_mt.n_cols == 1){
        m_case_indices = arma::find(m_y_mt.col(0) == 1);
        m_ctrl_indices = arma::find(m_y_mt.col(0) == 0);
	m_n_case = m_case_indices.n_elem;
	m_n_ctrl = m_ctrl_indices.n_elem;
      } 	
	m_is_firth_beta = t_is_firth_beta;
	m_p_cutoff_for_firth = t_p_cutoff_for_firth;
    }
    m_offset_mt = t_offset;
    //m_dimNum = t_dimNum;
    m_flag_sparse_grm = t_flag_sparse_grm;
    //m_isFastTest = t_isFastTest;
    m_isnoadj_cov = t_isnoadj_cov;
    m_pval_cutoff_for_fast_test = t_pval_cutoff_for_fast_test;
    //if(m_dimNum != 0){
    //	m_locationMat = t_locationMat;
    //	m_valueVec = t_valueVec;
    //}
    //
    //if(t_SigmaMat_sp.n_rows > 2){
	//std::cout << "here m_SigmaMat_sp" << std::endl;
	m_sigma_mat_sp = t_sigma_mat_sp;
    //}	   
   m_tau_val_sp = t_tau_val_sp;
   m_i_longl_mat = t_ilongmat;
   arma::uvec t_i_longl_vec_new = arma::conv_to< arma::uvec >::from(t_i_longl_vec);
   m_i_longl_vec = t_i_longl_vec_new;
   m_t_longl_mat = t_tlongmat;
   m_t_longl_vec = t_t_longl_vec;
   //m_res_sample = (g_I_longl_mat.t()) * m_res;
   //m_mu2_sample = (g_I_longl_mat.t()) * m_mu2;
   //m_mu_sample = (g_I_longl_mat.t()) * m_mu;
   m_is_emp_spa = false;
   if(t_is_emp_spa){
      m_k_0_emp.set_approx_fun(t_cumul.col(0), t_cumul.col(1));
      m_k_1_emp.set_approx_fun(t_cumul.col(0), t_cumul.col(2));
      m_k_2_emp.set_approx_fun(t_cumul.col(0), t_cumul.col(3));
      m_is_emp_spa = t_is_emp_spa;
      m_cumul = t_cumul;
      m_var_resid = arma::var(m_res);
   }
      m_x_gxe_mt = t_x_gxe;
      m_xvx_inv_xv_gxe_mt = t_xvx_inv_xv_gxe;
      m_xvx_gxe_mt = t_xvx_gxe;
      m_s_a_gxe_mt = t_s_a_gxe;
      m_xv_gxe_mt = t_xv_gxe;
      m_xxvx_inv_gxe_mt = t_xxvx_inv_gxe;
      m_y_gxe_mt = t_y_gxe;
      m_res_gxe_mt = t_res_gxe;
      m_mu2_gxe_mt = t_mu2_gxe;
      m_mu_gxe_mt = t_mu_gxe;
      m_var_weights_gxe_mt = t_var_weights_gxe;
}    


// http://thecoatlessprofessor.com/programming/set_rs_seed_in_rcpp_sequential_case/
void SAIGEClass::set_seed(unsigned int t_seed){
  Rcpp::Environment base_env("package:base");
  Rcpp::Function set_seed_r = base_env["set.seed"];
  set_seed_r(t_seed);
}

void SAIGEClass::score_test(arma::vec & t_g_vec,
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
		     double & t_pval){
    arma::vec sm, var2m;
    double s, var2;
    //t_GVec.print("t_GVec");
    //t_gtilde.print("t_gtilde before");
    get_adj_g_fast(t_g_vec, t_gtilde, t_index_for_non_zero);
    //t_gtilde.print("t_gtilde after");
    //getadjG(t_GVec, t_gtilde);


    if(t_is_region && m_trait_type == "binary"){
      t_gy = dot(t_gtilde, m_y_mt.col(m_itrait));
    }
    
    s = dot(t_gtilde, m_res_mt.col(m_itrait) % m_var_weightsvec_mt.col(m_itrait));
     
    //std::cout << "S " << S << std::endl;

    s = s/m_tauvec_mt(0,m_itrait); 

    double var_ratio_val_var2 = m_var_ratio_val;

   if(!m_flag_sparse_grm_cur){
      t_p2_vec = t_gtilde % (m_mu2_mt.col(m_itrait)) *(m_tauvec_mt(0,m_itrait)); 
      //t_P2Vec = t_gtilde % m_mu2; 
      var2m = dot(t_p2_vec, t_gtilde);
    }else{
      if(m_sigma_mat_sp.n_rows > 2){	
      //t_P2Vec = arma::spsolve(m_SigmaMat_sp, t_gtilde);
      //std::cout << "m_startin " << m_startin << " m_endin " << m_endin << std::endl;
      //arma::sp_mat m_SigmaMat_sp_firstcol = m_SigmaMat_sp.cols(m_startin, m_endin);
      //m_SigmaMat_sp_firstcol.print("m_SigmaMat_sp_firstcol");
      //t_gtilde.print("t_gtilde");
      t_p2_vec = (m_sigma_mat_sp.cols(m_startin, m_endin)) * t_gtilde;

      var2m = dot(t_p2_vec, t_gtilde);
      //std::cout << "m_isVarPsadj " << m_isVarPsadj << std::endl;

      if(m_is_var_psadj){
	var_ratio_val_var2 = 1;     
	var2m = var2m - t_gtilde.t() * m_sigma_i_xx_sigma_i_x * m_x.t() * t_p2_vec;	
      }
     }else{
	//t_P2Vec = m_sigmainvG_noV;
      //std::cout << t_gtilde.n_elem <<  std::endl;
      //#Sigma_iGE = getSigma_G_multiV(W, tauVecNew, GE_tilde, maxiterPCG, tolPCG, LOCO=FALSE)
      t_p2_vec = get_sigma_g_v(t_gtilde, 500, 1e-5);
      var2m = dot(t_p2_vec, t_gtilde);
      if(m_is_var_psadj){
	var_ratio_val_var2 = 1;      
	var2m = var2m - t_gtilde.t() * m_sigma_i_xx_sigma_i_x * m_x.t() * t_p2_vec;	
      }
     }
    }

    var2 = var2m(0,0);
    //std::cout << "var2 " << var2 << std::endl;
    //std::cout << "m_varRatioVal " << m_varRatioVal << std::endl;
    //double var1 = var2 * m_varRatioVal;
    double var1 = var2 * var_ratio_val_var2;
    //std::cout << "var1 " << var1 << std::endl;
    double stat = s*s/var1;
    //double t_pval;
    //std::cout << "S " << S << std::endl;    
    //std::cout << "var1 " << var1 << std::endl;    

    //if (var1 <= std::pow(std::numeric_limits<double>::min(), 2)){
    if (var1 <= std::numeric_limits<double>::min()){
        t_pval = 1;
    }else{
        boost::math::chi_squared chisq_dist(1);
        t_pval = boost::math::cdf(complement(chisq_dist, stat));
    }

    char p_value_buf[100];
    if (t_pval != 0)
        sprintf(p_value_buf, "%.6E", t_pval);
    else {
        double log10p = log10(2.0) - M_LOG10E*stat/2 - 0.5*log10(stat*2*M_PI);
        int exponent = floor(log10p);
        double fraction = pow(10.0, log10p - exponent);
        if (fraction >= 9.95) {
          fraction = 1;
           exponent++;
         }
        sprintf(p_value_buf, "%.1fE%d", fraction, exponent);
    }
    std::string buff_as_std_str = p_value_buf;
    t_pval_str = buff_as_std_str;
    t_beta = s/var1;
    t_se_beta = fabs(t_beta) / sqrt(fabs(stat));
    t_tstat = s;
    t_var1 = var1;
    t_var2 = var2;
}


void SAIGEClass::score_test_fast(arma::vec & t_g_vec,
                     arma::uvec & t_index_for_non_zero,
                     double& t_beta,
                     double& t_se_beta,
                     std::string& t_pval_str,
                     double t_alt_freq,
                     double &t_tstat,
                     double &t_var1,
                     double &t_var2, 
		     double & t_pval){

    arma::vec g1 = t_g_vec.elem(t_index_for_non_zero);

    arma::vec m_var_weightsvec_new = m_var_weightsvec.elem(t_index_for_non_zero);

    arma::mat x1 = m_x.rows(t_index_for_non_zero);
    arma::mat a1 = m_xvx_inv_xv.rows(t_index_for_non_zero);
    arma::vec mu21;
    arma::vec res1 = m_res.elem(t_index_for_non_zero);
    res1 = res1 % m_var_weightsvec_new;
    arma::vec z = a1.t() * g1;
    arma::vec b = x1 * z;
    arma::vec g1_tilde = g1 - b;
    double var1, var2, s, s1, s2, g1tildemu2;
    arma::vec s_a2;
    double bmu2;
    arma::mat  zt_xvxz = z.t() * m_xvx * z;
    if(m_trait_type == "binary" || m_trait_type == "count"){
      mu21  = m_mu2.elem(t_index_for_non_zero);
      g1tildemu2 = dot(square(g1_tilde), mu21);
      bmu2 = arma::dot(square(b),  mu21);
      var2 = zt_xvxz(0,0) - bmu2 + g1tildemu2;
    }else if(m_trait_type == "quantitative" || m_trait_type == "count_nb"){
      bmu2 = dot(g1, b % m_var_weightsvec_new);
      //Bmu2 = dot(g1, B);
      var2 = zt_xvxz(0,0)*m_tauvec[0] +  dot(g1,g1 % m_var_weightsvec_new) - 2*bmu2;
      //var2 = ZtXVXZ(0,0)*m_tauvec[0] +  dot(g1,g1) - 2*Bmu2;
    }
    
    var1 = var2 * m_var_ratio_val;
    s1 = dot(res1, g1_tilde);
    arma::mat res1_x1_temp = (res1.t()) * x1;
    arma::vec res1_x1 = res1_x1_temp.t();
    s_a2 = m_s_a - res1_x1;
    s2 = - arma::dot(s_a2,  z);
    s = s1 + s2;
    s = s/m_tauvec[0];

    double stat = s*s/var1;
    //double t_pval;
/*
    std::cout << "S FastTest " << S << std::endl;
    std::cout << "var1 " << var1 << std::endl;
    std::cout << "m_varRatioVal " << m_varRatioVal << std::endl;
*/

    //if (var1 <= std::pow(std::numeric_limits<double>::min(), 2)){
    if (var1 <= std::numeric_limits<double>::min()){
        t_pval = 1;
    } else{
      boost::math::chi_squared chisq_dist(1);
      t_pval = boost::math::cdf(complement(chisq_dist, stat));
    }
    

    char p_value_buf[100];
    if (t_pval != 0)
        sprintf(p_value_buf, "%.6E", t_pval);
    else {
        double log10p = log10(2.0) - M_LOG10E*stat/2 - 0.5*log10(stat*2*M_PI);
        int exponent = floor(log10p);
        double fraction = pow(10.0, log10p - exponent);
        if (fraction >= 9.95) {
          fraction = 1;
           exponent++;
         }
        sprintf(p_value_buf, "%.1fE%d", fraction, exponent);
    }
    std::string buff_as_std_str = p_value_buf;
    t_pval_str = buff_as_std_str;
    t_beta = s/var1;
    t_se_beta = fabs(t_beta) / sqrt(fabs(stat));
    t_tstat = s;
    t_var1 = var1;
    t_var2 = var2;
    //std::cout << "t_pval_str scoreTestFast " << t_pval_str << std::endl;
    //std::cout << "end of scoreTestFast" << std::endl;
}



void SAIGEClass::score_test_fast_noadj_cov(arma::vec & t_g_vec,
                     arma::uvec & t_index_for_non_zero,
                     double& t_beta,
                     double& t_se_beta,
                     std::string& t_pval_str,
                     double t_alt_freq,
                     double &t_tstat,
                     double &t_var1,
                     double &t_var2){

    arma::vec t_g_vec_center = t_g_vec-arma::mean(t_g_vec);
    //arma::vec mu2sub = m_mu2.subvec(t_start,t_end);
    //arma::vec ressub = m_res.subvec(t_start,t_end);
    //arma::vec tauvecsub = m_tauvec.subvec(t_start*m_tauvec_each_length, (t_start+1)*m_tauvec_each_length-1);
    double var2 = dot(m_mu2, pow(t_g_vec_center,2));

    double var1 = var2 * m_var_ratio_val;
    double s = dot(m_res, t_g_vec_center);
    s = s/m_tauvec[0];
    double stat = s*s/var1;
    double t_pval;

    //if (var1 <= std::pow(std::numeric_limits<double>::min(), 2)){
    if (var1 <= std::numeric_limits<double>::min()){
        t_pval = 1;
    } else{
      boost::math::chi_squared chisq_dist(1);
      t_pval = boost::math::cdf(complement(chisq_dist, stat));
       //                                                    t_pval = Rf_pchisq(S*S/var1, 1.0, 0, 0);
    }


    char p_value_buf[100];
    if (t_pval != 0)
        sprintf(p_value_buf, "%.6E", t_pval);
    else {
        double log10p = log10(2.0) - M_LOG10E*stat/2 - 0.5*log10(stat*2*M_PI);
        int exponent = floor(log10p);
        double fraction = pow(10.0, log10p - exponent);
        if (fraction >= 9.95) {
          fraction = 1;
           exponent++;
         }
        sprintf(p_value_buf, "%.1fE%d", fraction, exponent);
    }
    std::string buff_as_std_str = p_value_buf;
    t_pval_str = buff_as_std_str;
    t_beta = s/var1;
    t_se_beta = fabs(t_beta) / sqrt(fabs(stat));
    t_tstat = s;
    t_var1 = var1;
    t_var2 = var2;
    //std::cout << "t_pval_str scoreTestFast " << t_pval_str << std::endl;
    //std::cout << "end of scoreTestFast" << std::endl;
}




void SAIGEClass::score_test_fast_noadj_cov_multi_trait(arma::vec & t_g_vec,
                     arma::uvec & t_index_for_non_zero,
                     double& t_beta,
                     double& t_se_beta,
                     std::string& t_pval_str,
                     double t_alt_freq,
                     double &t_tstat,
                     double &t_var1,
                     double &t_var2){

    arma::vec t_g_vec_center = t_g_vec-arma::mean(t_g_vec);
    //arma::vec mu2sub = m_mu2.subvec(t_start,t_end);
    //arma::vec ressub = m_res.subvec(t_start,t_end);
    //arma::vec tauvecsub = m_tauvec.subvec(t_start*m_tauvec_each_length, (t_start+1)*m_tauvec_each_length-1);
    double var2 = dot(m_mu2_mt.col(m_itrait), pow(t_g_vec_center,2));
    //double var2 = dot(t_GVec_center,t_GVec_center);

    double var1 = var2 * m_var_ratio_val;
    //std::cout << "var2 " << var2 << std::endl;
    //std::cout << "var1 " << var1 << std::endl;


    double s = dot(m_res_mt.col(m_itrait), t_g_vec_center);
    s = s/m_tauvec_mt(0,m_itrait);
    double stat = s*s/var1;
    double t_pval;
    //std::cout << "S " << S << std::endl; 
    //if (var1 <= std::pow(std::numeric_limits<double>::min(), 2)){
    if (var1 <= std::numeric_limits<double>::min()){
        t_pval = 1;
    } else{
      boost::math::chi_squared chisq_dist(1);
      t_pval = boost::math::cdf(complement(chisq_dist, stat));
       //                                                    t_pval = Rf_pchisq(S*S/var1, 1.0, 0, 0);
    }
    //std::cout << "t_pval " << t_pval << std::endl;

    char p_value_buf[100];
    if (t_pval != 0)
        sprintf(p_value_buf, "%.6E", t_pval);
    else {
        double log10p = log10(2.0) - M_LOG10E*stat/2 - 0.5*log10(stat*2*M_PI);
        int exponent = floor(log10p);
        double fraction = pow(10.0, log10p - exponent);
        if (fraction >= 9.95) {
          fraction = 1;
           exponent++;
         }
        sprintf(p_value_buf, "%.1fE%d", fraction, exponent);
    }
    std::string buff_as_std_str = p_value_buf;
    t_pval_str = buff_as_std_str;
    t_beta = s/var1;
    t_se_beta = fabs(t_beta) / sqrt(fabs(stat));
    t_tstat = s;
    t_var1 = var1;
    t_var2 = var2;
    //std::cout << "t_pval_str scoreTestFast " << t_pval_str << std::endl;
    //std::cout << "end of scoreTestFast" << std::endl;
}




void SAIGEClass::get_adj_g(arma::vec & t_g_vec, arma::vec & t_g){
   //g = m_XV * t_GVec;
   t_g = m_xv_mt.rows(m_startip, m_endip) * t_g_vec;
   //t_GVec.t().print("t_GVec");
   //std::cout << "sum(t_GVec) " << arma::accu(t_GVec) << std::endl;
   //      m_XV.print("m_XV");
   //g = t_GVec - m_XXVX_inv * g;
   t_g = t_g_vec - m_xxvx_inv_mt.rows(m_startin, m_endin) * t_g;
    //m_XXVX_inv.print("m_XXVX_inv");
    //g.t().print("g");
}


void SAIGEClass::get_adj_g_fast(arma::vec & t_g_vec, arma::vec & t_g, arma::uvec & t_i_index)
{

   arma::vec t_g_vec0 = t_g_vec;	
   arma::uvec index_non_zero_vec0_arma = t_i_index;	
   //if(g_I_longl_mat.n_cols != g_I_longl_mat.n_rows && t_GVec.n_elem != m_XV.n_cols){
      //t_GVec0 = g_I_longl_mat * t_GVec;
      //indexNonZeroVec0_arma = arma::find(t_GVec0 > 0.0);
   //}
   /*else{
      t_GVec0 = t_GVec;
      indexNonZeroVec0_arma = iIndex;
   }*/	   


  // To increase computational efficiency when lots of GVec elements are 0
  arma::vec m_xvg(m_p, arma::fill::zeros);
  for(int i = 0; i < index_non_zero_vec0_arma.n_elem; i++){
      m_xvg += m_xv_mt.rows(m_startip, m_endip).col(index_non_zero_vec0_arma(i)) * t_g_vec0(index_non_zero_vec0_arma(i));
  }

   //std::cout << "m_XXVX_inv " << m_XXVX_inv.n_cols << " " << m_XXVX_inv.n_rows << std::endl;
   //std::cout << "m_XVG " << m_XVG.n_cols << " " << m_XVG.n_rows << std::endl;
  //t_GVec0.print("t_GVec0");
  //m_XVG.print("m_XVG");
  //arma::mat m_XXVX_inv_mtsub = m_XXVX_inv_mt.rows(m_startin, m_endin);
  //m_XXVX_inv_mtsub.print("m_XXVX_inv_mtsub");
  
  //g.print("g before");
  t_g = t_g_vec0 - m_xxvx_inv_mt.rows(m_startin, m_endin) * m_xvg;
  //g.print("g after");

}


void SAIGEClass::get_mu(arma::vec & t_mu){
    t_mu = m_mu;
}

void SAIGEClass::getindices(arma::uvec & t_case_indices,
      arma::uvec & t_ctrl_indices){
     t_case_indices = m_case_indices;
     t_ctrl_indices = m_ctrl_indices;
  }


void SAIGEClass::setup_sparse_mat(int t_r, arma::umat & t_location_matin_r, arma::vec & t_value_vecin_r) {
    m_location_mat = t_location_matin_r;
    m_value_vec = t_value_vecin_r;
    m_dim_num = t_r;
}



arma::sp_mat SAIGEClass::gen_sp_sigma_mat() {
    //std::cout << "gen_sp_SigmaMat " << std::endl;
    arma::sp_mat result_mat(m_location_mat, m_value_vec, m_dim_num, m_dim_num);
    //std::cout << "gen_sp_SigmaMat2 " << std::endl;
    return result_mat;
}

// revised
// need to add sparse Sigma version 
// This function only uses variance ratio and does not use sparse GRM
void SAIGEClass::get_marker_pval(arma::vec & t_g_vec,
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
                                bool t_is_sparse_grm)
{


  //std::cout << "herehrere" << std::endl;
  t_is_firth = false;
  std::string t_pval_str;
  double t_var2, t_spa_pval;
  double alt_freq0;
  arma::vec t_g_vec0 = t_g_vec;
  arma::uvec index_non_zero_vec0_arma = t_i_index;
  arma::uvec index_zero_vec0_arma = t_i_index_com_vec;

 if(t_is_sparse_grm){
 	t_isnoadj_cov = false;
 }
  //std::cout << "t_isnoadjCov " << t_isnoadjCov << std::endl;
  //std::cout << "t_isSparseGRM " << t_isSparseGRM << std::endl;

  if(!t_isnoadj_cov){  //t_isSparseGRM
	unsigned int nonzero = index_non_zero_vec0_arma.n_elem;
	unsigned int n_gvec = t_g_vec0.n_elem;
        t_is_gtilde = true;
	score_test(t_g_vec0, t_beta, t_se_beta, t_pval_str, t_alt_freq, t_tstat, t_var1, t_var2, t_gtilde, t_p2_vec, t_gy, t_is_region, index_non_zero_vec0_arma, t_pval);	
  }else{
  	t_is_gtilde = false;
	unsigned int nonzero = t_i_index.n_elem;
	unsigned int n_gvec = t_g_vec.n_elem;
	//std::cout << "nGvec " << nGvec << std::endl;
	score_test_fast_noadj_cov_multi_trait(t_g_vec, t_i_index, t_beta, t_se_beta, t_pval_str, alt_freq0,t_tstat, t_var1, t_var2);
  }


  double std_stat = std::abs(t_tstat) / sqrt(t_var1);
  t_is_spa_converge = false;

  double pval_noadj;
  try {
        pval_noadj = std::stod(t_pval_str);
  } catch (const std::invalid_argument&) {
        pval_noadj = 0;
        std::cerr << "Argument is invalid\n";
        //throw;
  } catch (const std::out_of_range&) {
        std::cerr << "Argument is out of range for a double\n";
        //throw;
        pval_noadj = 0;
  }


  t_pval_no_spa = pval_noadj;
  t_pval = pval_noadj;
 double tol1, m1;

 //std::cout << "t_Tstat " << t_Tstat << std::endl;
 //std::cout << "t_var1 " << t_var1 << std::endl;

if(abs(std_stat) > m_spa_cutoff && m_trait_type != "quantitative"){
   if(!t_is_gtilde){
          get_adj_g_fast(t_g_vec, t_gtilde, index_non_zero_vec0_arma);
   }
   t_var2 = dot(m_mu2_mt.col(m_itrait), pow(t_gtilde,2));
   arma::vec mu_vec = m_mu_mt.col(m_itrait);
   double q, qinv;
   //= t_Tstat/sqrt(t_var1/var2);
   //double qinv = -q;
   bool logp=false;
   m1 = dot(mu_vec, t_gtilde);
   double tol0 = std::numeric_limits<double>::epsilon();
   tol1 = std::pow(tol0, 0.25);

        if(m_trait_type == "binary"){
                q = t_tstat/sqrt(t_var1/t_var2) + m1;

                if((q-m1) > 0){
                        qinv = -1 * std::abs(q-m1) + m1;
                }else if ((q-m1) == 0){
                        qinv =  m1;
                }else{
                        qinv = std::abs(q-m1) + m1;
                }
        }else if(m_trait_type == "survival" || m_trait_type == "count"){
                q = t_tstat/sqrt(t_var1/t_var2);
                qinv = -q;
        }

   SPA(mu_vec, t_gtilde, q, qinv, pval_noadj, tol1, logp, m_trait_type, t_spa_pval, t_is_spa_converge);
   //if(t_SPApval > pval_noadj){
   t_pval = t_spa_pval;
     //t_isSPAConverge = true;
   //}
}

if(m_trait_type == "binary" && m_is_firth_beta && t_pval <= m_p_cutoff_for_firth){
   t_is_firth = true;
   if(!t_is_gtilde){
          get_adj_g_fast(t_g_vec, t_gtilde, index_non_zero_vec0_arma);
          t_is_gtilde = true;
   }
   arma::vec y = m_y_mt.col(m_itrait);
   arma::vec offset = m_offset_mt.col(m_itrait);
   arma::mat x(y.n_elem, 2, arma::fill::ones);
   x.col(1) = t_gtilde.n_elem < y.n_elem ? arma::vec(t_gtilde.elem(m_i_longl_vec)) : t_gtilde;  // repeated measures: one row per cell
   arma::vec init(2, arma::fill::zeros);
   fast_logistf_fit_simple(x, y, offset, true, init, 50, 15, 15, 1e-5, 1e-5, 1e-5, t_beta, t_se_beta, t_is_firth_converge);
}


//condition
if(t_is_condition){
	if(!t_is_gtilde){
        	get_adj_g_fast(t_g_vec, t_gtilde, t_i_index);
        	t_is_gtilde = true;
        }

	assign_single_variance_ratio(m_flag_sparse_grm_cur, false, true); //bool isnoXadj, bool issample

        t_g1tilde_p_g2tilde = sqrt(m_var_ratio_val) * t_gtilde.t() * (m_p2_mat_cond.cols(m_startic, m_endic));

        arma::vec t_tstat_ctemp =  t_g1tilde_p_g2tilde * (m_var_inv_mat_cond.cols(m_startic, m_endic)) * (m_tstat_cond.subvec(m_startic, m_endic));
	//std::cout << "here is_gtilde 2" << std::endl;
	arma::mat tempg_p2 = t_gtilde.t() * (m_p2_mat_cond.cols(m_startic, m_endic));
	//std::cout << "here is_gtilde 3" << std::endl;

    	t_tstat_c = t_tstat - t_tstat_ctemp(0);
	//std::cout << "here is_gtilde 4" << std::endl;
    	arma::vec t_var_t_ctemp = t_g1tilde_p_g2tilde * (m_var_inv_mat_cond.cols(m_startic, m_endic)) * (t_g1tilde_p_g2tilde.t());
	//std::cout << "here is_gtilde 5" << std::endl;
    	t_var_t_c = t_var1 - t_var_t_ctemp(0);
	//std::cout << "here is_gtilde 6" << std::endl;

    double s_c = t_tstat_c;

    double stat_c = s_c*s_c/t_var_t_c;
     if (t_var_t_c <= std::numeric_limits<double>::min()){
        t_pval_no_spa_c = 1;
	stat_c = 0;
     }else{
        boost::math::chi_squared chisq_dist(1);
        t_pval_no_spa_c = boost::math::cdf(complement(chisq_dist, stat_c));
     }

    char p_value_buf_c[100];
    if (t_pval_no_spa_c != 0)
        sprintf(p_value_buf_c, "%.6E", t_pval_no_spa_c);
    else {
        double log10p_c = log10(2.0) - M_LOG10E*stat_c/2 - 0.5*log10(stat_c*2*M_PI);
        int exponent_c = floor(log10p_c);
        double fraction_c = pow(10.0, log10p_c - exponent_c);
        if (fraction_c >= 9.95) {
          fraction_c = 1;
           exponent_c++;
         }
        sprintf(p_value_buf_c, "%.1fE%d", fraction_c, exponent_c);
    }
    std::string buff_as_std_str_c = p_value_buf_c;
    std::string& t_pval_no_spa_str_c = buff_as_std_str_c;

    t_beta_c = s_c/t_var_t_c;
    t_se_beta_c = fabs(t_beta_c) / sqrt(stat_c);
    t_tstat_c = s_c;
/*
*/

  double pval_no_spa_c;  
  try {
        pval_no_spa_c = std::stod(t_pval_no_spa_str_c);
  } catch (const std::invalid_argument&) {
        pval_no_spa_c = 0;
        std::cerr << "Argument is invalid\n";
        //throw;
  } catch (const std::out_of_range&) {
        std::cerr << "Argument is out of range for a double\n";
        //throw;
        pval_no_spa_c = 0;
  }
  t_pval_no_spa_c = pval_no_spa_c; 

  double std_stat_c = std::abs(t_tstat_c) / sqrt(t_var_t_c);

  if(abs(std_stat_c) > m_spa_cutoff && m_trait_type != "quantitative" && t_var_t_c > std::numeric_limits<double>::min()){
     bool t_is_spa_converge_c;
     double q_c, qinv_c, pval_noadj_c, spa_pval_c;
     arma::vec m_mu_vec = m_mu_mt.col(m_itrait);
       t_var2 = dot(m_mu2_mt.col(m_itrait), pow(t_gtilde,2));
      if(m_trait_type == "binary"){
                q_c = t_tstat_c/sqrt(t_var_t_c/t_var2) + m1;

                if((q_c-m1) > 0){
                        qinv_c = -1 * std::abs(q_c-m1) + m1;
                }else if ((q_c-m1) == 0){
                        qinv_c =  m1;
                }else{
                        qinv_c = std::abs(q_c-m1) + m1;
                }
        }else if(m_trait_type == "count"){
                q_c = t_tstat_c/sqrt(t_var_t_c/t_var2);
                qinv_c = -q_c;
        }	
     bool logp=false;
     SPA(m_mu_vec, t_gtilde, q_c, qinv_c, pval_noadj_c, tol1, logp, m_trait_type, spa_pval_c, t_is_spa_converge_c);

        boost::math::normal ns;
        t_pval_c = spa_pval_c;
        double t_qval_c;
        try {
           t_qval_c = boost::math::quantile(ns, t_pval_c/2);
           t_qval_c = fabs(t_qval_c);
           t_se_beta_c = fabs(t_beta_c)/t_qval_c;
        }catch (const std::overflow_error&) {
          t_qval_c = std::numeric_limits<double>::infinity();
          t_se_beta_c = 0;
        }
  }else{
     t_pval_c = t_pval_no_spa_c;
  }
} //if(t_isCondition){





   //std::cout << "is_region " << is_region << std::endl;
  if(t_is_region && !t_is_gtilde){
	    //arma::vec t_GVec0 = g_I_longl_mat * t_GVec;
	    //arma::uvec iIndex0 = arma::find(t_GVec0 > 0.0);
      get_adj_g_fast(t_g_vec, t_gtilde, t_i_index);
	//getadjGFast(t_GVec0, t_gtilde, iIndex0);
      t_is_gtilde = true; 
  }

    //if(is_region && isScoreFast){
    //if(is_region && (t_isnoadjCov || (!t_isnoadjCov && !t_isSparseGRM))){
    if(t_is_region){


      //if(!m_flagSparseGRM_cur){
      if(!t_is_sparse_grm){
        t_p2_vec = t_gtilde % (m_mu2_mt.col(m_itrait)) *(m_tauvec_mt(0,m_itrait));
      }
      //else{
        //if(t_isnoadjCov){
	//  t_P2Vec = t_gtilde % (m_mu2_mt.col(m_itrait)) *(m_tauvec_mt(0,m_itrait));		
        //}
       //if(m_SigmaMat_sp.n_rows > 2){
       // 	t_P2Vec = m_SigmaMat_sp * t_gtilde;
		
       // }else{
       //  	t_P2Vec = getSigma_G_V(t_gtilde, 500, 1e-5);
	//	//m_sigmainvG_noV;
       //}
        //arma::sp_mat m_SigmaMat_sp = gen_sp_SigmaMat();
        //t_P2Vec = arma::spsolve(m_SigmaMat_sp, t_gtilde);
      //}
    }
    //std::cout << "end of getPval" << std::endl;
}


bool SAIGEClass::assign_variance_ratio(double t_mac, bool t_is_sparse_for_vr, bool t_isno_xadj){
    bool has_var_ratio = false;
    arma::vec m_var_ratio;
    if(t_is_sparse_for_vr){
	//m_varRatio = m_varRatio_sparse;
	m_var_ratio = m_var_ratio_sparse_mt.col(m_itrait);
    }else{
	if(!t_isno_xadj){    
	    //m_varRatio = m_varRatio_null;
	    m_var_ratio = m_var_ratio_null_mt.col(m_itrait);
	}else{
	//m_varRatio_null_noXadj.print("m_varRatio_null_noXadj");
	    m_var_ratio = m_var_ratio_null_no_xadj_mt.col(m_itrait);
	    //m_varRatio.print("m_varRatio");
	}	
    }
   

    //m_cateVarRatioMinMACVecExclude.print("m_cateVarRatioMinMACVecExclude");
    //m_cateVarRatioMaxMACVecInclude.print("m_cateVarRatioMaxMACVecInclude");
    //m_varRatio.print("m_varRatio");
    //m_varRatio_null_noXadj_mt.print("m_varRatio_null_noXadj_mt");
    for(unsigned int i = 0; i < m_cate_var_ratio_max_mac_vec_include.n_elem; i++)
    {
        if(t_mac <= m_cate_var_ratio_max_mac_vec_include(i) && t_mac > m_cate_var_ratio_min_mac_vec_exclude(i)){    	    
		m_var_ratio_val = m_var_ratio(i);
		has_var_ratio = true;
	}	
    }

    if(!has_var_ratio){	
	if(t_mac < m_cate_var_ratio_min_mac_vec_exclude(0)){
		m_var_ratio_val = m_var_ratio(0);
		has_var_ratio = true;
	}	
    }

    if(!has_var_ratio){
        if(t_mac > m_cate_var_ratio_max_mac_vec_include.back()){
		//m_varRatioVal = m_varRatio(a-1);
		m_var_ratio_val = m_var_ratio.back();
                has_var_ratio = true;
        }
    }

   //m_varRatioVal = m_varRatio(0);
   has_var_ratio = true;
   //std::cout << "hasVarRatio " << hasVarRatio << std::endl;
   return(has_var_ratio);    
}


bool SAIGEClass::assign_variance_ratio(double t_mac, bool t_is_sparse_for_vr, bool t_isno_xadj, bool t_issample){
    bool has_var_ratio = false;
    arma::vec m_var_ratio;
    if(t_is_sparse_for_vr){
        //m_varRatio = m_varRatio_sparse;
        m_var_ratio = m_var_ratio_sparse_mt.col(m_itrait);
    }else{
        if(!t_isno_xadj){
            //m_varRatio = m_varRatio_null;
	   if(!t_issample){
            m_var_ratio = m_var_ratio_null_mt.col(m_itrait);
           }else{
            m_var_ratio = m_var_ratio_null_sample_mt.col(m_itrait);
	   }
        }else{
        //m_varRatio_null_noXadj.print("m_varRatio_null_noXadj");
            m_var_ratio = m_var_ratio_null_no_xadj_mt.col(m_itrait);
            //m_varRatio.print("m_varRatio");
        }
    }


    //m_cateVarRatioMinMACVecExclude.print("m_cateVarRatioMinMACVecExclude");
    //m_cateVarRatioMaxMACVecInclude.print("m_cateVarRatioMaxMACVecInclude");
    //m_varRatio.print("m_varRatio");
    //m_varRatio_null_noXadj_mt.print("m_varRatio_null_noXadj_mt");
    for(unsigned int i = 0; i < m_cate_var_ratio_max_mac_vec_include.n_elem; i++)
    {
        if(t_mac <= m_cate_var_ratio_max_mac_vec_include(i) && t_mac > m_cate_var_ratio_min_mac_vec_exclude(i)){
                m_var_ratio_val = m_var_ratio(i);
                has_var_ratio = true;
        }
    }

    if(!has_var_ratio){
        if(t_mac < m_cate_var_ratio_min_mac_vec_exclude(0)){
                m_var_ratio_val = m_var_ratio(0);
                has_var_ratio = true;
        }
    }

    if(!has_var_ratio){
        if(t_mac > m_cate_var_ratio_max_mac_vec_include.back()){
                //m_varRatioVal = m_varRatio(a-1);
                m_var_ratio_val = m_var_ratio.back();
                has_var_ratio = true;
        }
    }

   //m_varRatioVal = m_varRatio(0);
   has_var_ratio = true;
   //std::cout << "hasVarRatio " << hasVarRatio << std::endl;
   return(has_var_ratio);
}




arma::vec SAIGEClass::assign_variance_ratioi_multi(arma::vec & t_mac_vec, bool t_is_sparse_for_vr, bool t_isno_xadj){
    bool has_var_ratio = false;
    arma::vec m_var_ratio;
    if(t_is_sparse_for_vr){
        m_var_ratio = m_var_ratio_sparse;
    }else{
        if(!t_isno_xadj){
            m_var_ratio = m_var_ratio_null;
        }else{
            m_var_ratio = m_var_ratio_null_no_xadj;
        }
    }

    unsigned int q = t_mac_vec.n_elem;
    arma::vec var_ratio_vec_multi(q);

 double mac;
 for(unsigned int j = 0; j < q; j++){ 
    mac = t_mac_vec(j);
    for(unsigned int i = 0; i < m_cate_var_ratio_max_mac_vec_include.n_elem; i++)
    {
        if(mac <= m_cate_var_ratio_max_mac_vec_include(i) && mac > m_cate_var_ratio_min_mac_vec_exclude(i)){
                m_var_ratio_val = m_var_ratio(i);
                has_var_ratio = true;
        }
    }

    if(!has_var_ratio){
        if(mac < m_cate_var_ratio_min_mac_vec_exclude(0)){
                m_var_ratio_val = m_var_ratio(0);
                has_var_ratio = true;
        }
    }

    if(!has_var_ratio){
        if(mac > m_cate_var_ratio_max_mac_vec_include.back()){
                //m_varRatioVal = m_varRatio(a-1);
                m_var_ratio_val = m_var_ratio.back();
                has_var_ratio = true;
        }
    }
    var_ratio_vec_multi(j) = m_var_ratio_val;
 } 
    return(var_ratio_vec_multi);
}








void SAIGEClass::assign_single_variance_ratio(bool t_is_sparse_for_vr, bool t_isno_xadj){ 
    arma::rowvec m_var_ratio;
    if(t_is_sparse_for_vr){
        m_var_ratio = m_var_ratio_sparse_mt.row(0);
    }else{
	if(t_isno_xadj){    
            m_var_ratio = m_var_ratio_null_no_xadj_mt.row(0);
	}else{
	    m_var_ratio = m_var_ratio_null_mt.row(0);	
	}	
    }	
    m_var_ratio_val = m_var_ratio(m_itrait);
}


void SAIGEClass::assign_single_variance_ratio(bool t_is_sparse_for_vr, bool t_isno_xadj, bool t_issample){
    arma::rowvec m_var_ratio;
    if(t_is_sparse_for_vr){
        m_var_ratio = m_var_ratio_sparse_mt.row(0);
    }else{
        if(t_isno_xadj){
            m_var_ratio = m_var_ratio_null_no_xadj_mt.row(0);
        }else{
	  if(!t_issample){
            m_var_ratio = m_var_ratio_null_mt.row(0);
	  }else{
	    m_var_ratio = m_var_ratio_null_sample_mt.row(0);
	  }
        }
    }
    m_var_ratio_val = m_var_ratio(m_itrait);
}

void SAIGEClass::assign_single_variance_ratio_withinput(double t_var_ratio_val){
        m_var_ratio_val = t_var_ratio_val;
}


void SAIGEClass::assign_condition_factors(
      arma::mat & t_p2_mat_cond,
      arma::mat & t_var_inv_mat_cond,
      arma::mat & t_var_mat_cond,
      arma::vec & t_tstat_cond,
      arma::mat & t_g2_weight_cond,
      arma::vec & t_maf_cond,
      arma::mat & t_qsum_cond,
      arma::mat & t_gsum_cond,
      arma::vec & t_p_cond
      ){
	m_p2_mat_cond = t_p2_mat_cond;
	m_var_inv_mat_cond = t_var_inv_mat_cond;
	m_var_mat_cond = t_var_mat_cond;
	m_tstat_cond = t_tstat_cond;
	m_maf_cond = t_maf_cond;
	m_qsum_cond_mat = t_qsum_cond;
	m_gsum_cond_mat = t_gsum_cond;
	m_g2_weight_cond = t_g2_weight_cond;


	m_p_cond = t_p_cond;
	m_num_marker_cond = t_tstat_cond.n_elem;
}

void SAIGEClass::assign_condition_factors_scalefactor( 
	arma::vec & t_scalefactor_g2_cond	
		){
	m_scalefactor_g2_cond = t_scalefactor_g2_cond;
	arma::mat scalefactor_g2_cond_mat = arma::diagmat(arma::sqrt(m_scalefactor_g2_cond));
	arma::mat weight_mat_g2_g2 = m_g2_weight_cond * m_g2_weight_cond.t(); 
	arma::mat var_mat_cond_scaled = scalefactor_g2_cond_mat * m_var_mat_cond * scalefactor_g2_cond_mat;
	arma::mat var_mat_cond_scaled_weighted = var_mat_cond_scaled % weight_mat_g2_g2;
	m_var_inv_mat_cond_scaled_weighted = var_mat_cond_scaled_weighted.i();
	//m_VarInvMat_cond_region_binary = (1/scalefactor_G2_cond_Mat) * m_VarInvMat_cond	* (1/scalefactor_G2_cond_Mat);
	
}


void SAIGEClass::assign_condition_factors_scalefactor_multi_trait(
        arma::mat & t_scalefactor_g2_cond,
	unsigned int t_oml
                ){
	unsigned int startoml = t_oml * (m_var_mat_cond.n_rows);
	unsigned int endoml = (t_oml+1) * (m_var_mat_cond.n_rows) - 1;
	m_scalefactor_g2_cond_mat = t_scalefactor_g2_cond;
		
        m_scalefactor_g2_cond = t_scalefactor_g2_cond.col(t_oml);
        arma::mat scalefactor_g2_cond_mat = arma::diagmat(arma::sqrt(m_scalefactor_g2_cond));
        arma::mat weight_mat_g2_g2 = m_g2_weight_cond * m_g2_weight_cond.t();
        arma::mat var_mat_cond_scaled = scalefactor_g2_cond_mat * (m_var_mat_cond.cols(startoml, endoml)) * scalefactor_g2_cond_mat;
        arma::mat var_mat_cond_scaled_weighted = var_mat_cond_scaled % weight_mat_g2_g2;
        m_var_inv_mat_cond_scaled_weighted.cols(startoml, endoml) = var_mat_cond_scaled_weighted.i();
        //m_VarInvMat_cond_region_binary = (1/scalefactor_G2_cond_Mat) * m_VarInvMat_cond       * (1/scalefactor_G2_cond_Mat);
}


void SAIGEClass::extract_xv_xxvx_inv(arma::mat & t_xv, arma::mat & t_xxvx_inv){
	//std::cout << "m_XV_mt.n_rows " << m_XV_mt.n_rows << " " << m_XV_mt.n_cols << std::endl;
	//std::cout << "m_XXVX_inv_mt.n_rows " <<m_XXVX_inv_mt.n_rows << " " << m_XXVX_inv_mt.n_cols  << std::endl;
	t_xv = m_xv_mt.rows(m_startip, m_endip);
	t_xxvx_inv = m_xxvx_inv_mt.rows(m_startin, m_endin);

	//std::cout << " t_XV.n_rows " << t_XV.n_rows << " " << t_XV.n_cols << std::endl;
	//std::cout << " t_XXVX_inv.n_rows " << t_XXVX_inv.n_rows << " " << t_XXVX_inv.n_cols << std::endl;


} 



void SAIGEClass::fast_logistf_fit_simple(arma::mat & t_x,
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
	bool & t_isfirthconverge){
  t_isfirthconverge = false;	
  int n = t_x.n_rows;
  int k = t_x.n_cols;
  arma::vec beta = t_init;
  int iter = 0;
  arma::vec pi_0 = -t_x * beta - t_offset;
  pi_0 = arma::exp(pi_0) + 1;
  arma::vec pi = 1/pi_0;
  int evals = 1;
  arma::vec beta_old;
  arma::mat one_vec(k, 1 , arma::fill::ones);
  arma::mat xx_covs(k, k, arma::fill::zeros);
  while(iter <= t_maxit){
        beta_old = beta;
        arma::vec wpi = pi % (1 - pi);
        arma::vec w2 = arma::sqrt(wpi);
        //arma::vec wpi_sqrt = arma::sqrt(wpi);
        //arma::vec W2 = weight % wpi_sqrt;
        arma::mat xw2(n, k, arma::fill::zeros);
        for(int j = 0; j < k; j++){
                xw2.col(j) = t_x.col(j) % w2;
        }

        arma::mat q;
        arma::mat r;
        arma::qr_econ(q, r, xw2);
        arma::vec h = q % q * one_vec;
        arma::vec u_star(2, arma::fill::zeros);
        arma::vec ypih;
        if(t_firth){
                ypih = (t_y - pi) + (h % (0.5 - pi));
        }else{
                ypih = (t_y - pi);
        }
        //ypih.print();
        arma::vec xcol(n, arma::fill::zeros);
        u_star = t_x.t() * ypih;

        arma::mat xx_xw2(n, k, arma::fill::zeros);
        for(int j = 0; j < k; j++){
                xcol = t_x.col(j);
                xx_xw2.col(j) = xcol % w2;
        }
        arma::mat xx_fisher = xx_xw2.t() * (xx_xw2);
        bool isinv = arma::inv_sympd (xx_covs, xx_fisher);
        
	if(!isinv){
                break;
        }
        //}
        arma::vec delta = xx_covs * u_star;
        //delta.replace(arma::datum::nan, 0);

        double mx = arma::max(arma::abs(delta))/t_maxstep;
        if(mx > 1){
                delta = delta/mx;
        }
        evals = evals + 1;
        iter = iter + 1;
        beta = beta + delta;
        pi_0 = -t_x * beta - t_offset;
        pi_0 = arma::exp(pi_0) + 1;
        pi = 1/pi_0;
        if((iter == t_maxit) || ( (arma::max(arma::abs(delta)) <= t_xconv) & (abs(u_star).is_zero(t_gconv)))){
		t_isfirthconverge = true;
                break;
        }
  }
        arma::mat var;
        if(xx_covs.has_nan()){
                var = xx_covs;
                t_beta_g = arma::datum::nan;
                t_sebeta_g = arma::datum::nan;
        }else{
                t_beta_g = beta(1);
                t_sebeta_g = sqrt(xx_covs(1,1));
        }

	//std::cout << "beta_G " << beta_G << std::endl;
	//std::cout << "sebeta_G " << sebeta_G << std::endl;
        //return beta;
}

void SAIGEClass::set_flag_sparse_grm_cur(bool t_flag_sparse_grm_cur){
	m_flag_sparse_grm_cur = t_flag_sparse_grm_cur;
}




arma::vec SAIGEClass::get_diag_of_sigma_v(){
	std::cout << "getDiagOfSigma_V() 0" << std::endl;
	double tau_val0 = m_tauvec_mt(0,m_itrait);
	//m_mu2_mt.col(m_itrait)
        int nnomissing = m_mu2_mt.n_rows;
        arma::vec diag_vec(nnomissing);
        arma::sp_vec diag_vec_v0;
        arma::vec diag_vec_g, diag_vec_v, diag_vec_g_i, diag_vec_g_t, diag_vec_g_it,diag_vec_v_i, diag_vec_v_t, diag_vec_v_it;
        unsigned int tauind = 0;
	std::cout << "getDiagOfSigma_V() " << std::endl;
        if(m_i_longl_mat.n_rows == 0 && m_t_longl_mat.n_rows == 0){

             //diagVec = tauVal0/m_mu2;
             diag_vec = 1/(m_mu2_mt.col(m_itrait));
             tauind = tauind + 1;
             //diagVecG = spV.diag();
             diag_vec = diag_vec + m_var_ratio_val;
             tauind = tauind + 1;


        }else{ //if(g_I_longl_mat.n_rows == 0 && g_T_longl_mat.n_rows == 0){
                //diagVec = tauVal0/m_mu2;
                diag_vec = 1/(m_mu2_mt.col(m_itrait));
                //tauind = tauind + 1;
                //diagVecG = spV.diag();
                //diagVecG_I = diagVecG.elem(g_I_longl_vec);
                //diagVec = diagVec + tauVec(indforV) * diagVecG_I;
                diag_vec = diag_vec + m_var_ratio_val;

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







arma::vec SAIGEClass::get_crossprod_v(arma::vec& t_b_vec){
        //indforV starts from 0
        arma::vec cross_prod_vec;
        arma::vec cross_prod1, grm_i_bvec, ibvec, tbvec, grm_t_bvec, cross_prod_grm_tg_ib, cross_prod_grm_ig_tb, v_i_bvec, v_t_bvec, cross_prod_v_tg_ib, cross_prod_v_ig_tb, cross_prod_grm_t_ib, cross_prod_grm_i_tb;
	double tau_val0 = m_tauvec(0); 

        unsigned int tau_ind = 0;
        if(m_i_longl_mat.n_rows == 0 && m_t_longl_mat.n_rows == 0){ //it must have specified GRM
                  cross_prod1 = t_b_vec;
                  //crossProdVec = tauVal0*(bVec % (1/m_mu2)) + m_tauVal_sp*crossProd1;
                  cross_prod_vec = (t_b_vec % (1/m_mu2)) + m_tau_val_sp*cross_prod1;
                  tau_ind = tau_ind + 2;
        }else{

                  ibvec = m_i_longl_mat.t() * t_b_vec;

                  grm_i_bvec = ibvec;
                  cross_prod1 = m_i_longl_mat * grm_i_bvec;
                  //crossProdVec = tauVal0*(bVec % (1/m_mu2)) + m_tauVal_sp*crossProd1;
                  cross_prod_vec = (t_b_vec % (1/m_mu2)) + m_tau_val_sp*cross_prod1;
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



arma::vec SAIGEClass::get_pcg1_of_sigma_and_vector_v(arma::vec& t_b_vec, int t_maxiter_pcg, double t_tol_pcg){
    // Start Timers
    //double wall0 = get_wall_time();
    //double cpu0  = get_cpu_time();
    int nnomissing = m_mu2.n_elem;
    arma::vec x_vec(nnomissing);
    x_vec.zeros();
   std::cout << "getPCG1ofSigmaAndVector_V " << std::endl; 
    //if(g_isStoreSigma){
    //    std::cout << " arma::spsolve(g_spSigma, bVec) 0" << std::endl;
    //    //xVec = arma::spsolve(g_spSigma, bVec);
    //    xVec = arma::spsolve(g_spSigma_V, bVec);
    //    std::cout << " arma::spsolve(g_spSigma, bVec) 1" << std::endl;
    //}else{
        arma::vec r_vec = t_b_vec;
        arma::vec r1_vec;
        arma::vec cross_prod_vec(nnomissing);
        arma::vec z_vec(nnomissing);
        arma::vec minv_vec(nnomissing);
   std::cout << "getPCG1ofSigmaAndVector_V 2" << std::endl; 

        minv_vec = 1/get_diag_of_sigma_v();

	std::cout <<  "rVec.n_elem " << r_vec.n_elem << std::endl;
	std::cout <<  "minvVec.n_elem " << minv_vec.n_elem << std::endl;
        z_vec = minv_vec % r_vec;

        float sumr2 = sum(r_vec % r_vec);
        arma::vec z1_vec(nnomissing);
        arma::vec p_vec = z_vec;

        int iter = 0;

        while (sumr2 > t_tol_pcg && iter < t_maxiter_pcg) {
                iter = iter + 1;
                arma::colvec ap_vec = get_crossprod_v(p_vec);
                arma::vec pre_a = (r_vec.t() * z_vec)/(p_vec.t() * ap_vec);

                double a = pre_a(0);
                x_vec = x_vec + a * p_vec;
                r1_vec = r_vec - a * ap_vec;
                z1_vec = minv_vec % r1_vec;

                arma::vec prebet = (z1_vec.t() * r1_vec)/(z_vec.t() * r_vec);
                double bet = prebet(0);
                p_vec = z1_vec+ bet*p_vec;
                z_vec = z1_vec;
                r_vec = r1_vec;
                sumr2 = sum(r_vec % r_vec);
        }

        if (iter >= t_maxiter_pcg){
		std::cout << "pcg did not converge. You may increase maxiter number." << std::endl;

        }
	std::cout << "iter from getPCG1ofSigmaAndVector " << iter << std::endl;
//}
        return(x_vec);
}


arma::vec SAIGEClass::get_sigma_g_v(arma::vec & t_b_vec, int t_maxiter_pcg, double t_tol_pcg){
	arma::vec sigma_i_g;
        sigma_i_g = get_pcg1_of_sigma_and_vector_v(t_b_vec, t_maxiter_pcg, t_tol_pcg);
        return(sigma_i_g);
}



double SAIGEClass::emp_spa_k_0(double t_t, 
             int t_n0, 
             double adjG0, 
             arma::vec & adjG1)        // adjusted Genotype 
{
    double t_adj_g0 = t_t * adjG0;
    arma::vec t_adj_g1 = t_t * adjG1;
    double out = t_n0 * m_k_0_emp.get_value(t_adj_g0) + arma::sum(m_k_0_emp.get_vector(t_adj_g1));
    return out;
}

double SAIGEClass::emp_spa_k_1(double t_t,
             int t_n0, 
             double adjG0, 
             arma::vec & adjG1,        // adjusted Genotype
             double t_q2)
{
    double t_adj_g0 = t_t * adjG0;
    arma::vec t_adj_g1 = t_t * adjG1;
    double out = t_n0 * adjG0 * m_k_1_emp.get_value(t_adj_g0) + arma::sum(adjG1 % m_k_1_emp.get_vector(t_adj_g1)) - t_q2;
    return out;
}


double SAIGEClass::emp_spa_k_2(double t_t, 
             int t_n0, 
             double adjG0, 
             arma::vec & adjG1)       // adjusted Genotype
{
    double t_adj_g0 = t_t * adjG0;
    arma::vec t_adj_g1 = t_t * adjG1;
    double out = t_n0 * pow(adjG0, 2) * m_k_2_emp.get_value(t_adj_g0) + arma::sum(pow(adjG1, 2) % m_k_2_emp.get_vector(t_adj_g1));
    return out;
}

Rcpp::List SAIGEClass::emp_spa_fastgetroot_k1(double t_init_x,
                            int t_n0, 
                            double t_adj_g0, 
                            arma::vec & t_adj_g1,        // adjusted Genotype
                            double t_q2)
  {
    double x = t_init_x, old_x;
    double k1 = 0, k2 = 0, old_k1;
    double diff_x = arma::datum::inf, old_diff_x;
    bool converge = true;
    double tol = 0.001;
    int maxiter = 100;
    int iter = 0;
    
    for(iter = 0; iter < maxiter; iter ++){
      
      old_x = x;
      old_diff_x = diff_x;
      old_k1 = k1;
      
      k1 = emp_spa_k_1(x, t_n0, t_adj_g0, t_adj_g1, t_q2);
      k2 = emp_spa_k_2(x, t_n0, t_adj_g0, t_adj_g1);
      
      diff_x = -1 * k1 / k2;
      
      // Checked on 03/25/2021: Expected!!!!
      // std::cout << "x:\t" << x << std::endl;
      // std::cout << "K1:\t" << K1 << std::endl;
      // std::cout << "arma::sign(K1):\t" << arma::sign(K1) << std::endl;
      // std::cout << "arma::sign(oldK1):\t" << arma::sign(oldK1) << std::endl;
      // std::cout << "K2:\t" << K2 << std::endl;
      // std::cout << "diffX:\t" << diffX << std::endl;
      
      if(!std::isfinite(k1)){
        // checked it on 07/05:
        // if the solution 'x' tends to infinity, 'K2' tends to 0, and 'K1' tends to 0 very slowly.
        // then we can set the one sided p value as 0 (instead of setting converge = F)
        x = arma::datum::inf;
        k2 = 0;
        break;
      }
      
      if(arma::sign(k1) != arma::sign(old_k1)){
        while(std::abs(diff_x) > std::abs(old_diff_x) - tol){
          diff_x = diff_x / 2;
        }
      }
      
      if(std::abs(diff_x) < tol) break;
      
      x = old_x + diff_x;
    }
    
    if(iter == maxiter) 
      converge = false;

    Rcpp::List y_list = Rcpp::List::create(Rcpp::Named("root") = x,
                                          Rcpp::Named("iter") = iter,
                                          Rcpp::Named("converge") = converge,
                                          Rcpp::Named("K2") = k2);
    return y_list;
  }

double SAIGEClass::emp_spa_get_prob_spa(double t_adj_g0, 
                     arma::vec & t_adj_g1,
                     int t_n0, 
                     double t_q2, 
                     bool t_lower_tail)
  {
    double init_x = 0;
    
    // The following initial values are validated on 03/25/2021
    if(t_q2 > 0) init_x = 3;
    if(t_q2 <= 0) init_x = -3;
    
    Rcpp::List root_list = emp_spa_fastgetroot_k1(init_x, t_n0, t_adj_g0, t_adj_g1, t_q2);
    double zeta = root_list["root"];
    
    double k1 = emp_spa_k_0(zeta,  t_n0, t_adj_g0, t_adj_g1);
    double k2 = emp_spa_k_2(zeta,  t_n0, t_adj_g0, t_adj_g1);
    double temp1 = zeta * t_q2 - k1;
    
    double w = arma::sign(zeta) * sqrt(2 * temp1);
    double v = zeta * sqrt(k2);
    
    double pval = arma::normcdf(arma::sign(t_lower_tail-0.5) * (w + 1/w * log(v/w)));

    return pval;
  }

double SAIGEClass::emp_spa_get_marker_pval(arma::vec & t_g,
                       double t_tstat,
		       double t_g_alt_freq_new, 
		       int t_g_n)
{

    // estimated variance after adjusting for covariates

    arma::vec adj_g_vec2 = pow(t_g, 2);
    double var_s = m_var_resid * sum(adj_g_vec2) * m_var_ratio_val;
    double var_s_raw_g = m_var_resid*2*t_g_alt_freq_new*(1-t_g_alt_freq_new)*t_g_n * m_var_ratio_val; 
    //double t_zScore = t_Tstat / sqrt(VarS);
    double t_z_score = t_tstat;
    //arma::vec adjGVecNorm = t_g / sqrt(VarS);
    arma::vec adj_g_vec_norm = t_g / sqrt(sum(adj_g_vec2));
    double pval_no_emp_spa = arma::normcdf(-1*std::abs(t_z_score))*2;
    
    std::cout << "pval_noEmpSPA " << pval_no_emp_spa << std::endl;
    std::cout << "t_Tstat " << t_tstat << std::endl;
    std::cout << "VarS " << var_s << std::endl;
    std::cout << "VarS_rawG " << var_s_raw_g << std::endl;
    std::cout << "m_varResid " << m_var_resid << std::endl;
    std::cout << "m_varRatioVal " << m_var_ratio_val << std::endl;

    double varg = arma::mean(t_g);
    std::cout << "varg " << varg << std::endl;

    int n0 = 0;
    double adj_g0 = 0;   // since N0=0, this value actually does not matter

    double pval1 = emp_spa_get_prob_spa(adj_g0, adj_g_vec_norm, n0, std::abs(t_z_score), false);
    double pval2 = emp_spa_get_prob_spa(adj_g0, adj_g_vec_norm, n0, -1*std::abs(t_z_score), true);
    double pval = pval1 + pval2;
    std::cout << "pval " << pval << std::endl;
    return pval;
  }


void SAIGEClass::get_marker_pval_multi(arma::mat & t_g_mat,
				arma::vec & t_maf_vec,
				arma::vec & t_mac_vec,
                               std::vector <double> & t_beta,
                               std::vector <double> & t_se_beta,
                               std::vector <double> & t_pval,
                               std::vector <double> & t_pval_no_spa,
                               std::vector <double> & t_tstat,
                               std::vector <double> & t_var1, 
			       std::vector <std::string> & t_pval_str_vec)
{
  arma::vec t_beta_vec, t_se_beta_vec, t_tstat_vec, t_var1_vec, t_var2_vec, t_pval_noadj_vec, t_pval_vec;
  arma::uvec t_fast_testind_vec, t_spa_ind_vec;
  //std::cout << "t_GMat here2a " << std::endl; 

  arma::vec var_ratio_multi_vec;
  if(m_var_ratio_null.n_elem == 1){
        assign_single_variance_ratio(false, true);
  }else{
  	var_ratio_multi_vec = assign_variance_ratioi_multi(t_mac_vec, false, true);
  }


/*
double t_Tstat_compare, t_Tstat_compare_tilde, t_Tstat_compare_mean;
arma::vec t_GMatraw;
arma::vec t_GMatraw_tilde;
arma::vec t_GMatraw_mean;
arma::uvec indexForNonZero_compare;
for(int i = 0; i < 100; i++){
	t_GMatraw = t_GMat.col(i);
	indexForNonZero_compare = arma::find(t_GMatraw != 0); 
    	getadjGFast(t_GMatraw, t_GMatraw_tilde, indexForNonZero_compare);
	t_GMatraw_mean = t_GMatraw - arma::mean(t_GMatraw);
std::cout << "t_GMatraw.n_elem " << t_GMatraw.n_elem << std::endl;
	std::cout << "m_res.n_elem " << m_res.n_elem << std::endl;
	t_Tstat_compare = arma::dot(t_GMatraw,  m_res) / (m_tauvec[0]);
	t_Tstat_compare_tilde = arma::dot(t_GMatraw_tilde,  m_res) / (m_tauvec[0]);
	t_Tstat_compare_mean = arma::dot(t_GMatraw_mean,  m_res) / (m_tauvec[0]);
	std::cout << i << ": " << t_Tstat_compare << ", " << t_Tstat_compare_tilde << ", " << t_Tstat_compare_mean << std::endl;
	indexForNonZero_compare.clear();
}
*/


  //arma::mat t_GMat_center = t_GMat.each_row() - t_MAF_vec.t();
  score_test_fast_noadj_cov_multi(t_g_mat, t_maf_vec, t_beta_vec, t_se_beta_vec, t_pval_str_vec, t_tstat_vec, t_var1_vec, t_var2_vec, t_pval_noadj_vec, var_ratio_multi_vec);


  //arma::vec StdStat_vec = arma::abs(t_Tstat_vec) / arma::sqrt(t_var1_vec);
  //t_fastTestind_vec = arma::find(t_pval_noadj_vec < m_pval_cutoff_for_fastTest);
  
  //std::cout << "t_GMat here2b " << std::endl; 
  t_pval_vec = t_pval_noadj_vec;

  //t_pval_noadj_vec(t_fastTestind_vec).print("t_pval_noadj_vec");
  //t_fastTestind_vec.print("t_fastTestind_vec");

  //arma::vec timeoutput3_a = getTime();

/*

  if(t_fastTestind_vec.n_elem > 0){

  	if(m_varRatio_null.n_elem == 1){
        	assignSingleVarianceRatio(false, false);
  	}


	arma::vec t_Beta_vec_sub, t_seBeta_vec_sub, t_pval_vec_sub, t_Tstat_vec_sub, t_var1_vec_sub, t_var2_vec_sub, t_gy_vec_sub;
	arma::mat t_P2Mat_sub;
	std::vector <std::string> t_pval_str_vec_sub;
		
	arma::vec t_gtildeVec, t_P2Vec;
	double t_gy;
        t_GMat_sub = t_GMat.cols(t_fastTestind_vec);



        double altFreq0;
        arma::vec t_GVec0;
        arma::uvec indexNonZeroVec0_arma, indexZeroVec0_arma;

	
        if((g_I_longl_mat.n_cols != g_I_longl_mat.n_rows) && (t_GMat_sub.n_rows < m_y.n_elem)){
        	t_GMat0_sub = g_I_longl_mat * t_GMat_sub;
   	}else{
		t_GMat0_sub = t_GMat_sub;
   	}
	getadjGFast_multi(t_GMat_sub, t_GMat_tilde_sub);
}


*/



/*
	arma::vec t_varRatio_vec_sub;
	if(m_varRatio_null.n_elem == 1){
        	assignSingleVarianceRatio(false, true);
  	}else{
		t_varRatio_vec_sub = varRatio_multi_vec(t_fastTestind_vec); //need to correct
  	}
	


	scoreTest_multi(t_GMat_tilde_sub,
			t_Beta_vec_sub,
			t_seBeta_vec_sub,
			t_pval_str_vec_sub,
			t_pval_vec_sub,
			t_Tstat_vec_sub,
			t_var1_vec_sub,
			t_var2_vec_sub,
			t_P2Mat_sub,
			t_gy_vec_sub,
			t_varRatio_vec_sub,
			false);
}


	for(int i = 0; i < t_fastTestind_vec.n_elem; i++){	
		int j = t_fastTestind_vec(i);
		t_GVec0 = t_GMat0_sub.col(i);
		t_altFreq0_val = arma::mean(t_GVec0);
      		iIndex = arma::find(t_GVec0 != 0);
		if(m_varRatio_null.n_elem > 1){	
			hasVarRatio = assignVarianceRatio(t_MAC_vec(j), false, false);	
		}
		scoreTestFast(t_GVec0, iIndex, t_Beta_val, t_seBeta_val, t_pval_str_val, t_altFreq0_val, t_Tstat_val, t_var1_val, t_var2_val, t_pval_val);
		//scoreTest(t_GVec, t_Beta_val, t_seBeta_val, t_pval_str_val, t_altFreq0_val, t_Tstat_val, t_var1_val, t_var2_val, t_gtildeVec, t_P2Vec, t_gy, false, iIndex, t_pval_val);


		t_Beta_vec(j) = t_Beta_val;
		t_seBeta_vec(j) = t_seBeta_val;
		t_Beta_vec(j) = t_Tstat_val;
		t_var1_vec(j) = t_var1_val;
		t_pval_vec(j) = t_pval_val; //convert from string
		t_pval_noadj_vec(j) = t_pval_val;
		std::cout << "t_pval_val " << t_pval_val << std::endl;
	}
   }


*/


  arma::vec std_stat_vec = arma::abs(t_tstat_vec) / arma::sqrt(t_var1_vec);
  if(m_trait_type != "quantitative"){
  double q, qinv, m1, na_mu, na_sigma, tol1, p_i_index_com_vec_size;
  arma::uvec i_index_com_vec, i_index;
  bool t_is_spa_converge;
  arma::vec g_nb, g_na, mu_nb, mu_na, t_gtilde, t_g_vec;
  double gmu_nb, t_spa_pval, t_beta_val, t_se_beta_val, t_alt_freq0_val, t_tstat_val, t_var1_val, t_var2_val, t_pval_val;
  std::string t_pval_str_val;
  unsigned int i_index_com_vec_size, i_index_size;
  arma::mat t_g_mat_sub, t_g_mat_tilde_sub;
  //, t_GMat0_sub, t_GMat_tilde_sub;
  bool has_var_ratio;	
	t_spa_ind_vec = arma::find(std_stat_vec > m_spa_cutoff);
	if(t_spa_ind_vec.n_elem > 0){
		t_g_mat_sub = t_g_mat.cols(t_spa_ind_vec);
		//if((g_I_longl_mat.n_cols != g_I_longl_mat.n_rows) && (t_GMat_sub.n_rows < m_y.n_elem)){
                //	t_GMat0_sub = g_I_longl_mat * t_GMat_sub;
        	//}else{
                //	t_GMat0_sub = t_GMat_sub;
        	//}		
		//getadjGFast_multi(t_GMat0_sub, t_GMat_tilde_sub);
		//t_GMat_sub = t_GMat_center.cols(t_SPAind_vec);
		//t_GMat_sub = t_GMat_center.cols(t_SPAind_vec);
		get_adj_g_fast_multi(t_g_mat_sub, t_g_mat_tilde_sub);
		//
		//if(m_varRatio_null.n_elem == 1){
		//	assignSingleVarianceRatio(false, false);
		//}
	}
    //std::cout << "hererer" << std::endl; 
    //std::cout << "t_SPAind_vec.n_elem " << t_SPAind_vec.n_elem << std::endl; 
    for(int i = 0; i < t_spa_ind_vec.n_elem; i++){
      unsigned int j = t_spa_ind_vec(i);

     if(m_var_ratio_null.n_elem > 1){
     	has_var_ratio = assign_variance_ratio(t_mac_vec(j), m_flag_sparse_grm_cur, true);
      }
      t_gtilde = t_g_mat_tilde_sub.col(i);
      //t_gtilde = t_GMat_sub.col(i);
      t_g_vec = t_g_mat_sub.col(i);
      //m1 = dot(m_mu_sample, t_GVec);
      i_index = arma::find(t_g_vec != 0);
      i_index_com_vec = arma::find(t_g_vec == 0);
      i_index_com_vec_size = i_index_com_vec.n_elem;
      i_index_size = i_index.n_elem;
      g_nb.set_size(i_index_size);
      g_na.set_size(i_index_com_vec_size);
      mu_nb.set_size(i_index_size);
      mu_na.set_size(i_index_com_vec_size);

      m1 = dot(m_mu, t_gtilde);
      p_i_index_com_vec_size = double(i_index_com_vec_size)/m_n;

     //if(p_iIndexComVecSize >= 0.5 && !m_flagSparseGRM_cur){
      g_nb = t_gtilde(i_index);
      g_na = t_gtilde(i_index_com_vec);
      mu_nb = m_mu(i_index);
      mu_na = m_mu(i_index_com_vec);
      gmu_nb = dot(g_nb,mu_nb);
      na_mu= m1-gmu_nb;
     //} 



        if(m_trait_type == "binary"){
                q = (t_tstat_vec(j))/sqrt((t_var1_vec(j))/(t_var2_vec(j))) + m1;

                if((q-m1) > 0){
                        qinv = -1 * std::abs(q-m1) + m1;
                }else if ((q-m1) == 0){
                        qinv =  m1;
                }else{
                        qinv = std::abs(q-m1) + m1;
                }
                //if(p_iIndexComVecSize >= 0.5 && !m_flagSparseGRM_cur){
                        na_sigma = t_var2_vec(j) - arma::sum(mu_nb % (1-mu_nb) % arma::pow(g_nb,2));
                //}
		
        }else if(m_trait_type == "survival" || m_trait_type == "count"){
		q = (t_tstat_vec(j))/sqrt((t_var1_vec(j))/(t_var2_vec(j)));
                qinv = -q;
		//if(p_iIndexComVecSize >= 0.5 && !m_flagSparseGRM_cur){
                        na_sigma = t_var2_vec(j) - arma::sum(mu_nb % arma::pow(g_nb,2));
                //}
        }
        bool logp=false;
        double tol0 = std::numeric_limits<double>::epsilon();
        double pval_noadj = t_pval_noadj_vec(j); 
        tol1 = std::pow(tol0, 0.25);



	//if(p_iIndexComVecSize >= 0.5 && !m_flagSparseGRM_cur){
        //        std::cout << "SPA_fast" << std::endl;
        SPA_fast(m_mu, t_gtilde, q, qinv, pval_noadj, logp, g_na, g_nb, mu_na, mu_nb, na_mu, na_sigma, tol1, m_trait_type, t_spa_pval, t_is_spa_converge);

  //std::cout << "q " << q << std::endl;
        //m_mu.print("m_mu");
	//
/*
	        std::cout << "iIndex.n_elem " << iIndex.n_elem << std::endl;
	arma::uvec v = { 0, 1, 2, 3, 4 };
        //t_gtilde.print("t_gtilde");
	if(pval_noadj < 0.0001){
	arma::vec muvec = m_mu.elem(v);
	muvec.print("muvec");
	arma::vec gtilevec = t_gtilde.elem(v);
	gtilevec.print("gtilevec");
	std::cout << "NAmu " << NAmu << " NAsigma " << NAsigma << " m1 " << m1 << " gmuNB " << gmuNB << std::endl;
        std::cout << "pval_noadj " << pval_noadj << std::endl;
        std::cout << "t_SPApval " << t_SPApval << std::endl;
	}
*/	
	//}else{
 //               std::cout << "SPA" << std::endl;
        //        SPA(m_mu, t_GVec, q, qinv, pval_noadj, tol1, logp, m_traitType, t_SPApval, t_isSPAConverge);
        //}


        boost::math::normal ns;
        t_pval_val = t_spa_pval;
        double t_qval;
        t_beta_val = t_beta_vec(j);
        try {
           t_qval = boost::math::quantile(ns, t_pval_val/2);
           t_qval = fabs(t_qval);
           t_se_beta_val = fabs(t_beta_val)/t_qval;
        }catch (const std::overflow_error&) {
          t_qval = std::numeric_limits<double>::infinity();
          t_se_beta_val = 0;
        }

        t_se_beta_vec(j) = t_se_beta_val;
        t_pval_vec(j) = t_pval_val; 

	}
  }
  
  t_beta = arma::conv_to < std::vector<double> >::from(t_beta_vec);
  t_se_beta = arma::conv_to < std::vector<double> >::from(t_se_beta_vec);
  t_tstat = arma::conv_to < std::vector<double> >::from(t_tstat_vec);
  t_var1 = arma::conv_to < std::vector<double> >::from(t_var1_vec);
  t_pval = arma::conv_to < std::vector<double> >::from(t_pval_vec);
  t_pval_no_spa = arma::conv_to < std::vector<double> >::from(t_pval_noadj_vec);
}





void SAIGEClass::score_test_fast_noadj_cov_multi(arma::mat & t_g_mat,
		     arma::vec & t_maf_vec,
                     arma::vec & t_beta,
                     arma::vec & t_se_beta,
                     std::vector <std::string> & t_pval_str,
                     arma::vec &t_tstat,
                     arma::vec &t_var1,
                     arma::vec &t_var2,
                     arma::vec & t_pval_noadj_vec, 
		     arma::vec & t_var_ratio_multi_vec)
{


arma::mat g_mat_centered;
/*
getadjGFast_multi(t_GMat, GMat_tilde);

std::cout << "xxxxx" << std::endl;
unsigned int x = t_GMat.n_cols;
std::cout << "x " << x  << std::endl;
x = t_GMat.n_rows;
std::cout << "x " << x  << std::endl;
x = GMat_tilde.n_cols;
std::cout << "x " << x  << std::endl;
x = GMat_tilde.n_rows;
std::cout << "x " << x  << std::endl;
*/

//t_Tstat = GMat_tilde.t() * m_res_sample / (m_tauvec[0]);
//t_Tstat = t_GMat.t() * m_res / (m_tauvec[0]);
g_mat_centered = t_g_mat.each_row() - t_maf_vec.t();
t_tstat = g_mat_centered.t() * m_res / (m_tauvec[0]);
//arma::mat mu2Mat = arma::diag(m_mu2_sample);
arma::mat g_mat_centered_weight = (g_mat_centered.each_col()) % m_mu2;
g_mat_centered_weight = g_mat_centered_weight % g_mat_centered;
t_var2 = (arma::sum(g_mat_centered_weight, 0).t());

if(t_var_ratio_multi_vec.n_elem == 0){
	t_var1 = t_var2 * m_var_ratio_val;
}else{
	t_var1 = t_var2 % t_var_ratio_multi_vec;
}

arma::vec stat_vec = arma::pow(t_tstat, 2) / t_var1;
double pval, stat;

int num_markers = t_var1.n_elem;

t_pval_noadj_vec.set_size(num_markers);

for(int i = 0; i < num_markers; i++){
        if (t_var1(i) <= std::numeric_limits<double>::min()){
                pval = 1;
                stat = 0;
        }else{
                stat = stat_vec(i);
                pval = Rf_pchisq(stat, 1.0, 0, 0);
        }
        char p_value_buf[100];
        if (pval != 0){
                sprintf(p_value_buf, "%.6E", pval);
        }else {
                double log10p = log10(2.0) - M_LOG10E*stat/2 - 0.5*log10(stat*2*M_PI);
                int exponent = floor(log10p);
                double fraction = pow(10.0, log10p - exponent);
                if (fraction >= 9.95) {
                        fraction = 1;
                         exponent++;
                }
                sprintf(p_value_buf, "%.1fE%d", fraction, exponent);
        }
        std::string buff_as_std_str = p_value_buf;
        t_pval_str.push_back(buff_as_std_str);
        t_pval_noadj_vec(i) = pval;
}
t_beta = t_tstat/t_var1;
t_se_beta = arma::abs(t_beta) / sqrt(arma::abs(stat_vec));
}



void SAIGEClass::get_adj_g_fast_multi(arma::mat & t_g_mat, arma::mat & t_g_mat_tilde)
{
 unsigned int z = m_xv.n_cols;
 std::cout << "z " << z << std::endl;
 z = m_xv.n_rows;
 std::cout << "z " << z << std::endl;


   if(m_i_longl_mat.n_cols != m_i_longl_mat.n_rows && t_g_mat.n_rows != m_xv.n_cols){
      t_g_mat_tilde = m_i_longl_mat * t_g_mat;
   }else{
      t_g_mat_tilde = t_g_mat;	

   }
  t_g_mat_tilde = t_g_mat_tilde - m_xxvx_inv * m_xv * t_g_mat_tilde;
}



void SAIGEClass::score_test_multi(arma::mat & t_g_mat_tilde,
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
                     bool t_is_region){
    arma::vec sm_vec, var2m_vec, s_vec;
    double var2;

    if(t_is_region && m_trait_type == "binary"){
      t_gy_vec = t_g_mat_tilde.t() * m_y;
    }

    arma::vec weighted_res_vec = m_res % m_var_weightsvec;

    s_vec = t_g_mat_tilde.t() * weighted_res_vec;

    s_vec = s_vec/m_tauvec[0];

    arma::mat t_g_mat_tilde_weight;


        double var_ratio_val_var2 = m_var_ratio_val;



    if(!m_flag_sparse_grm_cur){
      t_p2_mat = t_g_mat_tilde.each_col() % m_mu2 * m_tauvec[0];
      t_g_mat_tilde_weight = t_p2_mat % t_g_mat_tilde;
      var2m_vec = (arma::sum(t_g_mat_tilde_weight, 0).t());
    }else{
      if(m_sigma_mat_sp.n_rows > 2){
      //t_P2Vec = arma::spsolve(m_SigmaMat_sp, t_gtilde);
      t_p2_mat = t_g_mat_tilde.t() * m_sigma_mat_sp;
      t_g_mat_tilde_weight = t_p2_mat % t_g_mat_tilde;
      var2m_vec = (arma::sum(t_g_mat_tilde_weight, 0).t());
      if(m_is_var_psadj){
        var_ratio_val_var2 = 1;
        var2m_vec = var2m_vec - t_g_mat_tilde.t() * m_sigma_i_xx_sigma_i_x * m_x.t() * t_p2_mat;
      }
     }else{
        //t_P2Vec = m_sigmainvG_noV;
	for(int i = 0; i < t_g_mat_tilde.n_cols; i++){
	arma::vec t_g_vec_tilde=t_g_mat_tilde.col(i);
          t_p2_mat.col(i) = get_sigma_g_v(t_g_vec_tilde, 500, 1e-5);
	}
	t_g_mat_tilde_weight = t_p2_mat % t_g_mat_tilde;
	var2m_vec = (arma::sum(t_g_mat_tilde_weight, 0).t());
      if(m_is_var_psadj){
        var_ratio_val_var2 = 1;
	var2m_vec = var2m_vec - t_g_mat_tilde.t() * m_sigma_i_xx_sigma_i_x * m_x.t() * t_p2_mat;
      }
     }
    }


    //std::cout << "var2 " << var2 << std::endl;
    //double var1 = var2 * m_varRatioVal;
	if(t_var_ratio_vec.n_elem == 0){
        	t_var1_vec = var2m_vec * m_var_ratio_val;
	}else{
        	t_var1_vec = var2m_vec % t_var_ratio_vec;
	}

    arma::vec stat_vec = arma::pow(s_vec, 2)/t_var1_vec;
    double t_pval, var1, stat;
    t_pval_vec.set_size(t_g_mat_tilde.n_cols);


  for(int i = 0; i < t_g_mat_tilde.n_cols; i++){
    var1 = t_var1_vec(i);
    stat = stat_vec(i);
    if (var1 <= std::numeric_limits<double>::min()){
        t_pval = 1;
    }else{
        boost::math::chi_squared chisq_dist(1);
        t_pval = boost::math::cdf(complement(chisq_dist, stat));
    }

    char p_value_buf[100];
    if (t_pval != 0)
        sprintf(p_value_buf, "%.6E", t_pval);
    else {
        double log10p = log10(2.0) - M_LOG10E*stat/2 - 0.5*log10(stat*2*M_PI);
        int exponent = floor(log10p);
        double fraction = pow(10.0, log10p - exponent);
        if (fraction >= 9.95) {
          fraction = 1;
           exponent++;
         }
        sprintf(p_value_buf, "%.1fE%d", fraction, exponent);
    }

    std::string buff_as_std_str = p_value_buf;
    t_pval_str_vec.push_back(buff_as_std_str);
  }  
    t_beta_vec = s_vec/t_var1_vec;
    t_se_beta_vec = arma::abs(t_beta_vec) / arma::sqrt(arma::abs(stat_vec));
    t_tstat_vec = s_vec;
}


void SAIGEClass::assign_for_trait_i_2(unsigned int t_itrait){
	//std::cout << "m_n " << m_n << std::endl;
        unsigned int startip = t_itrait*m_p;
        unsigned int endip = startip + m_p - 1;
        unsigned int startin = t_itrait*m_n;
        unsigned int endin = startin + m_n - 1;

	//std::cout << startip << " " << endip << " " << startin << " " << endin;
        m_y = m_y_mt.col(t_itrait);
        //m_offset = m_offset_mt.col(itrait);

        //m_X = m_X_mt.rows(startin, endin);
        //m_S_a = m_S_a_mt.col(itrait);
        m_mu = m_mu_mt.col(t_itrait);
        //m_resout = m_resout_mt.col(itrait);

        //m_XVX = m_XVX_mt.rows(startip, endip);
        m_xv = m_xv_mt.rows(startip, endip);
        m_xxvx_inv = m_xxvx_inv_mt.rows(startin, endin);
        //m_XVX_inv_XV = m_XVX_inv_XV_mt.rows(startin, endin);
}



void SAIGEClass::assign_for_trait_i(unsigned int t_itrait){
        //std::cout << "m_n " << m_n << std::endl;
        unsigned int startip = t_itrait*m_p;
        unsigned int endip = startip + m_p - 1;
        unsigned int startin = t_itrait*m_n;
        unsigned int endin = startin + m_n - 1;

        //std::cout << startip << " " << endip << " " << startin << " " << endin;


        //m_XVX = m_XVX_mt.rows(startip, endip);
        //m_XV = m_XV_mt.rows(startip, endip);
        //m_XXVX_inv = m_XXVX_inv_mt.rows(startin, endin);
        //m_XVX_inv_XV = m_XVX_inv_XV_mt.rows(startin, endin);
        //m_Sigma_iXXSigma_iX = m_Sigma_iXXSigma_iX_mt.rows(startin, endin); //check
        m_res = m_res_mt.col(t_itrait);
        m_mu2 = m_mu2_mt.col(t_itrait);
        m_var_ratio_sparse = m_var_ratio_sparse_mt.col(t_itrait);
        m_var_ratio_null = m_var_ratio_null_mt.col(t_itrait);
        m_var_ratio_null_no_xadj = m_var_ratio_null_no_xadj_mt.col(t_itrait);
        m_var_ratio_null_eg = m_var_ratio_null_eg_mt.col(t_itrait);
        m_var_ratio_sparse_eg = m_var_ratio_sparse_eg_mt.col(t_itrait);
        m_tauvec = m_tauvec_mt.col(t_itrait);
        m_var_weightsvec = m_var_weightsvec_mt.col(t_itrait);
        m_trait_type = m_trait_type_vec.at(t_itrait);
}


void SAIGEClass::assign_for_itrait(unsigned int t_itrait){
	m_itrait = t_itrait;
	m_trait_type = m_trait_type_vec.at(m_itrait);
	m_startip = m_itrait*m_p;
	m_endip = m_startip + m_p - 1;
	//std::cout << "assign_for_itrait m_is_gxe " << m_is_gxe << std::endl;

	if(m_is_gxe){
	//std::cout << "m_XV_gxe_mt.n_rows " << m_XV_gxe_mt.n_rows << std::endl;
	//std::cout << "m_itrait " << m_itrait << std::endl;
	m_p_gxe = (m_xv_gxe_mt.n_rows) / (m_trait_type_vec.size());
	//std::cout << "m_p_gxe " << m_p_gxe << std::endl;
	m_startip_gxe = m_itrait*m_p_gxe;
	m_endip_gxe = m_startip_gxe + m_p_gxe - 1;
	// m_n_gxe is the per-trait CELL count, used below to slice the rows of
	// m_XXVX_inv_gxe_mt. It must not be derived from m_XV_gxe_mt.n_cols.
	//
	// The two matrices are stacked along DIFFERENT axes on the R side
	// (SAIGE_Test_main.R, the isgxe_vec[1] branch):
	//     XV_gxe       <- rbind(XV_gxe,       obj.model$obj.noK$XV)         // XV is p x n
	//     XXVX_inv_gxe <- rbind(XXVX_inv_gxe, obj.model$obj.noK$XXVX_inv)   // XXVX_inv is n x p
	// so after rbind over T traits:
	//     m_XV_gxe_mt        is (p*T) x n   -> n_rows/T = p   (correct, used above)
	//     m_XXVX_inv_gxe_mt  is (n*T) x p   -> n_rows/T = n
	// m_XV_gxe_mt.n_cols is n already, so dividing it by T gave n/T.
	//
	// At T = 1 the old expression is correct, which is why single-trait runs are
	// unaffected. At T > 1 it made the row window in getadjGFast_gxe span n/T
	// rows, so m_XXVX_inv_gxe_mt.rows(...) * m_XVG_gxe returned a length-n/T
	// vector that was then subtracted from the length-n t_GVec.
	m_n_gxe = (m_xxvx_inv_gxe_mt.n_rows) / (m_trait_type_vec.size());
	m_startin_gxe = m_itrait*m_n_gxe;
	m_endin_gxe = m_startin_gxe + m_n_gxe - 1;
	}
	m_startin = m_itrait*m_n;
	m_endin = m_startin + m_n - 1;
	

	m_startic = m_itrait*m_num_marker_cond;
	m_endic = m_startic + m_num_marker_cond - 1;

}	


void SAIGEClass::assign_for_itrait_binaryindices(unsigned int t_itrait){

        m_case_indices = arma::find(m_y_mt.col(t_itrait) == 1);
        m_ctrl_indices = arma::find(m_y_mt.col(t_itrait) == 0);
        m_n_case = m_case_indices.n_elem;
        m_n_ctrl = m_ctrl_indices.n_elem;
}


// ---------------------------------------------------------------------------
// Model-based conditioning of the GxE score on the marginal G score.
//
// The conditional GxE test is T_c = T_GE - Cov(T_GE,T_G)/Var(T_G) * T_G with
// Var_c = Var(T_GE) - Cov(T_GE,T_G)^2/Var(T_G). With BLUP residuals the exact
// moments are u' P v, P = Sigma^-1 - Sigma^-1 X (X' Sigma^-1 X)^-1 X' Sigma^-1.
// The variance-ratio path approximates Cov(T_GE,T_G) by
// sqrt(VR_eg*VR_g) * <ge~, g~>_W, which over-adjusts by ~sqrt(VR_eg/VR_g)
// because G is donor-level (strongly shrunk by the donor random effects) while
// GxE is mostly within-donor. Here the three moments are computed exactly.
//
// Without a GRM the null-model covariance is donor-block-diagonal,
//   Sigma_d = tau0 W_d^-1 + tau1 11' + tau2 E_d E_d',
// so Sigma^-1 v = Wt v - Wt Z H_d Z' Wt v  (Wt = W/tau0, Z = [1, E]),
// H_d = T^1/2 (I + T^1/2 Z_d' Wt_d Z_d T^1/2)^-1 T^1/2, T = diag(tau1, tau2,...).
// This matches getPCG1ofSigmaAndVector_multiV (Cases 1/2) used in step 1.
// ---------------------------------------------------------------------------
void SAIGEClass::set_gxe_modelcond(arma::mat & t_x_cell_gxe,
                                   arma::mat & t_w_gxe,
                                   bool t_enable,
                                   bool t_donor_engine){
	m_x_cell_gxe_mt = t_x_cell_gxe;
	m_w_gxe_mt = t_w_gxe;
	m_gxe_modelcond = t_enable;
	m_gxe_donorcond = t_enable && t_donor_engine;
	m_gxe_cache.clear();
	m_gxe_cache.resize(m_trait_type_vec.size());
}


void SAIGEClass::build_gxe_cache(const arma::mat & t_emat, unsigned int t_ne){
	GxECondCache & c = m_gxe_cache.at(m_itrait);
	arma::vec tauvec = m_tauvec_mt.col(m_itrait);
	c.m_tau0 = tauvec(0);
	c.m_tau1 = (tauvec.n_elem > 1) ? tauvec(1) : 0.0;
	// slope taus: one shared (length 3) or one per context (length 2 + t_ne, step 1 --perContextTau)
	unsigned int ns = (tauvec.n_elem > 2) ? tauvec.n_elem - 2 : 0;
	c.m_tau2 = (ns > 0) ? tauvec.tail(ns).max() : 0.0;

	unsigned int n = m_n_gxe;
	unsigned int nk = (c.m_tau2 > 0) ? t_ne : 0;
	c.m_q = 1 + nk;
	c.m_z.set_size(n, c.m_q);
	c.m_z.col(0).ones();
	if(nk > 0){
		c.m_z.cols(1, nk) = t_emat.cols(m_itrait * t_ne, m_itrait * t_ne + t_ne - 1);
	}
	c.m_wt = m_w_gxe_mt.col(m_itrait) / c.m_tau0;

	unsigned int D = m_i_longl_mat.n_cols;
	arma::cube a(c.m_q, c.m_q, D, arma::fill::zeros);
	for(unsigned int i = 0; i < n; i++){
		arma::rowvec zi = c.m_z.row(i);
		a.slice(m_i_longl_vec(i)) += c.m_wt(i) * (zi.t() * zi);
	}
	arma::vec tsq(c.m_q);
	tsq(0) = std::sqrt(c.m_tau1);
	for(unsigned int j = 1; j < c.m_q; j++){
		tsq(j) = std::sqrt(tauvec(ns == 1 ? 2 : 1 + j));
	}
	arma::mat Tsq = arma::diagmat(tsq);
	arma::mat iq = arma::eye<arma::mat>(c.m_q, c.m_q);
	c.m_h.set_size(c.m_q, c.m_q, D);
	for(unsigned int d = 0; d < D; d++){
		arma::mat b = iq + Tsq * a.slice(d) * Tsq;
		c.m_h.slice(d) = Tsq * arma::inv_sympd(arma::symmatu(b)) * Tsq;
	}
	c.m_valid = true;   // gxe_SigmaInv below needs Z, wt and H

	const arma::subview<double> X =
		m_x_cell_gxe_mt.rows(m_startin_gxe, m_endin_gxe);
	arma::mat x_si_x(X.n_cols, X.n_cols, arma::fill::zeros);
	if(m_gxe_donorcond){
		// The donor engine only needs X' Sigma^-1 X, not the N x p SiX
		// matrix itself.  Avoid retaining another large cell-level object.
		for(unsigned int j = 0; j < X.n_cols; j++){
			const arma::vec si_x_col = gxe_sigma_inv(X.col(j));
			x_si_x.col(j) = X.t() * si_x_col;
		}
		c.m_si_x.reset();
	}else{
		c.m_si_x.set_size(n, X.n_cols);
		for(unsigned int j = 0; j < X.n_cols; j++){
			c.m_si_x.col(j) = gxe_sigma_inv(X.col(j));
		}
		x_si_x = X.t() * c.m_si_x;
	}
	c.m_x_si_x_inv = arma::inv_sympd(arma::symmatu(x_si_x));

	if(!m_gxe_donorcond){
		return;
	}

	// Build the sufficient statistics used by the donor-aggregate engine.
	// This setup is paid once per gene/trait and replaces all cell-length
	// Sigma^-1 and nuisance-projection work inside the marker/context loop.
	const unsigned int K = t_ne;
	const unsigned int p = X.n_cols;
	c.m_ne = K;
	c.m_info_11_d.zeros(D);
	c.m_info_1c_d.zeros(D, K);
	c.m_info_cc_d.zeros(D, K);
	c.m_proj_1_d.zeros(p, D);
	c.m_proj_c_d.zeros(p, D, K);
	c.m_score_1_d.zeros(D);
	c.m_score_c_d.zeros(D, K);
	c.m_adj_1_d.zeros(p, D);
	c.m_adj_c_d.zeros(p, D, K);
	c.m_residual_adj_d.zeros(p, D);

	const arma::subview<double> xv =
		m_xv_gxe_mt.rows(m_startip_gxe, m_endip_gxe);
	const arma::subview<double> b =
		m_xxvx_inv_gxe_mt.rows(m_startin_gxe, m_endin_gxe);
	const arma::vec eff_res =
		m_res_gxe_mt.col(m_itrait) % m_var_weights_gxe_mt.col(m_itrait) / c.m_tau0;

	if(xv.n_cols != n || b.n_rows != n || eff_res.n_elem != n){
		Rcpp::stop("Cannot build donor GxE cache: inconsistent cell-level dimensions");
	}

	const arma::vec one(n, arma::fill::ones);
	const arma::vec si1 = gxe_sigma_inv(one);
	for(unsigned int i = 0; i < n; i++){
		const unsigned int d = m_i_longl_vec(i);
		c.m_info_11_d(d) += si1(i);
		c.m_proj_1_d.col(d) += X.row(i).t() * si1(i);
		c.m_score_1_d(d) += eff_res(i);
		c.m_adj_1_d.col(d) += xv.col(i);
		c.m_residual_adj_d.col(d) += b.row(i).t() * eff_res(i);
	}

	for(unsigned int k = 0; k < K; k++){
		const arma::vec context =
			t_emat.col(m_itrait * K + k);
		const arma::vec si_c = gxe_sigma_inv(context);
		for(unsigned int i = 0; i < n; i++){
			const unsigned int d = m_i_longl_vec(i);
			c.m_info_1c_d(d, k) += si_c(i);
			c.m_info_cc_d(d, k) += context(i) * si_c(i);
			c.m_proj_c_d.slice(k).col(d) += X.row(i).t() * si_c(i);
			c.m_score_c_d(d, k) += eff_res(i) * context(i);
			c.m_adj_c_d.slice(k).col(d) += xv.col(i) * context(i);
		}
	}
	c.m_residual_adj_total = arma::sum(c.m_residual_adj_d, 1);
	c.m_donor_valid = true;
}


arma::vec SAIGEClass::gxe_sigma_inv(const arma::vec & t_v){
	const GxECondCache & C = m_gxe_cache.at(m_itrait);
	unsigned int n = t_v.n_elem;
	unsigned int D = C.m_h.n_slices;
	arma::vec wv = C.m_wt % t_v;
	arma::mat b(C.m_q, D, arma::fill::zeros);
	for(unsigned int i = 0; i < n; i++){
		unsigned int d = m_i_longl_vec(i);
		for(unsigned int j = 0; j < C.m_q; j++){
			b(j, d) += wv(i) * C.m_z(i, j);
		}
	}
	arma::mat c(C.m_q, D);
	for(unsigned int d = 0; d < D; d++){
		c.col(d) = C.m_h.slice(d) * b.col(d);
	}
	arma::vec x = wv;
	for(unsigned int i = 0; i < n; i++){
		unsigned int d = m_i_longl_vec(i);
		double s = 0;
		for(unsigned int j = 0; j < C.m_q; j++){
			s += C.m_z(i, j) * c(j, d);
		}
		x(i) -= C.m_wt(i) * s;
	}
	return x;
}


// Called once per marker (before the context loop) with the X-adjusted cell-level G.
void SAIGEClass::prepare_gxe_cond_g(arma::vec & t_gtilde_g, const arma::mat & t_emat, unsigned int t_ne){
	if(m_gxe_cache.size() <= m_itrait){
		m_gxe_cache.resize(m_itrait + 1);
	}
	if(!m_gxe_cache.at(m_itrait).m_valid){
		build_gxe_cache(t_emat, t_ne);
	}
	const GxECondCache & c = m_gxe_cache.at(m_itrait);
	m_gxe_gtilde_g = t_gtilde_g;
	m_gxe_si_g = gxe_sigma_inv(t_gtilde_g);
	m_gxe_a_g = c.m_si_x.t() * t_gtilde_g;
	m_gxe_i11 = arma::dot(t_gtilde_g, m_gxe_si_g) - arma::as_scalar(m_gxe_a_g.t() * c.m_x_si_x_inv * m_gxe_a_g);
	m_gxe_tg = arma::dot(t_gtilde_g, m_res_gxe_mt.col(m_itrait) % m_var_weights_gxe_mt.col(m_itrait)) / c.m_tau0;
}


// Donor-aggregate equivalent of prepare_gxe_condG().  The raw genotype is
// donor-level, so all exact information and score terms can be formed from
// the sufficient statistics cached once in build_gxe_cache().
void SAIGEClass::prepare_gxe_cond_g_donor(const arma::vec & t_donor_g,
                                         const arma::mat & t_emat,
                                         unsigned int t_ne){
	if(m_gxe_cache.size() <= m_itrait){
		m_gxe_cache.resize(m_itrait + 1);
	}
	if(!m_gxe_cache.at(m_itrait).m_valid){
		build_gxe_cache(t_emat, t_ne);
	}
	const GxECondCache & c = m_gxe_cache.at(m_itrait);
	if(!c.m_donor_valid){
		Rcpp::stop("Donor GxE conditioning cache is unavailable");
	}
	if(t_donor_g.n_elem != c.m_info_11_d.n_elem){
		Rcpp::stop("Donor genotype length does not match the GxE donor cache");
	}

	m_gxe_donor_g = t_donor_g;
	m_gxe_a_g = c.m_proj_1_d * t_donor_g;
	m_gxe_alpha_g = c.m_adj_1_d * t_donor_g;
	const arma::vec g2 = arma::square(t_donor_g);
	m_gxe_i11 = arma::dot(g2, c.m_info_11_d) -
		arma::as_scalar(m_gxe_a_g.t() * c.m_x_si_x_inv * m_gxe_a_g);

	m_gxe_tg = arma::dot(t_donor_g, c.m_score_1_d) -
		arma::dot(m_gxe_alpha_g, c.m_residual_adj_total);
}


// Exact conditional GxE test using donor-level sufficient statistics.  This
// is algebraically identical to the cell engine; only the accumulation order
// changes.  No variance-ratio approximation is used here.
void SAIGEClass::get_marker_pval_gxe_donor(
	unsigned int t_context_index,
	bool t_issw_v,
	double& t_beta_c,
	double& t_se_beta_c,
	double& t_pval_c,
	double& t_pval_no_spa_c,
	double& t_tstat_c,
	double& t_var_t_c,
	arma::rowvec & t_g1tilde_p_g2tilde){

	const GxECondCache & c = m_gxe_cache.at(m_itrait);
	if(!c.m_donor_valid || t_context_index >= c.m_ne){
		Rcpp::stop("Invalid donor GxE context cache");
	}

	const arma::vec g2 = arma::square(m_gxe_donor_g);
	const arma::vec a_ge = c.m_proj_c_d.slice(t_context_index) * m_gxe_donor_g;
	const double i21 = arma::dot(g2, c.m_info_1c_d.col(t_context_index)) -
		arma::as_scalar(a_ge.t() * c.m_x_si_x_inv * m_gxe_a_g);
	const double i22 = arma::dot(g2, c.m_info_cc_d.col(t_context_index)) -
		arma::as_scalar(a_ge.t() * c.m_x_si_x_inv * a_ge);

	t_g1tilde_p_g2tilde.set_size(1);
	t_g1tilde_p_g2tilde(0) = i21;

	double coef_gxe_c = 0.0;
	if(m_gxe_i11 > 0.0){
		coef_gxe_c = i21 / m_gxe_i11;
	}

	const arma::vec alpha_ge =
		c.m_adj_c_d.slice(t_context_index) * m_gxe_donor_g;
	const double tge = arma::dot(
		m_gxe_donor_g,
		c.m_score_c_d.col(t_context_index)
	) - arma::dot(alpha_ge, c.m_residual_adj_total);

	const double s_c = tge - coef_gxe_c * m_gxe_tg;
	const double a_bread_c = i22 - coef_gxe_c * i21;
	double score_variance = a_bread_c;

	if(t_issw_v){
		const arma::vec delta_alpha = alpha_ge - coef_gxe_c * m_gxe_alpha_g;
		arma::vec q_donor = m_gxe_donor_g %
			(c.m_score_c_d.col(t_context_index) - coef_gxe_c * c.m_score_1_d);
		q_donor -= c.m_residual_adj_d.t() * delta_alpha;

		const double q_bar = arma::mean(q_donor);
		score_variance = arma::accu(arma::square(q_donor - q_bar));
		const unsigned int n_donors = q_donor.n_elem;
		if(n_donors > (unsigned int)m_p_gxe){
			score_variance *=
				(double)n_donors / (double)(n_donors - m_p_gxe);
		}
	}

	t_tstat_c = s_c;
	t_var_t_c = score_variance;

	if(!std::isfinite(a_bread_c) || !std::isfinite(score_variance) ||
	   a_bread_c <= std::pow(10.0, -5.0) ||
	   score_variance <= std::pow(10.0, -5.0)){
		t_beta_c = 0.0;
		t_se_beta_c = 0.0;
		t_pval_no_spa_c = 1.0;
		t_pval_c = 1.0;
		return;
	}

	const double stat_c = s_c * s_c / score_variance;
	boost::math::chi_squared chisq_dist(1);
	t_pval_no_spa_c = boost::math::cdf(complement(chisq_dist, stat_c));
	t_pval_c = t_pval_no_spa_c;
	t_beta_c = s_c / a_bread_c;
	t_se_beta_c = std::sqrt(score_variance) / a_bread_c;

	// Match the existing post-processing used when the normal statistic is
	// beyond SPAcutoff.  The p-value remains the normal/chi-square p-value.
	if((m_trait_type == "binary" || m_trait_type == "count") &&
	   t_pval_no_spa_c != 1.0 && stat_c > std::pow(m_spa_cutoff, 2.0)){
		boost::math::normal ns;
		try {
			const double q = std::fabs(
				boost::math::quantile(ns, t_pval_c / 2.0)
			);
			t_se_beta_c = std::fabs(t_beta_c) / q;
		} catch (const std::overflow_error&) {
			t_se_beta_c = 0.0;
		}
	}
}



// revised
// need to add sparse Sigma version
// This function only uses variance ratio and does not use sparse GRM
void SAIGEClass::get_marker_pval_gxe(arma::vec & t_g_vec,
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
				bool t_issw_v){

  std::string t_pval_str;
  double t_var2, t_spa_pval;
  double alt_freq0;
  arma::vec t_g_vec0 = t_g_vec;
  arma::uvec index_non_zero_vec0_arma = t_i_index;
  arma::uvec index_zero_vec0_arma = t_i_index_com_vec;


	score_test_gxe(t_g_vec0, t_beta, t_se_beta, t_pval_str, t_alt_freq, t_tstat, t_var1, t_var2, t_gtilde, t_p2_vec, t_gy, t_is_region, index_non_zero_vec0_arma, t_pval);

        //scoreTestFast_gxe(t_GVec0, indexNonZeroVec0_arma, t_Beta, t_seBeta, t_pval_str, altFreq0, t_Tstat, t_var1, t_var2, t_pval);


 t_is_gtilde = true;

 if(!t_is_gtilde){
        get_adj_g_fast_gxe(t_g_vec, t_gtilde, index_non_zero_vec0_arma);
   }


//std::cout << "here is_gtilde" << std::endl;

//std::cout << "t_pval " << t_pval << std::endl;


	double coef_gxe_c = 0;   // Cov(T_GE,T_G)/Var(T_G), model-based path only
	if(m_gxe_modelcond){
		// exact moments under the null model (see build_gxe_cache)
		const GxECondCache & c = m_gxe_cache.at(m_itrait);
		arma::vec si_ge = gxe_sigma_inv(t_gtilde);
		arma::vec a_ge = c.m_si_x.t() * t_gtilde;
		double i21 = arma::dot(t_gtilde, m_gxe_si_g) - arma::as_scalar(a_ge.t() * c.m_x_si_x_inv * m_gxe_a_g);
		double i22 = arma::dot(t_gtilde, si_ge) - arma::as_scalar(a_ge.t() * c.m_x_si_x_inv * a_ge);
		t_g1tilde_p_g2tilde.set_size(1);
		t_g1tilde_p_g2tilde(0) = i21;
		if(m_gxe_i11 > 0){
			coef_gxe_c = i21 / m_gxe_i11;
		}
		t_tstat_c = t_tstat - coef_gxe_c * m_gxe_tg;
		t_var_t_c = i22 - coef_gxe_c * i21;
	}else{
        t_g1tilde_p_g2tilde = sqrt(m_var_ratio_val) * t_gtilde.t() * (m_p2_mat_cond.cols(m_startic, m_endic));
        arma::vec t_tstat_ctemp =  t_g1tilde_p_g2tilde * (m_var_inv_mat_cond.cols(m_startic, m_endic)) * (m_tstat_cond.subvec(m_startic, m_endic));
//std::cout << "here is_gtilde 2" << std::endl;
	//std::cout << "t_Tstat " << t_Tstat << std::endl;
	//std::cout << "t_Tstat_ctemp(0) " << t_Tstat_ctemp(0) << std::endl;
	//m_Tstat_cond.print("m_Tstat_cond");
	//t_G1tilde_P_G2tilde.print("t_G1tilde_P_G2tilde");
	//m_VarInvMat_cond.print("m_VarInvMat_cond");
        t_tstat_c = t_tstat - t_tstat_ctemp(0);
//std::cout << "here is_gtilde 4" << std::endl;
        arma::vec t_var_t_ctemp = t_g1tilde_p_g2tilde * (m_var_inv_mat_cond.cols(m_startic, m_endic)) * (t_g1tilde_p_g2tilde.t());
//std::cout << "here is_gtilde 5" << std::endl;
        t_var_t_c = t_var1 - t_var_t_ctemp(0);
	}
        double a_bread_c = t_var_t_c;   // model-based information (bread); saved before optional sandwich overwrite of t_varT_c below
        //std::cout << "t_varT_c " << t_varT_c << " t_var1 " << t_var1 << " t_varT_ctemp(0) " << t_varT_ctemp(0) << std::endl;
	//std::cout << "t_Tstat_c " << t_Tstat_c << " t_Tstat " << t_Tstat << " t_Tstat_ctemp(0) " << t_Tstat_ctemp(0) << std::endl;
//std::cout << "here is_gtilde 6" << std::endl;

	// Sandwich variance: cluster by donor, take max with model-based variance
	if(m_i_longl_mat.n_cols > 0 && t_issw_v) {
	    // use gxe cell-level residuals (m_res_gxe_mt) to match t_gtilde and P2G_c dimensions
	    arma::vec eff_res = m_res_gxe_mt.col(m_itrait) % m_var_weights_gxe_mt.col(m_itrait)
	                        / m_tauvec_mt(0, m_itrait);
	    arma::vec score_cell;
	    if(m_gxe_modelcond){
	        // per-donor contribution of T_c = sum_i res_i (ge~_i - coef * g~_i), as in step 1
	        score_cell = eff_res % (t_gtilde - coef_gxe_c * m_gxe_gtilde_g);
	    }else{
	        arma::vec c_coeff_vec = m_var_inv_mat_cond.cols(m_startic, m_endic) *
	                                m_tstat_cond.subvec(m_startic, m_endic);
	        arma::vec p2_g_c = m_p2_mat_cond.cols(m_startic, m_endic) * c_coeff_vec;
	        score_cell = t_gtilde % (eff_res - std::sqrt(m_var_ratio_val) * p2_g_c);
	    }
	    int n_donors = (int)m_i_longl_mat.n_cols;
	    arma::vec q_donor(n_donors, arma::fill::zeros);
	    for(int i = 0; i < (int)score_cell.n_elem; i++){
	        q_donor(m_i_longl_vec(i)) += score_cell(i);
	    }
	    double q_bar = arma::mean(q_donor);
	    double var_sandwich = 0.0;
	    for(int j = 0; j < n_donors; j++){
	        double dev = q_donor(j) - q_bar;
	        var_sandwich += dev * dev;
	    }
	    if(n_donors > m_p_gxe){
	        var_sandwich *= (double)n_donors / (double)(n_donors - m_p_gxe);
	    }
	    t_var_t_c = var_sandwich;
	}

    double s_c = t_tstat_c;
    double stat_c = s_c*s_c/t_var_t_c;
     //std::cout << "here is_gtilde 7" << std::endl;
     //std::cout << "t_varT_c " << t_varT_c << std::endl; 		
     //std::cout << "t_Tstat_c " << t_Tstat_c << std::endl; 		


     //std::cout << "t_var1 " << t_var1 << std::endl; 		
     //std::cout << "t_varT_ctemp(0) " << t_varT_ctemp(0) << std::endl; 	
     //std::cout << "std::numeric_limits<double>::min() " << std::numeric_limits<double>::min() << std::endl;
	double pval_no_spa_c; 
     //std::cout << "std::pow(std::numeric_limits<double>::min()) " << std::numeric_limits<double>::min() << std::endl;
     //std::cout << "t_varT_c " << t_varT_c << std::endl;
     if (t_var_t_c <= std::numeric_limits<double>::min() || t_var_t_c <= std::pow(10, -5) || a_bread_c <= std::pow(10, -5)){
     //if (t_varT_c <= 10^-10){
        t_pval_no_spa_c = 1;
        stat_c = 0;
	t_beta_c = 0;
	t_se_beta_c = fabs(t_beta_c) / sqrt(stat_c);
	t_tstat_c = s_c;
	std::string buff_as_std_str_c = "1";
	std::string& t_pval_no_spa_str_c =  buff_as_std_str_c;
	pval_no_spa_c = 1;
     }else{
        boost::math::chi_squared chisq_dist(1);
        t_pval_no_spa_c = boost::math::cdf(complement(chisq_dist, stat_c));

    //std::cout << "t_pval_noSPA_c " << t_pval_noSPA_c << std::endl;
    char p_value_buf_c[100];
    if (t_pval_no_spa_c != 0)
        sprintf(p_value_buf_c, "%.6E", t_pval_no_spa_c);
    else {
        double log10p_c = log10(2.0) - M_LOG10E*stat_c/2 - 0.5*log10(stat_c*2*M_PI);
        int exponent_c = floor(log10p_c);
        double fraction_c = pow(10.0, log10p_c - exponent_c);
        if (fraction_c >= 9.95) {
          fraction_c = 1;
           exponent_c++;
         }
        sprintf(p_value_buf_c, "%.1fE%d", fraction_c, exponent_c);
    }


    std::string buff_as_std_str_c = p_value_buf_c;
    std::string& t_pval_no_spa_str_c = buff_as_std_str_c;
//std::cout << "here is_gtilde 7" << std::endl;

    t_beta_c = s_c/a_bread_c;                 // Beta = U/A (bread), NOT U/sandwich; correct in both model-based and sandwich cases
    t_se_beta_c = sqrt(t_var_t_c)/a_bread_c;    // SE = sqrt(Var)/A: model-based -> 1/sqrt(A); sandwich -> sqrt(B)/A. z=Beta/SE unchanged
    t_tstat_c = s_c;
  //}
  //double pval_noSPA_c;
  try {
        pval_no_spa_c = std::stod(t_pval_no_spa_str_c);
  } catch (const std::invalid_argument&) {
        pval_no_spa_c = 0;
        std::cerr << "Argument is invalid\n";
        //throw;
  } catch (const std::out_of_range&) {
        std::cerr << "Argument is out of range for a double\n";
        //throw;
        pval_no_spa_c = 0;
  }
  
  
  t_pval_no_spa_c = pval_no_spa_c;
}
  //std::cout << "here is_gtilde 8" << std::endl;
  //std::cout << "pval_noSPA_c " << pval_noSPA_c << std::endl;

double q, qinv, m1, na_mu, na_sigma, tol1, p_i_index_com_vec_size;
arma::vec g_nb, g_na, mu_nb, mu_na;
  double gmu_nb;;

    if((m_trait_type == "binary" || m_trait_type == "count")  && pval_no_spa_c != 1 && stat_c > std::pow(m_spa_cutoff,2)){
/*
  	arma::vec mu_vec = m_mu_gxe_mt.col(m_itrait);
         m1 = dot(mu_vec, t_gtilde);
        bool t_isSPAConverge_c;
        double q_c, qinv_c, pval_noadj_c, SPApval_c;


        if(p_iIndexComVecSize >= 0.5 && !m_flagSparseGRM_cur ){
                unsigned int j1 = 0;
                unsigned int j2 = 0;
                gNB = t_gtilde(iIndex);
                gNA = t_gtilde(iIndexComVec);
                muNB = mu_vec(iIndex);
                //muNB = m_mu_mt(iIndex, m_itrait);
                muNA = mu_vec(iIndexComVec);
                //muNA = m_mu_mt(iIndexComVec, m_itrait);
                gmuNB = dot(gNB,muNB);
                NAmu= m1-gmuNB;
        }else{
                gNA.clear();
                gNB.clear();
                muNA.clear();
                gNB.clear();

        }

        if(m_traitType == "binary"){
                q_c = t_Tstat_c/sqrt(t_varT_c/t_var2) + m1;

                if((q_c-m1) > 0){
                        qinv_c = -1 * std::abs(q_c-m1) + m1;
                }else if ((q_c-m1) == 0){
                        qinv_c =  m1;
                }else{
                        qinv_c = std::abs(q_c-m1) + m1;
                }
        }else if(m_traitType == "count"){
                q_c = t_Tstat_c/sqrt(t_varT_c/t_var2);
                qinv = -q_c;
		NAsigma = t_var2 - arma::sum(muNB % arma::pow(gNB,2));
        }

        bool logp=false;

std::cout << "here is_gtilde 9" << std::endl;


        if(p_iIndexComVecSize >= 0.5 && !m_flagSparseGRM_cur){
                //std::cout << "SPA_fast " << std::endl;
                SPA_fast(mu_vec, t_gtilde, q_c, qinv_c, pval_noadj_c, false, gNA, gNB, muNA, muNB, NAmu, NAsigma, tol1, m_traitType, SPApval_c, t_isSPAConverge_c);
        }else{
                std::cout << "SPA " << std::endl;
                SPA(mu_vec, t_gtilde, q_c, qinv_c, pval_noadj_c, tol1, logp, m_traitType, SPApval_c, t_isSPAConverge_c);
        }
*/
	//std::cout << "here is_gtilde 10" << std::endl;
        boost::math::normal ns;
        t_pval_c =pval_no_spa_c;
        //t_pval_c = SPApval_c;
        double t_qval_c;
        try {
           t_qval_c = boost::math::quantile(ns, t_pval_c/2);
           t_qval_c = fabs(t_qval_c);
           t_se_beta_c = fabs(t_beta_c)/t_qval_c;
        }catch (const std::overflow_error&) {
          t_qval_c = std::numeric_limits<double>::infinity();
          t_se_beta_c = 0;
        }
    }else{
     t_pval_c = t_pval_no_spa_c;
    
    }
   }




void SAIGEClass::get_adj_g_fast_gxe(arma::vec & t_g_vec, arma::vec & t_g, arma::uvec & t_i_index)
{

  //arma::vec t_GVec0 = t_GVec;
  arma::uvec index_non_zero_vec0_arma = t_i_index;
  // To increase computational efficiency when lots of GVec elements are 0
  arma::vec m_xvg_gxe(m_p_gxe, arma::fill::zeros);
  //arma::mat m_XV_gxe_mt_sub(m_p_gxe, m_XV_gxe_mt.n_cols);
  for(int i = 0; i < index_non_zero_vec0_arma.n_elem; i++){
  	//m_XV_gxe_mt_sub = m_XV_gxe_mt.rows(m_startip_gxe, m_endip_gxe);
	//m_XVG_gxe += m_XV_gxe_mt_sub.col(indexNonZeroVec0_arma(i)) * t_GVec0(indexNonZeroVec0_arma(i)); 
        m_xvg_gxe += m_xv_gxe_mt.rows(m_startip_gxe, m_endip_gxe).col(index_non_zero_vec0_arma(i)) * t_g_vec(index_non_zero_vec0_arma(i));
  }
  t_g = t_g_vec - m_xxvx_inv_gxe_mt.rows(m_startin_gxe, m_endin_gxe) * m_xvg_gxe;
}

void SAIGEClass::score_test_gxe(arma::vec & t_g_vec,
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
                     double & t_pval){
    arma::vec sm, var2m;
    double s, var2;
    get_adj_g_fast_gxe(t_g_vec, t_gtilde, t_index_for_non_zero);
    //getadjG(t_GVec, t_gtilde);


    if(t_is_region && m_trait_type == "binary"){
      t_gy = dot(t_gtilde, m_y_gxe_mt.col(m_itrait));
    }

    s = dot(t_gtilde, m_res_gxe_mt.col(m_itrait) % m_var_weights_gxe_mt.col(m_itrait));

    //std::cout << "S scoreTest_gxe " << S << std::endl;

    s = s/m_tauvec_mt(0,m_itrait);

    double var_ratio_val_var2 = m_var_ratio_val;

   if(!m_flag_sparse_grm_cur){
      t_p2_vec = t_gtilde % (m_mu2_gxe_mt.col(m_itrait)) *(m_tauvec_mt(0,m_itrait));
      //t_P2Vec = t_gtilde % m_mu2;
      var2m = dot(t_p2_vec, t_gtilde);
    }else{
      if(m_sigma_mat_sp.n_rows > 2){
      //t_P2Vec = arma::spsolve(m_SigmaMat_sp, t_gtilde);
      t_p2_vec = m_sigma_mat_sp * t_gtilde;
      var2m = dot(t_p2_vec, t_gtilde);
      if(m_is_var_psadj){
        var_ratio_val_var2 = 1;
        var2m = var2m - t_gtilde.t() * m_sigma_i_xx_sigma_i_x * m_x.t() * t_p2_vec;
      }
     }else{
        //t_P2Vec = m_sigmainvG_noV;
        t_p2_vec = get_sigma_g_v(t_gtilde, 500, 1e-5);
        var2m = dot(t_p2_vec, t_gtilde);
      if(m_is_var_psadj){
        var_ratio_val_var2 = 1;
        var2m = var2m - t_gtilde.t() * m_sigma_i_xx_sigma_i_x * m_x.t() * t_p2_vec;
      }
     }
    }

    var2 = var2m(0,0);
    //std::cout << "var2 Scoretest_gxe " << var2 << std::endl;
    //std::cout << "m_varRatioVal " << m_varRatioVal << std::endl;
    //double var1 = var2 * m_varRatioVal;
    double var1 = var2 * var_ratio_val_var2;
    //std::cout << "var1 Scoretest_gxe " << var1 << std::endl;
    double stat = s*s/var1;
    //double t_pval;
    //std::cout << "S " << S << std::endl;
    //std::cout << "var1 " << var1 << std::endl;

    //if (var1 <= std::pow(std::numeric_limits<double>::min(), 2)){
    if (var1 <= std::numeric_limits<double>::min()){
        t_pval = 1;
    }else{
        boost::math::chi_squared chisq_dist(1);
        t_pval = boost::math::cdf(complement(chisq_dist, stat));
    }
    //std::cout << "t_pval Scoretest_gxe " << t_pval << std::endl;
/*
    char pValueBuf[100];
    if (t_pval != 0)
        sprintf(pValueBuf, "%.6E", t_pval);
    else {
        double log10p = log10(2.0) - M_LOG10E*stat/2 - 0.5*log10(stat*2*M_PI);
        int exponent = floor(log10p);
        double fraction = pow(10.0, log10p - exponent);
        if (fraction >= 9.95) {
          fraction = 1;
           exponent++;
         }
        sprintf(pValueBuf, "%.1fE%d", fraction, exponent);
    }
    std::string buffAsStdStr = pValueBuf;
    t_pval_str = buffAsStdStr;
*/
    t_beta = s/var1;
    t_se_beta = fabs(t_beta) / sqrt(fabs(stat));
    t_tstat = s;
    t_var1 = var1;
    t_var2 = var2;
}


void SAIGEClass::score_test_fast_gxe(arma::vec & t_g_vec,
                     arma::uvec & t_index_for_non_zero,
                     double& t_beta,
                     double& t_se_beta,
                     std::string& t_pval_str,
                     double t_alt_freq,
                     double &t_tstat,
                     double &t_var1,
                     double &t_var2,
                     double & t_pval){

    arma::vec g1 = t_g_vec.elem(t_index_for_non_zero);
    arma::vec m_var_weightsvec_new_sub = m_var_weights_gxe_mt.col(m_itrait);
    arma::vec m_var_weightsvec_new = m_var_weightsvec_new_sub.elem(t_index_for_non_zero);
//    std::cout << "m_startin_gxe " << m_startin_gxe << " " << m_endin_gxe << std::endl;
//    std::cout << "m_startip_gxe " << m_startip_gxe << " " << m_endip_gxe << std::endl;
//    std::cout << "m_X_gxe_mt.rows " << m_X_gxe_mt.n_rows << " " <<  m_X_gxe_mt.n_cols <<  std::endl;
    arma::mat x_gxe_mt = m_x_gxe_mt.rows(m_startin_gxe, m_endin_gxe);
    arma::mat x1 = x_gxe_mt.rows(t_index_for_non_zero);
    //arma::mat X1 = (m_X_gxe_mt.rows(m_startip_gxe, m_endip_gxe)).cols(t_indexForNonZero);
//    std::cout << "m_XVX_inv_XV_gxe_mt.rows " << m_XVX_inv_XV_gxe_mt.n_rows << " " <<  m_XVX_inv_XV_gxe_mt.n_cols <<  std::endl;
    arma::mat xvx_inv_xv_gxe_mt = m_xvx_inv_xv_gxe_mt.rows(m_startin_gxe, m_endin_gxe);
    arma::mat a1 = xvx_inv_xv_gxe_mt.rows(t_index_for_non_zero);
    //arma::mat A1 = (m_XVX_inv_XV_gxe_mt.rows(m_startip_gxe, m_endip_gxe)).cols(t_indexForNonZero);
    arma::vec mu21;
    arma::vec res_gxe_vec = m_res_gxe_mt.col(m_itrait);
    arma::vec res1 = res_gxe_vec.elem(t_index_for_non_zero);
    res1 = res1 % m_var_weightsvec_new;
    arma::vec z = a1.t() * g1;
    arma::vec b = x1 * z;
    arma::vec g1_tilde = g1 - b;
    double var1, var2, s, s1, s2, g1tildemu2;
    arma::vec s_a2;
    double bmu2;
    arma::mat  zt_xvxz = z.t() * m_xvx_gxe_mt * z;
//    std::cout << "OKKKKK\n";
    if(m_trait_type == "binary" || m_trait_type == "count"){

	arma::vec mu2_gxe_vec = m_mu2_gxe_mt.col(m_itrait);
      mu21  = mu2_gxe_vec.elem(t_index_for_non_zero);
//      std::cout << "OKKKKKa\n";
      g1tildemu2 = dot(square(g1_tilde), mu21);
//      std::cout << "OKKKKKb\n";
      bmu2 = arma::dot(square(b),  mu21);
//      std::cout << "OKKKKKc\n";
      var2 = zt_xvxz(0,0) - bmu2 + g1tildemu2;
//      std::cout << "OKKKKK1\n";
    }else if(m_trait_type == "quantitative" || m_trait_type == "count_nb"){
      bmu2 = dot(g1, b % m_var_weightsvec_new);
      //Bmu2 = dot(g1, B);
      var2 = zt_xvxz(0,0)*m_tauvec[0] +  dot(g1,g1 % m_var_weightsvec_new) - 2*bmu2;
      //var2 = ZtXVXZ(0,0)*m_tauvec[0] +  dot(g1,g1) - 2*Bmu2;
    }

    var1 = var2 * m_var_ratio_val;
  //    std::cout << "OKKKKK1\n";
    s1 = dot(res1, g1_tilde);
  //    std::cout << "OKKKKK1a\n";
    arma::mat res1_x1_temp = (res1.t()) * x1;
  //    std::cout << "OKKKKK1b\n";
    arma::vec res1_x1 = res1_x1_temp.t();
  //    std::cout << "OKKKKK1c\n";
  //    m_S_a_gxe_mt.print("m_S_a_gxe_mt");
  //    res1X1.print("res1X1");
    s_a2 = m_s_a_gxe_mt.col(m_itrait) - res1_x1;
    s2 = - arma::dot(s_a2,  z);
  //    std::cout << "OKKKKK1d\n";
    s = s1 + s2;
    s = s/(m_tauvec_mt(0,m_itrait));
  //    std::cout << "OKKKKK2\n";
    double stat = s*s/var1;
    //double t_pval;
/*
    std::cout << "S FastTest " << S << std::endl;
    std::cout << "var1 " << var1 << std::endl;
    std::cout << "m_varRatioVal " << m_varRatioVal << std::endl;
*/

    //if (var1 <= std::pow(std::numeric_limits<double>::min(), 2)){
    if (var1 <= std::numeric_limits<double>::min()){
        t_pval = 1;
    } else{
      boost::math::chi_squared chisq_dist(1);
      t_pval = boost::math::cdf(complement(chisq_dist, stat));
    }


//      std::cout << "OKKKKK3\n";
    char p_value_buf[100];
    if (t_pval != 0)
        sprintf(p_value_buf, "%.6E", t_pval);
    else {
        double log10p = log10(2.0) - M_LOG10E*stat/2 - 0.5*log10(stat*2*M_PI);
        int exponent = floor(log10p);
        double fraction = pow(10.0, log10p - exponent);
        if (fraction >= 9.95) {
          fraction = 1;
           exponent++;
         }
        sprintf(p_value_buf, "%.1fE%d", fraction, exponent);
    }
    std::string buff_as_std_str = p_value_buf;
    t_pval_str = buff_as_std_str;
    t_beta = s/var1;
    t_se_beta = fabs(t_beta) / sqrt(fabs(stat));
    t_tstat = s;
    t_var1 = var1;
    t_var2 = var2;
    //std::cout << "t_pval_str scoreTestFast " << t_pval_str << std::endl;
    //std::cout << "end of scoreTestFast" << std::endl;
}



}
