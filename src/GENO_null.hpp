
#ifndef NullGENO_HPP
#define NULL_GENO_HPP


#define ARMA_USE_SUPERLU 1
//[[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
//[[Rcpp::depends(RcppParallel)]]
#include <RcppParallel.h>
#include <tbb/concurrent_vector.h>
#include <omp.h>
#include <string>
#include <iostream>
#include <fstream>
#include <vector>
#include <memory>
#include <cmath>
#include <ctime>// include this header for calculating execution time
#include <cassert>
#include <boost/date_time.hpp> // for gettimeofday and timeval
#include "getMem.hpp"
using namespace Rcpp;
using namespace std;
using namespace RcppParallel;

namespace null_geno {

class NullGenoClass{
private:
        //COPY from RVTEST:
        // we reverse the two bits as defined in PLINK format
        const static unsigned char HOM_REF = 0x0;  // 0b00 ;
        const static unsigned char HET = 0x2;      // 0b10 ;
        const static unsigned char HOM_ALT = 0x3;  // 0b11 ;
        const static unsigned char MISSING = 0x1;  // 0b01 ;

	arma::sp_fmat m_i_longl_mat;
	arma::sp_fmat m_t_longl_mat;
	arma::uvec m_i_longl_vec;
	arma::fvec m_t_longl_vec;

	void set_std_geno_look_up_arr(float t_maf_val, float t_invsd_val, arma::fvec & t_std_geno_look_up_arr);
	void set_genotype(unsigned char* t_c, const int t_pos, const int t_geno);
	void init_one_snp_geno();
	void get_one_snp_geno_at_beginning(size_t t_snp_idx, vector<int> & t_index_na, vector<unsigned char> & t_geno_vec_one_marker_old, float & t_alt_freq, float & t_missing_rate, int & t_mac,  int & t_allele_count, bool & t_pass_qc, size_t t_snp_idx_new, bool & t_pass_var_ratio , size_t t_snp_idx_vr);

public:
	//to chunk the geno vector to avoid large continuous memory usage
        int m_num_markers_of_each_array;
        int m_num_of_geno_array;
        int m_num_markers_of_last_array;
        std::vector< std::unique_ptr< std::vector<unsigned char> > > m_geno_vec_of_pointers;
        ///////////
        std::vector< std::unique_ptr< std::vector<unsigned char> > > m_geno_vec_of_pointers_for_var_ratio;
        //arma::fvec g_cateVarRatioMinMACVecExclude;
        //arma::fvec g_cateVarRatioMaxMACVecInclude;
        float m_min_mac_var_ratio;
        float m_max_mac_var_ratio;
        bool m_is_var_ratio = false;
        int m_number_of_markers_var_ratio = 0;
        int m_number_of_markers_var_ratio_common = 0;
        arma::ivec m_rand_marker_ind_for_vr;
        std::vector<float>      m_invstdv_vec0_for_var_ratio;
        arma::fvec      m_invstdv_vec_for_var_ratio;
         std::vector<float>      m_allele_freq_vec0_for_var_ratio;
        arma::fvec      m_allele_freq_vec_for_var_ratio;
        std::vector<int>      m_mac_vec0_for_var_ratio;
        std::vector<int>      m_marker_index_vec0_for_var_ratio;
        arma::ivec m_mac_vec_for_var_ratio;
        arma::ivec m_marker_index_vec_for_var_ratio;
	        //vector<unsigned char> genoVec;
        size_t m_m;
        size_t m_n;
        size_t m_nnomissing;
        std::vector<float>      m_invstdv_vec0;
        arma::fvec      m_invstdv_vec;
        vector<int>     m_ptr_sub_sample_in_geno;
        std::vector<bool> m_indicator_geno_samples_with_pheno_in;
        std::vector<float>      m_allele_freq_vec0;
        arma::fvec      m_allele_freq_vec;
        arma::ivec      m_one_snp_geno;
        arma::fvec      m_one_snp_std_geno;
        arma::fvec      m_diag_std;
        arma::fvec      m_diag_std_loco;
        arma::fmat      m_mtx_diag_std_loco;


        std::vector<int>        m_mac_vec0; //for variance ratio based on different MAC categories
        arma::ivec      m_mac_vec;
        arma::ivec      m_sub_marker_index; //for sparse GRM
        arma::fmat      m_std_geno_multi_markers_mat;
        std::vector<float> m_std_geno_for_samples; //for sparse GRM
        std::vector<float>     m_kin_value_vec_final;
        float m_relatedness_cutoff;
        float m_max_missing_rate;
	        float m_min_maf_to_construct_grm;


        tbb::concurrent_vector< std::pair<int, int> > m_indice_vec;
        arma::ivec m_xout;
        arma::ivec m_yout;
        bool m_set_kin_diag_to_one;
        int m_number_of_markers_with_maf_ge_min_maf_to_construct_grm = 0;
        std::vector<bool> m_markers_with_maf_ge_min_maf_to_construct_grm_ind_vec;


        size_t m_msub;
        int m_start_index;
	int m_end_index;
        int m_chrom_index;


        arma::ivec m_start_index_vec;
        arma::ivec m_end_index_vec;
        arma::ivec m_start_index_vec_for_vr;
        arma::ivec m_end_index_vec_for_vr;


        int m_msub_maf_ge_min_maf_to_construct_grm;

        int m_msub_maf_ge_min_maf_to_construct_grm_single_chr;
        arma::ivec m_msub_maf_ge_min_maf_to_construct_grm_by_chr;

        unsigned char m_genotype_buffer[4];
        int m_geno_idx;
        int m_size_of_esi;
        unsigned char m_bits_val[8];

	//look-up table in a 2D array for sparseKin
        float m_s_kin_look_up_arr[3][3] = {{0}};

	//look-up table for std geno
        //float stdGenoLookUpArr[3] = {0};
	//
	//
	//NullGenoClass(std::string bedfile, std::string bimfile, std::string famfile, std::vector<int> & subSampleInGeno, std::vector<bool> & indicatorGenoSamplesWithPheno, float memoryChunk, bool  isDiagofKinSetAsOne);
	NullGenoClass();



        void set_sparse_kin_look_up_arr(float t_maf_val, float t_invsd_val);

	void set_start_end_index_vec(arma::ivec & t_start_index_vec, arma::ivec & t_end_index_vec);




	arma::ivec * get_one_snp_geno(size_t t_snp_idx);

	arma::ivec * get_one_snp_geno_for_var_ratio(size_t t_snp_idx);


	int get_one_snp_std_geno(size_t t_snp_idx, arma::fvec * t_out );

	arma::fvec * get_diag_of_std_geno();

	arma::fvec * get_diag_of_std_geno_loco();

	void set_geno_obj(std::string t_bedfile, std::string t_bimfile, std::string t_famfile, std::vector<int> & t_sub_sample_in_geno, std::vector<bool> & t_indicator_geno_samples_with_pheno, float t_memory_chunk, bool  t_is_diag_of_kin_set_as_one);


	int get_m() const;
	int get_number_of_markers_with_maf_ge_min_maf_to_construct_grm() const;

	int get_msub() const;
	int get_start_index() const;
	int get_end_index() const;
        int get_nnomissing() const;
	int get_msub_maf_ge_min_maf_to_construct_grm_in() const;
	int get_msub_maf_ge_min_maf_to_construct_grm_single_chr_in() const;
 
	
};

}

#endif	
