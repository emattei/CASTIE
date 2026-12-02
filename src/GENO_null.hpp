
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
public:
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

	// Main.cpp's uses of the data, inline so they compile to the direct member access they replace.
	bool get_is_kin_diag_set_to_one() const { return m_set_kin_diag_to_one; }
	bool get_is_var_ratio() const { return m_is_var_ratio; }
	const arma::fvec & get_allele_freq_vec() const { return m_allele_freq_vec; }
	const arma::fvec & get_invstdv_vec() const { return m_invstdv_vec; }
	const arma::ivec & get_mac_vec() const { return m_mac_vec; }
	const arma::ivec & get_mac_vec_for_var_ratio() const { return m_mac_vec_for_var_ratio; }
	const arma::ivec & get_marker_index_vec_for_var_ratio() const { return m_marker_index_vec_for_var_ratio; }
	const arma::ivec & get_sub_marker_index() const { return m_sub_marker_index; }
	const std::vector<bool> & get_markers_with_maf_ge_min_maf_to_construct_grm_ind_vec() const { return m_markers_with_maf_ge_min_maf_to_construct_grm_ind_vec; }
	const arma::fmat & get_std_geno_multi_markers_mat() const { return m_std_geno_multi_markers_mat; }
	// Not const: the related-pair worker in Main.cpp appends to it in parallel.
	tbb::concurrent_vector< std::pair<int, int> > & get_indice_vec() { return m_indice_vec; }

	void set_var_ratio_mac_range(float t_min_mac_var_ratio, float t_max_mac_var_ratio, bool t_is_var_ratio){
		m_min_mac_var_ratio = t_min_mac_var_ratio;
		m_max_mac_var_ratio = t_max_mac_var_ratio;
		m_is_var_ratio = t_is_var_ratio;
	}
	void set_min_maf_to_construct_grm(float t_min_maf){ m_min_maf_to_construct_grm = t_min_maf; }
	void set_max_missing_rate(float t_max_missing_rate){ m_max_missing_rate = t_max_missing_rate; }
	void set_relatedness_cutoff(float t_relatedness_cutoff){ m_relatedness_cutoff = t_relatedness_cutoff; }

	// Fills the one-marker buffer and returns it.
	arma::fvec * get_one_snp_std_geno(size_t t_snp_idx){
		get_one_snp_std_geno(t_snp_idx, &m_one_snp_std_geno);
		return &m_one_snp_std_geno;
	}
	void clear_one_snp_std_geno(){ m_one_snp_std_geno.clear(); }

	// Frees the packed genotypes once the fit and the variance ratios are done.
	void free_geno_buffers(){
		m_geno_vec_of_pointers.clear();
		m_geno_vec_of_pointers_for_var_ratio.clear();
	}
	void free_marker_data(){
		m_invstdv_vec.clear();
		m_ptr_sub_sample_in_geno.clear();
		m_allele_freq_vec.clear();
		m_one_snp_geno.clear();
		m_one_snp_std_geno.clear();
		m_diag_std.clear();
	}

	// LOCO: leaves out the markers in [t_start_index, t_end_index] of chromosome t_chrom_index.
	void set_start_end_index(int t_start_index, int t_end_index, int t_chrom_index){
		m_start_index = t_start_index;
		m_end_index = t_end_index;
		m_msub = 0;
		m_chrom_index = t_chrom_index;

		for(size_t i=0; i< m_m; i++){
			if(i < t_start_index || i > t_end_index){
				if(m_allele_freq_vec[i] >= m_min_maf_to_construct_grm && m_allele_freq_vec[i] <= 1-m_min_maf_to_construct_grm){
					m_msub = m_msub + 1;
				}
			}
		}
	}

	// LOCO diagonal of the GRM for each chromosome in m_start_index_vec/m_end_index_vec.
	void set_diag_of_std_geno_loco_by_chr(){
		int nnomissing = get_nnomissing();
		int chrlength = m_start_index_vec.n_elem;
		m_mtx_diag_std_loco.zeros(nnomissing, chrlength);
		m_msub_maf_ge_min_maf_to_construct_grm_by_chr.zeros(chrlength);
		int starti, endi;
		arma::fvec * temp = &m_one_snp_std_geno;
		for(size_t k=0; k< chrlength; k++){
			starti = m_start_index_vec[k];
			endi = m_end_index_vec[k];
			if((starti != -1) && (endi != -1)){
				for(int i=starti; i<= endi; i++){
					get_one_snp_std_geno(i, temp);
					m_mtx_diag_std_loco.col(k) = m_mtx_diag_std_loco.col(k) + (*temp) % (*temp);
					m_msub_maf_ge_min_maf_to_construct_grm_by_chr[k] = m_msub_maf_ge_min_maf_to_construct_grm_by_chr[k] + 1;
				}
				m_mtx_diag_std_loco.col(k) = *get_diag_of_std_geno() - m_mtx_diag_std_loco.col(k);
			}
		}
	}

	// Sparse GRM: the random markers whose standardized genotypes fill m_std_geno_multi_markers_mat.
	void set_sub_marker_index(arma::ivec & t_sub_marker_index){
		m_sub_marker_index = t_sub_marker_index;
		int nnomissing = get_nnomissing();
		m_std_geno_multi_markers_mat.set_size(t_sub_marker_index.n_elem, nnomissing);
	}

	void set_std_geno_multi_markers_mat(){
		int num_sub_markers = m_sub_marker_index.n_elem;
		int nnomissing = get_nnomissing();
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

		for(size_t k=0; k< num_sub_markers; k++){
			ind = 0;
			flag = 0;
			snp_idx = m_sub_marker_index[k];
			index_of_vector_pointer = snp_idx/m_num_markers_of_each_array;
			snp_idx_in_vec = snp_idx % m_num_markers_of_each_array;
			start_idx = m_size_of_esi * snp_idx_in_vec;
			freq = m_allele_freq_vec[snp_idx];
			inv_std = m_invstdv_vec[snp_idx];
			if(k == 0){
				std::cout << "freq: " << freq << " invStd: " << inv_std << "  SNPIdx: " << snp_idx << std::endl;
			}

			while(flag == 0){
				for(size_t i=start_idx; i< start_idx+m_size_of_esi; i++){
					geno1 = m_geno_vec_of_pointers[index_of_vector_pointer]->at(i);
					for(int j=0; j<4; j++){
						int b = geno1 & 1 ;
						geno1 = geno1 >> 1;
						int a = geno1 & 1 ;
						m_std_geno_multi_markers_mat(k, ind) = ((2-(a+b)) - 2*freq)* inv_std;
						indtotal++;
						ind++;
						geno1 = geno1 >> 1;
						if(ind == nnomissing){
							flag = 1;
							break;
						}
					}
				}
			}
		}

		std::cout << "stdGenoMultiMarkersMat.n_rows: " << m_std_geno_multi_markers_mat.n_rows << std::endl;
		std::cout << "stdGenoMultiMarkersMat.n_cols: " << m_std_geno_multi_markers_mat.n_cols << std::endl;
	}

	// Standardized genotypes of the markers in t_marker_index_vec, sample-major, into t_std_geno.
	void get_std_geno_of_markers(arma::fvec & t_marker_index_vec, std::vector<float> & t_std_geno){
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

		int num_sub_markers = t_marker_index_vec.n_elem;
		int nnomissing = get_nnomissing();

		for(size_t k=0; k< num_sub_markers; k++){
			ind = 0;
			flag = 0;
			snp_idx = t_marker_index_vec[k];
			index_of_vector_pointer = snp_idx/m_num_markers_of_each_array;
			snp_idx_in_vec = snp_idx % m_num_markers_of_each_array;
			start_idx = m_size_of_esi * snp_idx_in_vec;
			freq = m_allele_freq_vec[snp_idx];
			inv_std = m_invstdv_vec[snp_idx];

			while(flag == 0){
				for(size_t i=start_idx; i< start_idx+m_size_of_esi; i++){
					geno1 = m_geno_vec_of_pointers[index_of_vector_pointer]->at(i);
					for(int j=0; j<4; j++){
						int b = geno1 & 1 ;
						geno1 = geno1 >> 1;
						int a = geno1 & 1 ;
						t_std_geno[ind*num_sub_markers+k] = ((2-(a+b)) - 2*freq)* inv_std;;
						indtotal++;
						ind++;
						geno1 = geno1 >> 1;
						if(ind == nnomissing){
							flag = 1;
							break;
						}
					}
				}
			}
		}
	}

	// Sparse GRM pairs: the standardized-genotype kinship of samples i and j passes the relatedness cutoff.
	bool is_related_pair(int t_i, int t_j, int t_num_sub_markers) const {
		float kin_value_temp = arma::dot(m_std_geno_multi_markers_mat.col(t_i), m_std_geno_multi_markers_mat.col(t_j));
		kin_value_temp = kin_value_temp/t_num_sub_markers;
		return kin_value_temp >= m_relatedness_cutoff;
	}

	// One marker's contribution to pair t_pair's kinship, from the look-up table set_sparse_kin_look_up_arr filled.
	float get_sparse_kin_of_pair(size_t t_pair) const {
		int iint = m_indice_vec[t_pair].first;
		int jint = m_indice_vec[t_pair].second;
		int ival = m_one_snp_geno(iint);
		int jval = m_one_snp_geno(jint);
		return m_s_kin_look_up_arr[ival][jval];
	}

	void init_kin_value_vec_final(int t_ni){
		m_kin_value_vec_final.resize(t_ni);
		std::fill(m_kin_value_vec_final.begin(), m_kin_value_vec_final.end(), 0);
	}
	float add_to_kin_value(size_t t_pair, float t_x){
		m_kin_value_vec_final[t_pair] = t_x + m_kin_value_vec_final[t_pair];
		return m_kin_value_vec_final[t_pair];
	}
	float divide_kin_value(size_t t_pair, int t_num_markers){
		m_kin_value_vec_final[t_pair] = m_kin_value_vec_final[t_pair] /(t_num_markers);
		return m_kin_value_vec_final[t_pair];
	}
 
	
};

}

#endif	
