//[[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <cmath>
#include "Binary_HyperGeo.hpp"
#include "Binary_ComputeExact.hpp"
#include "Binary_global.hpp"

//https://github.com/cran/SKAT/blob/ebad53e501f67070f4858c76eb420d9e0ba28219/src/Binary_global.cpp#L118

void get_prob_new(int t_k, int t_ngroup, int t_ncase, int* t_group, double* t_weight, double* t_prob){    
    HyperGeo geo;
    geo.Run(t_k,t_ngroup,t_ncase, t_group, t_weight);
    geo.Get_lprob(t_prob);
    
}


void skat_exact_bin_compute_prob_group(arma::uvec & t_idx, arma::uvec & t_idx_comp_vec, arma::vec & t_pi1, uint32_t t_n, uint32_t t_ncase, int t_type_group, std::vector<double> & t_prob){

	uint32_t k = t_idx.n_elem;
	int ngroup1 = 10;  //use the default value as ER will only be used for variants with MAC <= 10;
	arma::vec p1 = t_pi1(t_idx);
	arma::vec p2 = t_pi1(t_idx_comp_vec);
		
	arma::uvec id_temp = arma::find(p1 >= 1);
	
	if(id_temp.n_elem > 0){
		for(unsigned int j = 0; j < id_temp.n_elem; j++){
			unsigned int id_temp_j = id_temp(j);
			p1(id_temp_j) = 0.999;
		}
	}

	std::vector<double> weight;
	std::vector<int> group;
	arma::uvec a1_vec, a2_vec, idx;
	double a1, a2, p1temp, p2temp, oddtemp, p2oddtemp;
	arma::vec p1temp_vec;

	for(int i = 0; i < ngroup1; i++){
		a1 = double(i) / ngroup1;
		a2 = double(i + 1) / ngroup1;
		if((i+1) < ngroup1){
			a1_vec = arma::find(p1 >= a1);				
			a2_vec = arma::find(p1 < a2);				
		}else{	
			a1_vec = arma::find(p1 >= a1);				
			a2_vec = arma::find(p1 <= a2);					
		}
		idx = arma::intersect(a1_vec, a2_vec);
		
		if(idx.n_elem > 0){
			p1temp_vec = p1(idx);
			p1temp = arma::mean(p1temp_vec);
			oddtemp = p1temp/(1-p1temp);
			weight.push_back(oddtemp);
			group.push_back(idx.n_elem);
		}	
        }
	p2temp = arma::mean(p2);
	p2oddtemp = p2temp / (1-p2temp);
	weight.push_back(p2oddtemp);

	for(int i = 0; i < weight.size(); i++){	
		weight[i] = weight[i] / p2oddtemp;
	}
	group.push_back(t_n-k);
	//std::vector<double> prob_k(k+1, 0.0);
	int ngroup = group.size();
	int ncasei = int(t_ncase);
	get_prob_new(k, ngroup, ncasei, &group[0], &weight[0], &t_prob[0]);
}


int fact(int t_n) {
	if (t_n == 0 || t_n == 1){
   		return 1;
	}else{
   		return t_n * fact(t_n - 1);
   	}
}

int n_choose_r(int t_n, int t_r){
	int comb;
	comb = fact(t_n) / (fact(t_r) * fact(t_n-t_r));	
	return(comb);
}


void get_total_k(int t_k, std::vector<int> & t_n_total_k){
	//std::vector<int> n_total_k(k+1, 0);
	for(int i = 0; i <= t_k; i++){
		t_n_total_k[i] = n_choose_r(t_k, i);
	}	
	//Rcpp::List re;
	//int ntotal = std::accumulate(n_total_k.begin(),n_total_k.end(),0);
	//re["ntotal"] = ntotal;
	//re["n_total_k"] = n_total_k;
        //return(re);
}

void skat_exact_bin_comput_prob_new(arma::uvec & t_idx, arma::uvec & t_idx_comp_vec, arma::vec & t_pi1, uint32_t t_n, uint32_t t_ncase, int t_n_resampling, int t_exact_max, int t_test_type, int t_type_group, std::vector<double> & t_prob, std::vector<int> & t_is_exact_vec, std::vector<int> & t_n_total_k, int & t_n_total, bool & t_is_exact_p){
	
        uint32_t k = t_idx.n_elem;
        //arma::vec p1 = pi1(idx);

	//std::vector<double> prob(k+1, 0.0);
	skat_exact_bin_compute_prob_group(t_idx, t_idx_comp_vec, t_pi1, t_n, t_ncase, t_type_group, t_prob);


	//std::vector<int> IsExactVec(k+1, 1);
		
	//Rcpp::List obj_total = Get_Total_K(k);
	get_total_k(k, t_n_total_k);
	t_n_total = std::accumulate(t_n_total_k.begin(),t_n_total_k.end(),0);
	//std::vector<int> n_total_k = obj_total["n_total_k"];
	t_is_exact_p = true;
	if(t_n_total > t_n_resampling){
		for(int i = 0; i <= k; i++){
			if(t_n_total_k[i] > t_exact_max){
				t_n_total_k[i] = int(ceil(t_n_resampling * t_prob[i]));
				t_is_exact_vec[i] = 0;
			}	
		}
		t_is_exact_p = false;
	}	
	t_n_total = std::accumulate(t_n_total_k.begin(),t_n_total_k.end(),0);

	//Rcpp::List re;
        //re["prob"] = prob;
        //re["k"] = k;
        //re["n"] = n;
        //re["ntotal"] = n_total;
        //re["n_total_k"] = n_total_k;
        //re["IsExact"] = IsExactVec;
        //re["p1"] = p1;
        //re["Is_ExactP"] = Is_ExactP;

	//return(re);
}	



void  get_res_arrays(arma::mat & t_res_out, arma::uvec & t_idx, std::vector<int> & t_resarray, int & t_nres, std::vector<int> & t_nres_k){
	//nres = res_out.n_cols;
	//std::vector<int> nres_k(nres, 0);
	arma::vec res_out_colvec;
	//std::vector<int> resarray;
	for(int i = 0; i < t_nres; i++){
		 res_out_colvec = t_res_out.col(i);
		 arma::uvec res_out_i = arma::find( res_out_colvec > 0);
		 arma::uvec res_out_i_s = arma::sort(res_out_i);
		 int res_out_i_s_k = res_out_i_s.n_elem;
		 t_nres_k[i] = res_out_i_s.n_elem;
		 for(int k = 0; k < res_out_i_s_k; k++){
			t_resarray.push_back(res_out_i_s(k));
		 }	 
	}

	//Rcpp::List re;
	//re["resarray"] = resarray;
	//re["nres"] = nres;
	//re["nres_k"] = nres_k;
	//return(re);
}


std::vector< std::vector<double> > mat_to_std_vec(arma::mat &t_a) { 

    std::vector< std::vector<double> > v(t_a.n_rows);
    typedef std::vector<double> Stdvec;
    for (size_t i = 0; i < t_a.n_rows; ++i) {
        v[i] = arma::conv_to< Stdvec >::from(t_a.row(i));
    };
    return v;


}


double skat_exact_bin_work(arma::mat & t_z, arma::vec & t_res, arma::vec & t_pi1, uint32_t t_ncase, arma::uvec & t_idx, arma::uvec & t_idx_comp_vec, arma::mat & t_res_out, int t_n_resampling, int t_exact_max, double t_epsilon, int t_test_type){

        uint32_t n = t_res.n_elem;
        arma::vec p1 = t_pi1(t_idx);
        arma::vec p2 = t_pi1(t_idx_comp_vec);

	arma::mat z_1 = t_z.rows(t_idx);
	arma::mat z1temp = (z_1 % (-p1)).t();
	arma::vec z0 = arma::vectorise(z1temp);

	arma::mat z1temp2 = (z_1 % (1-p1)).t();
	arma::vec z1 =  arma::vectorise(z1temp2);

	uint32_t m = z_1.n_cols;
	int k = t_idx.n_elem;
	std::vector<int> n_total_k(k+1, 0);

	std::vector<double> prob(k+1, 0.0);
	std::vector<int> is_exact_vec(k+1, 1);

	int n_total = 0;
	bool is_exact_p = false;
	skat_exact_bin_comput_prob_new(t_idx, t_idx_comp_vec, t_pi1, n, t_ncase, t_n_resampling, t_exact_max, t_test_type, 2, prob, is_exact_vec, n_total_k, n_total, is_exact_p); 
			
	
	double p1mean = arma::mean(p1);
	arma::vec p1_adj = p1 / p1mean;
	arma::vec odds = p1 / (1 - p1);
	int test_type_new=1;

	if(t_res_out.is_empty()){
		t_res_out = t_res(t_idx);
        }else{
		arma::vec res_out2 = arma::join_cols(t_res(t_idx), t_res_out(t_idx));
		t_res_out.resize(res_out2.n_elem);
		t_res_out = res_out2;
	}	


	std::vector<int> resarray;
	int nres = t_res_out.n_cols;
	std::vector<int> nres_k(nres, 0);
	
	get_res_arrays(t_res_out, t_idx, resarray, nres, nres_k);
	std::vector<double> pval(nres, 0.0); 
	std::vector<double> pval1(nres, 0.0); 
	double min_p = 100;
	
	typedef std::vector<double> Stdvec;
	Stdvec z1std = arma::conv_to< Stdvec >::from(z1);
	Stdvec z0std = arma::conv_to< Stdvec >::from(z0);
	Stdvec oddsstd = arma::conv_to< Stdvec >::from(odds);
	Stdvec p1_adjstd = arma::conv_to< Stdvec >::from(p1_adj);

	typedef std::vector<int> Istdvec;
	//istdvec nres_kstd = arma::conv_to< istdvec >::from(re_arr["nres_k"]);	
	//istdvec n_total_kstd = arma::conv_to< istdvec >::from(pr["n_total_k"]);
	//istdvec IsExactstd = arma::conv_to< istdvec >::from(pr["IsExact"]);


	SKAT_Exact(&resarray[0], nres, &nres_k[0], &z0std[0], &z1std[0], k, m, n_total, &n_total_k[0], &prob[0], &oddsstd[0], &p1_adjstd[0], &is_exact_vec[0], &pval[0], &pval1[0], &min_p, test_type_new, t_epsilon);

	//arma::mat pval_re(pval.size(),2);

	//arma::vec pval_b =  arma::conv_to< arma::vec >::from(pval);
	//arma::vec pval1_b =  arma::conv_to< arma::vec >::from(pval1);

	//pval_re.col(0) = pval_b;
	//pval_re.col(1) = pval1_b;

	//minP = minP/2;
	//arma::vec prob_k_b =  arma::conv_to< arma::vec >::from(probstd);


	//arma::mat pval_re1(pval.size(),3);
	//pval_re1.col(0) = pval_b;
	//pval_re1.col(1) = pval_b - pval1_b/2;
	//pval_re1.col(3) = pval1_b;


  	//if(!pr["Is_ExactP"]){
        //        minP=-1
        //}

        //p.value.resampling=NULL
        //p.value.standard.resampling=NULL
        //Q.resampling=NULL

	//std::cout << "pval[0] " << pval[0] << std::endl;
	//std::cout << "pval1[0] " << pval1[0]/2 << std::endl;
	double pvalue = pval[0] - pval1[0]/2;
	//std::cout << "pvalue " << pvalue << std::endl;
	return(pvalue);	
}
