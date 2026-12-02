// [[Rcpp::depends(BH)]]

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "getMem.hpp"
#include <chrono>         // std::chrono::seconds
#include <boost/iostreams/filter/zstd.hpp>
#include <boost/date_time.hpp>
#include <boost/math/distributions/cauchy.hpp>

#define _USE_MATH_DEFINES
#include <math.h> 


// [[Rcpp::export]]
double CCT_cpp(arma::vec & pval){
    double cauchyp, cctstat;
    uint np = pval.n_elem;    
    // no p-values to combine: missing, not a result
    if(np == 0){
        return NA_REAL;
    }
    //check if there is NA	
    bool isna = pval.has_nan();
    if(isna){
        Rcpp::stop("Cannot have NAs in the p-values!");
    }

    // check if all p-values are between 0 and 1

    arma::uvec between0and1_indice = arma::find(pval <= 1 && pval >= 0);
    if (between0and1_indice.n_elem != np){
        Rcpp::stop("All p-values must be between 0 and 1!");
    }

    bool isnonzero = arma::all(pval);
    if(!isnonzero){
       cauchyp = 0;  
    }

    //if any of the p-value is one
    arma::uvec notone_indice = arma::find(pval != 1.0);
    if(notone_indice.n_elem < np){
	double minpval = pval.min();
	minpval = minpval * np;
	cauchyp = std::min(1.0, minpval);
    }else{	    
    double weight = 1.0/double(np);
    arma::vec weights(np, arma::fill::zeros);
    weights.replace(0, weight);

    arma::uvec issmall_indice = arma::find(pval < 1e-16);
    arma::uvec is_not_small_indice = arma::find(pval >= 1e-16);
    if(issmall_indice.n_elem == 0){


	arma::vec tantemp = arma::tan((0.5 - pval) * M_PI);
	arma::vec weighttantemp = tantemp % weights;
        cctstat = arma::sum(weighttantemp);
    }else{
       arma::vec weightsub = weights.elem(issmall_indice);
       arma::vec pvalsub = pval.elem(issmall_indice);
       cctstat = arma::sum((weightsub/pvalsub)/M_PI);
       arma::vec pvalsub_b = pval.elem(is_not_small_indice);
       arma::vec weightsub_b = weights.elem(is_not_small_indice); 
       arma::vec tantemp_b = (0.5 - pvalsub_b) * M_PI;	
	tantemp_b = arma::tan(tantemp_b);
	arma::vec weighttantemp_b = tantemp_b % weightsub_b;
	cctstat = cctstat + arma::sum(weighttantemp_b);
    }

    if(cctstat > 1e+15){
       cauchyp = (1/cctstat)/M_PI;
    }else{
       boost::math::cauchy cauchy_dist(0,1);
       cauchyp = boost::math::cdf(complement(cauchy_dist, cctstat));
    }
    }//if(notoneIndice.n_elem < np){ 
    return(cauchyp);    
}




	
