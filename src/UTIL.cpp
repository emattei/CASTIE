
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "UTIL.hpp"
#include <sys/time.h>
#include <cerrno>
#include <cstdio>
#include <cstring>

arma::vec nb(unsigned int n){
  return(Rcpp::rbinom(n,1,0.5));
}



double get_weights(std::string t_kernel, 
                  double t_freq, 
                  arma::vec t_w_beta)
{
  if(t_w_beta.size() != 2)
    Rcpp::stop("The size of argument t_wBeta should be 2.");
  
  double weights;
  if(t_kernel == "linear")
    weights = 1;
  
  if(t_kernel == "linear.weighted"){
    Rcpp::NumericVector freq = {t_freq};
    Rcpp::NumericVector temp = Rcpp::dbeta(freq, t_w_beta(0), t_w_beta(1));
    weights = temp(0);
  }
  
  return weights;
}

void impute_geno(arma::vec& t_g_vec, 
                double t_alt_freq, 
                std::vector<uint32_t> t_index_for_missing,
                std::string t_impute_method) 
{
  int n_missing = t_index_for_missing.size();
  
  double impute_g = 0;
  
  if(t_impute_method == "mean")
    impute_g = 2 * t_alt_freq;
  
  if(t_impute_method == "none")
    impute_g = arma::datum::nan;
  
  if(t_impute_method == "bestguess")
    impute_g = std::round(2 * t_alt_freq);
  
  for(int i = 0; i < n_missing; i++){
    uint32_t index = t_index_for_missing.at(i);
    t_g_vec.at(index) = impute_g;
  }
}

// used in Main.cpp::mainMarkerInCPP
bool impute_geno_and_flip(arma::vec& t_g_vec, 
                       double & t_alt_freq,
		       double & t_alt_count, 
                       std::vector<uint32_t> & t_index_for_missing,
                       std::string t_impute_method,
		       double t_dosage_zerod_cutoff,
		       double t_dosage_zerod_mac_cutoff, 
		       double & t_mac,
		       std::vector<uint> & t_index_zero,
		       std::vector<uint> & t_index_non_zero)   
{
  bool flip = false;
  t_index_non_zero.clear();
  t_index_zero.clear();
  int n_missing = t_index_for_missing.size();
  uint dosages_size = t_g_vec.size();
  double impute_g = 0;
  if(t_alt_freq > 0.5){
    flip = true;
    t_g_vec = 2 - t_g_vec;
    t_alt_freq = 1 - t_alt_freq; 
  }

if(n_missing > 0){

switch(STRING_TO_CASE.at(t_impute_method)) {
  case 1:
    impute_g = std::round(2 * t_alt_freq);
    //std::cout << "t_impute_method " << t_impute_method << std::endl;
    break;
  case 2:
    impute_g = 2 * t_alt_freq;
    //std::cout << "t_impute_method " << t_impute_method << std::endl;
    break;
  case 3:
    impute_g = 0;
    //std::cout << "t_impute_method " << t_impute_method << std::endl;
    break;
}


  for(int i = 0; i < n_missing; i++){
    uint32_t j = t_index_for_missing.at(i);
    t_g_vec.at(j) = impute_g;
  }

 t_mac = t_mac + impute_g * n_missing;

}

  
  if(t_dosage_zerod_cutoff > 0){ 
    if(t_mac <= t_dosage_zerod_mac_cutoff){
      t_g_vec.clean(t_dosage_zerod_cutoff);
    }	  
  } 

  //if(nMissing > 0 || t_dosage_zerod_cutoff > 0){
     t_alt_count = arma::sum(t_g_vec);
     t_alt_freq = t_alt_count / (2*dosages_size);
     if(flip){
	t_alt_freq = 1 - t_alt_freq;
        t_alt_count = 2*dosages_size - t_alt_count;	
	//t_altCount = 2 * t_altFreq * dosagesSize;
     }	     
  //}

 for(unsigned int i = 0; i < dosages_size; i++){
 	if(t_g_vec(i) == 0){   
 		t_index_zero.push_back(i);
	}else{
		t_index_non_zero.push_back(i);
	}	
 }

  return flip;
}


double get_inner_prod(arma::mat& t_x1_mat, arma::mat& t_x2_mat)
{
  double inner_prod = arma::accu(t_x1_mat % t_x2_mat);
  return(inner_prod);
}

arma::vec get_time(){
  arma::vec Time(2, arma::fill::zeros);
  struct timeval time;
  Time(0) = 0;
  if(!gettimeofday(&time,NULL))
    Time(0) = (double)time.tv_sec + (double)time.tv_usec * .000001;
  Time(1) = (double)clock() / CLOCKS_PER_SEC;
  return Time;
}

void print_time(arma::vec t_t1, arma::vec t_t2, std::string t_message){
  double wall_time = t_t2(0) - t_t1(0);
  double cpu_time = t_t2(1) - t_t1(1);
  if(wall_time < 60){
    Rprintf ("It took %f seconds (%f CPU seconds) to %s.\n",
             wall_time, cpu_time, t_message.c_str());
  }else if(wall_time < 3600){
    Rprintf ("It took %f minutes (%f CPU minutes) to %s.\n",
             wall_time/60, cpu_time/60, t_message.c_str());
  }else{
    Rprintf ("It took %f hours (%f CPU hours) to %s.\n",
             wall_time/3600, cpu_time/3600, t_message.c_str());
  }
}

double get_inv_std(double t_freq)
{
  double std = sqrt(2 * t_freq * (1-t_freq));
  if(std == 0)
    return 0;
  else
    return 1/std;
}

// [[Rcpp::export]]
double sum_arma1(arma::vec& X) {
    double sum = 0;
    for (uint i = 0; i < X.n_elem; ++i) {
        if (arma::is_finite(X(i)))
            sum += X(i);
    }
    return sum;
}


// [[Rcpp::export]]
double add_logp(double p1, double p2)
{
        using namespace Rcpp;
        p1 = std::abs(p1);
        p2 = std::abs(p2);
        double maxp = std::max(p1,p2);
        double  minp = std::min(p1,p2);
        double result = maxp+std::log(1+std::exp(minp-maxp));
        return(result);
}

double calculate_pearson_correlation(arma::vec& t_x, arma::vec& t_y) {
    // Ensure vectors have the same size
    if (t_x.n_elem != t_y.n_elem) {
        throw std::invalid_argument("Vectors must have the same size");
    }

    // Calculate means
    double mean_x = arma::mean(t_x);
    double mean_y = arma::mean(t_y);

    // Calculate covariance
    double covariance = arma::dot(t_x - mean_x, t_y - mean_y) / (t_x.n_elem - 1);
    // Calculate standard deviations
    double stddev_x = arma::stddev(t_x);
    double stddev_y = arma::stddev(t_y);
    std::cout << "covariance " << covariance << std::endl;
    std::cout << "stddev_x " << stddev_x << std::endl;
    std::cout << "stddev_y " << stddev_y << std::endl;

    // Calculate Pearson correlation
    return covariance / (stddev_x * stddev_y);
}

std::ofstream & OutfileSet::open(const std::string & t_file, bool t_append){
  add_closed(t_file);
  if(t_append){
    m_streams.back().open(t_file.c_str(), std::ofstream::out | std::ofstream::app);
  }else{
    m_streams.back().open(t_file.c_str());
  }
  return m_streams.back();
}

void OutfileSet::add_closed(const std::string & t_file){
  m_streams.emplace_back();
  m_names.push_back(t_file);
}

void OutfileSet::flush(){
  for(unsigned int i = 0; i < m_streams.size(); i++){
    if(m_streams.at(i).is_open() && m_streams.at(i).flush().fail()) Rcpp::stop("Could not write the output file " + m_names.at(i));
  }
}

std::string OutfileSet::close(){
  std::string failed;
  for(unsigned int i = 0; i < m_streams.size(); i++){
    if(m_streams.at(i).is_open()){
      m_streams.at(i).flush();
      m_streams.at(i).close();
    }
    if(m_streams.at(i).fail() && failed.empty()){
      failed = m_names.at(i);
    }
  }
  m_streams.clear();
  m_names.clear();
  return failed;
}

void remove_temp_file(const std::string & t_file){
  if(std::remove(t_file.c_str()) != 0 && errno != ENOENT){
    Rcpp::Rcerr << "Could not remove the temp file " << t_file << ": " << std::strerror(errno) << std::endl;
  }
}

