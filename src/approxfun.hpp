#ifndef APPROXFUN_HPP
#define APPROXFUN_HPP

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

// 2021-01-27 (by Wenjian Bi): Most of the below codes are from R::stats::approxfun
namespace approxfun{

class ApproxfunClass
{
private:
  
  arma::vec m_x_vec, m_y_vec;
  double m_ylow, m_yhigh;
  int m_n;
  arma::vec m_slope_vec;
  
public:
  
  void set_approx_fun(arma::vec t_x_vec,
                    arma::vec t_y_vec)
  {
    m_x_vec = t_x_vec;
    m_y_vec = t_y_vec;
    m_n = t_x_vec.size();
    m_ylow = t_y_vec(0);
    m_yhigh = t_y_vec(m_n - 1);
    m_slope_vec.zeros(m_n - 1);
    
    for(int i = 0; i < m_n - 1; i ++)
      if(t_x_vec(i+1) <= t_x_vec(i)) Rcpp::stop("xVec(i+1) should be greater than xVec(i).");
    
    for(int i = 0; i < m_n - 1; i ++)
      m_slope_vec(i) = (t_y_vec(i+1) - t_y_vec(i)) / (t_x_vec(i+1) - t_x_vec(i));
  }
  
  double get_value(double t_v)
  {
    int i, j, ij;
    i = 0;
    j = m_n - 1;
    
    // handle out-of-domain points
    if(t_v < m_x_vec(i)) return m_ylow;
    if(t_v > m_x_vec(j)) return m_yhigh;
    
    // find the correct interval by bisection
    while(i < j - 1) { /* x[i] <= v <= x[j] */
      ij = (i + j)/2; /* i+1 <= ij <= j-1 */
      if(t_v < m_x_vec(ij)) j = ij; else i = ij;
      /* still i < j */
    }
    
    // interpolation
    if(t_v == m_x_vec(j)) return m_y_vec(j);
    if(t_v == m_x_vec(i)) return m_y_vec(i);
    
    // linear interpolation
    return m_y_vec(i) + (t_v - m_x_vec(i)) * m_slope_vec(i);
  }
  
  arma::vec get_vector(arma::vec t_v_vec)
  {
    int p = t_v_vec.size();
    arma::vec out_vec(p);
    for(int i = 0; i < p; i++)
    {
      out_vec(i) = get_value(t_v_vec(i));
    }
    return out_vec;
  }
  
};

}

#endif

// // [[Rcpp::depends(RcppArmadillo)]]
// #include <RcppArmadillo.h>
// 
// #include "approxfun.hpp"
// 
// // [[Rcpp::export]]
// double tempFun(double t_v,
//                arma::vec t_xVec,
//                arma::vec t_yVec) {
//   
//   static approxfun::approxfunClass* ptr_approxfun = NULL;
//   ptr_approxfun = new approxfun::approxfunClass(t_xVec,
//                                                 t_yVec);
//   
//   double out = ptr_approxfun->getValue(t_v);
//   return out;
// }
// 
// /*** R
// xVec = 1:10
// yVec = rnorm(10)
// v = 2.5
// yVec[2:3]
// tempFun(v, xVec, yVec)
// */

