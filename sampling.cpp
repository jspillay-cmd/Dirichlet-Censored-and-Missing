#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;


// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export]]

List importance_sampling_cpp(
    const arma::mat& x_u,          // Nmc x p_mis
    const arma::mat& log_u,        // Nmc x p_mis
    const arma::vec& l_ratio,      // length Nmc
    const arma::vec& resid_obs,    // length n_ind
    const arma::mat& LB_sub,       // n_ind x p_mis
    const arma::mat& UB_sub        // n_ind x p_mis
) {
  
  int Nmc    = x_u.n_rows;
  int p_mis  = x_u.n_cols;
  int n_ind  = resid_obs.n_elem;
  
  arma::vec zm_out(n_ind, fill::zeros);
  arma::mat lnx_out(n_ind, p_mis, fill::zeros);
  
  for(int j = 0; j < n_ind; j++){
    
    double closure = resid_obs[j];
    
    double weight_sum = 0.0;
    arma::rowvec log_accum(p_mis, fill::zeros);
    
    for(int m = 0; m < Nmc; m++){
      
      bool in_region = true;
      
      for(int d = 0; d < p_mis; d++){
        
        double scaled_LB = LB_sub(j,d) / closure;
        double scaled_UB = UB_sub(j,d) / closure;
        double val = x_u(m,d);
        
        bool in_interval;
        
        if (scaled_LB <= scaled_UB) {
          // Standard interval
          in_interval = (val <= scaled_LB || val >= scaled_UB);
        } else {
          // Wrap-around interval (crosses boundary of unit interval)
          in_interval = (val <= scaled_LB && val >= scaled_UB);
        }
        
        if (in_interval) {
          in_region = false;
          break;
        }
        
        if(val <= scaled_LB && val >= scaled_UB){
          in_region = false;
          break;
        }
      }
      
      if(in_region){
        
        double w = l_ratio[m];
        
        weight_sum += w;
        
        for(int d = 0; d < p_mis; d++){
          log_accum[d] += w * log_u(m,d);
        }
      }
    }
    
    if(weight_sum > 0){
      
      zm_out[j] = weight_sum / Nmc;
      
      for(int d = 0; d < p_mis; d++){
        lnx_out(j,d) = log_accum[d] / weight_sum;
      }
      
    } else {
      
      zm_out[j] = 0.0;
      lnx_out.row(j).zeros();
    }
  }
  
  return List::create(
    Named("zm") = zm_out,
    Named("lnx") = lnx_out
  );
}
// Only for log likelihood

// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export]]

arma::vec importance_sampling_prob(
    const arma::mat& x_u,          // Nmc x p_mis
    const arma::vec& l_ratio,      // length Nmc
    const arma::vec& resid_obs,    // length n_ind
    const arma::mat& LB_sub,       // n_ind x p_mis
    const arma::mat& UB_sub        // n_ind x p_mis
) {
  
  int Nmc    = x_u.n_rows;
  int p_mis  = x_u.n_cols;
  int n_ind  = resid_obs.n_elem;
  
  arma::vec tau0(n_ind, fill::zeros);
  
  for(int j = 0; j < n_ind; j++){
    
    double closure = resid_obs[j];
    double inv_closure = 1.0 / closure;
    double weight_sum = 0.0;
    
    arma::rowvec scaled_LB(p_mis);
    arma::rowvec scaled_UB(p_mis);
    
    for(int d = 0; d < p_mis; d++){
      scaled_LB[d] = LB_sub(j,d) * inv_closure;
      scaled_UB[d] = UB_sub(j,d) * inv_closure;
    }
    
    for(int m = 0; m < Nmc; m++){
      
      bool in_region = true;
      
      for (int k = 0; k < p_mis; k++) {
        
        double lb = scaled_LB[k];
        double ub = scaled_UB[k];
        double r0 = x_u(m, k);
        
        bool in_interval;
        
        if (lb <= ub) {
          // Standard interval
          in_interval = (r0 <= lb || r0 >= ub);
        } else {
          // Wrap-around interval (crosses boundary of unit interval)
          in_interval = (r0 <= lb && r0 >= ub);
        }
        
        if (in_interval) {
          in_region = false;
          break;
        }
      }
      
      if(in_region){
        
        double w = l_ratio[m];
        
        weight_sum += w;
        
        }
      }
    tau0[j] = weight_sum / Nmc ;
    }
  return tau0;
}
