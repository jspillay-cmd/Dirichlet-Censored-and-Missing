#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]

NumericMatrix empirical_update_cpp(
    const NumericMatrix& ref_sample,
    const NumericVector& alpha_mis,
    const NumericMatrix& LB,
    const NumericMatrix& UB,
    const NumericVector& residual
) {
  
  int Nmc   = ref_sample.nrow();
  int p_mis = alpha_mis.size();
  int n_ind = residual.size();
  NumericMatrix x_imp(n_ind,p_mis);
  NumericMatrix scaled_LB(n_ind,p_mis);
  NumericMatrix scaled_UB(n_ind,p_mis);
  double alpha_sum = sum(alpha_mis);
  
  //Store scaled bounds:
  for(int ii = 0; ii < n_ind; ii++){
    
    double closure = residual[ii];
    
    for (int k = 0; k < p_mis; k++) {
      
      scaled_LB(ii,k) = LB(ii,k) / closure;
      scaled_UB(ii,k) = UB(ii,k) / closure;
    } 
    
  }
  
  // Calculate tau0:
  
  IntegerVector tau_0(n_ind);
  
  for (int ii = 0; ii < n_ind; ii ++) {
    
    //double closure = residual[ii];
    
    for (int j = 0; j < Nmc; j++) {
      
      bool inside_0 = true;
      
      for (int k = 0; k < p_mis; k++) {
        
        double lb = scaled_LB(ii, k);
        double ub = scaled_UB(ii, k);
        double r0 = ref_sample(j, k);
        
        bool in_interval;
        
        if (lb <= ub) {
          // Standard interval
          in_interval = (r0 <= lb || r0 >= ub);
        } else {
          // Wrap-around interval (crosses boundary of unit interval)
          in_interval = (r0 <= lb && r0 >= ub);
        }
        
        if (in_interval) {
          inside_0 = false;
          break;
        }
      }
      
      if (inside_0) tau_0[ii] ++;
    }
  }
  
  
  for (int pos = 0; pos < p_mis; pos++) {
    
    NumericVector alpha_m_1 = clone(alpha_mis);
    alpha_m_1[pos] += 1.0;
    
    // simulate one_plus_sample
    NumericMatrix one_plus_sample(Nmc, p_mis);
    
    for (int j = 0; j < Nmc; j++) {
      
      double sum_x = 0.0;
      
      for (int k = 0; k < p_mis; k++) {
        one_plus_sample(j,k) = R::rgamma( alpha_m_1[k], 1.0);
        sum_x += one_plus_sample(j,k);
      }
      
      for (int k = 0; k < p_mis; k++) {
        one_plus_sample(j,k) /= sum_x;
      }
    }
    
    for (int ii_idx = 0; ii_idx < n_ind; ii_idx++) {
      
      int ii = ii_idx;  // R -> C++ index
      
      int tau_1 = 0;
      
      double closure = residual[ii];
      
      for (int j = 0; j < Nmc; j++) {
        
        bool inside_1 = true;
        
        for (int k = 0; k < p_mis; k++) {
          
          double lb = scaled_LB(ii, k);
          double ub = scaled_UB(ii, k);
          double r0 = ref_sample(j, k);
          
          bool in_interval;
          
          if (lb <= ub) {
            // Standard interval
            in_interval = (r0 <= lb || r0 >= ub);
          } else {
            // Wrap-around interval (crosses boundary of unit interval)
            in_interval = (r0 <= lb && r0 >= ub);
          }
          
          if (in_interval) {
            inside_1 = false;
            break;
          }
        }
        
        if (inside_1) tau_1++;
      }
      
      if (tau_0[ii] == 0) {
          x_imp(ii,pos) = closure *( alpha_mis[pos] / alpha_sum );
      }
      else{      
        x_imp(ii, pos) =
        closure * ( (double)tau_1 / (double)tau_0[ii] )
        * ( alpha_mis[pos] / alpha_sum );}
    }
  }
  
  return x_imp;
}
