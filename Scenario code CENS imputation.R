source("C:/Users/jason/Documents/Doctorate/Research/Dirichlet/cens with cpp importance block.R")
source("C:/Users/jason/Documents/Doctorate/Research/Dirichlet/geometric mean imputation.R")


#---------------------------Parallelisation setup-------------------------------#
list.of.packages <- c("foreach","doParallel","LaplacesDemon",'zCompositions' )
library(foreach)
library(doParallel)                       
n.cores = 12                                    
my.cluster <- parallel::makeCluster(            
  n.cores, 
  type = "PSOCK"
)
print(my.cluster)
doParallel::registerDoParallel(cl = my.cluster)
foreach::getDoParRegistered()
foreach::getDoParWorkers()
clusterEvalQ(my.cluster, {
  library(Rcpp)
  sourceCpp("C:/Users/jason/Documents/Doctorate/Research/Dirichlet/tester.cpp")
  sourceCpp("C:/Users/jason/Documents/Doctorate/Research/Dirichlet/imputation_cpp_block.cpp")
  NULL
})
#---------------------------Simulation design -----------------------------------#
B     = 1000
alpha = c(6, 3, 5, 0.5, 2)
rate  = seq(0.1,0.3,0.1)
p     = length(alpha)
# n = 100 #
n        = 100 
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c("alpha", 'rate', 'full_df',"n", "p", "ll_limit", "ratio_check"), envir = environment())

imp_cens   = c()
t100 <- system.time({for(i in seq_along(rate)){
  imp_cens[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfc         = full_df[,,j]
    ql = apply(dff,2,quantile,rate[i])
    dfc[,1] = ifelse(dfc[,1]<ql[1], NA, dfc[,1] )
    dfc[,2] = ifelse(dfc[,2]<ql[2], NA, dfc[,2] )
    dfc[,3] = ifelse(dfc[,3]<ql[3], NA, dfc[,3] )
    #dfc[,4] = ifelse(dfc[,4]<ql[4], NA, dfc[,4] )
    UB = matrix(rep(ql, each = n), nrow = n, ncol = p)
    LB = matrix(0, nrow = n, ncol = p)
    
    fit.d   = fit.Dirichlet.cpp(dfc,num.of.clusters = 1, LB = LB, UB = UB,verbose=FALSE,NR.control = list(tol = 1e-2, max_iter = 200))
    fit.ln  = zCompositions::lrEM(dfc, label = NA, ini.cov = "complete", tolerance = 1e-3, max.iter = 200, dl =ql , rob = TRUE,z.warning = 0.95)
    fit.gm  = gm.mi(dfc)
    clr_x   = compositions::clr(dff)
    clr_dr  = compositions::clr(fit.d$best_fit$x)
    clr_ln  = compositions::clr(fit.ln)
    clr_gm  = compositions::clr(fit.gm)
    
    mis     = is.na(dfc)
    n_mis   = sum(rowSums(is.na(dfc))>0)
    d_cev   = sum( (clr_x - clr_dr)^2 ) / n_mis
    ln_cev  = sum( (clr_x - clr_ln)^2 ) / n_mis
    gm_cev  = sum( (clr_x - clr_gm)^2 ) / n_mis
    
    results       = list( 'd_cev'   = d_cev, 
                          'ln_cev'  = ln_cev, 
                          'gm_cev'  = gm_cev)
    return(results)
  }
  cat('\nmissing rate ',rate[i]*100,'% completed. \n')
  }
})


save(imp_cens,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/CENS/imputation/imp_cens_100.RData')


# n = 250 #
n        = 250  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
imp_cens   = c()
t250<- system.time({for(i in seq_along(rate)){
  imp_cens[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfc         = full_df[,,j]
    ql = apply(dff,2,quantile,rate[i])
    dfc[,1] = ifelse(dfc[,1]<ql[1], NA, dfc[,1] )
    dfc[,2] = ifelse(dfc[,2]<ql[2], NA, dfc[,2] )
    dfc[,3] = ifelse(dfc[,3]<ql[3], NA, dfc[,3] )
    #dfc[,4] = ifelse(dfc[,4]<ql[4], NA, dfc[,4] )
    UB = matrix(rep(ql, each = n), nrow = n, ncol = p)
    LB = matrix(0, nrow = n, ncol = p)
    
    fit.d   = fit.Dirichlet.cpp(dfc,num.of.clusters = 1, LB = LB, UB = UB,verbose=FALSE, EM.control = list(tol = 1e-2, max_iter = 200), NR.control = list(tol = 1e-2, max_iter = 200))
    fit.ln  = zCompositions::lrEM(dfc, label = NA, ini.cov = "complete", tolerance = 1e-3, max.iter = 200, dl =ql , rob = TRUE,z.warning = 0.95)
    fit.gm  = gm.mi(dfc)
    clr_x   = compositions::clr(dff)
    clr_dr  = compositions::clr(fit.d$best_fit$x)
    clr_ln  = compositions::clr(fit.ln)
    clr_gm  = compositions::clr(fit.gm)
    
    mis     = is.na(dfc)
    n_mis   = sum(rowSums(is.na(dfc))>0)
    d_cev   = sum( (clr_x - clr_dr)^2 ) / n_mis
    ln_cev  = sum( (clr_x - clr_ln)^2 ) / n_mis
    gm_cev  = sum( (clr_x - clr_gm)^2 ) / n_mis
    
    results       = list( 'd_cev'   = d_cev, 
                          'ln_cev'  = ln_cev, 
                          'gm_cev'  = gm_cev)
    return(results)
  }
  cat('\nmissing rate ',rate[i]*100,'% completed. \n')
}
})
save(imp_cens,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/CENS/imputation/imp_cens_250.RData')

# n = 500 #
n        = 500  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
imp_cens   = c()
t500 <-system.time({for(i in seq_along(rate)){
  imp_cens[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfc         = full_df[,,j]
    ql = apply(dff,2,quantile,rate[i])
    dfc[,1] = ifelse(dfc[,1]<ql[1], NA, dfc[,1] )
    dfc[,2] = ifelse(dfc[,2]<ql[2], NA, dfc[,2] )
    dfc[,3] = ifelse(dfc[,3]<ql[3], NA, dfc[,3] )
    #dfc[,4] = ifelse(dfc[,4]<ql[4], NA, dfc[,4] )
    UB = matrix(rep(ql, each = n), nrow = n, ncol = p)
    LB = matrix(0, nrow = n, ncol = p)
    
    fit.d   = tryCatch({fit.Dirichlet.cpp(dfc,num.of.clusters = 1, LB = LB, UB = UB,verbose=FALSE, EM.control = list(tol = 1e-1, max_iter = 200), NR.control = list(tol = 1e-2, max_iter = 200))},error = function(e){return(NULL)})
    if(!is.null(fit.d)){
      fit.ln  = zCompositions::lrEM(dfc, label = NA, ini.cov = "complete", tolerance = 1e-3, max.iter = 200, dl =ql , rob = TRUE,z.warning = 0.95)
      fit.gm  = gm.mi(dfc)
      clr_x   = compositions::clr(dff)
      clr_dr  = compositions::clr(fit.d$best_fit$x)
      clr_ln  = compositions::clr(fit.ln)
      clr_gm  = compositions::clr(fit.gm)
      
      mis     = is.na(dfc)
      n_mis   = sum(rowSums(is.na(dfc))>0)
      d_cev   = sum( (clr_x - clr_dr)^2 ) / n_mis
      ln_cev  = sum( (clr_x - clr_ln)^2 ) / n_mis
      gm_cev  = sum( (clr_x - clr_gm)^2 ) / n_mis
      
      results       = list( 'd_cev'   = d_cev, 
                            'ln_cev'  = ln_cev, 
                            'gm_cev'  = gm_cev)
    }else{results = NULL }
    return(results)
  }
  cat('\nmissing rate ',rate[i]*100,'% completed. \n')
}
})
save(imp_cens,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/CENS/imputation/imp_cens_500.RData')


# n = 1000 #
n        = 1000  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
imp_cens   = c()
t1000 <-system.time({for(i in seq_along(rate)){
  imp_cens[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfc         = full_df[,,j]
    ql = apply(dff,2,quantile,rate[i])
    dfc[,1] = ifelse(dfc[,1]<ql[1], NA, dfc[,1] )
    dfc[,2] = ifelse(dfc[,2]<ql[2], NA, dfc[,2] )
    dfc[,3] = ifelse(dfc[,3]<ql[3], NA, dfc[,3] )
    #dfc[,4] = ifelse(dfc[,4]<ql[4], NA, dfc[,4] )
    UB = matrix(rep(ql, each = n), nrow = n, ncol = p)
    LB = matrix(0, nrow = n, ncol = p)
    
    fit.d   = fit.Dirichlet.cpp(dfc,num.of.clusters = 1, LB = LB, UB = UB,verbose=FALSE, NR.control = list(tol = 1e-2, max_iter = 200))
    fit.ln  = zCompositions::lrEM(dfc, label = NA, ini.cov = "complete", tolerance = 1e-3, max.iter = 200, dl =ql , rob = TRUE,z.warning = 0.95)
    fit.gm  = gm.mi(dfc)
    clr_x   = compositions::clr(dff)
    clr_dr  = compositions::clr(fit.d$best_fit$x)
    clr_ln  = compositions::clr(fit.ln)
    clr_gm  = compositions::clr(fit.gm)
    
    mis     = is.na(dfc)
    n_mis   = sum(rowSums(is.na(dfc))>0)
    d_cev   = sum( (clr_x - clr_dr)^2 ) / n_mis
    ln_cev  = sum( (clr_x - clr_ln)^2 ) / n_mis
    gm_cev  = sum( (clr_x - clr_gm)^2 ) / n_mis
    
    results       = list( 'd_cev'   = d_cev, 
                          'ln_cev'  = ln_cev, 
                          'gm_cev'  = gm_cev)
    return(results)
  }
  cat('\nmissing rate ',rate[i]*100,'% completed. \n')
}
})
save(imp_cens,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/CENS/imputation/imp_cens_1000.RData')

parallel::stopCluster(cl = my.cluster)


