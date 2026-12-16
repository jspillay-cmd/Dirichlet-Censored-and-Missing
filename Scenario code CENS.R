source("C:/Users/jason/Documents/Doctorate/Research/Dirichlet/cens with cpp importance block.R")


#---------------------------Parallelisation setup-------------------------------#
list.of.packages <- c("foreach","doParallel","LaplacesDemon", "VIM")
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
rate  = seq(0,0.9,0.1)
p     = length(alpha)
# n = 50 #
n        = 50 
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}

clusterExport(my.cluster, varlist = c("alpha", 'rate', 'full_df',"n", "p","ll_limit", "ratio_check"), envir = environment())

dir_cens   = c()
for(i in seq_along(rate)){
dir_cens[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
#    for(j in 1:10){
    dff         = full_df[,,j]
    dfc         = full_df[,,j]
    ql = apply(dff,2,quantile,rate[i]/2)
    qu = apply(dff,2,quantile,1-rate[i]/2)
    dfc[,1] = ifelse(dfc[,1]<ql[1], NA, ifelse( dfc[,1] >qu[1], NA,dfc[,1] ) )
    dfc[,2] = ifelse(dfc[,2]<ql[2], NA, ifelse( dfc[,2] >qu[2], NA,dfc[,2] ) )
    dfc[,3] = ifelse(dfc[,3]<ql[3], NA, ifelse( dfc[,3] >qu[3], NA,dfc[,3] ) )
    dfc[,4] = ifelse(dfc[,4]<ql[4], NA, ifelse( dfc[,4] >qu[4], NA,dfc[,4] ) )
    sum(is.na(dfc))/(n*4)*100
    UB = matrix(rep(ql, each = n), nrow = n, ncol = p)
    LB = matrix(rep(qu, each = n), nrow = n, ncol = p)
    fit = fit.Dirichlet.cpp(dfc,LB = LB, UB = UB)
    fit         = tryCatch({fit.Dirichlet.cpp(dfc,LB = LB, UB = UB)}, error = function(e) {
      message(sprintf("Error in iteration %d: %s", i, e$message))
      return(0)  } )
    if(!is.null(fit)){
      fit_abias     = sum( abs(fit$best_fit$alpha - alpha)    )
      fit_rmse      = sum( abs(fit$best_fit$alpha - alpha)**2 )

      results      = list(  'fit_abias'     = fit_abias,
                          'fit_rmse'      = fit_rmse)
    }else{results = NULL}
    return(results)
  }
}
save(dir_cens,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/CENS/dir_mcens_50.RData')

# n = 100 #
n        = 100  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
dir_cens   = c()
system.time({
for(i in seq_along(rate)){
  trials = list()
  dir_cens[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
   #for(j in 1:B){
    dff         = full_df[,,j]
    dfc         = full_df[,,j]
    ql = apply(dff,2,quantile,rate[i]/2)
    qu = apply(dff,2,quantile,1-rate[i]/2)
    dfc[,1] = ifelse(dfc[,1]<ql[1], NA, ifelse( dfc[,1] >qu[1], NA,dfc[,1] ) )
    dfc[,2] = ifelse(dfc[,2]<ql[2], NA, ifelse( dfc[,2] >qu[2], NA,dfc[,2] ) )
    dfc[,3] = ifelse(dfc[,3]<ql[3], NA, ifelse( dfc[,3] >qu[3], NA,dfc[,3] ) )
    dfc[,4] = ifelse(dfc[,4]<ql[4], NA, ifelse( dfc[,4] >qu[4], NA,dfc[,4] ) )
    sum(is.na(dfc))/(n*4)*100
    UB = matrix(rep(ql, each = n), nrow = n, ncol = p)
    LB = matrix(rep(qu, each = n), nrow = n, ncol = p)
    fit         = tryCatch({fit.Dirichlet.cpp(dfc,num.of.clusters = 1, LB = LB, UB = UB,verbose=FALSE)}, error = function(e) {
      message(sprintf("Error in iteration %d: %s", i, e$message))
      return(NULL)  } )
    if(!is.null(fit)){
      fit_abias     = sum( abs(fit$best_fit$alpha - alpha)    )
      fit_rmse      = sum( abs(fit$best_fit$alpha - alpha)**2 )
      results      = list(  'fit_abias'     = fit_abias,
                            'fit_rmse'      = fit_rmse)
    }else{results = NULL}
    return(results)
    #trials[[j]] = results
   }
  cat('\nmissing rate ',i,' completed. \n')
  #dir_cens[[i]] = trials
}
  
})
save(dir_cens,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/CENS/dir_cens_100.RData')
#7651.05 secs
# n = 250 #
n        = 250  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
dir_cens   = c()
system.time({
  for(i in seq_along(rate)){
    trials = list()
    dir_cens[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
      #for(j in 1:B){
      dff         = full_df[,,j]
      dfc         = full_df[,,j]
      ql = apply(dff,2,quantile,rate[i]/2)
      qu = apply(dff,2,quantile,1-rate[i]/2)
      dfc[,1] = ifelse(dfc[,1]<ql[1], NA, ifelse( dfc[,1] >qu[1], NA,dfc[,1] ) )
      dfc[,2] = ifelse(dfc[,2]<ql[2], NA, ifelse( dfc[,2] >qu[2], NA,dfc[,2] ) )
      dfc[,3] = ifelse(dfc[,3]<ql[3], NA, ifelse( dfc[,3] >qu[3], NA,dfc[,3] ) )
      dfc[,4] = ifelse(dfc[,4]<ql[4], NA, ifelse( dfc[,4] >qu[4], NA,dfc[,4] ) )
      sum(is.na(dfc))/(n*4)*100
      UB = matrix(rep(ql, each = n), nrow = n, ncol = p)
      LB = matrix(rep(qu, each = n), nrow = n, ncol = p)
      fit         = tryCatch({fit.Dirichlet.cpp(dfc,num.of.clusters = 1, LB = LB, UB = UB,verbose=FALSE)}, error = function(e) {
        message(sprintf("Error in iteration %d: %s", i, e$message))
        return(NULL)  } )
      if(!is.null(fit)){
        fit_abias     = sum( abs(fit$best_fit$alpha - alpha)    )
        fit_rmse      = sum( abs(fit$best_fit$alpha - alpha)**2 )
        results      = list(  'fit_abias'     = fit_abias,
                              'fit_rmse'      = fit_rmse)
      }else{results = NULL}
      return(results)
      #trials[[j]] = results
    }
    cat('\nmissing rate ',i,' completed. \n')
    #dir_cens[[i]] = trials
  }
  
})

save(dir_cens,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/CENS/dir_cens_250.RData')
#10966.63 sec.

n        = 500 
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
dir_cens   = c()
system.time({
  for(i in seq_along(rate)){
    trials = list()
    dir_cens[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
      #for(j in 1:B){
      dff         = full_df[,,j]
      dfc         = full_df[,,j]
      ql = apply(dff,2,quantile,rate[i]/2)
      qu = apply(dff,2,quantile,1-rate[i]/2)
      dfc[,1] = ifelse(dfc[,1]<ql[1], NA, ifelse( dfc[,1] >qu[1], NA,dfc[,1] ) )
      dfc[,2] = ifelse(dfc[,2]<ql[2], NA, ifelse( dfc[,2] >qu[2], NA,dfc[,2] ) )
      dfc[,3] = ifelse(dfc[,3]<ql[3], NA, ifelse( dfc[,3] >qu[3], NA,dfc[,3] ) )
      dfc[,4] = ifelse(dfc[,4]<ql[4], NA, ifelse( dfc[,4] >qu[4], NA,dfc[,4] ) )
      sum(is.na(dfc))/(n*4)*100
      UB = matrix(rep(ql, each = n), nrow = n, ncol = p)
      LB = matrix(rep(qu, each = n), nrow = n, ncol = p)
      fit         = tryCatch({fit.Dirichlet.cpp(dfc,num.of.clusters = 1, LB = LB, UB = UB,verbose=FALSE,EM.control = list(tol = 1e-2, max_iter = 200),NR.control = list(tol = 1e-2, max_iter = 200))}, error = function(e) {
        message(sprintf("Error in iteration %d: %s", i, e$message))
        return(NULL)  } )
      if(!is.null(fit)){
        fit_abias     = sum( abs(fit$best_fit$alpha - alpha)    )
        fit_rmse      = sum( abs(fit$best_fit$alpha - alpha)**2 )
        results      = list(  'fit_abias'     = fit_abias,
                              'fit_rmse'      = fit_rmse)
      }else{results = NULL}
      return(results)
      #trials[[j]] = results
    }
    cat('\nmissing rate ',i,' completed. \n')
    #dir_cens[[i]] = trials
  }
  
})

save(dir_cens,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/CENS/dir_cens_500.RData')
#10365.76 seconds

# n = 1000 #
n        = 1000  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
dir_cens   = c()
system.time({
  for(i in seq_along(rate)){
    trials = list()
    dir_cens[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
      #for(j in 1:B){
      dff         = full_df[,,j]
      dfc         = full_df[,,j]
      ql = apply(dff,2,quantile,rate[i]/2)
      qu = apply(dff,2,quantile,1-rate[i]/2)
      dfc[,1] = ifelse(dfc[,1]<ql[1], NA, ifelse( dfc[,1] >qu[1], NA,dfc[,1] ) )
      dfc[,2] = ifelse(dfc[,2]<ql[2], NA, ifelse( dfc[,2] >qu[2], NA,dfc[,2] ) )
      dfc[,3] = ifelse(dfc[,3]<ql[3], NA, ifelse( dfc[,3] >qu[3], NA,dfc[,3] ) )
      dfc[,4] = ifelse(dfc[,4]<ql[4], NA, ifelse( dfc[,4] >qu[4], NA,dfc[,4] ) )
      sum(is.na(dfc))/(n*4)*100
      UB = matrix(rep(ql, each = n), nrow = n, ncol = p)
      LB = matrix(rep(qu, each = n), nrow = n, ncol = p)
      fit         = tryCatch({fit.Dirichlet.cpp(dfc,num.of.clusters = 1, LB = LB, UB = UB,verbose=FALSE,EM.control = list(tol = 1e-2, max_iter = 200),NR.control = list(tol = 1e-2, max_iter = 200))}, error = function(e) {
        message(sprintf("Error in iteration %d: %s", i, e$message))
        return(NULL)  } )
      if(!is.null(fit)){
        fit_abias     = sum( abs(fit$best_fit$alpha - alpha)    )
        fit_rmse      = sum( abs(fit$best_fit$alpha - alpha)**2 )
        results      = list(  'fit_abias'     = fit_abias,
                              'fit_rmse'      = fit_rmse)
      }else{results = NULL}
      return(results)
      #trials[[j]] = results
    }
    cat('\nmissing rate ',i,' completed. \n')
    #dir_cens[[i]] = trials
  }
  
})
save(dir_cens,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/CENS/dir_cens_1000.RData')

parallel::stopCluster(cl = my.cluster)

