source("C:/Users/jason/Documents/Doctorate/Research/Dirichlet/Dirichlet EM algorithm.R")



#---------------------------Parallelisation setup-------------------------------#
list.of.packages <- c("foreach","doParallel","LaplacesDemon", "robCompositions")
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

#---------------------------Simulation design -----------------------------------#
B     = 1000
alpha = c(6, 3, 5, 0.5, 2)
rate  = seq(0,0.9,0.1)
p     = length(alpha)
# n = 50 #
n        = 100 
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}

clusterExport(my.cluster, varlist = c("alpha", 'rate', 'full_df',"n", "p","ll_limit", "ratio_check"), envir = environment())

dir_cens   = c()
for(i in seq_along(rate)){
  dir_cens[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfc         = full_df[,,j]
    ql = apply(dff,2,quantile,rate[i]/2)
    qu = apply(dff,2,quantile,1-rate[i]/2)
    dfc[,1] = ifelse(dfc[,1]<ql[1], NA, ifelse( dfc[,1] >qu[1], NA,dfc[,1] ) )
    dfc[,2] = ifelse(dfc[,2]<ql[2], NA, ifelse( dfc[,2] >qu[2], NA,dfc[,2] ) )
    dfc[,3] = ifelse(dfc[,3]<ql[3], NA, ifelse( dfc[,3] >qu[3], NA,dfc[,3] ) )
    dfc[,4] = ifelse(dfc[,4]<ql[4], NA, ifelse( dfc[,4] >qu[4], NA,dfc[,4] ) )
    UB = matrix(rep(ql, each = n), nrow = n, ncol = p)
    LB = matrix(rep(qu, each = n), nrow = n, ncol = p)
    df_subset    = dfc[rowSums(is.na(dfc))==0,]
    fit2         = tryCatch({fit.Dirichlet(df_subset)}, error = function(e) {
      message(sprintf("Error in iteration %d: %s", i, e$message))
      return(NULL)  } )
    if(!is.null(fit2)){
      fit2_abias     = sum( abs(fit2$alpha - alpha)    )
      fit2_rmse      = sum( abs(fit2$alpha - alpha)**2 ) 
      
      fit2_rel_abias = sum( abs(fit2$alpha - alpha) /alpha  )
      fit2_rel_rmse  = sum(    ( (fit2$alpha - alpha) /alpha )**2 ) 
      
      
      results2       = c('fit_abias_subset'     = fit2_abias, 
                         'fit_rmse_subset'      = fit2_rmse,
                         
                         'fit_rel_abias_subset' = fit2_rel_abias, 
                         'fit_rel_rmse_subset'  = fit2_rel_rmse)
    }
    else{results2 = NULL}
    return(results2)
  }
}
save(dir_cens,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/CENS/dir_mcens_complete_100.RData')

# n = 250 #
n        = 250  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
dir_cens   = c()
for(i in seq_along(rate)){
  dir_cens[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfc         = full_df[,,j]
    ql = apply(dff,2,quantile,rate[i]/2)
    qu = apply(dff,2,quantile,1-rate[i]/2)
    dfc[,1] = ifelse(dfc[,1]<ql[1], NA, ifelse( dfc[,1] >qu[1], NA,dfc[,1] ) )
    dfc[,2] = ifelse(dfc[,2]<ql[2], NA, ifelse( dfc[,2] >qu[2], NA,dfc[,2] ) )
    dfc[,3] = ifelse(dfc[,3]<ql[3], NA, ifelse( dfc[,3] >qu[3], NA,dfc[,3] ) )
    dfc[,4] = ifelse(dfc[,4]<ql[4], NA, ifelse( dfc[,4] >qu[4], NA,dfc[,4] ) )
    UB = matrix(rep(ql, each = n), nrow = n, ncol = p)
    LB = matrix(rep(qu, each = n), nrow = n, ncol = p)
    df_subset    = dfc[rowSums(is.na(dfc))==0,]
    fit2         = tryCatch({fit.Dirichlet(df_subset)}, error = function(e) {
      message(sprintf("Error in iteration %d: %s", i, e$message))
      return(NULL)  } )
    if(!is.null(fit2)){
      fit2_abias     = sum( abs(fit2$alpha - alpha)    )
      fit2_rmse      = sum( abs(fit2$alpha - alpha)**2 ) 
      
      fit2_rel_abias = sum( abs(fit2$alpha - alpha) /alpha  )
      fit2_rel_rmse  = sum(    ( (fit2$alpha - alpha) /alpha )**2 ) 
      
      
      results2       = c('fit_abias_subset'     = fit2_abias, 
                         'fit_rmse_subset'      = fit2_rmse,
                         
                         'fit_rel_abias_subset' = fit2_rel_abias, 
                         'fit_rel_rmse_subset'  = fit2_rel_rmse)
    }
    else{results2 = NULL}
    return(results2)
  }
}
save(dir_cens,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/CENS/dir_mcens_complete_250.RData')

# n = 500 #
n        = 500  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
dir_cens   = c()
for(i in seq_along(rate)){
  dir_cens[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfc         = full_df[,,j]
    ql = apply(dff,2,quantile,rate[i]/2)
    qu = apply(dff,2,quantile,1-rate[i]/2)
    dfc[,1] = ifelse(dfc[,1]<ql[1], NA, ifelse( dfc[,1] >qu[1], NA,dfc[,1] ) )
    dfc[,2] = ifelse(dfc[,2]<ql[2], NA, ifelse( dfc[,2] >qu[2], NA,dfc[,2] ) )
    dfc[,3] = ifelse(dfc[,3]<ql[3], NA, ifelse( dfc[,3] >qu[3], NA,dfc[,3] ) )
    dfc[,4] = ifelse(dfc[,4]<ql[4], NA, ifelse( dfc[,4] >qu[4], NA,dfc[,4] ) )
    UB = matrix(rep(ql, each = n), nrow = n, ncol = p)
    LB = matrix(rep(qu, each = n), nrow = n, ncol = p)
    df_subset    = dfc[rowSums(is.na(dfc))==0,]
    fit2         = tryCatch({fit.Dirichlet(df_subset)}, error = function(e) {
      message(sprintf("Error in iteration %d: %s", i, e$message))
      return(NULL)  } )
    if(!is.null(fit2)){
      fit2_abias     = sum( abs(fit2$alpha - alpha)    )
      fit2_rmse      = sum( abs(fit2$alpha - alpha)**2 ) 
      
      fit2_rel_abias = sum( abs(fit2$alpha - alpha) /alpha  )
      fit2_rel_rmse  = sum(    ( (fit2$alpha - alpha) /alpha )**2 ) 
      
      
      results2       = c('fit_abias_subset'     = fit2_abias, 
                         'fit_rmse_subset'      = fit2_rmse,
                         
                         'fit_rel_abias_subset' = fit2_rel_abias, 
                         'fit_rel_rmse_subset'  = fit2_rel_rmse)
    }
    else{results2 = NULL}
    return(results2)
  }
}
save(dir_cens,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/CENS/dir_mcens_complete_500.RData')


# n = 1000 #
n        = 1000  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
dir_cens   = c()
for(i in seq_along(rate)){
  dir_cens[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfc         = full_df[,,j]
    ql = apply(dff,2,quantile,rate[i]/2)
    qu = apply(dff,2,quantile,1-rate[i]/2)
    dfc[,1] = ifelse(dfc[,1]<ql[1], NA, ifelse( dfc[,1] >qu[1], NA,dfc[,1] ) )
    dfc[,2] = ifelse(dfc[,2]<ql[2], NA, ifelse( dfc[,2] >qu[2], NA,dfc[,2] ) )
    dfc[,3] = ifelse(dfc[,3]<ql[3], NA, ifelse( dfc[,3] >qu[3], NA,dfc[,3] ) )
    dfc[,4] = ifelse(dfc[,4]<ql[4], NA, ifelse( dfc[,4] >qu[4], NA,dfc[,4] ) )
    UB = matrix(rep(ql, each = n), nrow = n, ncol = p)
    LB = matrix(rep(qu, each = n), nrow = n, ncol = p)
    df_subset    = dfc[rowSums(is.na(dfc))==0,]
    fit2         = tryCatch({fit.Dirichlet(df_subset)}, error = function(e) {
      message(sprintf("Error in iteration %d: %s", i, e$message))
      return(NULL)  } )
    if(!is.null(fit2)){
      fit2_abias     = sum( abs(fit2$alpha - alpha)    )
      fit2_rmse      = sum( abs(fit2$alpha - alpha)**2 ) 
      
      fit2_rel_abias = sum( abs(fit2$alpha - alpha) /alpha  )
      fit2_rel_rmse  = sum(    ( (fit2$alpha - alpha) /alpha )**2 ) 
      
      
      results2       = c('fit_abias_subset'    = fit2_abias, 
                         'fit_rmse_subset'      = fit2_rmse,
                         
                         'fit_rel_abias_subset' = fit2_rel_abias, 
                         'fit_rel_rmse_subset'  = fit2_rel_rmse)
    }
    else{results2 = NULL}
    return(results2)
  }
}
save(dir_cens,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/CENS/dir_mcens_complete_1000.RData')


parallel::stopCluster(cl = my.cluster)

