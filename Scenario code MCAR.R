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
n        = 50 
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c("alpha", 'rate', 'full_df',"n", "p", "fit.Dirichlet", "ll_limit", "ratio_check"), envir = environment())

dir_mcar   = c()
for(i in seq_along(rate)){
  dir_mcar[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfm         = full_df[,,j]
    #eff_rate    = (rate[i]*(n*p))/(n*(p-1))
    eff_rate    = rate[i]
    mis_ind     = sample(x = 1:(n*(p-1)), size = eff_rate*(n*(p-1)) )
    #n_mis       = ifelse(eff_rate>0, length(mis_ind),1)
    #n_mis       = 1
    dfm[mis_ind]= NA   
    n_mis       = ifelse(eff_rate>0, sum( is.na(rowSums(dfm)) ), 1)
    fit         = tryCatch({fit.Dirichlet(dfm)}, error = function(e) {
      message(sprintf("Error in iteration %d: %s", i, e$message))
      return(NULL)  } )
    if(!is.null(fit)){
      fit_abias     = sum( abs(fit$alpha - alpha)    )
      fit_rmse      = sum( abs(fit$alpha - alpha)**2 ) 
      
      fit_rel_abias = sum( abs(fit$alpha - alpha) /alpha  )
      fit_rel_rmse  = sum(    ( (fit$alpha - alpha) /alpha )**2 ) 
      
      results1      = c(  'fit_abias'     = fit_abias, 
                          'fit_rmse'      = fit_rmse,
                          
                          'fit_rel_abias' = fit_rel_abias, 
                          'fit_rel_rmse'  = fit_rel_rmse)
    }
    else{results1 = NULL}
    df_subset    = dfm[rowSums(is.na(dfm))==0,]
    fit2         = tryCatch({fit.Dirichlet(df_subset)}, error = function(e) {
      message(sprintf("Error in iteration %d: %s", i, e$message))
      return(NULL)  } )
    if(!is.null(fit2)){
      fit2_abias     = sum( abs(fit2$alpha - alpha)    )
      fit2_rmse      = sum( abs(fit2$alpha - alpha)**2 ) 
      
      fit2_rel_abias = sum( abs(fit2$alpha - alpha) /alpha  )
      fit2_rel_rmse  = sum(    ( (fit2$alpha - alpha) /alpha )**2 ) 
      
      
      results2       = c('fit_abias_subset'       = fit2_abias, 
                         'fit_rmse_subset'      = fit2_rmse,
                         
                         'fit_rel_abias_subset' = fit2_rel_abias, 
                         'fit_rel_rmse_subset'  = fit2_rel_rmse)
    }
    else{results2 = NULL}
    results = do.call(c, list(results1,results2) )
    return(results)
  }
}
save(dir_mcar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MCAR/dir_mcar_50.RData')


# n = 250 #
n        = 250  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
dir_mcar   = c()
for(i in seq_along(rate)){
  dir_mcar[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfm         = full_df[,,j]
    #eff_rate    = (rate[i]*(n*p))/(n*(p-1))
    eff_rate    = rate[i]
    mis_ind     = sample(x = 1:(n*(p-1)), size = eff_rate*(n*(p-1)) )
    #n_mis       = ifelse(eff_rate>0, length(mis_ind),1)
    #n_mis       = 1
    dfm[mis_ind]= NA
    n_mis       = ifelse(eff_rate>0, sum( is.na(rowSums(dfm)) ), 1)
    fit         = tryCatch({fit.Dirichlet(dfm)}, error = function(e) {
      message(sprintf("Error in iteration %d: %s", i, e$message))
      return(NULL)  } )
    if(!is.null(fit)){
      fit_abias     = sum( abs(fit$alpha - alpha)    )
      fit_rmse      = sum( abs(fit$alpha - alpha)**2 ) 
      
      fit_rel_abias = sum( abs(fit$alpha - alpha) /alpha  )
      fit_rel_rmse  = sum(    ( (fit$alpha - alpha) /alpha )**2 ) 
      
      results1      = c(  'fit_abias'     = fit_abias, 
                          'fit_rmse'      = fit_rmse,
                          
                          'fit_rel_abias' = fit_rel_abias, 
                          'fit_rel_rmse'  = fit_rel_rmse )
    }
    else{results1 = NULL}
    df_subset    = dfm[rowSums(is.na(dfm))==0,]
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
    results = do.call(c, list(results1,results2) )
    return(results)
  }
}
save(dir_mcar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MCAR/dir_mcar_250.RData')

# n = 500 #
n        = 500  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
dir_mcar   = c()
for(i in seq_along(rate)){
  dir_mcar[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfm         = full_df[,,j]
    #eff_rate    = (rate[i]*(n*p))/(n*(p-1))
    eff_rate    = rate[i]
    mis_ind     = sample(x = 1:(n*(p-1)), size = eff_rate*(n*(p-1)) )
    #n_mis       = ifelse(eff_rate>0, length(mis_ind),1)
    #n_mis       = 1
    dfm[mis_ind]= NA   
    n_mis       = ifelse(eff_rate>0, sum( is.na(rowSums(dfm)) ), 1)
    fit         = tryCatch({fit.Dirichlet(dfm)}, error = function(e) {
      message(sprintf("Error in iteration %d: %s", i, e$message))
      return(NULL)  } )
    if(!is.null(fit)){
      fit_abias     = sum( abs(fit$alpha - alpha)    )
      fit_rmse      = sum( abs(fit$alpha - alpha)**2 ) 
      
      fit_rel_abias = sum( abs(fit$alpha - alpha) /alpha  )
      fit_rel_rmse  = sum(    ( (fit$alpha - alpha) /alpha )**2 ) 
      
      results1      = c(  'fit_abias'     = fit_abias, 
                          'fit_rmse'      = fit_rmse,
                          
                          'fit_rel_abias' = fit_rel_abias, 
                          'fit_rel_rmse'  = fit_rel_rmse)
    }
    else{results1 = NULL}
    df_subset    = dfm[rowSums(is.na(dfm))==0,]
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
    results = do.call(c, list(results1,results2) )
    return(results)
  }
}
save(dir_mcar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MCAR/dir_mcar_500.RData')


# n = 1000 #
n        = 1000  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
dir_mcar   = c()
for(i in seq_along(rate)){
  dir_mcar[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfm         = full_df[,,j]
    #eff_rate    = (rate[i]*(n*p))/(n*(p-1))
    eff_rate    = rate[i]
    mis_ind     = sample(x = 1:(n*(p-1)), size = eff_rate*(n*(p-1)) )
    #n_mis       = 1
    dfm[mis_ind]= NA 
    n_mis       = ifelse(eff_rate>0, sum( is.na(rowSums(dfm)) ), 1)
    fit         = tryCatch({fit.Dirichlet(dfm)}, error = function(e) {
      message(sprintf("Error in iteration %d: %s", i, e$message))
      return(NULL)  } )
    if(!is.null(fit)){
      fit_abias     = sum( abs(fit$alpha - alpha)    )
      fit_rmse      = sum( abs(fit$alpha - alpha)**2 ) 
      
      fit_rel_abias = sum( abs(fit$alpha - alpha) /alpha  )
      fit_rel_rmse  = sum(    ( (fit$alpha - alpha) /alpha )**2 ) 
      
      results1      = c(  'fit_abias'     = fit_abias, 
                          'fit_rmse'      = fit_rmse,
                          
                          'fit_rel_abias' = fit_rel_abias, 
                          'fit_rel_rmse'  = fit_rel_rmse)
    }
    else{results1 = NULL}
    df_subset    = dfm[rowSums(is.na(dfm))==0,]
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
    results = do.call(c, list(results1,results2) )
    return(results)
  }
}
save(dir_mcar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MCAR/dir_mcar_1000.RData')

parallel::stopCluster(cl = my.cluster)

