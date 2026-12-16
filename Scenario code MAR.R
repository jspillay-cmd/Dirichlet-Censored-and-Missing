source("C:/Users/jason/Documents/Doctorate/Research/Dirichlet/Dirichlet EM algorithm.R")



#---------------------------Parallelisation setup-------------------------------#
list.of.packages <- c("foreach","doParallel","LaplacesDemon")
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
p     = length(alpha)
# n = 50 #
n        = 50 
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}

clusterExport(my.cluster, varlist = c("alpha", 'full_df',"n", "p", "fit.Dirichlet", "ll_limit", "ratio_check"), envir = environment())

dir_mar       = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
  dff         = full_df[,,j]
  dfm         = full_df[,,j]
  xp          = dff[,p]
  qs          = quantile(xp,c(0.25,0.5,0.75))
  grp         = findInterval(xp, qs, rightmost.closed = TRUE)   # grp ∈ {0,1,2,3}
  is_mis      = matrix(FALSE, nrow = n, ncol = p)
  ## Column 1
  prob_col1 = numeric(n)
  prob_col1[grp == 0] = 0.1
  prob_col1[grp == 1] = 0.2
  prob_col1[grp == 2] = 0.4
  prob_col1[grp == 3] = 0.9
  
  is_mis[, 1] =  rbinom(n, 1, prob_col1) == 1
  ## Columns 2–4
  prob_col234 = numeric(n)
  prob_col234[grp == 0] = 0.1
  prob_col234[grp == 1] = 0.2
  prob_col234[grp == 2] = 0.5
  prob_col234[grp == 3] = 0.6
  
  for (k in 2:4) {is_mis[, k] = rbinom(n, 1, prob_col234) == 1}
  idx      = which(is_mis, arr.ind = TRUE)
  dfm[idx] = NA   
  n_mis    = colSums(is_mis)
  n_mis    = ifelse(n_mis>0,n_mis,1) 
  
  fit             = tryCatch({fit.Dirichlet(dfm)}, error = function(e) { return(NULL)  } )
  if(!is.null(fit)){
    fit_abias     = abs(fit$alpha - alpha)
    fit_rmse      = abs(fit$alpha - alpha)**2  
    
    fit_rel_abias = abs(fit$alpha - alpha) /alpha  
    fit_rel_rmse  =  ( (fit$alpha - alpha) /alpha )**2 
    
    lnx_abias     = colSums( abs(log(dff) - fit$lnx))                    / n_mis
    lnx_rmse      = colSums(    (log(dff) - fit$lnx)**2)                 / n_mis 
    
    x_abias       = colSums( abs(dff - fit$x) )                          / n_mis
    x_rmse        = colSums(    (dff - fit$x)**2 )                       / n_mis 
    
    lnx_rel_abias = colSums( abs( (log(dff) - fit$lnx) / log(dff) ) )    / n_mis
    lnx_rel_rmse  = colSums(    ( (log(dff) - fit$lnx) / log(dff) )**2 ) / n_mis 
    
    x_rel_abias   = colSums( abs( (dff - fit$x) / dff ) )                / n_mis 
    x_rel_rmse    = colSums(    ( (dff - fit$x) / dff )**2)              / n_mis
                       
    results       = list(fit,
                         'fit_abias'     = fit_abias, 
                         'fit_rmse'      = fit_rmse,
                         
                         'fit_rel_abias' = fit_rel_abias, 
                         'fit_rel_rmse'  = fit_rel_rmse,
                         
                         'lnx_abias'     = lnx_abias, 
                         'x_abias'       = x_abias, 
                         
                         'lnx_rmse'     = lnx_rmse, 
                         'x_rmse'       = x_rmse, 
                         
                         'lnx_rel_abias' = lnx_rel_abias, 
                         'x_rel_abias'   = x_rel_abias, 
                         
                         'lnx_rel_rmse' = lnx_rel_rmse, 
                         'x_rel_rmse'   = x_rel_rmse)
  }
  else{results = NULL}
  return(results)
}

save(dir_mar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MAR/dir_mar_50.RData')


# n = 250 #
n        = 250  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}

clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())

dir_mar        = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfm         = full_df[,,j]
    xp          = dff[,p]
    qs          = quantile(xp,c(0.25,0.5,0.75))
    grp         = findInterval(xp, qs, rightmost.closed = TRUE)   # grp ∈ {0,1,2,3}
    is_mis      = matrix(FALSE, nrow = n, ncol = p)
    ## Column 1
    prob_col1 = numeric(n)
    prob_col1[grp == 0] = 0.1
    prob_col1[grp == 1] = 0.2
    prob_col1[grp == 2] = 0.4
    prob_col1[grp == 3] = 0.9
    
    is_mis[, 1] =  rbinom(n, 1, prob_col1) == 1
    ## Columns 2–4
    prob_col234 = numeric(n)
    prob_col234[grp == 0] = 0.1
    prob_col234[grp == 1] = 0.2
    prob_col234[grp == 2] = 0.5
    prob_col234[grp == 3] = 0.6
    
    for (k in 2:4) {is_mis[, k] = rbinom(n, 1, prob_col234) == 1}
    idx      = which(is_mis, arr.ind = TRUE)
    dfm[idx] = NA   
    n_mis    = colSums(is_mis)
    n_mis    = ifelse(n_mis>0,n_mis,1)
    
    fit             = tryCatch({fit.Dirichlet(dfm)}, error = function(e) { return(NULL)  } )
    if(!is.null(fit)){
      fit_abias     = abs(fit$alpha - alpha)
      fit_rmse      = abs(fit$alpha - alpha)**2  
      
      fit_rel_abias = abs(fit$alpha - alpha) /alpha  
      fit_rel_rmse  =  ( (fit$alpha - alpha) /alpha )**2 
      
      lnx_abias     = colSums( abs(log(dff) - fit$lnx))                    / n_mis
      lnx_rmse      = colSums(    (log(dff) - fit$lnx)**2)                 / n_mis 
      
      x_abias       = colSums( abs(dff - fit$x) )                          / n_mis
      x_rmse        = colSums(    (dff - fit$x)**2 )                       / n_mis 
      
      lnx_rel_abias = colSums( abs( (log(dff) - fit$lnx) / log(dff) ) )    / n_mis
      lnx_rel_rmse  = colSums(    ( (log(dff) - fit$lnx) / log(dff) )**2 ) / n_mis 
      
      x_rel_abias   = colSums( abs( (dff - fit$x) / dff ) )                / n_mis 
      x_rel_rmse    = colSums(    ( (dff - fit$x) / dff )**2)              / n_mis
      
      results       = list(fit,
                           'fit_abias'     = fit_abias, 
                           'fit_rmse'      = fit_rmse,
                           
                           'fit_rel_abias' = fit_rel_abias, 
                           'fit_rel_rmse'  = fit_rel_rmse,
                           
                           'lnx_abias'     = lnx_abias, 
                           'x_abias'       = x_abias, 
                           
                           'lnx_rmse'     = lnx_rmse, 
                           'x_rmse'       = x_rmse, 
                           
                           'lnx_rel_abias' = lnx_rel_abias, 
                           'x_rel_abias'   = x_rel_abias, 
                           
                           'lnx_rel_rmse' = lnx_rel_rmse, 
                           'x_rel_rmse'   = x_rel_rmse)
    }
    else{results = NULL}
    return(results)
}
save(dir_mar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MAR/dir_mar_250.RData')

# n = 500 #
n        = 500  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}

clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())


dir_mar         = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfm         = full_df[,,j]
    xp          = dff[,p]
    qs          = quantile(xp,c(0.25,0.5,0.75))
    grp         = findInterval(xp, qs, rightmost.closed = TRUE)   # grp ∈ {0,1,2,3}
    is_mis      = matrix(FALSE, nrow = n, ncol = p)
    ## Column 1
    prob_col1 = numeric(n)
    prob_col1[grp == 0] = 0.1
    prob_col1[grp == 1] = 0.2
    prob_col1[grp == 2] = 0.4
    prob_col1[grp == 3] = 0.9
    
    is_mis[, 1] =  rbinom(n, 1, prob_col1) == 1
    ## Columns 2–4
    prob_col234 = numeric(n)
    prob_col234[grp == 0] = 0.1
    prob_col234[grp == 1] = 0.2
    prob_col234[grp == 2] = 0.5
    prob_col234[grp == 3] = 0.6
    
    for (k in 2:4) {is_mis[, k] = rbinom(n, 1, prob_col234) == 1}
    idx      = which(is_mis, arr.ind = TRUE)
    dfm[idx] = NA   
    n_mis    = colSums(is_mis)
    n_mis    = ifelse(n_mis>0,n_mis,1)   
    
    fit             = tryCatch({fit.Dirichlet(dfm)}, error = function(e) { return(NULL)  } )
    if(!is.null(fit)){
      fit_abias     = abs(fit$alpha - alpha)
      fit_rmse      = abs(fit$alpha - alpha)**2  
      
      fit_rel_abias = abs(fit$alpha - alpha) /alpha  
      fit_rel_rmse  =  ( (fit$alpha - alpha) /alpha )**2 
      
      lnx_abias     = colSums( abs(log(dff) - fit$lnx))                    / n_mis
      lnx_rmse      = colSums(    (log(dff) - fit$lnx)**2)                 / n_mis 
      
      x_abias       = colSums( abs(dff - fit$x) )                          / n_mis
      x_rmse        = colSums(    (dff - fit$x)**2 )                       / n_mis 
      
      lnx_rel_abias = colSums( abs( (log(dff) - fit$lnx) / log(dff) ) )    / n_mis
      lnx_rel_rmse  = colSums(    ( (log(dff) - fit$lnx) / log(dff) )**2 ) / n_mis 
      
      x_rel_abias   = colSums( abs( (dff - fit$x) / dff ) )                / n_mis 
      x_rel_rmse    = colSums(    ( (dff - fit$x) / dff )**2)              / n_mis
      
      results       = list(fit,
                           'fit_abias'     = fit_abias, 
                           'fit_rmse'      = fit_rmse,
                           
                           'fit_rel_abias' = fit_rel_abias, 
                           'fit_rel_rmse'  = fit_rel_rmse,
                           
                           'lnx_abias'     = lnx_abias, 
                           'x_abias'       = x_abias, 
                           
                           'lnx_rmse'     = lnx_rmse, 
                           'x_rmse'       = x_rmse, 
                           
                           'lnx_rel_abias' = lnx_rel_abias, 
                           'x_rel_abias'   = x_rel_abias, 
                           
                           'lnx_rel_rmse' = lnx_rel_rmse, 
                           'x_rel_rmse'   = x_rel_rmse)
    }
    else{results = NULL}
    return(results)
}
save(dir_mar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MAR/dir_mar_500.RData')


# n = 1000 #
n        = 1000  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}

clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())

dir_mar         = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfm         = full_df[,,j]
    xp          = dff[,p]
    qs          = quantile(xp,c(0.25,0.5,0.75))
    grp         = findInterval(xp, qs, rightmost.closed = TRUE)   # grp ∈ {0,1,2,3}
    is_mis      = matrix(FALSE, nrow = n, ncol = p)
    ## Column 1
    prob_col1 = numeric(n)
    prob_col1[grp == 0] = 0.1
    prob_col1[grp == 1] = 0.2
    prob_col1[grp == 2] = 0.4
    prob_col1[grp == 3] = 0.9
    
    is_mis[, 1] =  rbinom(n, 1, prob_col1) == 1
    ## Columns 2–4
    prob_col234 = numeric(n)
    prob_col234[grp == 0] = 0.1
    prob_col234[grp == 1] = 0.2
    prob_col234[grp == 2] = 0.5
    prob_col234[grp == 3] = 0.6
    
    for (k in 2:4) {is_mis[, k] = rbinom(n, 1, prob_col234) == 1}
    idx      = which(is_mis, arr.ind = TRUE)
    dfm[idx] = NA   
    n_mis    = colSums(is_mis)
    n_mis    = ifelse(n_mis>0,n_mis,1)
    fit             = tryCatch({fit.Dirichlet(dfm)}, error = function(e) { return(NULL)  } )
    
    if(!is.null(fit)){
      fit_abias     = abs(fit$alpha - alpha)
      fit_rmse      = abs(fit$alpha - alpha)**2  
      
      fit_rel_abias = abs(fit$alpha - alpha) /alpha  
      fit_rel_rmse  =  ( (fit$alpha - alpha) /alpha )**2 
      
      lnx_abias     = colSums( abs(log(dff) - fit$lnx))                    / n_mis
      lnx_rmse      = colSums(    (log(dff) - fit$lnx)**2)                 / n_mis 
      
      x_abias       = colSums( abs(dff - fit$x) )                          / n_mis
      x_rmse        = colSums(    (dff - fit$x)**2 )                       / n_mis 
      
      lnx_rel_abias = colSums( abs( (log(dff) - fit$lnx) / log(dff) ) )    / n_mis
      lnx_rel_rmse  = colSums(    ( (log(dff) - fit$lnx) / log(dff) )**2 ) / n_mis 
      
      x_rel_abias   = colSums( abs( (dff - fit$x) / dff ) )                / n_mis 
      x_rel_rmse    = colSums(    ( (dff - fit$x) / dff )**2)              / n_mis
      
      results       = list(fit,
                           'fit_abias'     = fit_abias, 
                           'fit_rmse'      = fit_rmse,
                           
                           'fit_rel_abias' = fit_rel_abias, 
                           'fit_rel_rmse'  = fit_rel_rmse,
                           
                           'lnx_abias'     = lnx_abias, 
                           'x_abias'       = x_abias, 
                           
                           'lnx_rmse'     = lnx_rmse, 
                           'x_rmse'       = x_rmse, 
                           
                           'lnx_rel_abias' = lnx_rel_abias, 
                           'x_rel_abias'   = x_rel_abias, 
                           
                           'lnx_rel_rmse' = lnx_rel_rmse, 
                           'x_rel_rmse'   = x_rel_rmse)
    }
    else{results = NULL}
    return(results)
}
save(dir_mar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MAR/dir_mar_1000.RData')

# n = 1500 #
n        = 1500  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}

clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())

dir_mar         = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
  dff         = full_df[,,j]
  dfm         = full_df[,,j]
  xp          = dff[,p]
  qs          = quantile(xp,c(0.25,0.5,0.75))
  grp         = findInterval(xp, qs, rightmost.closed = TRUE)   # grp ∈ {0,1,2,3}
  is_mis      = matrix(FALSE, nrow = n, ncol = p)
  ## Column 1
  prob_col1 = numeric(n)
  prob_col1[grp == 0] = 0.1
  prob_col1[grp == 1] = 0.2
  prob_col1[grp == 2] = 0.4
  prob_col1[grp == 3] = 0.9
  
  is_mis[, 1] =  rbinom(n, 1, prob_col1) == 1
  ## Columns 2–4
  prob_col234 = numeric(n)
  prob_col234[grp == 0] = 0.1
  prob_col234[grp == 1] = 0.2
  prob_col234[grp == 2] = 0.5
  prob_col234[grp == 3] = 0.6
  
  for (k in 2:4) {is_mis[, k] = rbinom(n, 1, prob_col234) == 1}
  idx      = which(is_mis, arr.ind = TRUE)
  dfm[idx] = NA   
  n_mis    = colSums(is_mis)
  n_mis    = ifelse(n_mis>0,n_mis,1)
  fit             = tryCatch({fit.Dirichlet(dfm)}, error = function(e) { return(NULL)  } )
  
  if(!is.null(fit)){
    fit_abias     = abs(fit$alpha - alpha)
    fit_rmse      = abs(fit$alpha - alpha)**2  
    
    fit_rel_abias = abs(fit$alpha - alpha) /alpha  
    fit_rel_rmse  =  ( (fit$alpha - alpha) /alpha )**2 
    
    lnx_abias     = colSums( abs(log(dff) - fit$lnx))                    / n_mis
    lnx_rmse      = colSums(    (log(dff) - fit$lnx)**2)                 / n_mis 
    
    x_abias       = colSums( abs(dff - fit$x) )                          / n_mis
    x_rmse        = colSums(    (dff - fit$x)**2 )                       / n_mis 
    
    lnx_rel_abias = colSums( abs( (log(dff) - fit$lnx) / log(dff) ) )    / n_mis
    lnx_rel_rmse  = colSums(    ( (log(dff) - fit$lnx) / log(dff) )**2 ) / n_mis 
    
    x_rel_abias   = colSums( abs( (dff - fit$x) / dff ) )                / n_mis 
    x_rel_rmse    = colSums(    ( (dff - fit$x) / dff )**2)              / n_mis
    
    results       = list(fit,
                         'fit_abias'     = fit_abias, 
                         'fit_rmse'      = fit_rmse,
                         
                         'fit_rel_abias' = fit_rel_abias, 
                         'fit_rel_rmse'  = fit_rel_rmse,
                         
                         'lnx_abias'     = lnx_abias, 
                         'x_abias'       = x_abias, 
                         
                         'lnx_rmse'     = lnx_rmse, 
                         'x_rmse'       = x_rmse, 
                         
                         'lnx_rel_abias' = lnx_rel_abias, 
                         'x_rel_abias'   = x_rel_abias, 
                         
                         'lnx_rel_rmse' = lnx_rel_rmse, 
                         'x_rel_rmse'   = x_rel_rmse)
  }
  else{results = NULL}
  return(results)
}
save(dir_mar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MAR/dir_mar_1500.RData')



# n = 2000 #
n        = 2000  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}

clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())

dir_mar       = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
  dff         = full_df[,,j]
  dfm         = full_df[,,j]
  xp          = dff[,p]
  qs          = quantile(xp,c(0.25,0.5,0.75))
  grp         = findInterval(xp, qs, rightmost.closed = TRUE)   # grp ∈ {0,1,2,3}
  is_mis      = matrix(FALSE, nrow = n, ncol = p)
  ## Column 1
  prob_col1 = numeric(n)
  prob_col1[grp == 0] = 0.1
  prob_col1[grp == 1] = 0.2
  prob_col1[grp == 2] = 0.4
  prob_col1[grp == 3] = 0.9
  
  is_mis[, 1] =  rbinom(n, 1, prob_col1) == 1
  ## Columns 2–4
  prob_col234 = numeric(n)
  prob_col234[grp == 0] = 0.1
  prob_col234[grp == 1] = 0.2
  prob_col234[grp == 2] = 0.5
  prob_col234[grp == 3] = 0.6
  
  for (k in 2:4) {is_mis[, k] = rbinom(n, 1, prob_col234) == 1}
  idx      = which(is_mis, arr.ind = TRUE)
  dfm[idx] = NA   
  n_mis    = colSums(is_mis)
  n_mis    = ifelse(n_mis>0,n_mis,1)
  fit             = tryCatch({fit.Dirichlet(dfm)}, error = function(e) { return(NULL)  } )
  
  if(!is.null(fit)){
    fit_abias     = abs(fit$alpha - alpha)
    fit_rmse      = abs(fit$alpha - alpha)**2  
    
    fit_rel_abias = abs(fit$alpha - alpha) /alpha  
    fit_rel_rmse  =  ( (fit$alpha - alpha) /alpha )**2 
    
    lnx_abias     = colSums( abs(log(dff) - fit$lnx))                    / n_mis
    lnx_rmse      = colSums(    (log(dff) - fit$lnx)**2)                 / n_mis 
    
    x_abias       = colSums( abs(dff - fit$x) )                          / n_mis
    x_rmse        = colSums(    (dff - fit$x)**2 )                       / n_mis 
    
    lnx_rel_abias = colSums( abs( (log(dff) - fit$lnx) / log(dff) ) )    / n_mis
    lnx_rel_rmse  = colSums(    ( (log(dff) - fit$lnx) / log(dff) )**2 ) / n_mis 
    
    x_rel_abias   = colSums( abs( (dff - fit$x) / dff ) )                / n_mis 
    x_rel_rmse    = colSums(    ( (dff - fit$x) / dff )**2)              / n_mis
    
    results       = list(fit,
                         'fit_abias'     = fit_abias, 
                         'fit_rmse'      = fit_rmse,
                         
                         'fit_rel_abias' = fit_rel_abias, 
                         'fit_rel_rmse'  = fit_rel_rmse,
                         
                         'lnx_abias'     = lnx_abias, 
                         'x_abias'       = x_abias, 
                         
                         'lnx_rmse'     = lnx_rmse, 
                         'x_rmse'       = x_rmse, 
                         
                         'lnx_rel_abias' = lnx_rel_abias, 
                         'x_rel_abias'   = x_rel_abias, 
                         
                         'lnx_rel_rmse' = lnx_rel_rmse, 
                         'x_rel_rmse'   = x_rel_rmse)
  }
  else{results = NULL}
  return(results)
}
save(dir_mar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MAR/dir_mar_2000.RData')

# n = 5000 #
n        = 5000  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}

clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())

dir_mar       = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
  dff         = full_df[,,j]
  dfm         = full_df[,,j]
  xp          = dff[,p]
  qs          = quantile(xp,c(0.25,0.5,0.75))
  grp         = findInterval(xp, qs, rightmost.closed = TRUE)   # grp ∈ {0,1,2,3}
  is_mis      = matrix(FALSE, nrow = n, ncol = p)
  ## Column 1
  prob_col1 = numeric(n)
  prob_col1[grp == 0] = 0.1
  prob_col1[grp == 1] = 0.2
  prob_col1[grp == 2] = 0.4
  prob_col1[grp == 3] = 0.9
  
  is_mis[, 1] =  rbinom(n, 1, prob_col1) == 1
  ## Columns 2–4
  prob_col234 = numeric(n)
  prob_col234[grp == 0] = 0.1
  prob_col234[grp == 1] = 0.2
  prob_col234[grp == 2] = 0.5
  prob_col234[grp == 3] = 0.6
  
  for (k in 2:4) {is_mis[, k] = rbinom(n, 1, prob_col234) == 1}
  idx      = which(is_mis, arr.ind = TRUE)
  dfm[idx] = NA   
  n_mis    = colSums(is_mis)
  n_mis    = ifelse(n_mis>0,n_mis,1)
  fit             = tryCatch({fit.Dirichlet(dfm)}, error = function(e) { return(NULL)  } )
  
  if(!is.null(fit)){
    fit_abias     = abs(fit$alpha - alpha)
    fit_rmse      = abs(fit$alpha - alpha)**2  
    
    fit_rel_abias = abs(fit$alpha - alpha) /alpha  
    fit_rel_rmse  =  ( (fit$alpha - alpha) /alpha )**2 
    
    lnx_abias     = colSums( abs(log(dff) - fit$lnx))                    / n_mis
    lnx_rmse      = colSums(    (log(dff) - fit$lnx)**2)                 / n_mis 
    
    x_abias       = colSums( abs(dff - fit$x) )                          / n_mis
    x_rmse        = colSums(    (dff - fit$x)**2 )                       / n_mis 
    
    lnx_rel_abias = colSums( abs( (log(dff) - fit$lnx) / log(dff) ) )    / n_mis
    lnx_rel_rmse  = colSums(    ( (log(dff) - fit$lnx) / log(dff) )**2 ) / n_mis 
    
    x_rel_abias   = colSums( abs( (dff - fit$x) / dff ) )                / n_mis 
    x_rel_rmse    = colSums(    ( (dff - fit$x) / dff )**2)              / n_mis
    
    results       = list(fit,
                         'fit_abias'     = fit_abias, 
                         'fit_rmse'      = fit_rmse,
                         
                         'fit_rel_abias' = fit_rel_abias, 
                         'fit_rel_rmse'  = fit_rel_rmse,
                         
                         'lnx_abias'     = lnx_abias, 
                         'x_abias'       = x_abias, 
                         
                         'lnx_rmse'     = lnx_rmse, 
                         'x_rmse'       = x_rmse, 
                         
                         'lnx_rel_abias' = lnx_rel_abias, 
                         'x_rel_abias'   = x_rel_abias, 
                         
                         'lnx_rel_rmse' = lnx_rel_rmse, 
                         'x_rel_rmse'   = x_rel_rmse)
  }
  else{results = NULL}
  return(results)
}
save(dir_mar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MAR/dir_mar_5000.RData')


parallel::stopCluster(cl = my.cluster)

