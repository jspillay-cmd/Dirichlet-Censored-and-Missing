source("C:/Users/jason/Documents/Doctorate/Research/Dirichlet/Dirichlet EM algorithm.R")



#---------------------------Parallelisation setup-------------------------------#
list.of.packages <- c("foreach","doParallel","LaplacesDemon","zCompositions","imputeTS")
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

imp_mar       = foreach(j = 1:B, .packages = list.of.packages, .inorder = FALSE) %dopar% {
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
  ## Columns 2–3
  prob_col234 = numeric(n)
  prob_col234[grp == 0] = 0.1
  prob_col234[grp == 1] = 0.2
  prob_col234[grp == 2] = 0.5
  prob_col234[grp == 3] = 0.6
  
  for (k in 2:3) {is_mis[, k] = rbinom(n, 1, prob_col234) == 1}
  idx      = which(is_mis, arr.ind = TRUE)
  dfm[idx] = NA   
  n_cev    = sum( is.na(rowSums(dfm)) )
  n_mis    = colSums(is_mis)
  n_mis    = ifelse(n_mis>0,n_mis,1)

  fit.d       = fit.Dirichlet(dfm,EM.max.iter = 500)             
  fit.ln      = zCompositions::lrEM(dfm, label = NA, ini.cov = "multRepl", tolerance = 1e-5, max.iter = 200, imp.missing = TRUE, rob = FALSE, closure = 1,z.warning = 0.95)
  fit.gm      = zCompositions::multRepl(dfm, label = NA, imp.missing = TRUE,z.warning = 0.95, closure = 1)
  fit.gm      = fit.gm / rowSums(fit.gm)
  clr_x       = compositions::clr(dff)
  clr_dr      = compositions::clr(fit.d$x)
  clr_ln      = compositions::clr(fit.ln)
  clr_gm      = compositions::clr(fit.gm)
  
  d_cev       = sum(    (clr_x - clr_dr)^2 )                / n_cev
  d_ab        = colSums( abs(  dff - fit.d$x ) )            / n_mis
  d_rmse      = colSums(    (  dff - fit.d$x )**2 )         / n_mis 
  d_rel_ab    = colSums( abs( (dff - fit.d$x ) / dff ) )    / n_mis 
  d_rel_rmse  = colSums(    ( (dff - fit.d$x ) / dff )**2)  / n_mis
  
  ln_cev      = sum(    (clr_x - clr_ln)^2 )                / n_cev
  ln_ab       = colSums( abs(  dff - fit.ln  ) )            / n_mis
  ln_rmse     = colSums(    (  dff - fit.ln  )**2 )         / n_mis 
  ln_rel_ab   = colSums( abs( (dff - fit.ln  ) / dff ) )    / n_mis 
  ln_rel_rmse = colSums(    ( (dff - fit.ln  ) / dff )**2)  / n_mis
  
  gm_cev       = sum(    (clr_x - clr_gm)^2 )               / n_cev
  gm_ab        = colSums( abs(  dff - fit.gm ) )            / n_mis
  gm_rmse      = colSums(    (  dff - fit.gm )**2 )         / n_mis 
  gm_rel_ab    = colSums( abs( (dff - fit.gm ) / dff ) )    / n_mis 
  gm_rel_rmse  = colSums(    ( (dff - fit.gm ) / dff )**2)  / n_mis
    
    results       = list( 'd_ab'       = d_ab      , 
                          'd_cev'       = d_cev    ,
                          'd_rmse'     = d_rmse    , 
                          'd_rel_ab'   = d_rel_ab  , 
                          'd_rel_rmse' = d_rel_rmse, 
                           
                          'ln_ab'       = ln_ab      ,
                          'ln_cev'      = ln_cev     ,
                          'ln_rmse'     = ln_rmse    , 
                          'ln_rel_ab'   = ln_rel_ab  , 
                          'ln_rel_rmse' = ln_rel_rmse, 
                          
                          'gm_ab'       = gm_ab      , 
                          'gm_cev'      = gm_cev     ,
                          'gm_rmse'     = gm_rmse    , 
                          'gm_rel_ab'   = gm_rel_ab  , 
                          'gm_rel_rmse' = gm_rel_rmse
                          )
  return(results)
}

save(imp_mar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MAR/imputation/imp_mar_50.RData')


# n = 100 #
n        = 250  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}

clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())

imp_mar       = foreach(j = 1:B, .packages = list.of.packages, .inorder = FALSE) %dopar% {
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
  ## Columns 2–3
  prob_col234 = numeric(n)
  prob_col234[grp == 0] = 0.1
  prob_col234[grp == 1] = 0.2
  prob_col234[grp == 2] = 0.5
  prob_col234[grp == 3] = 0.6
  
  for (k in 2:3) {is_mis[, k] = rbinom(n, 1, prob_col234) == 1}
  idx      = which(is_mis, arr.ind = TRUE)
  dfm[idx] = NA  
  n_cev    = sum( is.na(rowSums(dfm)) )
  n_mis    = colSums(is_mis)
  n_mis    = ifelse(n_mis>0,n_mis,1) 
  fit.d       = fit.Dirichlet(dfm,EM.max.iter = 500)             
  fit.ln      = zCompositions::lrEM(dfm, label = NA, ini.cov = "multRepl", tolerance = 1e-5, max.iter = 200, imp.missing = TRUE, rob = FALSE, closure = 1,z.warning = 0.95,dl = 1)
  fit.gm      = zCompositions::multRepl(dfm, label = NA, imp.missing = TRUE,z.warning = 0.95, closure = 1)
  fit.gm      = fit.gm / rowSums(fit.gm) 
  clr_x       = compositions::clr(dff)
  clr_dr      = compositions::clr(fit.d$x)
  clr_ln      = compositions::clr(fit.ln)
  clr_gm      = compositions::clr(fit.gm)
  
  d_cev       = sum(    (clr_x - clr_dr)^2 )                / n_cev
  d_ab        = colSums( abs(  dff - fit.d$x ) )            / n_mis
  d_rmse      = colSums(    (  dff - fit.d$x )**2 )         / n_mis 
  d_rel_ab    = colSums( abs( (dff - fit.d$x ) / dff ) )    / n_mis 
  d_rel_rmse  = colSums(    ( (dff - fit.d$x ) / dff )**2)  / n_mis
  
  ln_cev      = sum(    (clr_x - clr_ln)^2 )                / n_cev
  ln_ab       = colSums( abs(  dff - fit.ln  ) )            / n_mis
  ln_rmse     = colSums(    (  dff - fit.ln  )**2 )         / n_mis 
  ln_rel_ab   = colSums( abs( (dff - fit.ln  ) / dff ) )    / n_mis 
  ln_rel_rmse = colSums(    ( (dff - fit.ln  ) / dff )**2)  / n_mis
  
  gm_cev       = sum(    (clr_x - clr_gm)^2 )               / n_cev
  gm_ab        = colSums( abs(  dff - fit.gm ) )            / n_mis
  gm_rmse      = colSums(    (  dff - fit.gm )**2 )         / n_mis 
  gm_rel_ab    = colSums( abs( (dff - fit.gm ) / dff ) )    / n_mis 
  gm_rel_rmse  = colSums(    ( (dff - fit.gm ) / dff )**2)  / n_mis
  
  results       = list( 'd_ab'       = d_ab      , 
                        'd_cev'       = d_cev    ,
                        'd_rmse'     = d_rmse    , 
                        'd_rel_ab'   = d_rel_ab  , 
                        'd_rel_rmse' = d_rel_rmse, 
                        
                        'ln_ab'       = ln_ab      ,
                        'ln_cev'      = ln_cev     ,
                        'ln_rmse'     = ln_rmse    , 
                        'ln_rel_ab'   = ln_rel_ab  , 
                        'ln_rel_rmse' = ln_rel_rmse, 
                        
                        'gm_ab'       = gm_ab      , 
                        'gm_cev'      = gm_cev     ,
                        'gm_rmse'     = gm_rmse    , 
                        'gm_rel_ab'   = gm_rel_ab  , 
                        'gm_rel_rmse' = gm_rel_rmse
  )
  return(results)
}

save(imp_mar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MAR/imputation/imp_mar_250.RData')

# n = 500 #
n        = 500  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}

clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())


imp_mar       = foreach(j = 1:B, .packages = list.of.packages, .inorder = FALSE) %dopar% {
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
  ## Columns 2–3
  prob_col234 = numeric(n)
  prob_col234[grp == 0] = 0.1
  prob_col234[grp == 1] = 0.2
  prob_col234[grp == 2] = 0.5
  prob_col234[grp == 3] = 0.6
  
  for (k in 2:3) {is_mis[, k] = rbinom(n, 1, prob_col234) == 1}
  idx      = which(is_mis, arr.ind = TRUE)
  dfm[idx] = NA  
  n_cev    = sum( is.na(rowSums(dfm)) )
  n_mis    = colSums(is_mis)
  n_mis    = ifelse(n_mis>0,n_mis,1) 
  #n_mis    = 1
  fit.d       = fit.Dirichlet(dfm,EM.max.iter = 500)             
  fit.ln      = zCompositions::lrEM(dfm, label = NA, ini.cov = "multRepl", tolerance = 1e-5, max.iter = 200, imp.missing = TRUE, rob = FALSE, closure = 1,z.warning = 0.95,dl = 1)
  fit.gm      = zCompositions::multRepl(dfm, label = NA, imp.missing = TRUE,z.warning = 0.95, closure = 1)
  fit.gm      = fit.gm / rowSums(fit.gm)
  clr_x       = compositions::clr(dff)
  clr_dr      = compositions::clr(fit.d$x)
  clr_ln      = compositions::clr(fit.ln)
  clr_gm      = compositions::clr(fit.gm)
  
  d_cev       = sum(    (clr_x - clr_dr)^2 )                / n_cev
  d_ab        = colSums( abs(  dff - fit.d$x ) )            / n_mis
  d_rmse      = colSums(    (  dff - fit.d$x )**2 )         / n_mis 
  d_rel_ab    = colSums( abs( (dff - fit.d$x ) / dff ) )    / n_mis 
  d_rel_rmse  = colSums(    ( (dff - fit.d$x ) / dff )**2)  / n_mis
  
  ln_cev      = sum(    (clr_x - clr_ln)^2 )                / n_cev
  ln_ab       = colSums( abs(  dff - fit.ln  ) )            / n_mis
  ln_rmse     = colSums(    (  dff - fit.ln  )**2 )         / n_mis 
  ln_rel_ab   = colSums( abs( (dff - fit.ln  ) / dff ) )    / n_mis 
  ln_rel_rmse = colSums(    ( (dff - fit.ln  ) / dff )**2)  / n_mis
  
  gm_cev       = sum(    (clr_x - clr_gm)^2 )               / n_cev
  gm_ab        = colSums( abs(  dff - fit.gm ) )            / n_mis
  gm_rmse      = colSums(    (  dff - fit.gm )**2 )         / n_mis 
  gm_rel_ab    = colSums( abs( (dff - fit.gm ) / dff ) )    / n_mis 
  gm_rel_rmse  = colSums(    ( (dff - fit.gm ) / dff )**2)  / n_mis
  
  results       = list( 'd_ab'       = d_ab      , 
                        'd_cev'       = d_cev    ,
                        'd_rmse'     = d_rmse    , 
                        'd_rel_ab'   = d_rel_ab  , 
                        'd_rel_rmse' = d_rel_rmse, 
                        
                        'ln_ab'       = ln_ab      ,
                        'ln_cev'      = ln_cev     ,
                        'ln_rmse'     = ln_rmse    , 
                        'ln_rel_ab'   = ln_rel_ab  , 
                        'ln_rel_rmse' = ln_rel_rmse, 
                        
                        'gm_ab'       = gm_ab      , 
                        'gm_cev'      = gm_cev     ,
                        'gm_rmse'     = gm_rmse    , 
                        'gm_rel_ab'   = gm_rel_ab  , 
                        'gm_rel_rmse' = gm_rel_rmse
  )
  return(results)
}

save(imp_mar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MAR/imputation/imp_mar_500.RData')


# n = 1000 #
n        = 1000  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}

clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())

imp_mar       = foreach(j = 1:B, .packages = list.of.packages, .inorder = FALSE) %dopar% {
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
  ## Columns 2–3
  prob_col234 = numeric(n)
  prob_col234[grp == 0] = 0.1
  prob_col234[grp == 1] = 0.2
  prob_col234[grp == 2] = 0.5
  prob_col234[grp == 3] = 0.6
  
  for (k in 2:3) {is_mis[, k] = rbinom(n, 1, prob_col234) == 1}
  idx      = which(is_mis, arr.ind = TRUE)
  dfm[idx] = NA  
  n_cev    = sum( is.na(rowSums(dfm)) )
  n_mis    = colSums(is_mis)
  n_mis    = ifelse(n_mis>0,n_mis,1) 
  #n_mis    = 1
  fit.d       = fit.Dirichlet(dfm,EM.max.iter = 500)             
  fit.ln      = zCompositions::lrEM(dfm, label = NA, ini.cov = "multRepl", tolerance = 1e-5, max.iter = 200, imp.missing = TRUE, rob = FALSE, closure = 1,z.warning = 0.95,dl = 1)
  fit.gm      = zCompositions::multRepl(dfm, label = NA, imp.missing = TRUE,z.warning = 0.95, closure = 1)
  fit.gm      = fit.gm / rowSums(fit.gm)
  clr_x       = compositions::clr(dff)
  clr_dr      = compositions::clr(fit.d$x)
  clr_ln      = compositions::clr(fit.ln)
  clr_gm      = compositions::clr(fit.gm)
  
  d_cev       = sum(    (clr_x - clr_dr)^2 )                / n_cev
  d_ab        = colSums( abs(  dff - fit.d$x ) )            / n_mis
  d_rmse      = colSums(    (  dff - fit.d$x )**2 )         / n_mis 
  d_rel_ab    = colSums( abs( (dff - fit.d$x ) / dff ) )    / n_mis 
  d_rel_rmse  = colSums(    ( (dff - fit.d$x ) / dff )**2)  / n_mis
  
  ln_cev      = sum(    (clr_x - clr_ln)^2 )                / n_cev
  ln_ab       = colSums( abs(  dff - fit.ln  ) )            / n_mis
  ln_rmse     = colSums(    (  dff - fit.ln  )**2 )         / n_mis 
  ln_rel_ab   = colSums( abs( (dff - fit.ln  ) / dff ) )    / n_mis 
  ln_rel_rmse = colSums(    ( (dff - fit.ln  ) / dff )**2)  / n_mis
  
  gm_cev       = sum(    (clr_x - clr_gm)^2 )               / n_cev
  gm_ab        = colSums( abs(  dff - fit.gm ) )            / n_mis
  gm_rmse      = colSums(    (  dff - fit.gm )**2 )         / n_mis 
  gm_rel_ab    = colSums( abs( (dff - fit.gm ) / dff ) )    / n_mis 
  gm_rel_rmse  = colSums(    ( (dff - fit.gm ) / dff )**2)  / n_mis
  
  results       = list( 'd_ab'       = d_ab      , 
                        'd_cev'       = d_cev    ,
                        'd_rmse'     = d_rmse    , 
                        'd_rel_ab'   = d_rel_ab  , 
                        'd_rel_rmse' = d_rel_rmse, 
                        
                        'ln_ab'       = ln_ab      ,
                        'ln_cev'      = ln_cev     ,
                        'ln_rmse'     = ln_rmse    , 
                        'ln_rel_ab'   = ln_rel_ab  , 
                        'ln_rel_rmse' = ln_rel_rmse, 
                        
                        'gm_ab'       = gm_ab      , 
                        'gm_cev'      = gm_cev     ,
                        'gm_rmse'     = gm_rmse    , 
                        'gm_rel_ab'   = gm_rel_ab  , 
                        'gm_rel_rmse' = gm_rel_rmse
  )
  return(results)
}

save(imp_mar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MAR/imputation/imp_mar_1000.RData')
parallel::stopCluster(cl = my.cluster)
