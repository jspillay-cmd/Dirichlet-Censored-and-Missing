source("C:/Users/jason/Documents/Doctorate/Research/Dirichlet/Dirichlet EM algorithm.R")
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

#---------------------------Simulation design -----------------------------------#
B     = 1000
alpha = c(6, 3, 5, 0.5, 2)
rate  = seq(0.1,0.7,0.1)
p     = length(alpha)
# n = 50 #
n        = 50 
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c("alpha", 'rate', 'full_df',"n", "p", "fit.Dirichlet", "ll_limit", "ratio_check"), envir = environment())

imp_mcar   = c()
for(i in seq_along(rate)){
  imp_mcar[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfm         = full_df[,,j]
    #eff_rate    = (rate[i]*(n*p))/(n*(p-1))
    eff_rate    = rate[i]
    mis_ind     = sample(x = 1:(n*(p-2)), size = eff_rate*(n*(p-2)) )
    #n_mis       = ifelse(eff_rate>0, length(mis_ind),1)
    #n_mis       = 1
    dfm[mis_ind]= NA
    n_mis       = ifelse(eff_rate>0, sum( is.na(rowSums(dfm)) ), 1)
    
    fit.d       = fit.Dirichlet(dfm)             
    fit.ln      = zCompositions::lrEM(dfm, label = NA, ini.cov = "multRepl", tolerance = 1e-5, max.iter = 200, imp.missing = TRUE, rob = FALSE, closure = 1,z.warning = 0.95)
    fit.gm      = gm.mi(dfm)
    clr_x       = compositions::clr(dff)
    clr_dr      = compositions::clr(fit.d$x)
    clr_ln      = compositions::clr(fit.ln)
    clr_gm      = compositions::clr(fit.gm)
    
    d_ab        = sum(    (clr_x - clr_dr)^2 )            / n_mis
    d_rmse      = sum(    (  dff - fit.d$x )**2 )         / n_mis 
    d_rel_ab    = sum( abs( (dff - fit.d$x ) / dff ) )    / n_mis 
    d_rel_rmse  = sum(    ( (dff - fit.d$x ) / dff )**2)  / n_mis
    
    ln_ab       = sum(    (clr_x - clr_ln)^2 )            / n_mis
    ln_rmse     = sum(    (  dff - fit.ln  )**2 )         / n_mis 
    ln_rel_ab   = sum( abs( (dff - fit.ln  ) / dff ) )    / n_mis 
    ln_rel_rmse = sum(    ( (dff - fit.ln  ) / dff )**2)  / n_mis
    
    gm_ab        = sum(    (clr_x - clr_gm)^2 )           / n_mis
    gm_rmse      = sum(    (  dff - fit.gm )**2 )         / n_mis 
    gm_rel_ab    = sum( abs( (dff - fit.gm ) / dff ) )    / n_mis 
    gm_rel_rmse  = sum(    ( (dff - fit.gm ) / dff )**2)  / n_mis
    
    results       = list( 'd_ab'       = d_ab      , 
                          'd_rmse'     = d_rmse    , 
                          'd_rel_ab'   = d_rel_ab  , 
                          'd_rel_rmse' = d_rel_rmse, 
                          
                          'ln_ab'       = ln_ab      , 
                          'ln_rmse'     = ln_rmse    , 
                          'ln_rel_ab'   = ln_rel_ab  , 
                          'ln_rel_rmse' = ln_rel_rmse, 
                          
                          'gm_ab'       = gm_ab      , 
                          'gm_rmse'     = gm_rmse    , 
                          'gm_rel_ab'   = gm_rel_ab  , 
                          'gm_rel_rmse' = gm_rel_rmse
    )
    return(results)
  }
}


save(imp_mcar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MCAR/imputation/imp_mcar_50.RData')


# n = 250 #
n        = 250  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
imp_mcar   = c()
for(i in seq_along(rate)){
  imp_mcar[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfm         = full_df[,,j]
    #eff_rate    = (rate[i]*(n*p))/(n*(p-1))
    eff_rate    = rate[i]
    mis_ind     = sample(x = 1:(n*(p-2)), size = eff_rate*(n*(p-2)) )
    #n_mis       = ifelse(eff_rate>0, length(mis_ind),1)
    n_mis       = 1
    dfm[mis_ind]= NA   
    n_mis       = ifelse(eff_rate>0, sum( is.na(rowSums(dfm)) ), 1)
    fit.d       = fit.Dirichlet(dfm,EM.max.iter = 500)             
    fit.ln      = zCompositions::lrEM(dfm, label = NA, ini.cov = "multRepl", tolerance = 1e-5, max.iter = 200, imp.missing = TRUE, rob = FALSE, closure = 1,z.warning = 0.95)
    fit.gm      = gm.mi(dfm)
    clr_x       = compositions::clr(dff)
    clr_dr      = compositions::clr(fit.d$x)
    clr_ln      = compositions::clr(fit.ln)
    clr_gm      = compositions::clr(fit.gm)
    
    d_ab        = sum(    (clr_x - clr_dr)^2 )            / n_mis
    d_rmse      = sum(    (  dff - fit.d$x )**2 )         / n_mis 
    d_rel_ab    = sum( abs( (dff - fit.d$x ) / dff ) )    / n_mis 
    d_rel_rmse  = sum(    ( (dff - fit.d$x ) / dff )**2)  / n_mis
    
    ln_ab       = sum(    (clr_x - clr_ln)^2 )            / n_mis
    ln_rmse     = sum(    (  dff - fit.ln  )**2 )         / n_mis 
    ln_rel_ab   = sum( abs( (dff - fit.ln  ) / dff ) )    / n_mis 
    ln_rel_rmse = sum(    ( (dff - fit.ln  ) / dff )**2)  / n_mis
    
    gm_ab        = sum(    (clr_x - clr_gm)^2 )           / n_mis
    gm_rmse      = sum(    (  dff - fit.gm )**2 )         / n_mis 
    gm_rel_ab    = sum( abs( (dff - fit.gm ) / dff ) )    / n_mis 
    gm_rel_rmse  = sum(    ( (dff - fit.gm ) / dff )**2)  / n_mis
    
    results       = list( 'd_ab'       = d_ab      , 
                          'd_rmse'     = d_rmse    , 
                          'd_rel_ab'   = d_rel_ab  , 
                          'd_rel_rmse' = d_rel_rmse, 
                          
                          'ln_ab'       = ln_ab      , 
                          'ln_rmse'     = ln_rmse    , 
                          'ln_rel_ab'   = ln_rel_ab  , 
                          'ln_rel_rmse' = ln_rel_rmse, 
                          
                          'gm_ab'       = gm_ab      , 
                          'gm_rmse'     = gm_rmse    , 
                          'gm_rel_ab'   = gm_rel_ab  , 
                          'gm_rel_rmse' = gm_rel_rmse
    )
    return(results)
  }
}
save(imp_mcar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MCAR/imputation/imp_mcar_250.RData')

# n = 500 #
n        = 500  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
imp_mcar   = c()
for(i in seq_along(rate)){
  imp_mcar[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfm         = full_df[,,j]
    #eff_rate    = (rate[i]*(n*p))/(n*(p-1))
    eff_rate    = rate[i]
    mis_ind     = sample(x = 1:(n*(p-2)), size = eff_rate*(n*(p-2)) )
    #n_mis       = ifelse(eff_rate>0, length(mis_ind),1)
    n_mis       = 1
    dfm[mis_ind]= NA   
    n_mis       = ifelse(eff_rate>0, sum( is.na(rowSums(dfm)) ), 1)
    fit.d       = fit.Dirichlet(dfm,EM.max.iter = 500)             
    fit.ln      = zCompositions::lrEM(dfm, label = NA, ini.cov = "multRepl", tolerance = 1e-5, max.iter = 200, imp.missing = TRUE, rob = FALSE, closure = 1,z.warning = 0.95)
    fit.gm      = gm.mi(dfm)
    clr_x       = compositions::clr(dff)
    clr_dr      = compositions::clr(fit.d$x)
    clr_ln      = compositions::clr(fit.ln)
    clr_gm      = compositions::clr(fit.gm)
    
    d_ab        = sum(    (clr_x - clr_dr)^2 )            / n_mis
    d_rmse      = sum(    (  dff - fit.d$x )**2 )         / n_mis 
    d_rel_ab    = sum( abs( (dff - fit.d$x ) / dff ) )    / n_mis 
    d_rel_rmse  = sum(    ( (dff - fit.d$x ) / dff )**2)  / n_mis
    
    ln_ab       = sum(    (clr_x - clr_ln)^2 )            / n_mis
    ln_rmse     = sum(    (  dff - fit.ln  )**2 )         / n_mis 
    ln_rel_ab   = sum( abs( (dff - fit.ln  ) / dff ) )    / n_mis 
    ln_rel_rmse = sum(    ( (dff - fit.ln  ) / dff )**2)  / n_mis
    
    gm_ab        = sum(    (clr_x - clr_gm)^2 )           / n_mis
    gm_rmse      = sum(    (  dff - fit.gm )**2 )         / n_mis 
    gm_rel_ab    = sum( abs( (dff - fit.gm ) / dff ) )    / n_mis 
    gm_rel_rmse  = sum(    ( (dff - fit.gm ) / dff )**2)  / n_mis
    
    results       = list( 'd_ab'       = d_ab      , 
                          'd_rmse'     = d_rmse    , 
                          'd_rel_ab'   = d_rel_ab  , 
                          'd_rel_rmse' = d_rel_rmse, 
                          
                          'ln_ab'       = ln_ab      , 
                          'ln_rmse'     = ln_rmse    , 
                          'ln_rel_ab'   = ln_rel_ab  , 
                          'ln_rel_rmse' = ln_rel_rmse, 
                          
                          'gm_ab'       = gm_ab      , 
                          'gm_rmse'     = gm_rmse    , 
                          'gm_rel_ab'   = gm_rel_ab  , 
                          'gm_rel_rmse' = gm_rel_rmse
    )
    return(results)
  }
}
save(imp_mcar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MCAR/imputation/imp_mcar_500.RData')


# n = 1000 #
n        = 1000  
full_df  = array(NA, dim=c(n,p,B))
for(i in 1:B){
  full_df[, , i] = LaplacesDemon::rdirichlet(n,alpha)
}
clusterExport(my.cluster, varlist = c('full_df', "n"), envir = environment())
imp_mcar   = c()
for(i in seq_along(rate)){
  imp_mcar[[i]]  = foreach(j = 1:B, .packages = list.of.packages) %dopar% {
    dff         = full_df[,,j]
    dfm         = full_df[,,j]
    #eff_rate    = (rate[i]*(n*p))/(n*(p-1))
    eff_rate    = rate[i]
    mis_ind     = sample(x = 1:(n*(p-2)), size = eff_rate*(n*(p-2)) )
    #n_mis       = ifelse(eff_rate>0, length(mis_ind),1)
    #n_mis       = 1
    dfm[mis_ind]= NA 
    n_mis       = ifelse(eff_rate>0, sum( is.na(rowSums(dfm)) ), 1)
    fit.d       = fit.Dirichlet(dfm,EM.max.iter = 500)             
    fit.ln      = zCompositions::lrEM(dfm, label = NA, ini.cov = "multRepl", tolerance = 1e-5, max.iter = 200, imp.missing = TRUE, rob = FALSE, closure = 1,z.warning = 0.95)
    fit.gm      = gm.mi(dfm)
    clr_x       = compositions::clr(dff)
    clr_dr      = compositions::clr(fit.d$x)
    clr_ln      = compositions::clr(fit.ln)
    clr_gm      = compositions::clr(fit.gm)
    
    d_ab        = sum(    (clr_x - clr_dr)^2 )            / n_mis
    d_rmse      = sum(    (  dff - fit.d$x )**2 )         / n_mis 
    d_rel_ab    = sum( abs( (dff - fit.d$x ) / dff ) )    / n_mis 
    d_rel_rmse  = sum(    ( (dff - fit.d$x ) / dff )**2)  / n_mis
    
    ln_ab       = sum(    (clr_x - clr_ln)^2 )            / n_mis
    ln_rmse     = sum(    (  dff - fit.ln  )**2 )         / n_mis 
    ln_rel_ab   = sum( abs( (dff - fit.ln  ) / dff ) )    / n_mis 
    ln_rel_rmse = sum(    ( (dff - fit.ln  ) / dff )**2)  / n_mis
    
    gm_ab        = sum(    (clr_x - clr_gm)^2 )           / n_mis
    gm_rmse      = sum(    (  dff - fit.gm )**2 )         / n_mis 
    gm_rel_ab    = sum( abs( (dff - fit.gm ) / dff ) )    / n_mis 
    gm_rel_rmse  = sum(    ( (dff - fit.gm ) / dff )**2)  / n_mis
    
    results       = list( 'd_ab'       = d_ab      , 
                          'd_rmse'     = d_rmse    , 
                          'd_rel_ab'   = d_rel_ab  , 
                          'd_rel_rmse' = d_rel_rmse, 
                          
                          'ln_ab'       = ln_ab      , 
                          'ln_rmse'     = ln_rmse    , 
                          'ln_rel_ab'   = ln_rel_ab  , 
                          'ln_rel_rmse' = ln_rel_rmse, 
                          
                          'gm_ab'       = gm_ab      , 
                          'gm_rmse'     = gm_rmse    , 
                          'gm_rel_ab'   = gm_rel_ab  , 
                          'gm_rel_rmse' = gm_rel_rmse
    )
    return(results)
  }
}
save(imp_mcar,file='C:/Users/jason/Documents/Doctorate/Research/Dirichlet/MCAR/imputation/imp_mcar_1000.RData')

parallel::stopCluster(cl = my.cluster)


