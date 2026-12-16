ratio_check = function(num,den){
  r = num/den
  r = ifelse(is.nan(r), 1 , r)
  r = ifelse(r == Inf, num/(den+.Machine$double.eps), r)
  return(r)
}


#Atiken measure
ll_limit <- function(logs,r){
  a_r = ratio_check( (logs[r] - logs[r-1]),(logs[r-1] - logs[r-2]) )
  lim = ifelse(a_r == 1, 0, logs[r-1] + 1/(1-a_r)*(logs[r] - logs[r-1]) )
  return(lim)
}



fit.Dirichlet <- function(data, G=1, EM.tol = 0.001, NR.tol = 10^(-10), only.MAR = FALSE, EM.max.iter = 200, NR.max.iter = 200, LB = NULL, UB = NULL, uniform.proposal =0.5){
  #-------Stopping Criteria------#
  EM.diff = 10
  EM.iter = 0
  #---------pre checks-----------#
  x        = as.matrix(data)
  x[x==0]  = .Machine$double.eps
  logs     = c()
  #----------data prep-----------#
  # only one missing? 
  om       = which(rowSums(is.na(x)) == 1)
  idx      = which(is.na(x[om, ,drop=FALSE ]), arr.ind = TRUE )
  ind      = cbind(om[idx[, "row"]], idx[, "col"])
  x[ind]   = 1- rowSums(x[om[idx[, "row"]], ,drop=FALSE ], na.rm = TRUE)
  is_full  = !any(is.na(x))
  #-------Shape of matrix---------#
  p       = ncol(x)
  x       = x[rowSums(is.na(x))!=p,]
  n       = nrow(x)
  if(G==1){
    #--------Initialisation--------#
    x_imp   = x
    lnx_imp = log(x)
    x_min   = apply(x,2,'min',na.rm=T)
    x_bar   = colMeans(x,na.rm=T) 
    xbar_11 = x_bar[1]
    xbar_21 = mean(x[,1]^2,na.rm=T)
    mm      = (xbar_11 - xbar_21)*x_bar / ( xbar_21 - xbar_11^2  )
    alpha   = ifelse(x_min>mm,x_min,mm) 
    alpha[is.na(alpha)] = 1
    #alpha[alpha< .Machine$double.eps] = 1
    beta    = log(alpha)
    prob    = 1
    clusters = rep(1,n)
    #If the dataset is complete (at most one observation is missing):
    if(is_full){
      #----------M Step: NR----------#
      b0   = Sys.time()
      NR.diff = 10
      NR.iter = 0
      while(NR.diff> NR.tol & NR.iter < NR.max.iter){
        b_old   = beta
        alpha_0 = sum(alpha)
        nabla   = n*alpha*digamma(alpha_0) - n*alpha*digamma(alpha) + alpha*colSums(lnx_imp)
        dkk     = nabla - n*exp(2*beta)*trigamma(alpha)
        gam     = n*trigamma(alpha_0)
        w       = sum(alpha*nabla/dkk) / (  1/gam +sum(exp(2*beta)/dkk )  )
        beta    = beta  - (nabla - w*alpha) / dkk 
        alpha   = exp(beta)
        NR.diff = sum( (beta - b_old)^2 )
        NR.iter = NR.iter + 1
      }
      logs = sum(LaplacesDemon::ddirichlet(x, alpha = alpha,log = TRUE))
      b1   = Sys.time()
    }
    
    if(!is_full){
      #-------Censored/Missing patterns-------#
      observed_pattern  = unname(!is.na(x))
      unique_patterns   = unique(observed_pattern)
      UP                = nrow(unique_patterns)
      mm                = alpha
      indices           = vector("list", UP)
      ll                = matrix(0, n, 1)
      b0                = Sys.time()
      
      if(only.MAR){
        for(j in 1:UP){ indices[[j]] <- which(apply(x, 1, function(row) all(!is.na(row) == unique_patterns[j,]))) }
          #----------E Step--------------#
          #Expected values of latent variable lnx#
          for(k in 1:UP){
            ind    = indices[[k]]
            obs    = unique_patterns[k,]
            p_obs  = sum(obs)
            if(p_obs !=p){
              mis           = !obs
              alpha_mis     = alpha[mis]
              sumx_obs      = rowSums( x[ind,obs,drop=FALSE] )
              lnx_imp[ind, mis] = outer(log(1 - sumx_obs), digamma(alpha_mis) - digamma(sum(alpha_mis)), "+" )
            }
          }
        while( EM.diff > EM.tol & EM.iter < EM.max.iter){
          #----------E Step--------------#
          #Expected values of latent variable lnx#
          for(k in 1:UP){
            ind    = indices[[k]]
            obs    = unique_patterns[k,]
            p_obs  = sum(obs)
            if(p_obs !=p){
              mis           = !obs
              alpha_mis     = alpha[mis]
              sumx_obs      = rowSums( x[ind,obs,drop=FALSE] )
              lnx_imp[ind, mis] = outer(log(1 - sumx_obs), digamma(alpha_mis) - digamma(sum(alpha_mis)), "+" )
            }
          }
          #----------M Step: NR----------#
          NR.diff = 10
          NR.iter = 0
          while(NR.diff> NR.tol & NR.iter < NR.max.iter){
            b_old   = beta
            alpha_0 = sum(alpha)
            nabla   = n*alpha*digamma(alpha_0) - n*alpha*digamma(alpha) + alpha*colSums(lnx_imp)
            dkk     = nabla - n*exp(2*beta)*trigamma(alpha)
            gam     = n*trigamma(alpha_0)
            w       = sum(alpha*nabla/dkk) / (  1/gam +sum(exp(2*beta)/dkk )  )
            beta    = beta  - (nabla - w*alpha) / dkk 
            alpha   = exp(beta)
            NR.diff = sum( (beta - b_old)^2 )
            NR.iter = NR.iter + 1
          }
          #------Observed likelihood-----#
          for(k in 1:UP){
            ind    = indices[[k]]
            obs    = unique_patterns[k,]
            p_obs  = sum(obs)
            if(p_obs !=p){
              alpha_0  = sum(alpha)
              alpha_obs   = c(alpha[obs], alpha_0 - sum(alpha[obs] ) )
              x_obs       = x[ind, obs, drop=FALSE]
              sumx_obs    = 1 - rowSums(x_obs)
              x_obs       = cbind(x_obs, sumx_obs )
              ll[ind,]    = LaplacesDemon::ddirichlet(x_obs, alpha = alpha_obs, log=TRUE)
            }
            else if(p_obs ==p){
              x_all    = x[ind, ]
              ll[ind,] = LaplacesDemon::ddirichlet(x_all, alpha = alpha,log = TRUE)
            }
          }
          summed_ll = sum(ll)
          logs      = append(logs, summed_ll)
          EM.iter   = EM.iter +1
          if(EM.iter >3){EM.diff = abs(ll_limit(logs,EM.iter) - ll_limit(logs,EM.iter-1))  }
          print(paste0('Iteration: ', EM.iter, ' difference: ', EM.diff, ' Log-likelihood: ', summed_ll) )
        }
      }
      else if(!only.MAR){
      Nmc        = 10000
      alpha_init = rep(uniform.proposal,p)
      MC_clouds  = vector("list", UP)
      for(j in 1:UP){
        indices[[j]] <- unname(which(apply(x, 1, function(row) all(!is.na(row) == unique_patterns[j,]))))
        obs   = unique_patterns[j,]
        mis   = !obs
        MC_clouds[[j]] <- LaplacesDemon::rdirichlet( Nmc, alpha = alpha_init[mis]  )
      }
      while( EM.diff > EM.tol & EM.iter < EM.max.iter){
        #----------E Step--------------#
        #Expected values of latent variable lnx#
        for(k in 1:UP){
          ind    = indices[[k]]
          obs    = unique_patterns[k,]
          p_obs  = sum(obs)
          if(p_obs !=p){
            mis           = !obs
            p_mis         = sum(mis)
            alpha_mis     = alpha[mis]
            sumx_obs      = rowSums( x[ind,obs,drop=FALSE] )
            x_u           = MC_clouds[[k]]
            l_ratio       = ratio_check(LaplacesDemon::ddirichlet(x_u, alpha = alpha_mis), LaplacesDemon::ddirichlet(x_u, alpha = alpha_init[mis]))
            log_u         = log(x_u)
            for(j in seq_along(ind)){
              i             = ind[j]
              closure       = 1 - sumx_obs[j]
              scaled_LB     = matrix(LB[i, mis],nrow = Nmc,ncol = p_mis,byrow=TRUE) / closure
              scaled_UB     = matrix(UB[i, mis],nrow = Nmc,ncol = p_mis,byrow=TRUE) / closure
              in_region     = rowSums(x_u >= scaled_LB) == p_mis & rowSums(x_u <= scaled_UB) == p_mis
              w_u           = in_region * l_ratio
              emp_ln_ev     = colSums(w_u*log_u)/sum(w_u)
              lnx_imp[i, mis] = emp_ln_ev
            }
            lnx_imp[ind, mis] = log(1 - sumx_obs) + lnx_imp[ind, mis]
          }
        }
        #----------M Step: NR----------#
        NR.diff = 10
        NR.iter = 0
        while(NR.diff> NR.tol & NR.iter < NR.max.iter){
          b_old   = beta
          alpha_0 = sum(alpha)
          nabla   = n*alpha*digamma(alpha_0) - n*alpha*digamma(alpha) + alpha*colSums(lnx_imp)
          dkk     = nabla - n*exp(2*beta)*trigamma(alpha)
          gam     = n*trigamma(alpha_0)
          w       = sum(alpha*nabla/dkk) / (  1/gam +sum(exp(2*beta)/dkk )  )
          beta    = beta  - (nabla - w*alpha) / dkk 
          alpha   = exp(beta)
          NR.diff = sum( (beta - b_old)^2 )
          NR.iter = NR.iter + 1
        }
        #------Observed likelihood-----#
        for(k in 1:UP){
          ind    = indices[[k]]
          obs    = unique_patterns[k,]
          p_obs  = sum(obs)
          if(p_obs !=p){
            mis         = !obs
            alpha_0     = sum(alpha)
            alpha_mis   = alpha[mis]
            alpha_obs   = c(alpha[obs], alpha_0 - sum(alpha[obs] ) )
            p_mis       = sum(mis)
            x_obs       = x[ind, obs, drop=FALSE]
            sumx_obs    = 1 - rowSums(x_obs)
            x_obs       = cbind(x_obs, sumx_obs)
            ll[ind,]    = LaplacesDemon::ddirichlet(x_obs, alpha = alpha_obs, log=TRUE)
            x_u           = MC_clouds[[k]]
            l_ratio       = ratio_check(LaplacesDemon::ddirichlet(x_u, alpha = alpha_mis), LaplacesDemon::ddirichlet(x_u, alpha = alpha_init[mis]))
            log_u         = log(x_u)
            for(j in seq_along(ind)){
              i             = ind[j]
              closure       = sumx_obs[j]
              scaled_LB     = matrix(LB[i, mis],nrow = Nmc,ncol = p_mis,byrow=TRUE) / closure
              scaled_UB     = matrix(UB[i, mis],nrow = Nmc,ncol = p_mis,byrow=TRUE) / closure
              in_region     = rowSums(x_u >= scaled_LB) == p_mis & rowSums(x_u <= scaled_UB) == p_mis
              tau_0         = mean(in_region * l_ratio)
              ll[i,]        = ll[i,] +  log(tau_0)
            }
          }
          else if(p_obs ==p){
            x_all    = x[ind, ]
            ll[ind,] = LaplacesDemon::ddirichlet(x_all, alpha = alpha,log = TRUE)
          }
        }
        summed_ll = sum(ll)
        logs      = append(logs, summed_ll)
        EM.iter   = EM.iter +1
        if(EM.iter >3){EM.diff = abs(ll_limit(logs,EM.iter) - ll_limit(logs,EM.iter-1))  }
        print(paste0('Iteration: ', EM.iter, ' difference: ', EM.diff, ' Log-likelihood: ', summed_ll) )
      }
      
    }
      #----------Final imputations--------------#
      #Expected values of latent variable lnx#
      for(k in 1:UP){
        ind    = indices[[k]]
        obs    = unique_patterns[k,]
        p_obs  = sum(obs)
        if(p_obs !=p){
          mis           = !obs
          alpha_mis     = alpha[mis]
          sumx_obs      = rowSums( x[ind,obs,drop=FALSE] )
          lnx_imp[ind, mis] = outer(log(1 - sumx_obs), digamma(alpha_mis) - digamma(sum(alpha_mis)), "+" )
          x_imp[ind, mis]   = outer( (1 - sumx_obs), alpha_mis / sum(alpha_mis), "*" )
        }
      }
    }
    
  }
  if(G>1){
    #---------Cluster ll-----------#
    ll  =  zm  = matrix(0, n, G)
    #If the dataset is complete (at most one observation is missing):
    if(is_full){
      #--------Initialisation--------#
      b0      = Sys.time()
      x_imp   = x + .Machine$double.eps
      lnx_imp = log(x + .Machine$double.eps)
      km_run  = kmeans(x, centers=G, nstart = 25, iter.max = 50)
      km_lbl  = km_run$cluster
      x_bar   = km_run$centers
      xbar_11 = x_bar[,1]
      xsq_11  = rowsum(x[, 1]^2, km_lbl)/ km_run$size
      const   = (xbar_11 - xsq_11)/(xsq_11 - xbar_11^2)
      alpha   = t(sweep(x_bar, 1, const,'*'))
      alpha[is.na(alpha)] = 1
      beta    = log(alpha)
      prob    = km_run$size/n
      while( EM.diff > EM.tol & EM.iter < EM.max.iter){
        #-----------E Step-------------#
        for(g in 1:G){
          alpha_g = alpha[, g]
          prob_g  = prob[g ]
          zm[, g] = prob_g*LaplacesDemon::ddirichlet(x_imp, alpha = alpha_g,log = F)
        }
        zm = zm/rowSums(zm)
        zm[is.nan(zm)] = 1/G
        #------------M Step-------------#
        for(g in 1:G){
          alpha_g = alpha[, g]
          beta_g  = log(alpha_g) 
          z       = zm[, g]
          ng      = sum(z)
          #--------pi----------#
          prob[g] = ng/n
          
          #-----alpha: NR------#  
          NR.diff = 10
          NR.iter = 0
          while(NR.diff> NR.tol & NR.iter < NR.max.iter){
            b_old   = beta_g
            alpha_0 = sum(alpha_g)
            nabla   = ng*alpha_g*digamma(alpha_0) - ng*alpha_g*digamma(alpha_g) + alpha_g*colSums(z*lnx_imp)
            dkk     = nabla - ng*exp(2*beta_g)*trigamma(alpha_g)
            gam     = ng*trigamma(alpha_0)
            w       = sum(alpha_g*nabla/dkk) / (  1/gam +sum(exp(2*beta_g)/dkk )  )
            beta_g  = beta_g  - (nabla - w*alpha_g) / dkk 
            alpha_g = exp(beta_g)
            NR.diff = sum( (beta_g - b_old)^2 )
            NR.iter = NR.iter + 1
          }
          alpha[ ,g] = alpha_g
          #-----component ll-------#
          ll[, g] = prob[g]*( LaplacesDemon::ddirichlet(x_imp, alpha = alpha_g,log = FALSE) )
        }
        summed_ll = sum(log( rowSums(ll)) )
        logs      = append(logs, summed_ll)
        EM.iter   = EM.iter +1
        if(EM.iter >3){EM.diff = abs(ll_limit(logs,EM.iter) - ll_limit(logs,EM.iter-1))  }
        print(paste0('Iteration: ', EM.iter, ' difference: ', EM.diff, ' Log-likelihood: ', summed_ll) )
      }
      #---------------Clusters------------------#
      clusters = apply(zm, MARGIN = 1, FUN = which.max, simplify = TRUE)
    }
    
    if(!is_full){
      #---------Cluster replicates------#
      lnx_imp = replicate(G, log(x + 2*.Machine$double.eps), simplify = "array")
      #--------Initialisation--------#
      b0      = Sys.time()
      x_s     = x
      x_s[colSums(is.na(x))==n] = rowMeans(x,na.rm = T)
      knn_imp = VIM::kNN(data = x_s, k = 5, imp_var = F, trace = F)
      km_run  = kmeans(knn_imp, centers=G, nstart = 50, iter.max = 100)
      km_lbl  = km_run$cluster
      x_bar   = km_run$centers
      xbar_11 = x_bar[,1]
      xsq_11  = rowsum(knn_imp[, 1]^2, km_lbl, na.rm=T)/ km_run$size
      const   = (xbar_11 - xsq_11)/(xsq_11 - xbar_11^2)
      alpha   = t(sweep(x_bar, 1, const,'*'))
      alpha[is.na(alpha)] = 1
      mm      = alpha
      beta    = log(alpha)
      prob    = km_run$size/n
      
      #-------Censored/Missing patterns-------#
      observed_pattern  = !is.na(x)
      unique_patterns   = unique(observed_pattern)
      UP                = nrow(unique_patterns)
      indices           = vector("list", UP)
      
      if(only.MAR){
        
        for(j in 1:UP){ indices[[j]] <- which(apply(x, 1, function(row) all(!is.na(row) == unique_patterns[j,]))) }
        
        while( EM.diff > EM.tol & EM.iter < EM.max.iter){
          #----------E Step--------------#
          #Expected values of latent variable lnx an z#
          for(g in 1:G){
            alpha_g = alpha[, g]
            prob_g  = prob[g ]
            
            for(k in 1:UP){
              ind    = indices[[k]]
              obs    = unique_patterns[k,]
              p_obs  = sum(obs)
              if(p_obs !=p){
                mis                  = !obs
                alpha_mis            = alpha_g[mis]
                alpha_obs            = alpha_g[obs]
                x_obs                = x[ind, obs, drop=FALSE]
                resid_obs            = 1 - rowSums(x_obs)
                lnx_imp[ind, mis, g] = outer(log(resid_obs), digamma(alpha_mis) - digamma(sum(alpha_mis)), "+" )
                alpha_0              = sum(alpha_g)
                alpha_obs            = c(alpha_obs, alpha_0 - sum(alpha_obs) )
                x_obs                = cbind(x_obs, resid_obs )
                zm[ind, g]           = prob_g*LaplacesDemon::ddirichlet(x_obs, alpha = alpha_obs)
              }
              else if(p_obs ==p){
                alpha_g    = alpha[, g]
                prob_g     = prob[g ]
                x_all      = x[ind, ]
                zm[ind, g] = prob_g*LaplacesDemon::ddirichlet(x_all,alpha = alpha_g)
              }
            }
          }
          zm = zm/rowSums(zm)
          
          #------------M Step-------------#
          for(g in 1:G){
            alpha_g = alpha[,g]
            beta_g  = log(alpha_g) 
            z       = zm[, g]
            lnx_g   = lnx_imp[, , g]
            ng      = sum(z)
            #--------pi----------#
            prob_g  = ng/n
            
            #-----alpha: NR------# 
            NR.diff = 10
            NR.iter = 0
            while (NR.diff > NR.tol & NR.iter < NR.max.iter) {
              
              b_old   = beta_g
              alpha_0 = sum(alpha_g)
              nabla   = ng*alpha_g*digamma(alpha_0) - ng*alpha_g*digamma(alpha_g) + alpha_g*colSums(z*lnx_g)
              dkk     = nabla - ng*exp(2*beta_g)*trigamma(alpha_g)
              gam     = ng*trigamma(alpha_0)
              w       = sum(alpha_g*nabla/dkk) / (  1/gam +sum(exp(2*beta_g)/dkk )  )
              step    =  (nabla - w * alpha_g) / dkk
              
              #------start backtracking
              lambda     = 1
              accepted   = FALSE
              while (!accepted) {
                beta_new  = b_old - lambda * step
                alpha_new = exp(beta_new)
                if (all(is.finite(alpha_new)) && all(alpha_new <= 1e3)) {
                  accepted = TRUE
                } else {
                  lambda = lambda / 2
                  if (lambda < 1e-100) {
                    stop("NR failed: step could not be stabilised")
                  }
                }
              }
              #--------end back tracking
              
              beta_g  = beta_new
              alpha_g = alpha_new
              
              NR.diff = sum((beta_g - b_old)^2)
              NR.iter = NR.iter + 1
            }
            
            alpha[ ,g] = alpha_g
            prob[g]    = prob_g 
            #---Observed likelihood---#
            for(k in 1:UP){
              ind    = indices[[k]]
              obs    = unique_patterns[k,]
              p_obs  = sum(obs)
              if(p_obs !=p){
                alpha_0     = sum(alpha_g)
                alpha_obs   = c(alpha_g[obs], alpha_0 - sum(alpha_g[obs] ) )
                x_obs       = x[ind, obs, drop=FALSE]
                resid_obs   = 1 - rowSums(x_obs)
                x_obs       = cbind(x_obs, resid_obs )
                ll[ind,g]   = prob_g*LaplacesDemon::ddirichlet(x_obs, alpha = alpha_obs, log=FALSE)
              }
              else if(p_obs ==p){
                x_all    = x[ind, ]
                ll[ind,g] = prob_g*LaplacesDemon::ddirichlet(x_all, alpha = alpha_g,log = FALSE)
              }
            }
          }
          
          summed_ll = sum(log( rowSums(ll) ))
          logs      = append(logs, summed_ll)
          EM.iter   = EM.iter +1
          if(EM.iter >3){EM.diff = abs(ll_limit(logs,EM.iter) - ll_limit(logs,EM.iter-1))  }
          print(paste0('Iteration: ', EM.iter, ' difference: ', EM.diff, ' Log-likelihood: ', summed_ll) )
        }
      }
      
      else if(!only.MAR){
        lambda            = 1
        Nmc               = 50000
        alpha_init        = rep(uniform.proposal,p)
        MC_clouds         = vector("list", UP)
        for(j in 1:UP){
          indices[[j]] <- which(apply(x, 1, function(row) all(!is.na(row) == unique_patterns[j,])))
          obs   = unique_patterns[j,]
          mis   = !obs
          MC_clouds[[j]] <- LaplacesDemon::rdirichlet( Nmc, alpha = alpha_init[mis]  )
        }
        
        while( EM.diff > EM.tol & EM.iter < EM.max.iter){
          #----------E Step--------------#
          #Expected values of latent variable lnx an z#
          for(g in 1:G){
            alpha_g = alpha[, g]
            prob_g  = prob[g ]
            
            for(k in 1:UP){
              ind    = indices[[k]]
              obs    = unique_patterns[k,]
              p_obs  = sum(obs)
              if(p_obs !=p){
                mis       = !obs
                p_mis     = sum(mis)
                alpha_mis = alpha_g[mis]
                alpha_obs = alpha_g[obs]
                x_obs     = x[ind, obs, drop=FALSE]
                resid_obs = 1 - rowSums(x_obs)
                x_u       = MC_clouds[[k]]
                l_ratio   = ratio_check(LaplacesDemon::ddirichlet(x_u, alpha = alpha_mis), LaplacesDemon::ddirichlet(x_u, alpha = alpha_init[mis]))
                log_u     = log(x_u)
                for(j in seq_along(ind)){
                  i                  = ind[j]
                  closure            = resid_obs[j]
                  scaled_LB          = matrix(LB[i, mis],nrow = Nmc,ncol = p_mis,byrow=TRUE) / closure
                  scaled_UB          = matrix(UB[i, mis],nrow = Nmc,ncol = p_mis,byrow=TRUE) / closure
                  in_region          = rowSums(x_u >= scaled_LB) == p_mis & rowSums(x_u <= scaled_UB) == p_mis
                  w_u                = in_region * l_ratio
                  zm[i, g]           = mean(w_u)
                  emp_ln_ev          = colSums(w_u*log_u)/sum(w_u)
                  lnx_imp[i, mis, g] = emp_ln_ev
                }
                lnx_imp[ind, mis, g] =  log(resid_obs) + lnx_imp[ind, mis,g]
                alpha_0              = sum(alpha_g)
                alpha_obs            = c(alpha_obs, alpha_0 - sum(alpha_obs) )
                x_obs                = cbind(x_obs, resid_obs )
                zm[ind, g]           = prob_g*LaplacesDemon::ddirichlet(x_obs, alpha = alpha_obs)*zm[ind, g]
              }
              else if(p_obs ==p){
                alpha_g    = alpha[, g]
                prob_g     = prob[g ]
                x_all      = x[ind, ]
                zm[ind, g] = prob_g*LaplacesDemon::ddirichlet(x_all,alpha = alpha_g)
              }
            }
          }
          zm = zm/rowSums(zm)
          
          #------------M Step-------------#
          for(g in 1:G){
            alpha_g = alpha[,g]
            beta_g  = log(alpha_g) 
            z       = zm[, g]
            lnx_g   = lnx_imp[, , g]
            ng      = sum(z)
            #--------pi----------#
            prob_g  = ng/n
            
            #-----alpha: NR------# 
            NR.diff = 10
            NR.iter = 0
            while (NR.diff > NR.tol & NR.iter < NR.max.iter) {
              
                 b_old   = beta_g
                 alpha_0 = sum(alpha_g)
                 nabla   = ng*alpha_g*digamma(alpha_0) - ng*alpha_g*digamma(alpha_g) + alpha_g*colSums(z*lnx_g)
                 dkk     = nabla - ng*exp(2*beta_g)*trigamma(alpha_g)
                 gam     = ng*trigamma(alpha_0)
                 w       = sum(alpha_g*nabla/dkk) / (  1/gam +sum(exp(2*beta_g)/dkk )  )
                 step    =  (nabla - w * alpha_g) / dkk
              
              #------start backtracking
              lambda     = 1
              accepted   = FALSE
              while (!accepted) {
                beta_new  = b_old - lambda * step
                alpha_new = exp(beta_new)
                if (all(is.finite(alpha_new)) && all(alpha_new <= 1e3)) {
                  accepted = TRUE
                } else {
                  lambda = lambda / 2
                  if (lambda < 1e-100) {
                    stop("NR failed: step could not be stabilised")
                  }
                }
              }
              #--------end back tracking
              
              beta_g  = beta_new
              alpha_g = alpha_new
              
              NR.diff = sum((beta_g - b_old)^2)
              NR.iter = NR.iter + 1
            }
            
            alpha[ ,g] = alpha_g
            prob[g]    = prob_g 
            #---Observed likelihood---#
            for(k in 1:UP){
              ind    = indices[[k]]
              obs    = unique_patterns[k,]
              p_obs  = sum(obs)
              if(p_obs !=p){
                mis         = !obs
                p_mis       = sum(mis)
                alpha_mis   = alpha_g[mis]
                alpha_0     = sum(alpha_g)
                alpha_obs   = c(alpha_g[obs], alpha_0 - sum(alpha_g[obs] ) )
                x_obs       = x[ind, obs, drop=FALSE]
                resid_obs   = 1 - rowSums(x_obs)
                x_obs       = cbind(x_obs, resid_obs )
                ll[ind,g]   = prob_g*LaplacesDemon::ddirichlet(x_obs, alpha = alpha_obs, log=FALSE)
                x_u         = MC_clouds[[k]]
                l_ratio     = ratio_check(LaplacesDemon::ddirichlet(x_u, alpha = alpha_mis), LaplacesDemon::ddirichlet(x_u, alpha = alpha_init[mis]))
                for(j in seq_along(ind)){
                  i             = ind[j]
                  closure       = resid_obs[j]
                  scaled_LB     = matrix(LB[i, mis],nrow = Nmc,ncol = p_mis,byrow=TRUE) / closure
                  scaled_UB     = matrix(UB[i, mis],nrow = Nmc,ncol = p_mis,byrow=TRUE) / closure
                  in_region     = rowSums(x_u >= scaled_LB) == p_mis & rowSums(x_u <= scaled_UB) == p_mis
                  tau_0         = mean(in_region * l_ratio)
                  ll[i,g]       = ll[i,g] * (tau_0)
                }
              }
              else if(p_obs ==p){
                x_all    = x[ind, ]
                ll[ind,g] = prob_g*LaplacesDemon::ddirichlet(x_all, alpha = alpha_g,log = FALSE)
              }
            }
          }
          
          summed_ll = sum(log( rowSums(ll) ))
          logs      = append(logs, summed_ll)
          EM.iter   = EM.iter +1
          if(EM.iter >3){EM.diff = abs(ll_limit(logs,EM.iter) - ll_limit(logs,EM.iter-1))  }
          print(paste0('Iteration: ', EM.iter, ' difference: ', EM.diff, ' Log-likelihood: ', summed_ll) )
        }
        
        
        
      }
      
      #---------------Clusters------------------#
      clusters = apply(zm, MARGIN = 1, FUN = which.max, simplify = TRUE)
      
      #----------Final imputations--------------#
      #Expected values of latent variable lnx#
      x_imp   = x
      #lnx_imp = lnx_imp[,,1]
      
      if(only.MAR){
        for(k in 1:UP){
          ind    = indices[[k]]
          obs    = unique_patterns[k,]
          p_obs  = sum(obs)
          if(p_obs !=p){
            mis           = !obs
            clust         = clusters[ind]
            for(i in seq_along(clust)){
              g             = clust[i]
              ii            = ind[i]
              alpha_g       = alpha[, g]
              alpha_mis     = alpha_g[mis]
              sumx_obs      = rowSums( x[ii,obs,drop=FALSE] )
              x_imp[ii, mis]   = outer( (1 - sumx_obs), alpha_mis / sum(alpha_mis), "*" ) 
              #lnx_imp[ii, mis] = outer(log(1 - sumx_obs), digamma(alpha_mis) - digamma(sum(alpha_mis)), "+" )
            }
          }
        }
      }
      else if(! only.MAR){
        for(k in 1:UP){
          ind    = indices[[k]]
          obs    = unique_patterns[k,]
          p_obs  = sum(obs)
          if(p_obs !=p){
            mis         = !obs
            p_mis       = sum(mis)
            x_u         = MC_clouds[[k]]
            proposed_d  = LaplacesDemon::ddirichlet(x_u, alpha = alpha_init[mis])
            clust_mis   = unique(clusters[ind])
            
            for(g in clust_mis){
              alpha_g   = alpha[, g]
              alpha_mis = alpha_g[mis]
              ind_g     = ind[ clusters[ind] ==g ]
              l_a_1     = matrix(0, ncol = p_mis, nrow = Nmc)
              l_a       = ratio_check(LaplacesDemon::ddirichlet(x_u, alpha = alpha_mis), proposed_d )
              
              for(pos in 1:p_mis){
                alpha_m_1      = alpha_mis
                alpha_m_1[pos] = alpha_mis[pos]+1
                l_a_1[,pos]    = ratio_check(LaplacesDemon::ddirichlet(x_u, alpha = alpha_m_1), proposed_d )
              }
              
              for(i in seq_along(ind_g)){
                ii             = ind_g[i]
                closure        = 1- rowSums( x[ii, obs,drop=FALSE] )
                scaled_LB      = matrix(LB[ii, mis],nrow = Nmc,ncol = p_mis,byrow=TRUE) / closure
                scaled_UB      = matrix(UB[ii, mis],nrow = Nmc,ncol = p_mis,byrow=TRUE) / closure
                in_region      = rowSums(x_u >= scaled_LB) == p_mis & rowSums(x_u <= scaled_UB) == p_mis
                tau_0          = sum(in_region * l_a)
                tau_1          = colSums( sweep(x = l_a_1, MARGIN = 1,STATS = in_region, FUN = '*') )
                x_imp[ii, mis] =  closure *  (tau_1  / tau_0) * ( alpha_mis / sum(alpha_mis) )
                #lnx_imp[ii, mis] = outer(log(1 - sumx_obs), digamma(alpha_mis) - digamma(sum(alpha_mis)), "+" )
              }
            }
          }
        } 
      }
    }
  }
  
  b1      = Sys.time() 
  time    = as.numeric(difftime(b1, b0, units = "secs"))
  last_ll = tail(logs,1)
  AIC     = 2*last_ll - 2*     ( G-1 + G*p)
  BIC     = 2*last_ll - log(n)*( G-1 + G*p)
  if(G>1){
    comp_ll = numeric(n)
    for(i in 1:n)comp_ll[i] = ll[i,clusters[i]]
    comp_ll = sum(log(comp_ll))
    #comp_ll = sum(zm* log(ll) )
    ICL     = 2*comp_ll - log(n)*( G-1 + G*p)
  }
  else{ICL = BIC}
  x_imp[data==0] =0   
  return(list('prob' = prob, 'alpha' = alpha,'cluster' = clusters, 'mm' = mm,
              'AIC' = AIC, 'BIC'=BIC, 'ICL' = ICL,
              #'lnx' = lnx_imp, 
              'x' = x_imp,
              'll'=logs, 'EM Iterations' = EM.iter, 'NR Iterations' = NR.iter, "err" = NR.diff, 'time'=time)) }


#TEST PHASE 1.: DISTRIBUTIION OF CENSORED OBSERVATIONS
n     = 500
#alpha = rep(0.6,5)
alpha =  c(0.8,0.05,0.05,0.04,0.06)*20
alpha = c(5,3,5,0.5,2)
p     = length(alpha)
df    = as.matrix(LaplacesDemon::rdirichlet(n,alpha = alpha))
dfc = df
ql = apply(df,2,quantile,0.30)
qu = rep(1,5)
dfc[,1] = ifelse(dfc[,1]<=ql[1], NA, ifelse (dfc[,1]>=qu[1],NA, dfc[,1] ) )
dfc[,2] = ifelse(dfc[,2]<=ql[2], NA, ifelse (dfc[,2]>=qu[2],NA, dfc[,2] ) )
dfc[,3] = ifelse(dfc[,3]<=ql[3], NA, ifelse (dfc[,3]>=qu[3],NA, dfc[,3] ) )
dfc[,4] = ifelse(dfc[,4]<=ql[4], NA, ifelse (dfc[,4]>=qu[4],NA, dfc[,4] ) )

UB = matrix(rep(ql, each = n), nrow = n, ncol = p)
LB = matrix(0, nrow = n, ncol = p)


fit.ln      = zCompositions::lrEM(dfc, label = NA, ini.cov = "multRepl", tolerance = 1e-5, max.iter = 200, dl = ql,z.delete = 0.95)
fit.cpp   = fit.Dirichlet.cpp(data = dfc,
                              num.of.clusters = 1,
                              missing = "censored",
                              select  = "ICL",
                              n.start = 1,
                              init = "kmeans",
                              EM.control = list(tol = 1e-4, max_iter = 200),
                              NR.control = list(tol = 1e-10, max_iter = 200),
                              importance_control = 0.5,
                              LB = LB, UB = UB,
                              verbose = TRUE)

fit.cpp$best_fit$alpha
fit.old = fit.Dirichlet(data = dfc
                        , G=1, only.MAR = FALSE,
                        EM.max.iter = 200, 
                        NR.max.iter = 200, 
                        LB = LB, UB = UB, uniform.proposal =0.5)
fit.imp = fit.cpp$best_fit$x
any(is.nan(fit.imp))
ql
dfc[2,]
df[2,]
fit.imp[2,]
cls = rowSums(fit.cpp$best_fit$x)
cls[2]
which(rowSums(fit.cpp$best_fit$x)<.999999)



