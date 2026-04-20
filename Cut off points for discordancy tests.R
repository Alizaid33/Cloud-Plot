# R code to obtain the cut off points for Q1, E and C discordance tests generated from von Mises Fisher distribution 
# with give mean 

library(Directional)
precompute_cutoffs <- function(n_values, k_values, alpha , Nsim){
set.seed(2000)
  cutoff_cache <- list()
  
  for (n in n_values) {
    for (k in k_values) {
      
      Q1_vals <- numeric(Nsim)
      C_vals  <- numeric(Nsim)
      E_vals  <- numeric(Nsim)
      
      mu <- c(0.6525, 0.1554, 0.728)  # Mean vector
      
      for (i in 1:Nsim){
        
        D <- rvmf(n, mu, k)   #  Fisher-von Mises
        
        R_vec <- colSums(D)
        R <- sqrt(sum(R_vec^2))
        
        # Q1
        S <- D %*% t(D)
        diag(S) <- NA
        Q1_vals[i] <- max(apply(1 - S, 1, min, na.rm = TRUE))
        
        # C
        Ri <- sqrt(rowSums((matrix(R_vec, n, 3, byrow=TRUE) - D)^2))
        Cst <- abs((Ri/(n-1)) - R/n)/(R/n)
        C_vals[i] <- max(Cst)
        
        # E
        Ee <- (n - 2) * (1 + Ri - R) / (n - 1 - Ri)
        E_vals[i] <- max(Ee)
      }
      
      key <- paste(n, k, sep = "_")
      
      cutoff_cache[[key]] <- list(
        Q1_cut = quantile(Q1_vals, 0.95),
        C_cut  = quantile(C_vals, 0.95),
        E_cut  = quantile(E_vals, 0.95)
      )
      
      cat("\nCutoffs computed for n=", n, " k=", k)
    }
  }
  
  cutoff_cache
}
precompute_cutoffs(n_values=39, k_values=99.46, alpha = 0.05, Nsim = 2000)