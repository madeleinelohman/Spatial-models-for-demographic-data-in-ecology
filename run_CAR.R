
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Set up
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
library(beepr)
library(prioritizr)
library(rstan)
library(sf)
library(spdep)
library(tidyverse)
library(corrplot)

set.seed(23)

load("data/CAR_data.RData")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Run model
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#~~~~~~~~~~~~
# Data
#~~~~~~~~~~~~
data=list("Ns"=n.strata, 
          "Nt"=n.years, 
          "D"=D,
          "W"=W,
          "marr_ad"=marr.a,
          "marr_j"=marr.j,
          "alpha_prior"=alpha.prior,
          "beta_prior"=beta.prior,
          "W_n" = W_n,
          "spei" =spei,
          "c"=0.2,
          "zeros" =rep(0, n.years))


#~~~~~~~~~~~~
# Initial values
#~~~~~~~~~~~~
pr = array(t(matrix(c(rep(0.015, n.years), 1-(0.015*n.years)), n.years+1, n.years)), dim=c(n.years, n.years+1, n.strata))
pr.j = array(t(matrix(c(rep(0.015, n.years), 1-(0.015*n.years)), n.years+1, n.years)), dim=c(n.years, n.years+1, n.strata))


# initf2 <- function(chain_id=1){
#   list(pr_ad = pr, pr_j = pr.j,
#        sigma_nm_ad=0.3,
#        sigma_nm_j=0.3,
#        sigma_k_ad=0.3,
#        sigma_k_j=0.3,
#        site_sigma_j_nm=1.2,
#        site_sigma_ad_nm=1.2,
#        site_sigma_j_k=1.2,
#        site_sigma_ad_k=1.2)
# }

initf2 <- function(chain_id=1){
  list(pr_ad = pr, pr_j = pr.j,
       sigma_nm_ad=0.15,
       sigma_nm_j=0.15,
       sigma_k_ad=0.15,
       sigma_k_j=0.15,
       site_sigma_j_nm=0.5,
       site_sigma_ad_nm=0.15,
       site_sigma_j_k=0.4,
       site_sigma_ad_k=0.4)
}
params <- c("sigma_nm_ad", "sigma_k_ad", "sigma_nm_j", "sigma_k_j",
            "phi", "kappa", "eta", "phi_j", "kappa_j", "eta_j",
            'beta_nm', 'beta_nm_j', 
            'site_sigma_ad_nm','site_sigma_j_nm',
            'site_sigma_ad_k','site_sigma_j_k',
            'alpha_nm', 'alpha_nm_j',
            'alpha_hm', 'alpha_hm_j',
            'xi', 'xi_j',
            'eps', 'eps_j',
            'site_ad_k', 'site_j_k',
            'site_ad_nm','site_j_nm')

#~~~~~~~~~~~~
# Run model
#~~~~~~~~~~~~

source("CAR.R")

start.time = Sys.time()
m <- stan(model_code=CAR_surv, data=data, 
           chains=2, iter=2500, init=initf2,
           cores=2, pars=params)
end.time = Sys.time()
end.time - start.time

# CRN: Model run errors due to potentially misspelled variable "spei" in code (-> semantic error)
