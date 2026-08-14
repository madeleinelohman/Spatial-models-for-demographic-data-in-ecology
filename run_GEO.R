#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Set up
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
library(beepr)
library(prioritizr)
library(rstan)
library(sf)
library(fields)

set.seed(23)

load('data/geo_data.RData')

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Run model
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#~~~~~~~~~~~~
# Data
#~~~~~~~~~~~~=
data=list("Ns"=nrow(pd2), 
          "y"=pd2$y,
          "N"=pd2$N,
          "Nt"=length(unique(pd2$yr)),
          "yr"=pd2$yr,
          "elev" = pd2$elev,
          "murand"=rep(0,length(knots[,1])),
          "k"=length(knots[,1]),
          "distknots"=distknots,
          "distPtoK"=distPtoK)

#~~~~~~~~~~~~
# Initial values
#~~~~~~~~~~~~
initf2 <- function(chain_id = 1) {
  list(p=rep(0.95, nrow(pd2)))
}


#~~~~~~~~~~~~
# Run model
#~~~~~~~~~~~~

### Geostatistical
#source("GEO_simple.R") #CRN: This does not run due to incompatible parameter names
source("GEO_knots.R")

par.geo <- c("phiG", "mu", "beta_elev", "sigma", "sigmaG", "p")

ni = 10000 

start.time = Sys.time()
m <- stan(model_code=geostat_surv, data=data, 
          chains=2, iter=ni, init=initf2,
          cores=2, pars=par.geo)
end.time = Sys.time()
end.time - start.time

# CRN: Model run errors due to apparently non-existent variable Ni (-> failure to create sampler)