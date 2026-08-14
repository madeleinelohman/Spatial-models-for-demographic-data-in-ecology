library(sf)
library(terra)
library(nimble)
library(coda)
library(ggplot2)
library(tidyterra)


set.seed(23)

# CRN: Code cannot be run due to missing data files

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### Load and prep data
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#~~~~~~~~~~~~~~~~~~~~~~~~~
# Covariates
#~~~~~~~~~~~~~~~~~~~~~~~~~
wipt.s=read.csv('wipt_20km.csv')
pt=st_as_sf(wipt.s,coords=c("Longitude","Latitude"),crs=4326)
pt.t=st_transform(pt,3338)
elev.c=rast('wipt_elev_20km.tiff')
plot(elev.c)
plot(pt.t$geometry,add=TRUE)
plot(pt.t$geometry[pt.t$Status=='DEAD'],add=TRUE,col='blue')
rd.d=rast('wipt_rd_dist.tiff')
shrub.c=rast('wipt_shrub_20km.tiff')
plot(shrub.c)

y=rasterize(st_coordinates(pt.t),elev.c,
            fun='sum',background=0)
m=rasterize(st_coordinates(pt.t[pt.t$Status=='DEAD',]),
            elev.c,fun='sum',background=0)
plot(y)
plot(m)

y.v=y[]
m.v=m[]

### Make covariate matrices
X=model.matrix(y.v~(scale(elev.c[][,1]))+scale(shrub.c[][,1]))
W=model.matrix(m.v~(scale(rd.d[][,1])))

W=W[,2]

## RSF to get "known" relative abundance
x1=scale(elev.c[][,1])
x2=scale(shrub.c[][,1])
rsf.fit=glm(y.v~x1+x2,family=poisson(log))

lam=exp(X%*%rsf.fit$coefficients)
lam.r=elev.c
lam.r[]=lam
plot(lam.r)

## Adjacency data for CAR subcomponent
q=length(x1)
adj=adjacent(m,1:q)
adj.n=as.carAdjacency(adj)


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### Nimble model
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#~~~~~~~~~~~~~~~~~~~~~~~~~
# Model
#~~~~~~~~~~~~~~~~~~~~~~~~~
model.code=nimbleCode({
  ### Spatially-structured random effect using a CAR model within the PPM
  s[1:q] ~ dcar_normal(adj[1:L], , num[1:q], tau.p, zero_mean=1)
  
  for(i in 1:q){
    ### Regression including spatially-structured random effect
    logit(p[i]) <- alpha0 + alpha1*W[i] + s[i] 
    ### Observation process
    m[i] ~ dpois(p[i]*lam[i])
  }
  
  ### Priors
  # Regression coefficient
  alpha1 ~ dnorm(0,sd=1.5)
  # Intercept
  alpha0 ~ dnorm(0,sd=1.5)
  # Precision for spatially-structured site random effect
  tau2 ~ T(dnorm(0,sd=.25),0,)
  tau.p <- 1/tau2
})


#~~~~~~~~~~~~~~~~~~~~~~~~~
# Run model
#~~~~~~~~~~~~~~~~~~~~~~~~~
### Format model data
L = length(adj.n$adj)
consts = list(q=q,lam=c(lam),W=W,L=L,
            adj=unname(adj.n$weights),num=unname(adj.n$num))
data = list(m=as.vector(m.v))
inits = list(alpha0=rnorm(1,0,1.5),alpha1=rnorm(1,0,1.5),
           tau2=runif(1,.01,1),s=rep(0,q))

### Run model
model.outp=nimbleMCMC(model.code,consts,data,inits,
                      niter=50000,nburnin=10000,thin=20,nchains=3,
                      summary=TRUE,samples=TRUE,
                      monitors=c('alpha0','alpha1','tau2','p','s'))
