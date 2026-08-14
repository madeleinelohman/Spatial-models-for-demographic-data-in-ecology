geostat_surv="
data{
  int Ni; //This is the number of sites
  int Ns; //This is the number of sites
  
  int y[Ni]; // Alive or dead?
  
  int site[Ni]; //Match tree to site
  
  int<lower=0> k;   //Number of knots                    
  matrix[Ns,k] distPtoK; //distance from plots to knots
  matrix[k,k] distknots; //distance from knots to knots
  vector[k] murand; //Mean of random effect --A vector of zeros
}

parameters{
  
  real<lower=0> psig; //random effect standard deviation growth
  real<lower=0> rho; ///spatial decay growth
  vector[k] knots; //random effect for each knot growth 
  
  real mu; // Intercept
}

transformed parameters{
  vector<lower=0, upper=1>[Ni] p; // Survival probability
  
  //SPATIAL RANDOM EFFECT
  vector[Ns] eta; 
  eta = (psig*exp(-rho*distPtoK)) * inverse(psig*exp(-rho*distknots)) * (knots); //Calculate plot random effect from knots
  
  
  for (i in 1:Ns){
      p[i] = inv_logit(mu + eta[i]); // Regression
      
  }
    
}
  

model{
  //PRIORS 
  psig ~ uniform(0,5); //Variance associated with knots
  
  knots ~ multi_normal(murand, psig*exp(-rho*distknots)); //Knots
   
  mu ~ normal(0, 3); //Intercept
  
  
  //LIKELIHOOD
    for (i in 1:Ni){
      y[i] ~ bernoulli(p[site[i]]);
    }
}
generated quantities {
// To calculate residuals
  vector[Ni] y_new;
  for (i in 1:Ni){
    y_new[i] = bernoulli_rng(p[site[i]]);
  }
}

"


