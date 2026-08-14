geostat_surv="

data{
  int Ns; //This is the number of sites
  int Nt; //This is the number of years
  
  int yr[Ns]; // What year each observation is associated with
  
  int y[Ns]; // Number of dead trees found at re-survey at each site
  int N[Ns]; // Number of trees surveyed at each site
  
  matrix[Ns, Ns] D; // Distance matrix (distance of all points to all other points)
}

transformed data{
  vector[Ns] zeros; // For use in multinomial distribution
  zeros = rep_vector(0, Ns); //Vector of 0s for year 1
}

parameters{
  
  real<lower=0, upper=1> rho; //This is the correlation coefficient for survival
  
  real<lower=0> sigma_site; // Variance associated with site random effect
 
  vector[Ns] eps; // Site random effect
  
  real mu;
}

transformed parameters{
  matrix[Ns, Ns] Sigma_site; // Covariance matrix
  vector<lower=0, upper=1>[Ns] p; // Survival probability - probability of # of dead trees upon re-survey
  
  // SPATIAL COVARIANCE MATRIX
  Sigma_site = sigma_site^2 * exp(-D/rho); 
  
  
  for (s in 1:Ns){
      p[s] = inv_logit(mu + eta[s]); // Regression
  }
    
    p = inv_logit(eta); // Transformation to probability space
}
  

model{
  //PRIORS 
  sigma_site ~ gamma(1,4); // Spatial variance
  
  rho ~ beta(10,2); // How related are sites? (correlation coefficient)
  
  mu ~ normal(0, 3); // Intercept
  
  
  eta[1:Ns] ~ multi_normal(zeros, Sigma_site); // SITE RANDOM EFFECT
  
  
  //LIKELIHOOD
  for (s in 1:Ns){
    y[s] ~ binomial(N[s], p[s]);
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


