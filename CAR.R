CAR_surv="
functions {
  /** Adapted from Max Joseph: https://mc-stan.org/learn-stan/case-studies/mbjoseph-CARStan.html
  * Return the log probability of a proper conditional autoregressive (CAR) prior 
  * with a sparse representation for the adjacency matrix
  *
  * @param phi Vector containing the parameters with a CAR prior
  * @param tau Precision parameter for the CAR prior (real)
  * @param alpha Dependence (usually spatial) parameter for the CAR prior (real)
  * @param W_sparse Sparse representation of adjacency matrix (int array)
  * @param n Length of phi (int)
  * @param W_n Number of adjacent pairs (int)
  * @param D_sparse Number of neighbors for each location (vector)
  * @param lambda Eigenvalues of D^{-1/2}*W*D^{-1/2} (vector)
  *
  * @return Log probability density of CAR prior up to additive constant
  */
  real sparse_car_lpdf(vector phi, real tau, real alpha,
                       array[,] int W_sparse, vector D_sparse, vector lambda,
                       int n, int W_n) {
    row_vector[n] phit_D; // phi' * D
    row_vector[n] phit_W; // phi' * W
    vector[n] ldet_terms;
    
    phit_D = (phi .* D_sparse)';
    phit_W = rep_row_vector(0, n);
    for (i in 1 : W_n) {
      phit_W[W_sparse[i, 1]] = phit_W[W_sparse[i, 1]] + phi[W_sparse[i, 2]];
      phit_W[W_sparse[i, 2]] = phit_W[W_sparse[i, 2]] + phi[W_sparse[i, 1]];
    }
    
    for (i in 1 : n) {
      ldet_terms[i] = log1m(alpha * lambda[i]);
    }
    return 0.5
           * (n * log(tau) + sum(ldet_terms)
              - tau * (phit_D * phi - alpha * (phit_W * phi)));
  }
}
data{
  int Ns; //This is the number of sites
  int Nt; //This is the number of years
  
  int<lower=0> marr_ad[Nt, Nt+1, Ns]; //Adult m-array
  int<lower=0> marr_j[Nt, Nt+1, Ns]; //Juvenile m-array
  
  matrix[Ns, Ns] W; //Neighborhood matrix
  int W_n; // number of adjacent region pairs
  
  real<lower=0, upper=1> c; // crippling rate
  
  real alpha_prior[Nt];
  real beta_prior[Nt];
  
  
}
transformed data {
  array[W_n, 2] int W_sparse; // adjacency pairs
  vector[Ns] D_sparse; // diagonal of D (number of neigbors for each site)
  vector[Ns] lambda; // eigenvalues of invsqrtD * W * invsqrtD
  
  {
    // generate sparse representation for W
    int counter;
    counter = 1;
    // loop over upper triangular part of W to identify neighbor pairs
    for (i in 1 : (Ns - 1)) {
      for (j in (i + 1) : Ns) {
        if (W[i, j] == 1) {
          W_sparse[counter, 1] = i;
          W_sparse[counter, 2] = j;
          counter = counter + 1;
        }
      }
    }
  }
  for (i in 1 : Ns) {
    D_sparse[i] = sum(W[i]);
  }
  {
    vector[Ns] invsqrtD;
    for (i in 1 : Ns) {
      invsqrtD[i] = 1 / sqrt(D_sparse[i]);
    }
    lambda = eigenvalues_sym(quad_form(W, diag_matrix(invsqrtD)));
  }
}

parameters{
  real<lower=0, upper=1> r[Nt]; // reporting rate
   
  real<lower=0> sigma_nm_j; //Temporal SD on juvenile natural mortality
  real<lower=0> sigma_k_j; //Temporal SD on adult harvest mortality
  real<lower=0> site_sigma_j_nm; //Spatial SD on juvenile natural mortality
  real<lower=0> site_sigma_j_k; //Spatial SD on juvenile harvest mortality
  vector[Ns] site_j_nm; //Spatially structured site random effect for juvenile natural mortality
  vector[Ns] site_j_k; //Spatially structured site random effect for juvenile harvest mortality
  
  real<lower=0> sigma_nm_ad; //Temporal SD on adult natural mortality
  real<lower=0> sigma_k_ad; //Temporal SD on adult harvest mortality
  real<lower=0> site_sigma_ad_nm; //Spatial SD on adult natural mortality
  real<lower=0> site_sigma_ad_k; //Spatial SD on adult harvest mortality
  vector[Ns] site_ad_nm; //Spatially structured site random effect for adult natural mortality
  vector[Ns] site_ad_k; //Spatially structured site random effect for adult harvest mortality
  
  
  vector[Nt] xi; //Adult harvest mortality untransformed
  vector[Nt-1] eps; //Adult natural mortality untransformed
  
  vector[Nt] xi_j; //Juvenile harvest mortality untransformed
  vector[Nt-1] eps_j; //Juvenile natural mortality untransformed
  
  real alpha_hm; //Intercept for adult harvest mortality
  real alpha_nm; //Intercept for adult natural mortality
  real alpha_hm_j; //Intercept for juvenile harvest mortality
  real alpha_nm_j; //Intercept for juvenile natural mortality
  
  real beta_nm; //Beta coefficients for adult natural mortality
  real beta_nm_j; //Beta coefficients for juvenile natural mortality
  
}

transformed parameters{
  //SET UP
  
  matrix[Nt-1, Ns] nm; //Adult natural mortality hazard rate
  matrix[Nt, Ns] hm; //Adult harvest mortality hazard rate
  matrix[Nt-1, Ns] nm_j; //Juvenile natural mortality hazard rate
  matrix[Nt, Ns] hm_j; //Juvenile harvest mortality hazard rate
  
  matrix<lower=0, upper=1>[Nt-1, Ns] phi; //Adult survival probability
  matrix<lower=0, upper=1>[Nt, Ns] kappa; //Adult harvest mortality probability
  matrix<lower=0, upper=1>[Nt-1, Ns] eta; //Adult natural mortality probability
  matrix<lower=0, upper=1>[Nt, Ns] f; //Adult direct recovery rate
  
  matrix<lower=0, upper=1>[Nt-1, Ns] phi_j; //Juvenile survival probability
  matrix<lower=0, upper=1>[Nt, Ns] kappa_j; //Juvenile harvest mortality probability
  matrix<lower=0, upper=1>[Nt-1, Ns] eta_j; //Juvenile natural mortality probability
  matrix<lower=0, upper=1>[Nt, Ns] f_j; //Juvenile direct recovery rate
  
  real<lower=0, upper=1> pr[Nt, Nt+1, Ns]; //Juvenile m-array probabilities
  real<lower=0, upper=1> pr_j[Nt, Nt+1, Ns]; //Juvenile m-array probabilities
  
  
  //HAZARD RATES
  for(t in 1:Nt){
    for(s in 1:Ns){
      // Harvest mortality
      hm[t,s] = exp(alpha_hm + xi[t] + site_ad_k[s]); 
      hm_j[t,s] = exp(alpha_hm_j + xi_j[t] + site_j_k[s]);
      
      //PROBABILITIES
      // Harvest mortality
      kappa[t,s] = 1 - exp(-(hm[t,s])); 
      kappa_j[t,s] = 1 - exp(-(hm_j[t,s]));
      // Direct recovery rate
      f[t, s] = kappa[t, s] * r[t] * (1-c);
      f_j[t, s] = kappa_j[t, s] * r[t] * (1-c);
    }

  }
  
  for(s in 1:Ns){
    for(t in 1:(Nt-1)){
    // Natural mortality
      nm_j[t,s] = exp(alpha_nm_j + eps_j[t] + site_j_nm[s] + beta_nm_j*spei[t,s]);
      nm[t,s] = exp(alpha_nm + eps[t] + site_ad_nm[s] + beta_nm*spei[t,s]);
    
      eta[t,s] = (1-kappa[t,s]) * (1-exp(-(nm[t,s])));
      eta_j[t,s] = (1-kappa_j[t,s]) * (1-exp(-(nm_j[t,s])));
      
      // Survival
      phi[t,s] = exp(-(nm[t,s] + hm[t,s]));
      phi_j[t,s] = exp(-(nm_j[t,s] + hm_j[t,s]));
    }
  }
  
  
  //M-ARRAY PROBABILITIES
  // Adults
  for (t in 1:(Nt-1)){
    for (j in (t+1):Nt){
      for (s in 1:Ns){
        pr[t,j,s] = prod(phi[t:(j-1), s]) * f[j, s];   
      }
    }
  }
  
  for (t in 2:Nt){
    for (j in 1:(t-1)){
      for (s in 1:Ns){
        pr[t,j,s] = 0;
      }
    }
  }
  
  for (t in 1:Nt){
    for (s in 1:Ns){
      pr[t,t,s] = f[t, s];
      pr[t,(Nt+1),s] = 1 - sum(pr[t, 1:Nt, s]);
    }
  }
  
  
  // Juveniles
  for (s in 1:Ns){
    for (t in 1:(Nt-1)){
      pr_j[t,t+1,s] = phi_j[t, s] * f[t+1, s];
      if((t+2) <= Nt)
        for (j in (t+2):Nt){
          pr_j[t,j,s] = phi_j[t, s] * prod(phi[(t+1):(j-1), s]) * f[j, s]; 
        }
    }
  }
  
  for (t in 2:Nt){
    for (j in 1:(t-1)){
      for (s in 1:Ns){
        pr_j[t,j,s] = 0;
      }
    }
  }
  
  for (t in 1:Nt){
    for (s in 1:Ns){
      pr_j[t,t,s] = f_j[t, s];
      pr_j[t,(Nt+1),s] = 1 - sum(pr_j[t, 1:Nt, s]);
    }
  }
}

model{
  //PRIORS 
  alpha_hm ~ normal(-0.9,1);
  alpha_hm_j ~ normal(-1.3,1);
  alpha_nm ~ normal(-0.8,1);
  alpha_nm_j ~ normal(-1.2,1);
  
  site_sigma_ad_nm ~ uniform(0,3);
  site_sigma_j_nm ~ uniform(0,3);
  site_sigma_ad_k ~ uniform(0,3);
  site_sigma_j_k ~ uniform(0,3);

  sigma_nm_ad ~ uniform(0,3);
  sigma_nm_j ~ uniform(0,3);
  sigma_k_ad ~ uniform(0,3);
  sigma_k_j ~ uniform(0,3);
  
  // Reporting rate
  for(t in 1:(Nt-1)){
    r[t] ~ beta(alpha_prior[t], beta_prior[t]);
  }
  
  // CAR PRIORS
  site_ad_nm ~ sparse_iar(1/(site_sigma_ad_nm^2),W_sparse, D_sparse, lambda, Ns, W_n);
  site_j_nm ~ sparse_iar(1/(site_sigma_j_nm^2), W_sparse, D_sparse, lambda, Ns, W_n);
  site_ad_k ~ sparse_iar(1/(site_sigma_ad_k^2), W_sparse, D_sparse, lambda, Ns, W_n);
  site_j_k ~ sparse_iar(1/(site_sigma_j_k^2), W_sparse, D_sparse, lambda, Ns, W_n);
    
  // Temporal priors  
  xi[1] ~ normal(0, sigma_k_ad);
  eps[1] ~ normal(0, sigma_nm_ad);

  xi_j[1] ~ normal(0, sigma_k_j);
  eps_j[1] ~ normal(0, sigma_nm_j);
  
  for(t in 2:(Nt-1)){
    xi[t] ~ normal(xi[t-1], sigma_k_ad);
    eps[t] ~ normal(eps[t-1], sigma_nm_ad);
    xi_j[t] ~ normal(xi_j[t-1], sigma_k_j);
    eps_j[t] ~ normal(eps_j[t-1], sigma_nm_j);
  }
  xi[Nt] ~ normal(xi[Nt-1], sigma_k_ad);
  xi_j[Nt] ~ normal(xi_j[Nt-1], sigma_k_j);
  
  // Regression coefficients
  beta_nm ~ normal(0, 3);
  beta_nm_j ~ normal(0, 3);
  
  
  
  //LIKELIHOOD
  for (t in 1:Nt){
    for (s in 1:Ns){
      marr_ad[t,,s] ~ multinomial(to_vector(pr[t,,s]));
      marr_j[t,,s] ~ multinomial(to_vector(pr_j[t,,s]));
    }
  }
}

"


