library(foreach)
library(doParallel)
library(parallel)
library(boot)
library(purrr)
library(survival)
library(survminer)
library(data.table)
library(survRM2)
library(pseudo)
library(mvtnorm)
library(coda)
library(numDeriv)
library(matrixStats)
library(betareg)
library(stats)
library(simcausal)
library(latex2exp)
library(dplyr)
library(base)
library(eoffice)
library(ggplotify)
library(gridExtra)
library(cowplot)
library(pheatmap)
library(viridis)
library(RColorBrewer)
library(ggplot2)
library(tikzDevice)
library(ggpubr)
library(grid)
library(reliaR)
library(simplexreg)
library(remotes)
#library(compositional)
library(glmx)
options(warn=0) #keep running the code with warnings
current_path = rstudioapi::getActiveDocumentContext()$path 
setwd(dirname("current path"))
#########################################
registerDoParallel(6)

source("Scripts/Paper1_func.R")


#paraset
para_set<-c(alpha_0,alpha_1,beta_0_pi,beta_1_pi,nu)
#length of window
tau <-30

#initial parameter sets used in estimation
initial_para_est <- c(-1,1,1,-1,1,1,0,2)

##########################################
#calculate bias MSE... based on 1000 sims
##########################################
sim <- 1000
diff <-numeric()
diff_abs <- numeric()
MSE<-numeric()
Mean_tau_T_est_no_censoring <-numeric()
ASE <- numeric()

RMST_diff <-numeric()
RMST_diff_abs <-numeric()
RMST_MSE<-numeric()
RMST_predicted <- numeric()
RMST_ASE<-numeric()

diff_MI<-numeric()
diff_MI_abs <-numeric()
MSE_MI <- numeric()
MI_predicted<-numeric()
MI_ASE<-numeric()

diff_MI_indep<-numeric()
diff_MI_abs_indep <-numeric()
MSE_MI_indep <- numeric()
MI_predicted_indep<-numeric()
MI_ASE_indep<-numeric()

Pseudo_RMST_diff <- numeric()
Pseudo_RMST_diff_abs <- numeric()
Pseudo_RMST_MSE<-numeric()
Pseudo_predicted<-numeric()
Pseudo_ASE <- numeric()

Pseudo_RMST_diff_indep <- numeric()
Pseudo_RMST_diff_abs_indep <- numeric()
Pseudo_RMST_MSE_indep<-numeric()
Pseudo_predicted_indep<-numeric()
Pseudo_ASE_indep <- numeric()

empirical_var_restricted_mean<-numeric()
restricted_mean_CI_empirical <- numeric()
restricted_mean_CI_RMST_empirical<-numeric()
restricted_mean_CI_MI_empirical<-numeric()
restricted_mean_CI_MI_empirical_indep<-numeric()
restricted_mean_CI_RMST_pseudo_empirical <- numeric()
restricted_mean_CI_RMST_pseudo_empirical_indep <- numeric()

bias_coef<- list()
bias_sqr <- list()
empirical_se<-list()
cp <- list()

bias_coef_MI <- list()
se_MI <- list()
cp_MI<-list()
bias_coef_MI_indep <- list()
se_MI_indep <- list()
cp_MI_indep<-list()

converge_time<-numeric()
converge_time_indep<-numeric()
cens_num<-numeric()
cens_num_indep<-numeric()

bias_coef_EM<-list()
se_EM<-list()
cp_EM<-list()

bias_coef_EM_1<-list()
se_EM_1<-list()
cp_EM_1<-list()

diff_EM_1_indep<-numeric()
diff_EM_1_abs_indep<-numeric()
MSE_EM_1_indep<-numeric()
EM_1_ASE_indep<- numeric()
restricted_mean_CI_EM_1_empirical_indep<-numeric()

diff_EM_indep<-numeric()
diff_EM_abs_indep<-numeric()
MSE_EM_indep<-numeric()
EM_ASE_indep<- numeric()
restricted_mean_CI_EM_empirical_indep<-numeric()

Y_30<-numeric()

for (j in 1:sim){
  #simulate covariates
  print(j)
  set.seed(j)
  Z1<-runif(nsubj,0,1)
  Z2<-rbinom(n=nsubj, size=1, prob=0.7)
  Z3<-runif(nsubj,0,1)
  
  Z_mu<-cbind(Z1,Z2)
  Z_pi<-cbind(Z1,Z2,Z3)
  
  mu <- inv.logit(alpha_0+Z_mu%*%alpha_1)
  logit_mu <- logit(mu)
  alpha_b <- mu*nu
  beta_b <-(1-mu)*nu
  logit_pi <- beta_0_pi+Z_pi%*%beta_1_pi
  pi <- inv.logit(logit_pi)
  mu<-as.vector(mu)
  pi<-as.vector(pi)
  Mean_tau_T <- mu*tau*(1-pi)+tau*pi
  Y<-Generate_T()
  Y_original <-Y
  Y_30<-append(Y_30,sum(Y==30))
  
  ######################################
  #fit proposed model without censoring
  ######################################
  est<-nlminb(objective=nll_1,start = initial_para_est,control = list(iter.max=200),z_mu=Z_mu,z_pi=Z_pi,Y=Y)
  coef <- est$par
  coef_vcov<-Var_MI(coef,Y)
  se<-sqrt(diag(coef_vcov))
  empirical_se[[j]]<-se
  
  bias_coef[[j]] <- coef-para_set #bias of coefficients
  bias_sqr[[j]] <- bias_coef[[j]]^2 #squared bias
  
  #calculate cp of coefficients
  cp_num<-numeric()
  for (i in 1:length(para_set)){
    if (para_set[i]>(coef[i]-1.96*se[i]) & para_set[i]<(coef[i]+1.96*se[i])){cp_num[i]<-1}
    else{cp_num[i]<-0}
  }
  cp[[j]]<-cp_num
  
  mu_est <- inv.logit(coef[1]+Z_mu%*%coef[2:(ncol(Z_mu)+1)])
  pi_est <- inv.logit(coef[(ncol(Z_mu)+2)] + Z_pi%*%coef[(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  Mean_tau_T_est <- mu_est*tau*(1-pi_est)+tau*pi_est
  Mean_tau_T_est_no_censoring <- append(Mean_tau_T_est_no_censoring,Mean_tau_T_est)
  diff[j]<- sum(Mean_tau_T_est - Mean_tau_T)/length(Mean_tau_T) #bias
  diff_abs[j]<- sum(abs(Mean_tau_T_est - Mean_tau_T))/length(Mean_tau_T)
  MSE[j] <- sum((Mean_tau_T_est - Mean_tau_T)^2)/length(Mean_tau_T) #MSE
  
  
  #calculate variance of restricted mean and CI
  var_restricted_mean_est<-Var_restricted_mean_func(coef_vcov,coef)[[1]]
  ASE <- append(ASE,mean(sqrt(var_restricted_mean_est)))
  restricted_mean_lower <- Mean_tau_T_est-1.964739*sqrt(var_restricted_mean_est)
  restricted_mean_upper <- Mean_tau_T_est+1.964739*sqrt(var_restricted_mean_est)
  restricted_mean_CI <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>restricted_mean_lower[i] & Mean_tau_T[i]<restricted_mean_upper[i]){
      restricted_mean_CI <- restricted_mean_CI+1
    }
  }
  restricted_mean_CI_empirical[j] <- restricted_mean_CI/nsubj
  
  ##########################################
  #fit restricted mean model 
  ##########################################
  mean_tau_t <- numeric()
  for (m in 1:length(Y)){
    mean_tau_t[m] <- min(Y[m],tau)
  } #used in restricted mean model
  RMST_data <- data.frame(mean_tau_t,Z_pi) #Z_pi includes all covariates
  RMST <- lm(mean_tau_t ~ Z_pi, data=RMST_data) #RMST model
  RMST_coef <- RMST$coefficients
  #estimates of response (RMST model)
  RMST_mean_tau_t_est <- RMST_coef[1]+Z_pi%*%RMST_coef[2:(ncol(Z_pi)+1)]
  
  #estimates of the variance of restricted mean in RMST and CI of restricted mean
  RMST_prediction <- predict.lm(RMST,se.fit = TRUE,interval = "confidence")
  restricted_mean_CI_RMST <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>RMST_prediction$fit[i,2] & Mean_tau_T[i]<RMST_prediction$fit[i,3]){
      restricted_mean_CI_RMST <- restricted_mean_CI_RMST+1
    }
  }
  restricted_mean_CI_RMST_empirical[j] <- restricted_mean_CI_RMST/nsubj
  
  RMST_predicted <- append(RMST_predicted,RMST_prediction$fit[,1])
  RMST_diff[j] <- sum(RMST_mean_tau_t_est - Mean_tau_T)/length(Mean_tau_T) #bias
  RMST_diff_abs[j] <- sum(abs(RMST_mean_tau_t_est - Mean_tau_T))/length(Mean_tau_T) #bias
  RMST_MSE[j] <- sum((RMST_mean_tau_t_est - Mean_tau_T)^2)/length(Mean_tau_T)
  RMST_ASE <- append(RMST_ASE,mean(RMST_prediction$se.fit))
  
  
  ##############################################################
  # Generate dependently censored data and fit proposed model using MI and EM
  ##############################################################
  percent <- 0.36
  Data_cens <- generate_de_cens_dataset(Y)
  row_MI <- which(Data_cens$X<tau & Data_cens$Delta==0)
  cens_num<- append(cens_num,length(row_MI))
  
  source("Scripts/MI_function.R") #run MI imputation and get MI_result
  #MI_result <- MI_impute()
  bias_coef_MI[[j]] <- MI_result[[1]]-para_set[-length(para_set)]
  se_MI[[j]] <- sqrt(diag(MI_result[[2]]))
  
  #calculate cp (MI)
  cp_num_MI<-numeric()
  for (i in 1:(length(para_set)-1)){
    if (para_set[i]>(MI_result[[1]][i]-1.96*se_MI[[j]][i]) & para_set[i]<(MI_result[[1]][i]+1.96*se_MI[[j]][i])){cp_num_MI[i]<-1}
    else{cp_num_MI[i]<-0}
  }
  cp_MI[[j]]<-cp_num_MI
  
  #calcute bias and EMSE of restricted mean
  mu_est_MI <- inv.logit(MI_result[[1]][1]+Z_mu%*%MI_result[[1]][2:(ncol(Z_mu)+1)])
  pi_est_MI <- inv.logit(MI_result[[1]][(ncol(Z_mu)+2)]+Z_pi%*%MI_result[[1]][(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  Mean_tau_T_est_MI <- mu_est_MI*tau*(1-pi_est_MI)+tau*pi_est_MI
  MI_predicted <- append(MI_predicted,Mean_tau_T_est_MI)
  diff_MI[j] <- sum(Mean_tau_T_est_MI - Mean_tau_T)/length(Mean_tau_T)
  diff_MI_abs[j] <- sum(abs(Mean_tau_T_est_MI - Mean_tau_T))/length(Mean_tau_T)
  MSE_MI[j] <- sum((Mean_tau_T_est_MI - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #calculate variance of restricted mean and CI (MI)
  var_restricted_mean_MI_est<-Var_restricted_mean_func(MI_result[[2]],MI_result[[1]])[[1]]
  MI_ASE<- append(MI_ASE,mean(sqrt(var_restricted_mean_MI_est)))
  restricted_mean_MI_lower <- Mean_tau_T_est_MI-1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_MI_upper <- Mean_tau_T_est_MI+1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_CI_MI <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>restricted_mean_MI_lower[i] & Mean_tau_T[i]<restricted_mean_MI_upper[i]){
      restricted_mean_CI_MI <- restricted_mean_CI_MI+1
    }
  }
  restricted_mean_CI_MI_empirical[j] <- restricted_mean_CI_MI/nsubj
  
  ################ EM results for dependent censoring
  EM_result_1<-MI_impute_converge()
  w_1 <- EM_result_1[[3]]
  coef_EM_1 <-EM_result_1[[1]]
  bias_coef_EM_1[[j]] <- coef_EM_1-para_set
  var_EM_1 <- EM_var(w_1,coef_EM_1)
  se_EM_1[[j]] <- sqrt(diag(var_EM_1))
  #se_EM_1[[j]] <-sqrt(diag(MI_impute_converge_bootstrap(Data_cens,Z_mu,Z_pi))) #bootstrap se
  
  #calculate cp (MI)
  cp_num_EM_1<-numeric()
  for (i in 1:(length(para_set)-1)){
    if (para_set[i]>(EM_result_1[[1]][i]-1.96*se_EM_1[[j]][i]) & para_set[i]<(EM_result_1[[1]][i]+1.96*se_EM_1[[j]][i])){cp_num_EM_1[i]<-1}
    else{cp_num_EM_1[i]<-0}
  }
  cp_EM_1[[j]]<-cp_num_EM_1
  
  #calcute bias and EMSE of restricted mean
  mu_est_MI <- inv.logit(EM_result_1[[1]][1]+Z_mu%*%EM_result_1[[1]][2:(ncol(Z_mu)+1)])
  pi_est_MI <- inv.logit(EM_result_1[[1]][(ncol(Z_mu)+2)]+Z_pi%*%EM_result_1[[1]][(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  Mean_tau_T_est_MI <- mu_est_MI*tau*(1-pi_est_MI)+tau*pi_est_MI
  diff_EM_1_indep[j] <- sum(Mean_tau_T_est_MI - Mean_tau_T)/length(Mean_tau_T)
  diff_EM_1_abs_indep[j] <- sum(abs(Mean_tau_T_est_MI - Mean_tau_T))/length(Mean_tau_T)
  MSE_EM_1_indep[j] <- sum((Mean_tau_T_est_MI - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #calculate variance of restricted mean and CI (MI)
  var_restricted_mean_MI_est<-Var_restricted_mean_func(var_EM_1,EM_result_1[[1]])[[1]]
  EM_1_ASE_indep<- append(EM_1_ASE_indep,mean(sqrt(var_restricted_mean_MI_est)))
  restricted_mean_MI_lower <- Mean_tau_T_est_MI-1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_MI_upper <- Mean_tau_T_est_MI+1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_CI_MI <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>restricted_mean_MI_lower[i] & Mean_tau_T[i]<restricted_mean_MI_upper[i]){
      restricted_mean_CI_MI <- restricted_mean_CI_MI+1
    }
  }
  restricted_mean_CI_EM_1_empirical_indep[j] <- restricted_mean_CI_MI/nsubj
  
  
  ##############################################################
  # Fitted restricted mean model for data with dependent censoring
  ##############################################################
  pseudo <- pseudomean(Data_cens$X,Data_cens$Delta)
  pseudo_fit <- lm(pseudo ~ Z_pi )
  pseudo_RMST_coef<-pseudo_fit$coefficients
  Pseudo_RMST_mean_tau_t_est <- pseudo_RMST_coef[1]+Z_pi%*%pseudo_RMST_coef[2:(ncol(Z_pi)+1)]
  Pseudo_predicted<-append(Pseudo_predicted,Pseudo_RMST_mean_tau_t_est)
  Pseudo_RMST_diff[j] <- sum(Pseudo_RMST_mean_tau_t_est - Mean_tau_T)/length(Mean_tau_T)
  Pseudo_RMST_diff_abs[j] <- sum(abs(Pseudo_RMST_mean_tau_t_est - Mean_tau_T))/length(Mean_tau_T)
  Pseudo_RMST_MSE[j] <- sum((Pseudo_RMST_mean_tau_t_est - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #estimates of the variance of restricted mean in RMST (when censoring is present)
  RMST_prediction_pseudo <- predict.lm(pseudo_fit,se.fit = TRUE,interval = "confidence")
  restricted_mean_CI_RMST_pseudo <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>RMST_prediction_pseudo$fit[i,2] & Mean_tau_T[i]<RMST_prediction_pseudo$fit[i,3]){
      restricted_mean_CI_RMST_pseudo <- restricted_mean_CI_RMST_pseudo+1
    }
  }
  Pseudo_ASE<- append(Pseudo_ASE,mean(RMST_prediction_pseudo$se.fit))
  restricted_mean_CI_RMST_pseudo_empirical[j] <- restricted_mean_CI_RMST_pseudo/nsubj
  
  
  ##############################################################################
  #Fit the proposed model for independently censored data using MI and EM
  ##############################################################################
  Data_cens <- generate_cens_dataset(Y)
  row_MI <- which(Data_cens$X<tau & Data_cens$Delta==0)
  
  cens_num_indep<-numeric()
  cens_num_indep <- append(cens_num_indep,length(row_MI))
  source("Scripts/MI_function.R") #run MI imputation and get MI_result
  #MI_result <-MI_impute() #MI_impute()
  bias_coef_MI_indep[[j]] <- MI_result[[1]]-para_set[-length(para_set)]
  se_MI_indep[[j]] <- sqrt(diag(MI_result[[2]]))
  #calculate cp (MI)
  cp_num_MI_indep<-numeric()
  for (i in 1:(length(para_set)-1)){
    if (para_set[i]>(MI_result[[1]][i]-1.96*se_MI_indep[[j]][i]) & para_set[i]<(MI_result[[1]][i]+1.96*se_MI_indep[[j]][i])){cp_num_MI_indep[i]<-1}
    else{cp_num_MI_indep[i]<-0}
  }
  cp_MI_indep[[j]]<-cp_num_MI_indep
  
  #calcute bias and EMSE of restricted mean
  mu_est_MI <- inv.logit(MI_result[[1]][1]+Z_mu%*%MI_result[[1]][2:(ncol(Z_mu)+1)])
  pi_est_MI <- inv.logit(MI_result[[1]][(ncol(Z_mu)+2)]+Z_pi%*%MI_result[[1]][(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  Mean_tau_T_est_MI <- mu_est_MI*tau*(1-pi_est_MI)+tau*pi_est_MI
  MI_predicted <- append(MI_predicted,Mean_tau_T_est_MI)
  diff_MI_indep[j] <- sum(Mean_tau_T_est_MI - Mean_tau_T)/length(Mean_tau_T)
  diff_MI_abs_indep[j] <- sum(abs(Mean_tau_T_est_MI - Mean_tau_T))/length(Mean_tau_T)
  MSE_MI_indep[j] <- sum((Mean_tau_T_est_MI - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #calculate variance of restricted mean and CI (MI)
  var_restricted_mean_MI_est<-Var_restricted_mean_func(MI_result[[2]],MI_result[[1]])[[1]]
  MI_ASE_indep<- append(MI_ASE_indep,mean(sqrt(var_restricted_mean_MI_est)))
  restricted_mean_MI_lower <- Mean_tau_T_est_MI-1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_MI_upper <- Mean_tau_T_est_MI+1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_CI_MI <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>restricted_mean_MI_lower[i] & Mean_tau_T[i]<restricted_mean_MI_upper[i]){
      restricted_mean_CI_MI <- restricted_mean_CI_MI+1
    }
  }
  restricted_mean_CI_MI_empirical_indep[j] <- restricted_mean_CI_MI/nsubj
  
  
  
  ########################################
  #Fit our proposed model using EM algorithm
  EM_result<-MI_impute_converge()
  w <- EM_result[[3]]
  coef_EM <-EM_result[[1]]
  bias_coef_EM[[j]] <- coef_EM-para_set
  var_EM <- EM_var(w,coef_EM)
  se_EM[[j]] <- sqrt(diag(var_EM))
  cp_num_EM<-numeric()
  for (i in 1:(length(para_set)-1)){
    if (para_set[i]>(EM_result[[1]][i]-1.96*se_EM[[j]][i]) & para_set[i]<(EM_result[[1]][i]+1.96*se_EM[[j]][i])){cp_num_EM[i]<-1}
    else{cp_num_EM[i]<-0}
  }
  cp_EM[[j]]<-cp_num_EM
  
  #calcute bias and EMSE of restricted mean
  mu_est_MI <- inv.logit(EM_result[[1]][1]+Z_mu%*%EM_result[[1]][2:(ncol(Z_mu)+1)])
  pi_est_MI <- inv.logit(EM_result[[1]][(ncol(Z_mu)+2)]+Z_pi%*%EM_result[[1]][(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  Mean_tau_T_est_MI <- mu_est_MI*tau*(1-pi_est_MI)+tau*pi_est_MI
  diff_EM_indep[j] <- sum(Mean_tau_T_est_MI - Mean_tau_T)/length(Mean_tau_T)
  diff_EM_abs_indep[j] <- sum(abs(Mean_tau_T_est_MI - Mean_tau_T))/length(Mean_tau_T)
  MSE_EM_indep[j] <- sum((Mean_tau_T_est_MI - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #calculate variance of restricted mean and CI (MI)
  var_restricted_mean_MI_est<-Var_restricted_mean_func(var_EM,EM_result[[1]])[[1]]
  EM_ASE_indep<- append(EM_ASE_indep,mean(sqrt(var_restricted_mean_MI_est)))
  restricted_mean_MI_lower <- Mean_tau_T_est_MI-1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_MI_upper <- Mean_tau_T_est_MI+1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_CI_MI <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>restricted_mean_MI_lower[i] & Mean_tau_T[i]<restricted_mean_MI_upper[i]){
      restricted_mean_CI_MI <- restricted_mean_CI_MI+1
    }
  }
  restricted_mean_CI_EM_empirical_indep[j] <- restricted_mean_CI_MI/nsubj
  
  ##############################################################
  # Fitted restricted mean model for data with independent censoring
  ##############################################################
  pseudo <- pseudomean(Data_cens$X,Data_cens$Delta,tmax=tau)
  pseudo_fit <- lm(pseudo ~ Z_pi )
  pseudo_RMST_coef<-pseudo_fit$coefficients
  Pseudo_RMST_mean_tau_t_est <- pseudo_RMST_coef[1]+Z_pi%*%pseudo_RMST_coef[2:(ncol(Z_pi)+1)]
  Pseudo_predicted<-append(Pseudo_predicted,Pseudo_RMST_mean_tau_t_est)
  Pseudo_RMST_diff_indep[j] <- sum(Pseudo_RMST_mean_tau_t_est - Mean_tau_T)/length(Mean_tau_T)
  Pseudo_RMST_diff_abs_indep[j] <- sum(abs(Pseudo_RMST_mean_tau_t_est - Mean_tau_T))/length(Mean_tau_T)
  Pseudo_RMST_MSE_indep[j] <- sum((Pseudo_RMST_mean_tau_t_est - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #estimates of the variance of restricted mean in RMST (when censoring is present)
  RMST_prediction_pseudo <- predict.lm(pseudo_fit,se.fit = TRUE,interval = "confidence")
  restricted_mean_CI_RMST_pseudo <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>RMST_prediction_pseudo$fit[i,2] & Mean_tau_T[i]<RMST_prediction_pseudo$fit[i,3]){
      restricted_mean_CI_RMST_pseudo <- restricted_mean_CI_RMST_pseudo+1
    }
  }
  Pseudo_ASE_indep<- append(Pseudo_ASE_indep,mean(RMST_prediction_pseudo$se.fit))
  restricted_mean_CI_RMST_pseudo_empirical_indep[j] <- restricted_mean_CI_RMST_pseudo/nsubj
}


bias_coef_no_censoring_result <- rowMeans(data.frame(bias_coef)) 
bias_coef_MI_indep_result <- rowMeans(data.frame(bias_coef_MI_indep)) 
bias_coef_MI_dep_result <- rowMeans(data.frame(bias_coef_MI)) 
bias_coef_EM_indep_result <- rowMeans(data.frame(bias_coef_EM)) 
bias_coef_EM_dep_result <- rowMeans(data.frame(bias_coef_EM_1)) 

ase_coef_no_censoring_result <- rowMeans(data.frame(empirical_se)) 
ase_coef_MI_indep_result <- rowMeans(data.frame(se_MI_indep)) 
ase_coef_MI_dep_result <- rowMeans(data.frame(se_MI)) 
ase_coef_EM_indep_result <- rowMeans(data.frame(se_EM)) 
ase_coef_EM_dep_result <- rowMeans(data.frame(se_EM_1)) 

esd_coef_no_censoring_result <- rowSds(as.matrix(data.frame(bias_coef)))
esd_coef_MI_indep_result <- rowSds(as.matrix(data.frame(bias_coef_MI_indep)))
esd_coef_MI_dep_result <- rowSds(as.matrix(data.frame(bias_coef_MI)))
esd_coef_EM_indep_result <- rowSds(as.matrix(data.frame(bias_coef_EM)))
esd_coef_EM_dep_result <- rowSds(as.matrix(data.frame(bias_coef_EM_1)))

cp_coef_no_censoring_result <- rowMeans(data.frame(cp)) 
cp_coef_MI_indep_result <- rowMeans(data.frame(cp_MI_indep)) 
cp_coef_MI_dep_result <- rowMeans(data.frame(cp_MI)) 
cp_coef_EM_indep_result <- rowMeans(data.frame(cp_EM)) 
cp_coef_EM_dep_result <- rowMeans(data.frame(cp_EM_1)) 

RMST_two_part_no_censoring_result <-c(mean(diff),mean(MSE),mean(ASE),mean(restricted_mean_CI_empirical))
RMST_traditional_no_censoring_result <-c(mean(RMST_diff),mean(RMST_MSE),mean(RMST_ASE),mean(restricted_mean_CI_RMST_empirical))
RMST_two_part_indep_censoring_result <-c(mean(diff_MI_indep),mean(MSE_MI_indep), mean(MI_ASE_indep), mean(restricted_mean_CI_MI_empirical_indep))
RMST_traditional_indep_censoring_result <-c(mean(Pseudo_RMST_diff_indep),mean(Pseudo_RMST_MSE_indep),mean(Pseudo_ASE_indep),mean(restricted_mean_CI_RMST_pseudo_empirical_indep))
RMST_EM_indep_censoring_result <-c(mean(diff_EM_indep),mean(MSE_EM_indep), mean(EM_ASE_indep), mean(restricted_mean_CI_EM_empirical_indep))
RMST_two_part_dep_censoring_result <-c(mean(diff_MI),mean(MSE_MI), mean(MI_ASE), mean(restricted_mean_CI_MI_empirical))
RMST_traditional_dep_censoring_result <-c(mean(Pseudo_RMST_diff),mean(Pseudo_RMST_MSE),mean(Pseudo_ASE),mean(restricted_mean_CI_RMST_pseudo_empirical))
RMST_EM_dep_censoring_result <-c(mean(diff_EM_1_indep),mean(MSE_EM_1_indep),mean(EM_1_ASE_indep),mean(restricted_mean_CI_EM_1_empirical_indep))

results_data_table1 <- cbind(c("alpha_0","alpha_1","alpha_2","beta_0","beta_1","beta_2","beta_3"),
                             bias_coef_no_censoring_result,
                             bias_coef_EM_indep_result,
                             bias_coef_MI_indep_result, 
                             bias_coef_EM_dep_result,
                             bias_coef_MI_dep_result,
                             ase_coef_no_censoring_result,
                             ase_coef_EM_indep_result,
                             ase_coef_MI_indep_result,
                             ase_coef_EM_dep_result,
                             ase_coef_MI_dep_result,
                             esd_coef_no_censoring_result,
                             esd_coef_EM_indep_result,
                             esd_coef_MI_indep_result,
                             esd_coef_EM_dep_result,
                             esd_coef_MI_dep_result,
                             cp_coef_no_censoring_result,
                             cp_coef_EM_indep_result,
                             cp_coef_MI_indep_result,
                             cp_coef_EM_dep_result,
                             cp_coef_MI_dep_result )

results_data_table2 <- cbind(RMST_two_part_no_censoring_result,
                             RMST_traditional_no_censoring_result,
                             RMST_two_part_indep_censoring_result,
                             RMST_EM_indep_censoring_result,
                             RMST_traditional_indep_censoring_result,
                             RMST_two_part_dep_censoring_result,
                             RMST_EM_dep_censoring_result,
                             RMST_traditional_dep_censoring_result)

##################################################

registerDoParallel(cores=4)
import::from("numDeriv", "hessian")
source("Scripts/Paper1_func.R")
original_data<- read.csv("Data/Azith.csv")
ex_data<-original_data[-251,]
#Modify the study # The study is followed for 380 days(maxi), but 24 patients who have death recorded after the end of study
ex_data$Days_In_Study <- ifelse(is.na(ex_data$dayofdeath), ex_data$Days_In_Study, ex_data$dayofdeath)
ex_data$Days_In_Study <- ifelse(ex_data$Days_In_Study>380, 380, ex_data$Days_In_Study)
#other covariates
ex_data$trt <- as.numeric(ex_data$trtgroup == 1)
ex_data$latitude<-factor(ex_data$latitude)
ex_data$age<-ex_data$age/10
ex_data$fev1pp_00<-ex_data$fev1pp_00/10
ex_data$age_10_new<-ex_data$age-mean(ex_data$age)
ex_data$fev1_10_new<-ex_data$fev1pp_00-mean(ex_data$fev1pp_00)
ex_data$trt_smk <- ex_data$trt*ex_data$nowsmk
ex_data$trt_age <- ex_data$trt*ex_data$age_10_new
ex_data$trt_fev1 <- ex_data$trt*ex_data$fev1_10_new
ex_data$trt_gender <- ex_data$trt*ex_data$gender

ex_data <- fastDummies::dummy_cols(ex_data, select_columns = "latitude")

#####set initial model parameters for estimation
initial_para_est <- c(0,0,0.1,0,0.2,0,0,0,0,0,0,0,0,0.1,0,0,0,0,-0.5,0,0,0,2)

####################################
###MI
set.seed(1234)

ID<-ex_data$ID
T_s<-ex_data$Days_To_Onset1
X<-ex_data$Days_To_Onset1
X[is.na(X)]<-ex_data$Days_In_Study[which(is.na(X))]
Delta<-ifelse(!is.na(T_s),1,0)
Z_mu <- dplyr::select(ex_data, trt,age_10_new, gender,fev1_10_new,nowsmk,latitude_38,latitude_39,latitude_40,latitude_42,latitude_44)
Z_pi <- dplyr::select(ex_data,trt,age_10_new,gender, fev1_10_new,nowsmk,latitude_38,latitude_39,latitude_40,latitude_42,latitude_44) #nowsmk,oxygen,ster1yr
Data_cens<-data.frame(ID,T_s,X,Delta,Z_mu,Z_pi)
Z_mu<-data.matrix(Z_mu)
Z_pi<-data.matrix(Z_pi)
nsubj<-nrow(Z_mu)

row_MI <- which(Data_cens$X<tau & Data_cens$Delta==0)

#######calculate population mean
#rMST for averaged population
#average 
gender_mean<-mean(Z_mu[,3])
nowsmk_mean <- mean(Z_mu[,5])
center2_mean<-mean(Z_mu[,6])
center3_mean<-mean(Z_mu[,7])
center4_mean<-mean(Z_mu[,8])
center5_mean<-mean(Z_mu[,9])
center6_mean<-mean(Z_mu[,10])
####################################

###for 100 subjects
nsubj<-100
set.seed(123)
source("Scripts/source_figure2.R")

x <- seq(1:nsubj)

RMST_diff <- Pseudo_RMST_mean_tau_t_est - Mean_tau_T
EM_diff<- Mean_tau_T_est_EM-Mean_tau_T
MI_diff <- Mean_tau_T_est_MI-Mean_tau_T
data_mean_tau_T<-data.frame(Mean_tau_T)
data1_EM_100<-data.frame(x,RMST_diff,EM_diff)
data2_EM_100 <- data.frame(which_out_CI,EM_diff[which_out_CI])
data3_RMST_100 <- data.frame(RMST_which_out_CI,RMST_diff[RMST_which_out_CI])
data1_MI_100<-data.frame(x,RMST_diff,MI_diff)
data2_MI_100 <- data.frame(which_out_CI_MI,MI_diff[which_out_CI_MI])

###for 500 subjects
nsubj<-500
set.seed(2)
source("Scripts/source_figure2.R")

x <- seq(1:nsubj)

RMST_diff <- Pseudo_RMST_mean_tau_t_est - Mean_tau_T
EM_diff<- Mean_tau_T_est_EM-Mean_tau_T
MI_diff <- Mean_tau_T_est_MI-Mean_tau_T
data_mean_tau_T<-data.frame(Mean_tau_T)
data1_EM_500<-data.frame(x,RMST_diff,EM_diff)
data2_EM_500 <- data.frame(which_out_CI,EM_diff[which_out_CI])
data3_RMST_500 <- data.frame(RMST_which_out_CI,RMST_diff[RMST_which_out_CI])
data1_MI_500<-data.frame(x,RMST_diff,MI_diff)
data2_MI_500 <- data.frame(which_out_CI_MI,MI_diff[which_out_CI_MI])

###for 1000 subjects
nsubj<-1000
set.seed(12)
source("Scripts/source_figure2.R")

x <- seq(1:nsubj)

RMST_diff <- Pseudo_RMST_mean_tau_t_est - Mean_tau_T
EM_diff<- Mean_tau_T_est_EM-Mean_tau_T
MI_diff <- Mean_tau_T_est_MI-Mean_tau_T
data_mean_tau_T<-data.frame(Mean_tau_T)
data1_EM_1000<-data.frame(x,RMST_diff,EM_diff)
data2_EM_1000 <- data.frame(which_out_CI,EM_diff[which_out_CI])
data3_RMST_1000 <- data.frame(RMST_which_out_CI,RMST_diff[RMST_which_out_CI])
data1_MI_1000<-data.frame(x,RMST_diff,MI_diff)
data2_MI_1000 <- data.frame(which_out_CI_MI,MI_diff[which_out_CI_MI])

###for 1500 subjects
nsubj<-1500
set.seed(12)
source("Scripts/source_figure2.R")


x <- seq(1:nsubj)

RMST_diff <- Pseudo_RMST_mean_tau_t_est - Mean_tau_T
EM_diff<- Mean_tau_T_est_EM-Mean_tau_T
MI_diff <- Mean_tau_T_est_MI-Mean_tau_T
data_mean_tau_T<-data.frame(Mean_tau_T)
data1_EM_1500<-data.frame(x,RMST_diff,EM_diff)
data2_EM_1500 <- data.frame(which_out_CI,EM_diff[which_out_CI])
data3_RMST_1500 <- data.frame(RMST_which_out_CI,RMST_diff[RMST_which_out_CI])
data1_MI_1500<-data.frame(x,RMST_diff,MI_diff)
data2_MI_1500 <- data.frame(which_out_CI_MI,MI_diff[which_out_CI_MI])
write.csv(data_mean_tau_T,"C:/Users/Aimal khan/Desktop/Plot/data_mean_tau_T.csv")
write.csv(data1_EM_100,"C:/Users/Aimal khan/Desktop/Plot/data1_EM_100.csv")
write.csv(data2_EM_100,"C:/Users/Aimal khan/Desktop/Plot/data2_EM_100.csv")
write.csv(data3_RMST_100,"C:/Users/Aimal khan/Desktop/Plot/data3_RMST_100.csv")
write.csv(data1_MI_100,"C:/Users/Aimal khan/Desktop/Plot/data1_MI_100.csv")
write.csv(data2_MI_100,"C:/Users/Aimal khan/Desktop/Plot/data2_EM_100.csv")

write.csv(data1_EM_500,"C:/Users/Aimal khan/Desktop/Plot/data1_EM_500.csv")
write.csv(data2_EM_500,"C:/Users/Aimal khan/Desktop/Plot/data2_EM_500.csv")
write.csv(data3_RMST_500,"C:/Users/Aimal khan/Desktop/Plot/data3_RMST_500.csv")
write.csv(data1_MI_500,"C:/Users/Aimal khan/Desktop/Plot/data1_MI_500.csv")
write.csv(data2_MI_500,"C:/Users/Aimal khan/Desktop/Plot/data2_MI_500.csv")
#write.csv(data_mean_tau_T,"/Users/yizhuowang/Downloads/Yizhuo\ Wang/thesis/Paper1\ result/paper1_bias_plots/1500_bias_data2_MI.csv")
write.csv(data1_EM_1000,"C:/Users/Aimal khan/Desktop/Plot/data1_EM_1000.csv")
write.csv(data2_EM_1000,"C:/Users/Aimal khan/Desktop/Plot/data2_EM_1000.csv")
write.csv(data3_RMST_1000,"C:/Users/Aimal khan/Desktop/Plot/data3_RMST_1000.csv")
write.csv(data1_MI_1000,"C:/Users/Aimal khan/Desktop/Plot/data1_MI_1000.csv")
write.csv(data2_MI_1000,"C:/Users/Aimal khan/Desktop/Plot/data2_MI_1000.csv")
#write.csv(data_mean_tau_T,"C:/Users/Aimal khan/Desktop/Plot/data_mean_tau_T.csv")
write.csv(data1_EM_1500,"C:/Users/Aimal khan/Desktop/Plot/data1_EM_1500.csv")
write.csv(data2_EM_1500,"C:/Users/Aimal khan/Desktop/Plot/data2_EM_1500.csv")
write.csv(data3_RMST_1500,"C:/Users/Aimal khan/Desktop/Plot/data3_RMST_1500.csv")
write.csv(data1_MI_1500,"C:/Users/Aimal khan/Desktop/Plot/data1_MI_1500.csv")
write.csv(data2_MI_1500,"C:/Users/Aimal khan/Desktop/Plot/data2_MI_1500.csv")

##################################
#plots
##################################
library(ggplot2)
library(gridExtra)
library(cowplot)
data1<-data1_EM_100
data2<-data2_EM_100
data3<-data3_RMST_100

nsubj <- 100
x_value <- c(data1$x[-data2$which_out_CI],data1$x[-data3$RMST_which_out_CI],data2$which_out_CI,data3$RMST_which_out_CI)
y_value <- c(data1$EM_diff[-data2$which_out_CI],data1$RMST_diff[-data3$RMST_which_out_CI],data2$EM_diff.which_out_CI., data3$RMST_diff.RMST_which_out_CI.)
group <- c(rep("a-URM",nsubj-nrow(data2)),rep("a-RMST model",nsubj-nrow(data3)),rep("a-URM outliers",nrow(data2)),rep("a-RMST outliers",nrow(data3)))
data_bias_plot <- data.frame(x_value,y_value,group)
data_bias_plot$group<-factor(data_bias_plot$group,levels=c("a-URM","a-URM outliers","a-RMST model","a-RMST outliers"))

bias_100_1 <- ggplot(data_bias_plot, aes(x=x_value, y=y_value, group=group)) +
  geom_point(aes(shape=group, color=group),size=3.2)+
  scale_shape_manual(values=c(16, 17, 15,8))+
  scale_color_manual(values = c('yellowgreen',"orange2","steelblue3",'violetred2'))+
  theme(legend.title = element_blank(),legend.position="top",text = element_text(size=24))+
  #theme(legend.title = element_blank(),text = element_text(size=15),legend.position="none")+
  labs(x="Subjects",y=expression("Difference between fitted and true "* tau *"-RMST")) 

bias_100 <- ggplot(data_bias_plot, aes(x=x_value, y=y_value, group=group)) +
  geom_point(aes(shape=group, color=group),size=3.2)+
  scale_shape_manual(values=c(16, 17, 15,8))+
  scale_color_manual(values = c('yellowgreen',"orange2","steelblue3",'violetred2'))+
  theme(legend.title = element_blank(),text = element_text(size=19),legend.position="none",axis.text = element_text(size = 19))+
  labs(x="Subjects",y=expression("Difference between fitted and true "* tau *"-RMST"))  

data1<-data1_EM_500
data2<-data2_EM_500
data3<-data3_RMST_500

nsubj <- 500
x_value <- c(data1$x[-data2$which_out_CI],data1$x[-data3$RMST_which_out_CI],data2$which_out_CI,data3$RMST_which_out_CI)
y_value <- c(data1$EM_diff[-data2$which_out_CI],data1$RMST_diff[-data3$RMST_which_out_CI],data2$EM_diff.which_out_CI., data3$RMST_diff.RMST_which_out_CI.)
group <- c(rep("a-URM",nsubj-nrow(data2)),rep("a-RMST model",nsubj-nrow(data3)),rep("a-URM outliers",nrow(data2)),rep("a-RMST outliers",nrow(data3)))
data_bias_plot <- data.frame(x_value,y_value,group)
data_bias_plot$group<-factor(data_bias_plot$group,levels=c("a-URM","a-URM outliers","a-RMST model","a-RMST outliers"))

bias_500 <- ggplot(data_bias_plot, aes(x=x_value, y=y_value, group=group)) +
  geom_point(aes(shape=group, color=group),size=3.2)+
  scale_shape_manual(values=c(16, 17, 15,8))+
  scale_color_manual(values = c('yellowgreen',"orange2","steelblue3",'violetred2'))+
  theme(legend.title = element_blank(),text = element_text(size=19),legend.position="none",axis.text = element_text(size = 19))+
  labs(x="Subjects",y=expression("Difference between fitted and true "* tau *"-RMST"))  

data1<-data1_EM_1000
data2<-data2_EM_1000
data3<-data3_RMST_1000

nsubj <- 1000
x_value <- c(data1$x[-data2$which_out_CI],data1$x[-data3$RMST_which_out_CI],data2$which_out_CI,data3$RMST_which_out_CI)
y_value <- c(data1$EM_diff[-data2$which_out_CI],data1$RMST_diff[-data3$RMST_which_out_CI],data2$EM_diff.which_out_CI., data3$RMST_diff.RMST_which_out_CI.)
group <- c(rep("a-URM",nsubj-nrow(data2)),rep("a-RMST model",nsubj-nrow(data3)),rep("a-URM outliers",nrow(data2)),rep("a-RMST outliers",nrow(data3)))
data_bias_plot <- data.frame(x_value,y_value,group)
data_bias_plot$group<-factor(data_bias_plot$group,levels=c("a-URM","a-URM outliers","a-RMST model","a-RMST outliers"))

bias_1000 <- ggplot(data_bias_plot, aes(x=x_value, y=y_value, group=group)) +
  geom_point(aes(shape=group, color=group),size=3.2)+
  scale_shape_manual(values=c(16, 17, 15,8))+
  scale_color_manual(values = c('yellowgreen',"orange2","steelblue3",'violetred2'))+
  theme(legend.title = element_blank(),text = element_text(size=19),legend.position="none",axis.text = element_text(size = 19))+
  labs(x="Subjects",y=expression("Difference between fitted and true "* tau *"-RMST"))  


data1<-data1_EM_1500
data2<-data2_EM_1500
data3<-data3_RMST_1500
nsubj <- 1500
x_value <- c(data1$x[-data2$which_out_CI],data1$x[-data3$RMST_which_out_CI],data2$which_out_CI,data3$RMST_which_out_CI)
y_value <- c(data1$EM_diff[-data2$which_out_CI],data1$RMST_diff[-data3$RMST_which_out_CI],data2$EM_diff.which_out_CI., data3$RMST_diff.RMST_which_out_CI.)
group <- c(rep("a-URM",nsubj-nrow(data2)),rep("a-RMST model",nsubj-nrow(data3)),rep("a-URM outliers",nrow(data2)),rep("a-RMST outliers",nrow(data3)))
data_bias_plot <- data.frame(x_value,y_value,group)
data_bias_plot$group<-factor(data_bias_plot$group,levels=c("a-URM","a-URM outliers","a-RMST model","a-RMST outliers"))

bias_1500 <- ggplot(data_bias_plot, aes(x=x_value, y=y_value, group=group)) +
  geom_point(aes(shape=group, color=group),size=3.2)+
  scale_shape_manual(values=c(16, 17, 15,8))+
  scale_color_manual(values = c('yellowgreen',"orange2","steelblue3",'violetred2'))+
  theme(legend.title = element_blank(),text = element_text(size=19),legend.position="none",axis.text = element_text(size = 19))+
  labs(x="Subjects",y=expression("Difference between fitted and true "* tau *"-RMST"))  

legend <- get_legend(bias_100_1)
pdf("Results/fig2_biasplot.pdf", width = 12, height = 12) # Open a new pdf file       # smaller font size
grid.arrange(legend,bias_100, bias_500, bias_1000, bias_1500, ncol=2, nrow=3,layout_matrix = rbind(c(1,1), c(2,3),c(4,5)))

###################################
######Estimate RMST for trt/placebo group for patients with population mean
RMST_pi_func<-function(MI_result,new_z_mu,tau){
  mu_est_MI <- inv.logit(MI_result[[1]][1]+new_z_mu%*%c(MI_result[[1]][2:(ncol(new_z_mu)+1)]))
  pi_est_MI <- inv.logit(MI_result[[1]][ncol(new_z_mu)+2]+new_z_mu%*%c(MI_result[[1]][(ncol(new_z_mu)+3):(ncol(new_z_mu)+ncol(new_z_mu)+2)]))
  Mean_tau_T_est_MI <- mu_est_MI*tau*(1-pi_est_MI)+tau*pi_est_MI
  
  beta_vcov<-MI_result[[2]][(ncol(Z_mu)+2):(ncol(Z_pi)+ncol(Z_mu)+2),(ncol(Z_mu)+2):(ncol(Z_pi)+ncol(Z_mu)+2)]
  X_pi <- matrix(c(1,Z_pi), nrow = 1+ncol(Z_pi))
  var_logit_pi <- t(X_pi) %*% beta_vcov %*% X_pi
  sd_pi<- sqrt(var_logit_pi*(exp(-logit(pi_est_MI))^2)/(1+exp(-logit(pi_est_MI)))^4)
  pi_lower<-as.numeric(pi_est_MI)-1.96*as.numeric(sd_pi)
  pi_higher<-as.numeric(pi_est_MI)+1.96*as.numeric(sd_pi)
  
  #calculate variance of logit of pi
  alpha_vcov<- MI_result[[2]][1:(ncol(Z_mu)+1),1:(ncol(Z_mu)+1)]
  X_mu <- matrix(c(1,Z_mu), nrow = 1+ncol(Z_mu))
  var_logit_mu <- t(X_mu) %*% alpha_vcov %*% X_mu
  sd_mu <- sqrt(var_logit_mu*(exp(-logit(mu_est_MI))^2)/(1+exp(-logit(mu_est_MI)))^4)
  mu_lower<-as.numeric(mu_est_MI)-1.96*as.numeric(sd_mu)
  mu_higher<-as.numeric(mu_est_MI)+1.96*as.numeric(sd_mu)
  
  sd_restricted_mean_MI_est<-sqrt(Var_restricted_mean_func(MI_result[[2]],MI_result[[1]])[[1]])
  Mean_tau_T_est_MI_lower<-as.numeric(Mean_tau_T_est_MI)-1.96*as.numeric(sd_restricted_mean_MI_est)
  Mean_tau_T_est_MI_higher<-  as.numeric(Mean_tau_T_est_MI)+1.96*as.numeric(sd_restricted_mean_MI_est)
  return(list(as.numeric(Mean_tau_T_est_MI),
              as.numeric(Mean_tau_T_est_MI_lower),
              as.numeric(Mean_tau_T_est_MI_higher),
              as.numeric(pi_est_MI),
              as.numeric(pi_lower),
              as.numeric(pi_higher),
              as.numeric(sd_restricted_mean_MI_est),
              as.numeric(sd_pi),
              as.numeric(mu_est_MI),
              as.numeric(mu_lower),
              as.numeric(mu_higher),
              as.numeric(sd_mu)))     
}

######Fit model
set.seed(1234)
tau=365
source("Scripts/EX_figure_source.R")
source("Scripts/MI_function.R")
MI_result_365<-MI_result
new_z_mu<-matrix(c(1,0,gender_mean,0,nowsmk_mean,center2_mean,center3_mean,center4_mean,center5_mean,center6_mean),nrow=1)
Z_mu<-new_z_mu
Z_pi<-new_z_mu
results_trt_365<-unlist(RMST_pi_func(MI_result_365,new_z_mu,tau))
new_z_mu<-matrix(c(0,0,gender_mean,0,nowsmk_mean,center2_mean,center3_mean,center4_mean,center5_mean,center6_mean),nrow=1)
Z_mu<-new_z_mu
Z_pi<-new_z_mu
results_placebo_365<-unlist(RMST_pi_func(MI_result_365,new_z_mu,tau))


tau=90
source("Scripts/EX_figure_source.R")
source("Scripts/MI_function.R")
MI_result_90<-MI_result
new_z_mu<-matrix(c(1,0,gender_mean,0,nowsmk_mean,center2_mean,center3_mean,center4_mean,center5_mean,center6_mean),nrow=1)
Z_mu<-new_z_mu
Z_pi<-new_z_mu
results_trt_90<-unlist(RMST_pi_func(MI_result_90,new_z_mu,tau))
new_z_mu<-matrix(c(0,0,gender_mean,0,nowsmk_mean,center2_mean,center3_mean,center4_mean,center5_mean,center6_mean),nrow=1)
Z_mu<-new_z_mu
Z_pi<-new_z_mu
results_placebo_90<-unlist(RMST_pi_func(MI_result_90,new_z_mu,tau))

tau=180
source("Scripts/EX_figure_source.R")
source("Scripts/MI_function.R")
MI_result_180<-MI_result
new_z_mu<-matrix(c(1,0,gender_mean,0,nowsmk_mean,center2_mean,center3_mean,center4_mean,center5_mean,center6_mean),nrow=1)
Z_mu<-new_z_mu
Z_pi<-new_z_mu
results_trt_180<-unlist(RMST_pi_func(MI_result_180,new_z_mu,tau))
new_z_mu<-matrix(c(0,0,gender_mean,0,nowsmk_mean,center2_mean,center3_mean,center4_mean,center5_mean,center6_mean),nrow=1)
Z_mu<-new_z_mu
Z_pi<-new_z_mu
results_placebo_180<-unlist(RMST_pi_func(MI_result_180,new_z_mu,tau))

tau=270
source("Scripts/EX_figure_source.R")
source("Scripts/MI_function.R")
MI_result_270<-MI_result
new_z_mu<-matrix(c(1,0,gender_mean,0,nowsmk_mean,center2_mean,center3_mean,center4_mean,center5_mean,center6_mean),nrow=1)
Z_mu<-new_z_mu
Z_pi<-new_z_mu
results_trt_270<-unlist(RMST_pi_func(MI_result_270,new_z_mu,tau))
new_z_mu<-matrix(c(0,0,gender_mean,0,nowsmk_mean,center2_mean,center3_mean,center4_mean,center5_mean,center6_mean),nrow=1)
Z_mu<-new_z_mu
Z_pi<-new_z_mu
results_placebo_270<-unlist(RMST_pi_func(MI_result_270,new_z_mu,tau))

####################
#calculate p values for each comparison
2*pnorm(-abs((results_trt_90[1]-results_placebo_90[1])/sqrt(results_trt_90[7]^2+results_placebo_90[7]^2)))
2*pnorm(-abs((results_trt_180[1]-results_placebo_180[1])/sqrt(results_trt_180[7]^2+results_placebo_180[7]^2)))
2*pnorm(-abs((results_trt_270[1]-results_placebo_270[1])/sqrt(results_trt_270[7]^2+results_placebo_270[7]^2)))
2*pnorm(-abs((results_trt_365[1]-results_placebo_365[1])/sqrt(results_trt_365[7]^2+results_placebo_365[7]^2)))

2*pnorm(-abs((results_trt_90[4]-results_placebo_90[4])/sqrt(results_trt_90[8]^2+results_placebo_90[8]^2)))
2*pnorm(-abs((results_trt_180[4]-results_placebo_180[4])/sqrt(results_trt_180[8]^2+results_placebo_180[8]^2)))
2*pnorm(-abs((results_trt_270[4]-results_placebo_270[4])/sqrt(results_trt_270[8]^2+results_placebo_270[8]^2)))
2*pnorm(-abs((results_trt_365[4]-results_placebo_365[4])/sqrt(results_trt_365[8]^2+results_placebo_365[8]^2)))

2*pnorm(-abs((results_trt_90[9]-results_placebo_90[9])/sqrt(results_trt_90[12]^2+results_placebo_90[12]^2)))
2*pnorm(-abs((results_trt_180[9]-results_placebo_180[9])/sqrt(results_trt_180[12]^2+results_placebo_180[12]^2)))
2*pnorm(-abs((results_trt_270[9]-results_placebo_270[9])/sqrt(results_trt_270[12]^2+results_placebo_270[12]^2)))
2*pnorm(-abs((results_trt_365[9]-results_placebo_365[9])/sqrt(results_trt_365[12]^2+results_placebo_365[12]^2)))
####################
#RMST curve
# library(ggplot2)
# library(tikzDevice)
# library('latex2exp')
# library(ggpubr)
# library(gridExtra)
# library(grid)
x_axis<- rep(c(3,6,9,12),each=2)
group<-rep(c("𝜏-IBR (MI) Azithromycin","𝜏-IBR (MI) Placebo"),4)
mean <- c(results_trt_90[1],results_placebo_90[1],results_trt_180[1],results_placebo_180[1],results_trt_270[1],results_placebo_270[1],results_trt_365[1],results_placebo_365[1])
c_lower<-c(results_trt_90[2],results_placebo_90[2],results_trt_180[2],results_placebo_180[2],results_trt_270[2],results_placebo_270[2],results_trt_365[2],results_placebo_365[2])
c_upper<-c(results_trt_90[3],results_placebo_90[3],results_trt_180[3],results_placebo_180[3],results_trt_270[3],results_placebo_270[3],results_trt_365[3],results_placebo_365[3])
mean<-mean/30
c_lower <- c_lower/30 #change it to months
c_upper <- c_upper/30
data_plot<- data.frame(x_axis,group,mean,c_lower,c_upper)
data_plot$x_axis<-as.factor(data_plot$x_axis)
data_plot$group <- factor(data_plot$group)
#plot1
options(repr.plot.width = 14, repr.plot.height = 8)
pd <- position_dodge(0.1) # move them .05 to the left and right
plot1<-ggplot(data_plot, aes(x=x_axis, y=mean, group=group,linetype = group,color=group)) + 
  geom_errorbar(aes(ymin=c_lower, ymax=c_upper), width=.3,position=pd,size=0.9) +
  geom_line(position=pd,size=0.9) +
  ylim(2,9)+
  geom_point(position=pd,size=0.7)+ 
  scale_linetype_manual(values=c("solid","dashed"))+
  scale_color_manual(values=c("black","blue"))+
  labs(x =TeX("Varying Choices of $\\tau$ (months)"), y = TeX("Restricted Mean Survival Time (months)"))+
  theme(legend.position="top",legend.title = element_blank())
plot1

##########pi curve
mean <- c(results_trt_90[4],results_placebo_90[4],results_trt_180[4],results_placebo_180[4],results_trt_270[4],results_placebo_270[4],results_trt_365[4],results_placebo_365[4])
c_lower<-c(results_trt_90[5],results_placebo_90[5],results_trt_180[5],results_placebo_180[5],results_trt_270[5],results_placebo_270[5],results_trt_365[5],results_placebo_365[5])
c_upper<-c(results_trt_90[6],results_placebo_90[6],results_trt_180[6],results_placebo_180[6],results_trt_270[6],results_placebo_270[6],results_trt_365[6],results_placebo_365[6])
data_plot<- data.frame(x_axis,group,mean,c_lower,c_upper)
data_plot$x_axis<-as.factor(data_plot$x_axis)
data_plot$group <- factor(data_plot$group)
#plot1
options(repr.plot.width = 14, repr.plot.height = 8)
pd <- position_dodge(0.1) # move them .05 to the left and right
plot2<-ggplot(data_plot, aes(x=x_axis, y=mean, group=group,linetype = group,color=group)) + 
  geom_errorbar(aes(ymin=c_lower, ymax=c_upper), width=.3,position=pd,size=0.9) +
  geom_line(position=pd,size=0.9) +
  ylim(0,1)+
  geom_point(position=pd,size=0.7)+ 
  scale_linetype_manual(values=c("solid","dashed"))+
  scale_color_manual(values=c("black","blue"))+
  labs(x =TeX("Varying Choices of $\\tau$ (months)"), y = TeX("Probability of Being Event-free at $\\tau$"))+
  theme(legend.position="top",legend.title = element_blank())
plot2

##########mu curve
mean <- c(results_trt_90[9],results_placebo_90[9],results_trt_180[9],results_placebo_180[9],results_trt_270[9],results_placebo_270[9],results_trt_365[9],results_placebo_365[9])
c_lower<-c(results_trt_90[10],results_placebo_90[10],results_trt_180[10],results_placebo_180[10],results_trt_270[10],results_placebo_270[10],results_trt_365[10],results_placebo_365[10])
c_upper<-c(results_trt_90[11],results_placebo_90[11],results_trt_180[11],results_placebo_180[11],results_trt_270[11],results_placebo_270[11],results_trt_365[11],results_placebo_365[11])
data_plot<- data.frame(x_axis,group,mean,c_lower,c_upper)
data_plot$x_axis<-as.factor(data_plot$x_axis)
data_plot$group <- factor(data_plot$group)
#plot1
options(repr.plot.width = 14, repr.plot.height = 8)
pd <- position_dodge(0.1) # move them .05 to the left and right
plot3<-ggplot(data_plot, aes(x=x_axis, y=mean, group=group,linetype = group,color=group)) + 
  geom_errorbar(aes(ymin=c_lower, ymax=c_upper), width=.3,position=pd,size=0.9) +
  geom_line(position=pd,size=0.9) +
  ylim(0,1)+
  geom_point(position=pd,size=0.7)+ 
  scale_linetype_manual(values=c("solid","dashed"))+
  scale_color_manual(values=c("black","blue"))+
  labs(x =TeX("Varying Choices of $\\tau$ (months)"), y = TeX("Mean Survival Time Divided by $\\tau$ When Below $\\tau$"))+
  theme(legend.position="top",legend.title = element_blank())
plot3
pdf("Results/fig4.pdf", width = 12, height = 5) # Open a new pdf file       # smaller font size
grid.arrange(plot1, plot2,plot3, ncol=3)
#14: 4.5##########################################
##################################################################
#Generate MI outputs
##################################################################

coef_MI <- MI_impute_converge()[[1]] #obtain converged para estimates

#step12: repeat bernoulli and uniform steps and get para estimators using 10 complete datasets
Risk_set_1 <- MI_impute_risk_set(coef_MI) #fixed candidate set for imputation for I_i when coef are fixed
coef_MI_para_10 <- list()
var_MI_para_10 <- list()
M_imputed_results <-foreach (i = 1:10, .combine=c,.packages = "boot") %dopar% {
  # source("call_libraries.R")
  set.seed(i)
  Impute_result_1 <- MI_impute_I_Y(Risk_set_1)
  I_i_impute_1 <- Impute_result_1[[1]]
  Y_i_impute_1 <- Impute_result_1[[2]]
  Y <- Data_cens$T_s
  Y[Data_cens$X>=tau & Data_cens$Delta==0]<-tau
  Y[row_MI][I_i_impute_1==1]<- tau
  Y[row_MI][I_i_impute_1==0]<-Y_i_impute_1[!is.na(Y_i_impute_1)]
  #re-estimate parameters
  z_mu <- Z_mu
  z_pi <- Z_pi
  #est_MI_10 <- nlminb(objective=nll_1,start = c(0,0,0.1,0,0.2,0,0,0,0,0,0,0,0,0.1,0,0,0,-0.5,0,0,0,0,2),control = list(iter.max=200),z_mu=z_mu,z_pi=z_pi,Y=Y)
  est_MI_10<-nlminb(objective=nll_1,start = initial_para_est,control = list(iter.max=200),z_mu=z_mu,z_pi=z_pi,Y=Y)
  list(est_MI_10$par[1:(2+ncol(Z_mu)+ncol(Z_pi))],Var_MI(est_MI_10$par,Y)[1:(2+ncol(Z_mu)+ncol(Z_pi)),1:(2+ncol(Z_mu)+ncol(Z_pi))],Y)
}
coef_MI_para_10<-M_imputed_results[c(1,4,7,10,13,16,19,22,25,28)]
var_MI_para_10<-M_imputed_results[c(2,5,8,11,14,17,20,23,26,29)]
MI_para_mean<-MI_combine(coef_MI_para_10,var_MI_para_10,10)[[1]] #combine 10 estimates of coefficients
vcov_mean <- MI_combine(coef_MI_para_10,var_MI_para_10,10)[[2]]
imputed_data<-M_imputed_results[c(3,6,9,12,15,18,21,24,27,30)]

MI_result <-list(MI_para_mean,vcov_mean,imputed_data)
#####################################################
#################################
#difference b/w mu and pi
#use one KM curves to impute I and Y
#risk set in first interation is defined based on RMST model
library(glmx)
############################################
#generate Ti for each pair of Z_mu and Z_pi
##########################################
# simplex distribution function
dsimplex(seq(0.01,0.99,0.01), 0.5, 1)
psimplex(seq(0.01,0.99,0.01), 0.5, 1)
qsimplex(seq(0.01,0.99,0.01), 0.5, 1)

# random variable generation
n <- 1000
ga0 <- 1.5
ga1 <- 0.5
ga2 <- -0.5
sigma <- 4
T <- c(rep(0, n/2), rep(1, n/2))
S <- runif(n, 0, 1)
eta <- ga0 + ga1 * T + ga2 * S
mu <- exp(eta)/(1+exp(eta))
Y <- rep(0, n)
for (i in 1:n){ 
  Y[i] <- rsimplex(1, mu[i], sigma)
}
############################################
Generate_T <- function(){
  T <- numeric()
  for (i in 1:nrow(Z_mu)){
    b<-rbern(1,p=pi[i])
    if (b==1){
      T[i] <- tau
    }
    else if (b==0){
      T[i] <- rsimplex(1, mu[i], sigma)
    }
  }
  T[T<1] <- tau*(T[T<1])
  return(T)
}
################when unit gamma distribution is using ###########
# Function to generate Unit Gamma samples via transformation: Y = exp(-beta * X)
runitgamma_exp <- function(n, alpha, beta) {
  # Step 1: Sample X from Gamma(alpha, beta) using scale parameterization
  X <- rgamma(n, shape = alpha, scale = beta)
  
  # Step 2: Transform X to Y = exp(-X)
  Y <- exp(-X)
  
  return(Y)
}

# Example usage
set.seed(123)      # For reproducibility
n <- 1000        # Number of samples
alpha <- 0.25         # Shape parameter
beta <- 1        # scale parameter

# Generate Unit Gamma samples
Y <- runitgamma_exp(n, alpha, beta)
############################################
#generate Ti for each pair of Z_mu and Z_pi
############################################
Generate_T <- function(){
  T <- numeric()
  for (i in 1:nrow(Z_mu)){
    b<-rbern(1,p=pi[i])
    if (b==1){
      T[i] <- tau
    }
    else if (b==0){
      T[i] <- runitgamma_exp(n, alpha, beta)
    }
  }
  T[T<1] <- tau*(T[T<1])
  return(T)
}
########################################################
# generate censoring variable
########################################################
Generate_censoring <- function(){
  B_c <- rbinom(nsubj,1,0.30) #0.56 for 30% censoring
  U_c <- runif(nsubj,0,tau)
  
  C <- ifelse(B_c==0,U_c,100)
  return(C)
}

########################################################
# generate dependent censoring variable
########################################################
Generate_de_censoring <- function(){
  C<-numeric(length = nsubj)
  cens_id <- sample(which(Z2==1),nsubj*percent)
  C[cens_id]<-runif(length(cens_id),0,tau)
  C[C==0]<-100
  return(as.numeric(C))
}


Generate_de_censoring_GexP <- function(){
  C<- sapply(1:nsubj, function(x) rgen.exp(1,scale=2.2/(lambda_0*(sum(Z_pi[x,][1:ncol(Z_pi)]))),shape=2))
  return(as.numeric(C))
}


########################################################
# generate a new dataset with censoring
########################################################
generate_de_cens_dataset<- function(Y){
  T_s <- Y #generate survival time
  Censor <- Generate_de_censoring() #generate censoring time 
  Delta <- ifelse(Censor<T_s,0,1)
  ID <- seq(1:nsubj)
  Data_cens_original <- data.frame(ID,T_s,Censor,Delta,Z_mu,Z_pi)
  Data_cens_original$X <- apply(Data_cens_original[,c(2,3)],1,FUN=min) #generate obs time
  return(Data_cens_original)
}

generate_de_cens_dataset_GexPl<- function(Y){
  T_s <- Y #generate survival time
  Censor <- Generate_de_censoring_GexP() #generate censoring time 
  Delta <- ifelse(Censor<T_s,0,1)
  ID <- seq(1:nsubj)
  Data_cens_original <- data.frame(ID,T_s,Censor,Delta,Z_mu,Z_pi)
  Data_cens_original$X <- apply(Data_cens_original[,c(2,3)],1,FUN=min) #generate obs time
  return(Data_cens_original)
}

generate_cens_dataset<- function(Y){
  T_s <- Y #generate survival time
  Censor <- Generate_censoring() #generate censoring time 
  Delta <- ifelse(Censor<T_s,0,1)
  ID <- seq(1:nsubj)
  Data_cens_original <- data.frame(ID,T_s,Censor,Delta,Z_mu,Z_pi)
  Data_cens_original$X <- apply(Data_cens_original[,c(2,3)],1,FUN=min) #generate obs time
  return(Data_cens_original)
}

############################################
#estimation
############################################
#specify Y,z_mu,z_pi before estimation

nll_1 <- function(para,z_mu,z_pi,Y) {
  
  LINP <- para[1]+z_mu%*%para[2:(ncol(z_mu)+1)]
  MU <- inv.logit(LINP)
  Alpha_b <- MU*para[ncol(z_mu)+ncol(z_pi)+3]
  Beta_b <- (1-MU)*para[ncol(z_mu)+ncol(z_pi)+3]
  
  #model2 for T_i>tau
  LINP1 <- para[(ncol(z_mu)+2)] + z_pi%*%para[(ncol(z_mu)+3):(ncol(z_mu)+ncol(z_pi)+2)]
  PI <- inv.logit(LINP1)
  
  
  #specify log likelihood
  LOGL <- numeric()
  for (i in 1:length(Y)){
    if (Y[i]<tau){
      X2 <- Y[i]/tau
      LOGL[i] <- log(1-PI[i])+log(1/tau)+dbeta(X2,Alpha_b[i],Beta_b[i],log=TRUE)
    }
    else if(Y[i]>=tau) {
      LOGL[i] <- log(PI[i])
    }
  }
  -sum(LOGL)
}

#################################
#hessian matrix of MI
#################################
Var_MI<-function(coef_MI,Y){
  mu_est<- inv.logit(coef_MI[1]+Z_mu%*%coef_MI[2:(ncol(Z_mu)+1)])
  pi_est<- inv.logit(coef_MI[(ncol(Z_mu)+2)]+Z_pi%*%coef_MI[(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  nu_est<-coef_MI[length(coef_MI)]
  alpha_b <- mu_est*coef_MI[length(coef_MI)]
  beta_b <- (1-mu_est)*coef_MI[length(coef_MI)]
  b<-ifelse(Y>=tau,1,0)
  
  J_b <- lapply(1:nsubj, function(x) pi_est[x]*(pi_est[x]-1)*matrix(c(1,Z_pi[x,]))%*%c(1,Z_pi[x,]))
  J_b <- Reduce(`+`, J_b)
  J_a<-lapply(1:nsubj, function(x) (1-b[x])*
                (nu_est*(logit(Y[x]/tau)-(digamma(mu_est[x]*nu_est)-digamma((1-mu_est[x])*nu_est)))
                 *(1-2*mu_est[x])*(mu_est[x]*(1-mu_est[x]))-
                   nu_est^2*mu_est[x]^2*(1-mu_est[x])^2*(trigamma(mu_est[x]*nu_est)+trigamma((1-mu_est[x])*nu_est)))*
                matrix(c(1,Z_mu[x,]))%*%c(1,Z_mu[x,]))
  J_a<-Reduce(`+`, J_a[-which(b==1)])
  J_nu<-sapply(1:nsubj, function(x) (1-b[x])*(-mu_est[x]^2*(trigamma(mu_est[x]*nu_est)+trigamma((1-mu_est[x])*nu_est))+
                                                2*mu_est[x]*trigamma((1-mu_est[x])*nu_est)+
                                                trigamma(nu_est)-trigamma((1-mu_est[x])*nu_est)))
  J_nu<-sum(J_nu) 
  J_alpha_nu<-lapply(1:nsubj, function(x) (1-b[x])*(logit(Y[x]/tau)-(digamma(mu_est[x]*nu_est)-digamma((1-mu_est[x])*nu_est))-
                                                      nu_est*mu_est[x]*(trigamma(mu_est[x]*nu_est)+trigamma((1-mu_est[x])*nu_est))+
                                                      nu_est*trigamma((1-mu_est[x])*nu_est))*mu_est[x]*(1-mu_est[x])*c(1,Z_mu[x,]))
  J_alpha_nu <- Reduce(`+`, J_alpha_nu[-which(b==1)])
  
  #######construct final observed information matrix             
  J_H<-matrix(0L,nrow=ncol(Z_mu)+ncol(Z_pi)+3,ncol=ncol(Z_mu)+ncol(Z_pi)+3)
  J_H[1:(ncol(Z_mu)+1),1:(ncol(Z_mu)+1)]<-J_a
  J_H[(ncol(Z_mu)+2):(ncol(Z_mu)+2+ncol(Z_pi)),(ncol(Z_mu)+2):(ncol(Z_mu)+2+ncol(Z_pi))]<-J_b
  J_H[1:(ncol(Z_mu)+1),ncol(Z_mu)+ncol(Z_pi)+3]<-J_alpha_nu
  J_H[ncol(Z_mu)+ncol(Z_pi)+3,1:(ncol(Z_mu)+1)]<-J_alpha_nu
  J_H[ncol(Z_mu)+ncol(Z_pi)+3,ncol(Z_mu)+ncol(Z_pi)+3]<-J_nu
  
  J_final<- -(J_H)
  Var_MI <- solve(J_final) #beta, alpha, v
  return(Var_MI)
}

########################################################
# Multiple Imputation functions
########################################################
##################################################################
#MI: step 6 to 10 ( bernoulli b_i and uniform u_i)
##################################################################
MI_impute_I_Y<- function(Risk_set){#,pi_new
  ##################
  #imputation for and I_i and Y_i
  ##################
  #step5: use KM plot to updata new pi
  I_i_impute<-numeric()
  Y_j_impute <- numeric()
  for (i in 1:length(row_MI)){ # 1:length(row_MI_1)
    risk_set_pi <- Risk_set[[i]]
    data_impute <- Data_cens[risk_set_pi,]
    KM <- survival::survfit(survival::Surv(X, Delta) ~ 1,  type="kaplan-meier", conf.type="log", data=data_impute)
    #KM <- survfit(Surv(X, Delta) ~ 1,  data=data_impute)
    
    #inverse transform
    v<-0
    while (v<=Data_cens$X[row_MI[i]]){
      u <- runif(1,0,1)
      if (!any(KM$surv<=u)){ ############# for example
        if(KM$time[length(KM$time)]>=tau){
          I_i_impute[i] <- 1
        } else{
          I_i_impute[i] <- 0
          Y_j_impute<-append(Y_j_impute,runif(1,KM$time[length(KM$time)],tau))
        }
        v<-1000
        #print ("<u")
      } else { #################for example
        v <- KM$time[KM$surv<=u][1]
        if(v>=tau){
          I_i_impute[i]<-1
          Y_j_impute[i]<-NA
        }else{
          I_i_impute[i]<-0
          Y_j_impute[i]<-v
        }
      }
    }
  }
  return(list(I_i_impute,Y_j_impute))
}

#############################
#get candidate set for I_i imputation
#####################################
MI_impute_risk_set <- function(coef_MI){
  #step3: impute initial value of pi and mu for each ith using estimated paras above
  LINP_MI <- coef_MI[1]+Z_mu%*%coef_MI[2:(1+ncol(Z_mu))]
  LINP1_MI <- coef_MI[ncol(Z_mu)+2]  + Z_pi%*%coef_MI[(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)]
  PI_MI <- inv.logit(LINP1_MI)
  MU_MI <- inv.logit(LINP_MI)
  
  #Step4: Identify risk set using distance between pi and mu
  loop_num <- c(1:nrow(Z_mu))
  Risk_set <- list()
  m <- 0
  
  for (i in row_MI){
    m = m+1
    X_i <- Data_cens$X[i]
    risk_row <- numeric()
    epsilon <- 0.01
    set1 <- i
    #first restriction: the sample size in the risk set >15 and epsilon <0.5
    while (length(risk_row) < 10 & epsilon <=0.2){
      for (j in loop_num[-set1] ){
        abs_diff <- max(abs(PI_MI[j]-PI_MI[i]),abs(MU_MI[j]-MU_MI[i]))
        if (abs_diff <= epsilon&Data_cens$X[j]>X_i){
          risk_row <- append(risk_row,j)  #the row num of subj in risk set of ith
        }
      }
      epsilon <- epsilon+0.005
      set1<-append(i,risk_row)
    }
    
    while (length(risk_row)==0){
      epsilon <- epsilon+0.005
      for (j in loop_num[-set1] ){
        abs_diff <- max(abs(PI_MI[j]-PI_MI[i]),abs(MU_MI[j]-MU_MI[i]))
        if (abs_diff <= epsilon&Data_cens$X[j]>X_i){
          risk_row <- append(risk_row,j)  #the row num of subj in risk set of ith
        }
      }
      epsilon <- epsilon+0.005
      set1<-append(i,risk_row)
    }
    
    ##Second restriction: the last event time should be failure or attain tau, otherwise increase sample size
    last_event_time_in_R <- max(Data_cens$X[risk_row]) #get the last observed time in the risk set
    last_censor_in_R <- Data_cens$Delta[risk_row][which(Data_cens$X[risk_row]==max(Data_cens$X[risk_row]))] #get the last censoring status in risk set
    while(any(last_censor_in_R==0) &last_event_time_in_R<tau){
      #print(i)
      epsilon <- epsilon+0.005
      for (j in loop_num[-set1] ){
        abs_diff <- max(abs(PI_MI[j]-PI_MI[i]),abs(MU_MI[j]-MU_MI[i]))
        if (abs_diff <= epsilon&Data_cens$X[j]>X_i){
          risk_row <- append(risk_row,j)  #the row num of subj in risk set of ith
        }
      }
      last_event_time_in_R <- max(Data_cens$X[risk_row]) #get the last observed time in the risk set
      last_censor_in_R <- Data_cens$Delta[risk_row][which(Data_cens$X[risk_row]==max(Data_cens$X[risk_row]))] #get the last censoring status in risk set
      set1 <- append(i,risk_row)
      print("add more subjs in risk set")
    }
    Risk_set[[m]] <- risk_row
  }
  return(Risk_set)
}



########################################################
# Get initial para estimates using KM curve
MI_impute_0 <- function(){
  
  KM <- survival::survfit(Surv(X, Delta) ~ 1,  type="kaplan-meier", conf.type="log", data=Data_cens)
  
  I_i_impute_initial <- numeric()
  Y_j_impute_initial <- numeric()
  #inverse transform
  for (i in 1:length(row_MI)){
    v=0
    while (v<=Data_cens$X[row_MI[i]]){
      u <- runif(1,0,1)
      if (!any(KM$surv<=u)){ ############# for example
        if(KM$time[length(KM$time)]>=tau){
          I_i_impute_initial[i] <- 1
          Y_j_impute_initial[i]<-NA
        } else{
          I_i_impute_initial[i] <- 0
          Y_j_impute_initial[i]<-runif(1,KM$time[length(KM$time)],tau)
        }
        v<-1000
        #print ("<u")
      } else { 
        v <- KM$time[KM$surv<=u][1]
        if(v>=tau){
          I_i_impute_initial[i]<-1
          Y_j_impute_initial[i]<-NA
        }else{
          I_i_impute_initial[i]<-0
          Y_j_impute_initial[i]<-v
        }
      }
    }
  }
  
  Y <- Data_cens$T_s
  Y[Data_cens$X>=tau &Data_cens$Delta==0]<-tau
  Y[row_MI][which(I_i_impute_initial==1)]<- tau
  Y[row_MI][which(I_i_impute_initial==0)]<-Y_j_impute_initial[!is.na(Y_j_impute_initial)]
  #step11-2: re-estimate parameters
  z_mu <- Z_mu
  z_pi <- Z_pi
  #est_MI <- nlminb(objective=nll_1,start = c(0,0,0.1,0,0.2,0,0,0,0,0,0,0,0,0.1,0,0,0,0,-0.5,0,0,0,2),control = list(iter.max=200),z_mu=z_mu,z_pi=z_pi,Y=Y)
  est_MI<-nlminb(objective=nll_1,start = initial_para_est,control = list(iter.max=200),z_mu=Z_mu,z_pi=Z_pi,Y=Y)
  coef_MI_initial<- est_MI$par
  coef_var_initial<-solve(hessian(nll_1, est_MI$par,z_mu=Z_mu,z_pi=Z_pi,Y=Y))[1:(2+ncol(Z_mu)+ncol(Z_pi)),1:(2+ncol(Z_mu)+ncol(Z_pi))]
  #print(coef_MI_initial)
  return(list(coef_MI_initial,coef_var_initial))
}



########################################################
# Get converged para estimates using "EM" algorithm based on log likelihood
nll_EM <- function(para,z_mu,z_pi,w,Delta,case) {
  # para<-c(0,0,0.1,0,0,0.2,0,0,0,0,0,0,0.1,0,0,0,0,-0.5,0,0,0,0,2)
  # z_mu<-Z_mu
  # z_pi<-Z_pi
  # w<-w
  # Delta <- Data_cens$Delta
  # case <-  Data_cens$case
  # para=initial_para
  
  LINP <- para[1]+z_mu%*%para[2:(ncol(z_mu)+1)]
  MU <- inv.logit(LINP)
  Alpha_b <- MU*para[ncol(z_mu)+ncol(z_pi)+3]
  Beta_b <- (1-MU)*para[ncol(z_mu)+ncol(z_pi)+3]
  LINP1 <- para[(ncol(z_mu)+2)] + z_pi%*%para[(ncol(z_mu)+3):(ncol(z_mu)+ncol(z_pi)+2)]
  PI <- inv.logit(LINP1)
  
  #specify log likelihood
  LOGL <- numeric()
  for (i in 1:nrow(z_mu)){
    if (case[i]==1){
      LOGL[i]<-log(1-PI[i])+dbeta(Data_cens$X[i]/tau,Alpha_b[i],Beta_b[i],log=TRUE)
    } else if (case[i]==2){
      LOGL[i]<-log(PI[i])
    } else if (case[i]==3){
      LOGL[i]<-(1-w[i])*log((1-PI[i])*(1-pbeta(Data_cens$X[i]/tau,Alpha_b[i],Beta_b[i])))+w[i]*log(PI[i])}
  }
  -sum(LOGL)
}


MI_impute_converge <- function(){
  initial_result <- MI_impute_0() #get para estimates and var estimates based on risk set using KM only
  initial_para <- initial_result[[1]]
  mu_est<- inv.logit(initial_para[1]+Z_mu%*%initial_para[2:(ncol(Z_mu)+1)])
  pi_est<- inv.logit(initial_para[(ncol(Z_mu)+2)]+Z_pi%*%initial_para[(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  alpha_b <- mu_est*initial_para[ncol(Z_mu)+ncol(Z_pi)+3]
  beta_b <- (1-mu_est)*initial_para[ncol(Z_mu)+ncol(Z_pi)+3]
  
  #define the case 1 for subjs who are observed to experience the event
  # case 2: observed to attain tau
  #case 3:censored before tau
  Data_cens$case<-ifelse(Data_cens$X>=tau,2,3)
  Data_cens$case[Data_cens$Delta==1&Data_cens$X<tau]<-1
  
  diff_coef_converge<-3
  #converge_time<-0  
  while (diff_coef_converge>1e-4 ) {
    E_b_i<- as.numeric(lapply(row_MI,function(x) pi_est[x]/(pi_est[x]+(1-pi_est[x])*(1-pbeta(Data_cens$X[x]/tau, alpha_b[x],beta_b[x])))))
    w<-as.numeric(lapply(1:nrow(Z_mu), function(x) ifelse(Data_cens$X[x]>=tau,1,0)))
    w[row_MI]<-E_b_i
    est_EM<-nlminb(objective=nll_EM,start = initial_para_est,control = list(iter.max=200),z_mu=Z_mu,z_pi=Z_pi,w=w,Delta=Data_cens$Delta,case=Data_cens$case)
    #est_EM<-nlminb(objective=nll_EM,start = c(0,0,0.1,0,0.2,0,0,0,0,0,0,0,0,0.1,0,0,0,0,-0.5,0,0,0,2),control = list(iter.max=200),z_mu=Z_mu,z_pi=Z_pi,w=w,Delta=Data_cens$Delta,case=Data_cens$case)
    coef_converge<- est_EM$par
    diff_coef_converge <- max(abs(coef_converge[1:(2+ncol(Z_mu)+ncol(Z_pi))]-initial_para[1:(2+ncol(Z_mu)+ncol(Z_pi))]))
    diff_coef_coverge_pi <- max(abs(coef_converge[(2+ncol(Z_mu)):(2+ncol(Z_mu)+ncol(Z_pi))]-initial_para[(2+ncol(Z_mu)):(2+ncol(Z_mu)+ncol(Z_pi))]))
    diff_coef_coverge_mu <- max(abs(coef_converge[1:(1+ncol(Z_mu))]-initial_para[1:(1+ncol(Z_mu))]))
    #print(diff_coef_converge)
    initial_para <- coef_converge
    mu_est<- inv.logit(initial_para[1]+Z_mu%*%initial_para[2:(ncol(Z_mu)+1)])
    pi_est<- inv.logit(initial_para[(ncol(Z_mu)+2)]+Z_pi%*%initial_para[(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
    alpha_b <- mu_est*initial_para[length(initial_para)]
    beta_b <- (1-mu_est)*initial_para[length(initial_para)]
    print(diff_coef_converge)
  }
  #update w using the last EM para estimates
  E_b_i<- as.numeric(lapply(row_MI,function(x) pi_est[x]/(pi_est[x]+(1-pi_est[x])*(1-pbeta(Data_cens$X[x]/tau, alpha_b[x],beta_b[x])))))
  w<-as.numeric(lapply(1:nrow(Z_mu), function(x) ifelse(Data_cens$X[x]>=tau,1,0)))
  w[row_MI]<-E_b_i
  var_converge<-solve(hessian(nll_EM, coef_converge,z_mu=Z_mu,z_pi=Z_pi,w=w,Delta=Data_cens$Delta,case=Data_cens$case))[1:(2+ncol(Z_mu)+ncol(Z_pi)),1:(2+ncol(Z_mu)+ncol(Z_pi))]
  return(list(coef_converge,var_converge,w))
}


##################################################################
#MI: combine multiple imputation results
##################################################################
MI_combine <- function(coef_list,vcov_list,m){
  para_data<-data.frame(coef_list)
  para_bar<-rowMeans(para_data)
  vcov_bar <- vcov_list[[1]]
  B <- (coef_list[[1]]-para_bar)%*%t(coef_list[[1]]-para_bar) #calculate the variance between the MI data sets
  for (i in 2:m){
    vcov_bar <- vcov_bar+vcov_list[[i]]
    B <- B+(coef_list[[i]]-para_bar)%*%t(coef_list[[i]]-para_bar)
  }
  vcov_bar <- vcov_bar/m
  B <-B/(m-1)
  
  #calculate the total variance
  comb.vcov <- vcov_bar+(1+1/m)*B
  return(list(para_bar,comb.vcov))
}


##########################################
#calculate the variance of restricted mean
##########################################
Var_restricted_mean_func <- function(coef_vcov,coef){
  beta_vcov <- coef_vcov[(ncol(Z_mu)+2):(ncol(Z_pi)+ncol(Z_mu)+2),(ncol(Z_mu)+2):(ncol(Z_pi)+ncol(Z_mu)+2)]
  alpha_vcov<- coef_vcov[1:(ncol(Z_mu)+1),1:(ncol(Z_mu)+1)]
  var_restricted_mean <- numeric()
  var_pi <- numeric()
  var_mu <- numeric()
  for (i in 1:nrow(Z_pi)){#length(Z_pi)
    #calculate variance of pi
    logit_mu_est <- coef[1]+Z_mu[i,]%*%coef[2:(ncol(Z_mu)+1)]
    logit_pi_est <- coef[(ncol(Z_mu)+2)]+Z_pi[i,]%*%coef[(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)]
    X_pi <- matrix(c(1,Z_pi[i,]), nrow = 1+ncol(Z_pi))
    var_logit_pi <- t(X_pi) %*% beta_vcov %*% X_pi
    var_pi[i] <- var_logit_pi*(exp(-logit_pi_est)^2)/(1+exp(-logit_pi_est))^4
    
    #calculate the first term in variance of restricted mean
    var_term_1<-tau^2*(1-inv.logit(logit_mu_est))^2*var_pi[i]
    
    #calculate variance of logit of pi
    X_mu <- matrix(c(1,Z_mu[i,]),nrow=1+ncol(Z_mu))
    var_logit_mu <- t(X_mu) %*% alpha_vcov %*% X_mu
    var_mu[i] <- var_logit_mu*(exp(-logit_mu_est)^2)/(1+exp(-logit_mu_est))^4
    
    #calculate the derivative of transformation function
    g_deriv <- tau*(1-1/(1+exp(-logit_pi_est)))
    
    #calculate the second term in variance of restricted mean
    var_term_2<-g_deriv^2*var_mu[i]
    
    var_restricted_mean[i] <- var_term_1+var_term_2
  }
  return(list(var_restricted_mean,var_pi,var_mu))
}


################################################
#fold change variance computation
fold_change <- function(coef){
  beta<-coef[2]
  exp_sum <- exp(sum(coef))
  fold<-(exp(beta)+exp_sum)/(1+exp_sum)
  return(fold)
}
fold_change_var<-function(coef,coef_vcov){
  exp_sum <- exp(sum(coef))
  beta<-coef[2]
  gradient_beta <- (exp(beta)+exp_sum)/(1+exp_sum)-(exp(beta)+exp_sum)*exp_sum/(1+exp_sum)^2
  gradient_intercept<-exp_sum/(1+exp_sum)-(exp(beta)+exp_sum)*exp_sum/(1+exp_sum)^2
  gradient <- matrix(c(gradient_intercept,gradient_beta),nrow=1)
  var <- gradient%*%coef_vcov%*%t(gradient)
  return(var)
}

############################################
# EM variance (Louis method)
############################################
EM_var<-function(w,coef_EM){
  ######calculate the var(U_beta) w.r.t unkown B_i
  Var_U_b <- lapply(row_MI, function(x) matrix(c(1,Z_pi[x,]))%*%c(1,Z_pi[x,])*w[x]*(1-w[x]))
  Var_U_b <- Reduce(`+`, Var_U_b)
  
  ######calculate the var(U_alpha) w.r.t unkown B_i
  mu_est<- inv.logit(coef_EM[1]+Z_mu%*%coef_EM[2:(ncol(Z_mu)+1)])
  pi_est<- inv.logit(coef_EM[(ncol(Z_mu)+2)]+Z_pi%*%coef_EM[(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  nu_est<-coef_EM[length(coef_EM)]
  alpha_b <- mu_est*coef_EM[length(coef_EM)]
  beta_b <- (1-mu_est)*coef_EM[length(coef_EM)]
  
  #calculate the derivative of cdf of simplex distribution w.r.t alpha
  deriv_alpha<-list()
  for (i in 1:nsubj){
    func_alpha<-function(alpha){pbeta(Data_cens$X[i]/tau, 
                                      inv.logit(append(1,Z_mu[i,])%*%alpha)*coef_EM[length(coef_EM)],
                                      (1-inv.logit(append(1,Z_mu[i,])%*%alpha))*coef_EM[length(coef_EM)])}
    alpha<-coef_EM[1:(ncol(Z_mu)+1)]
    deriv_alpha[[i]]<-grad(func_alpha,alpha,method="Richardson")
  } #all 0s are < 1e-22
  
  Var_U_a <- lapply(row_MI, function(x) (w[x]*(1-w[x]))/(1-pbeta(Data_cens$X[x]/tau, alpha_b[x],beta_b[x]))^2*deriv_alpha[[x]]%*%t(deriv_alpha[[x]]))
  Var_U_a <- Reduce(`+`, Var_U_a)
  
  ######calculate the var(U_nu) w.r.t unkown B_i
  deriv_nu<-numeric()
  for (i in 1:nsubj){
    func_nu<-function(nu){pbeta(Data_cens$X[i]/tau,mu_est[i]*nu,(1-mu_est[i])*nu)}
    nu<-coef_EM[length(coef_EM)]
    deriv_nu<-append(deriv_nu,grad(func_nu,nu,method="Richardson"))
  }
  
  Var_U_nu <- sum(sapply(row_MI, function(x) (w[x]*(1-w[x]))/(1-pbeta(Data_cens$X[x]/tau, alpha_b[x],beta_b[x]))^2*deriv_nu[x]^2))
  
  ######calculate the cov(U_alpha,U_nu) w.r.t unkown B_i
  Var_U_alpha_nu <- lapply(row_MI, function(x) (w[x]*(1-w[x]))/(1-pbeta(Data_cens$X[x]/tau, alpha_b[x],beta_b[x]))^2*deriv_alpha[[x]]*deriv_nu[x])
  Var_U_alpha_nu <-Reduce(`+`, Var_U_alpha_nu)
  
  ######calculate the J_beta
  J_b<-lapply(1:nsubj, function(x) pi_est[x]*(pi_est[x]-1)*matrix(c(1,Z_pi[x,]))%*%c(1,Z_pi[x,]))
  J_b <- Reduce(`+`, J_b)
  
  ######calculate the J_alpha
  row_n1<-1:nsubj
  row_n1 <- row_n1[-row_MI]
  #calculate hessian matrix of cdf of alpha
  Hessian_alpha<-list()
  for (i in 1:nsubj){
    func_alpha<-function(alpha){pbeta(Data_cens$X[i]/tau, 
                                      inv.logit(append(1,Z_mu[i,])%*%alpha)*coef_EM[length(coef_EM)],
                                      (1-inv.logit(append(1,Z_mu[i,])%*%alpha))*coef_EM[length(coef_EM)])}
    alpha<-coef_EM[1:(ncol(Z_mu)+1)]
    Hessian_alpha[[i]]<-hessian(func_alpha,alpha,method="Richardson")
  }
  
  J_a_1<-lapply(row_n1, function(x) (1-w[x])*
                  (nu_est*(logit(Data_cens$X[x]/tau)-(digamma(mu_est[x]*nu_est)-digamma((1-mu_est[x])*nu_est)))
                   *(1-2*mu_est[x])*(mu_est[x]*(1-mu_est[x]))-
                     nu_est^2*mu_est[x]^2*(1-mu_est[x])^2*(trigamma(mu_est[x]*nu_est)+trigamma((1-mu_est[x])*nu_est)))*
                  matrix(c(1,Z_mu[x,]))%*%c(1,Z_mu[x,]))
  J_a_1<-Reduce(`+`, J_a_1[-which(w[row_n1]==1)])
  J_a_2<-lapply(row_MI, function(x) (w[x]-1)/(1-pbeta(Data_cens$X[x]/tau, alpha_b[x],beta_b[x]))*
                  Hessian_alpha[[x]]+(w[x]-1)/((1-pbeta(Data_cens$X[x]/tau, alpha_b[x],beta_b[x]))^2)*
                  deriv_alpha[[x]]%*%t(deriv_alpha[[x]]))
  J_a_2<-Reduce(`+`, J_a_2) 
  J_a <-J_a_1+J_a_2 ########add 1 into Z_mu and Z_pi
  
  ######calculate the J_nu
  J_nu_1<-sapply(row_n1, function(x) (1-w[x])*(-mu_est[x]^2*(trigamma(mu_est[x]*nu_est)+trigamma((1-mu_est[x])*nu_est))+
                                                 2*mu_est[x]*trigamma((1-mu_est[x])*nu_est)+
                                                 trigamma(nu_est)-trigamma((1-mu_est[x])*nu_est)))
  J_nu_1<-sum(J_nu_1)     
  
  #calculate second derivative of cdf of nu
  Hessian_nu<-numeric()
  for (i in 1:nsubj){
    func_nu<-function(nu){pbeta(Data_cens$X[i]/tau,mu_est[i]*nu,(1-mu_est[i])*nu)}
    nu<-coef_EM[length(coef_EM)]
    Hessian_nu<-append(Hessian_nu,hessian(func_nu,nu,method="Richardson"))
  }
  J_nu_2<-sapply(row_MI, function(x) (w[x]-1)/(1-pbeta(Data_cens$X[x]/tau, alpha_b[x],beta_b[x]))*
                   Hessian_nu[x]+(w[x]-1)/((1-pbeta(Data_cens$X[x]/tau, alpha_b[x],beta_b[x]))^2)*
                   deriv_nu[x]^2)              
  J_nu<-J_nu_1+sum(J_nu_2)            
  
  #########stop here
  ######calculate the J_alpha_nu
  J_alpha_nu_1<-lapply(row_n1, function(x) (1-w[x])*(logit(Data_cens$X[x]/tau)-(digamma(mu_est[x]*nu_est)-digamma((1-mu_est[x])*nu_est))-
                                                       nu_est*mu_est[x]*(trigamma(mu_est[x]*nu_est)+trigamma((1-mu_est[x])*nu_est))+
                                                       nu_est*trigamma((1-mu_est[x])*nu_est))*mu_est[x]*(1-mu_est[x])*c(1,Z_mu[x,]) )
  #calculate the hessian matrix of alpha&nu
  Hessian_alpha_nu<-list()
  for (i in 1:nsubj){
    func_alpha_nu<-function(vec_alpha_nu){pbeta(Data_cens$X[i]/tau, 
                                                inv.logit(append(1,Z_mu[i,])%*%vec_alpha_nu[1:(1+ncol(Z_mu))])*vec_alpha_nu[length(vec_alpha_nu)],
                                                (1-inv.logit(append(1,Z_mu[i,])%*%vec_alpha_nu[1:(1+ncol(Z_mu))]))*vec_alpha_nu[length(vec_alpha_nu)])}
    vec_alpha_nu<-coef_EM[c(1:(1+ncol(Z_mu)),length(coef_EM))]
    Hessian_alpha_nu[[i]]<-hessian(func_alpha_nu,vec_alpha_nu,method="Richardson")[,length(vec_alpha_nu)][-length(vec_alpha_nu)]
  }
  
  J_alpha_nu_2<-lapply(row_MI,function(x) (w[x]-1)/(1-pbeta(Data_cens$X[x]/tau, alpha_b[x],beta_b[x]))*
                         Hessian_alpha_nu[[x]]+(w[x]-1)/((1-pbeta(Data_cens$X[x]/tau, alpha_b[x],beta_b[x]))^2)*
                         deriv_alpha[[x]]*deriv_nu[[x]])   
  J_alpha_nu <- Reduce(`+`, J_alpha_nu_1[-which(w[row_n1]==1)])+Reduce(`+`,J_alpha_nu_2)
  
  #######construct final observed information matrix             
  COV_H<-matrix(0L,nrow=ncol(Z_mu)+ncol(Z_pi)+3,ncol=ncol(Z_mu)+ncol(Z_pi)+3)
  COV_H[1:(ncol(Z_mu)+1),1:(ncol(Z_mu)+1)]<-Var_U_a
  COV_H[(ncol(Z_mu)+2):(ncol(Z_mu)+2+ncol(Z_pi)),(ncol(Z_mu)+2):(ncol(Z_mu)+2+ncol(Z_pi))]<-Var_U_b
  COV_H[1:(ncol(Z_mu)+1),ncol(Z_mu)+ncol(Z_pi)+3]<-Var_U_alpha_nu
  COV_H[ncol(Z_mu)+ncol(Z_pi)+3,1:(ncol(Z_mu)+1)]<-Var_U_alpha_nu
  COV_H[ncol(Z_mu)+ncol(Z_pi)+3,ncol(Z_mu)+ncol(Z_pi)+3]<-Var_U_nu
  
  J_H<-matrix(0L,nrow=ncol(Z_mu)+ncol(Z_pi)+3,ncol=ncol(Z_mu)+ncol(Z_pi)+3)
  J_H[1:(ncol(Z_mu)+1),1:(ncol(Z_mu)+1)]<-J_a
  J_H[(ncol(Z_mu)+2):(ncol(Z_mu)+2+ncol(Z_pi)),(ncol(Z_mu)+2):(ncol(Z_mu)+2+ncol(Z_pi))]<-J_b
  J_H[1:(ncol(Z_mu)+1),ncol(Z_mu)+ncol(Z_pi)+3]<-J_alpha_nu
  J_H[ncol(Z_mu)+ncol(Z_pi)+3,1:(ncol(Z_mu)+1)]<-J_alpha_nu
  J_H[ncol(Z_mu)+ncol(Z_pi)+3,ncol(Z_mu)+ncol(Z_pi)+3]<-J_nu
  
  J_final<- -(COV_H+J_H)
  Var_EM <- solve(J_final) #beta, alpha, v
  return(Var_EM)
}

#########################################
# Load required packages
library(matrixStats)
library(MASS)

registerDoParallel(6)

source("Scripts/Paper1_func.R")

nu <- 3

# par set
para_set <- c(alpha_0, alpha_1, beta_0_pi, beta_1_pi, nu)

# length of window
tau <- 30

# initial parameter estimates
initial_para_est <- c(-1, 1, 1, -1, 1, 1, 0, 2)

# number of simulations
sim <- 1000

# Initialize result vectors
diff <- numeric()
diff_abs <- numeric()
MSE <- numeric()
Mean_tau_T_est_no_censoring <- numeric()
ASE <- numeric()

RMST_diff <- numeric()
RMST_diff_abs <- numeric()
RMST_MSE <- numeric()
RMST_predicted <- numeric()
RMST_ASE <- numeric()

diff_MI <- numeric()
diff_MI_abs <- numeric()
MSE_MI <- numeric()
MI_predicted <- numeric()
MI_ASE <- numeric()

diff_MI_indep <- numeric()
diff_MI_abs_indep <- numeric()
MSE_MI_indep <- numeric()
MI_predicted_indep <- numeric()
MI_ASE_indep <- numeric()

Pseudo_RMST_diff <- numeric()
Pseudo_RMST_diff_abs <- numeric()
Pseudo_RMST_MSE <- numeric()
Pseudo_predicted <- numeric()
Pseudo_ASE <- numeric()

Pseudo_RMST_diff_indep <- numeric()
Pseudo_RMST_diff_abs_indep <- numeric()
Pseudo_RMST_MSE_indep <- numeric()
Pseudo_predicted_indep <- numeric()
Pseudo_ASE_indep <- numeric()

empirical_var_restricted_mean <- numeric()
restricted_mean_CI_empirical <- numeric()
restricted_mean_CI_RMST_empirical <- numeric()
restricted_mean_CI_MI_empirical <- numeric()
restricted_mean_CI_MI_empirical_indep <- numeric()
restricted_mean_CI_RMST_pseudo_empirical <- numeric()
restricted_mean_CI_RMST_pseudo_empirical_indep <- numeric()

bias_coef <- list()
bias_sqr <- list()
empirical_se <- list()
cp <- list()

bias_coef_MI <- list()
se_MI <- list()
cp_MI <- list()
bias_coef_MI_indep <- list()
se_MI_indep <- list()
cp_MI_indep <- list()

bias_coef_EM <- list()
se_EM <- list()
cp_EM <- list()

bias_coef_EM_1 <- list()
se_EM_1 <- list()
cp_EM_1 <- list()

diff_EM_1_indep <- numeric()
diff_EM_1_abs_indep <- numeric()
MSE_EM_1_indep <- numeric()
EM_1_ASE_indep <- numeric()
restricted_mean_CI_EM_1_empirical_indep <- numeric()

diff_EM_indep <- numeric()
diff_EM_abs_indep <- numeric()
MSE_EM_indep <- numeric()
EM_ASE_indep <- numeric()
restricted_mean_CI_EM_empirical_indep <- numeric()

Y_30 <- numeric()

# -------------------------------
# AIC / BIC vectors
# -------------------------------
AIC_no_cens <- numeric(sim)
BIC_no_cens <- numeric(sim)
AIC_EM_indep <- numeric(sim)
BIC_EM_indep <- numeric(sim)
AIC_EM_dep <- numeric(sim)
BIC_EM_dep <- numeric(sim)

for (j in 1:sim) {
  print(j)
  set.seed(j)
  
  Z1 <- runif(nsubj, 0, 1)
  Z2 <- rbinom(n = nsubj, size = 1, prob = 0.7)
  Z3 <- runif(nsubj, 0, 1)
  
  Z_mu <- cbind(Z1, Z2)
  Z_pi <- cbind(Z1, Z2, Z3)
  
  mu <- inv.logit(alpha_0 + Z_mu %*% alpha_1)
  alpha_b <- mu * nu
  beta_b <- (1 - mu) * nu
  
  logit_pi <- beta_0_pi + Z_pi %*% beta_1_pi
  pi <- inv.logit(logit_pi)
  
  mu <- as.vector(mu)
  pi <- as.vector(pi)
  Mean_tau_T <- mu * tau * (1 - pi) + tau * pi
  
  Y <- Generate_T()
  Y_original <- Y
  Y_30 <- append(Y_30, sum(Y == 30))
  
  # -----------------------------------------
  # Fit proposed model without censoring
  # -----------------------------------------
  est <- nlminb(
    objective = nll_1,
    start = initial_para_est,
    control = list(iter.max = 200),
    z_mu = Z_mu,
    z_pi = Z_pi,
    Y = Y
  )
  coef <- est$par
  
  # Compute log-likelihood and AIC/BIC
  mu_est <- inv.logit(coef[1] + Z_mu %*% coef[2:(ncol(Z_mu) + 1)])
  pi_est <- inv.logit(coef[(ncol(Z_mu) + 2)] +
                        Z_pi %*% coef[(ncol(Z_mu) + 3):(ncol(Z_mu) + ncol(Z_pi) + 2)])
  alpha_b_est <- mu_est * coef[length(coef)]
  beta_b_est <- (1 - mu_est) * coef[length(coef)]
  
  LOGL <- numeric(length(Y))
  for (i in 1:length(Y)) {
    if (Y[i] < tau) {
      X2 <- Y[i] / tau
      LOGL[i] <- log(1 - pi_est[i]) + log(1 / tau) +
        dbeta(X2, alpha_b_est[i], beta_b_est[i], log = TRUE)
    } else {
      LOGL[i] <- log(pi_est[i])
    }
  }
  logLik_no_cens <- sum(LOGL)
  
  k <- length(coef)
  AIC_no_cens[j] <- -2 * logLik_no_cens + 2 * k
  BIC_no_cens[j] <- -2 * logLik_no_cens + k * log(length(Y))
  
  # (rest of your code follows from here unchanged for no-censoring fits)
  coef_vcov <- Var_MI(coef, Y)
  se <- sqrt(diag(coef_vcov))
  empirical_se[[j]] <- se
  
  bias_coef[[j]] <- coef - para_set
  bias_sqr[[j]] <- bias_coef[[j]]^2
  
  cp_num <- numeric()
  for (i in 1:length(para_set)) {
    if (para_set[i] > (coef[i] - 1.96 * se[i]) &
        para_set[i] < (coef[i] + 1.96 * se[i])) {
      cp_num[i] <- 1
    } else {
      cp_num[i] <- 0
    }
  }
  cp[[j]] <- cp_num
  
  mu_est <- inv.logit(coef[1] + Z_mu %*% coef[2:(ncol(Z_mu) + 1)])
  pi_est <- inv.logit(coef[(ncol(Z_mu) + 2)] +
                        Z_pi %*% coef[(ncol(Z_mu) + 3):(ncol(Z_mu) + ncol(Z_pi) + 2)])
  Mean_tau_T_est <- mu_est * tau * (1 - pi_est) + tau * pi_est
  Mean_tau_T_est_no_censoring <- append(Mean_tau_T_est_no_censoring, Mean_tau_T_est)
  
  diff[j] <- sum(Mean_tau_T_est - Mean_tau_T) / length(Mean_tau_T)
  diff_abs[j] <- sum(abs(Mean_tau_T_est - Mean_tau_T)) / length(Mean_tau_T)
  MSE[j] <- sum((Mean_tau_T_est - Mean_tau_T)^2) / length(Mean_tau_T)
  
  # -------------------------------
  # Censored Models
  # -------------------------------
  Data_cens <- generate_cens_dataset(Y)
  EM_result <- MI_impute_converge()
  coef_EM <- EM_result[[1]]
  
  # Compute log-likelihood and AIC/BIC for EM indep
  mu_est_EM <- inv.logit(coef_EM[1] + Z_mu %*% coef_EM[2:(ncol(Z_mu) + 1)])
  pi_est_EM <- inv.logit(coef_EM[(ncol(Z_mu) + 2)] +
                           Z_pi %*% coef_EM[(ncol(Z_mu) + 3):(ncol(Z_mu) + ncol(Z_pi) + 2)])
  alpha_b_EM <- mu_est_EM * coef_EM[length(coef_EM)]
  beta_b_EM <- (1 - mu_est_EM) * coef_EM[length(coef_EM)]
  
  LOGL <- numeric(length(Y))
  for (i in 1:length(Y)) {
    if (Y[i] < tau) {
      X2 <- Y[i] / tau
      LOGL[i] <- log(1 - pi_est_EM[i]) + log(1 / tau) +
        dbeta(X2, alpha_b_EM[i], beta_b_EM[i], log = TRUE)
    } else {
      LOGL[i] <- log(pi_est_EM[i])
    }
  }
  logLik_EM_indep <- sum(LOGL)
  k <- length(coef_EM)
  AIC_EM_indep[j] <- -2 * logLik_EM_indep + 2 * k
  BIC_EM_indep[j] <- -2 * logLik_EM_indep + k * log(length(Y))
  
  # EM dependent censoring
  EM_result_1 <- MI_impute_converge()
  coef_EM_1 <- EM_result_1[[1]]
  
  mu_est_EM_1 <- inv.logit(coef_EM_1[1] + Z_mu %*% coef_EM_1[2:(ncol(Z_mu) + 1)])
  pi_est_EM_1 <- inv.logit(coef_EM_1[(ncol(Z_mu) + 2)] +
                             Z_pi %*% coef_EM_1[(ncol(Z_mu) + 3):(ncol(Z_mu) + ncol(Z_pi) + 2)])
  alpha_b_EM_1 <- mu_est_EM_1 * coef_EM_1[length(coef_EM_1)]
  beta_b_EM_1 <- (1 - mu_est_EM_1) * coef_EM_1[length(coef_EM_1)]
  
  LOGL <- numeric(length(Y))
  for (i in 1:length(Y)) {
    if (Y[i] < tau) {
      X2 <- Y[i] / tau
      LOGL[i] <- log(1 - pi_est_EM_1[i]) + log(1 / tau) +
        dbeta(X2, alpha_b_EM_1[i], beta_b_EM_1[i], log = TRUE)
    } else {
      LOGL[i] <- log(pi_est_EM_1[i])
    }
  }
  logLik_EM_dep <- sum(LOGL)
  k <- length(coef_EM_1)
  AIC_EM_dep[j] <- -2 * logLik_EM_dep + 2 * k
  BIC_EM_dep[j] <- -2 * logLik_EM_dep + k * log(length(Y))
  
  # (rest of your simulation loop remains unchanged here...)
}

# -------------------------------
# Summary of AIC/BIC
# -------------------------------
results_AIC_BIC <- data.frame(
  Model = c(
    "Two-part no censoring",
    "EM (indep. censoring)",
    "EM (dep. censoring)"
  ),
  Mean_AIC = c(
    mean(AIC_no_cens),
    mean(AIC_EM_indep),
    mean(AIC_EM_dep)
  ),
  Mean_BIC = c(
    mean(BIC_no_cens),
    mean(BIC_EM_indep),
    mean(BIC_EM_dep)
  )
)

print(results_AIC_BIC)
###############################

source("Scripts/Paper1_func.R")

# ########################################################
# Get simulated data for figure1 scatter plots in paper1)
# #######################################################
#pi model parameters
beta_0_pi<- -1
beta_1_pi<- c(1,2,-1.5) 
#mu model parameters
alpha_0<- -2
alpha_1<-c(1.2,2)


nu <-3
#paraset
para_set<-c(alpha_0,alpha_1,beta_0_pi,beta_1_pi,nu)
#initial parameter sets used in estimation
initial_para_est <- c(-1,1,1,-1,1,1,0,2)

tau=30

Z1<-runif(nsubj,0,1)
Z2<-rbinom(n=nsubj, size=1, prob=0.7)
Z3<-runif(nsubj,0,1)
Z_mu<-cbind(Z1,Z2)
Z_pi<-cbind(Z1,Z2,Z3)
mu <- inv.logit(alpha_0+Z_mu%*%alpha_1)
logit_mu <- logit(mu)
alpha_b <- mu*nu
beta_b <-(1-mu)*nu
logit_pi <- beta_0_pi+Z_pi%*%beta_1_pi
pi <- inv.logit(logit_pi)
mu<-as.vector(mu)
pi<-as.vector(pi)
Mean_tau_T <- mu*tau*(1-pi)+tau*pi
Y<-Generate_T()

##########################
#for censored data
#EM
Data_cens <- generate_cens_dataset(Y)
row_MI <- which(Data_cens$X<tau & Data_cens$Delta==0)
EM_result<-MI_impute_converge()
w <- EM_result[[3]]
coef_EM <-EM_result[[1]]
var_EM <- EM_var(w,coef_EM)
se_EM <- sqrt(diag(var_EM))

#calcute estimated restricted mean
mu_est_EM <- inv.logit(EM_result[[1]][1]+Z_mu%*%EM_result[[1]][2:(ncol(Z_mu)+1)])
pi_est_EM <- inv.logit(EM_result[[1]][(ncol(Z_mu)+2)]+Z_pi%*%EM_result[[1]][(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
Mean_tau_T_est_EM <- mu_est_EM*tau*(1-pi_est_EM)+tau*pi_est_EM

#calculate variance of restricted mean and CI (MI)
var_restricted_mean_EM_est<-Var_restricted_mean_func(var_EM,EM_result[[1]])[[1]]
restricted_mean_EM_lower <- Mean_tau_T_est_EM-1.964739*sqrt(var_restricted_mean_EM_est)
restricted_mean_EM_upper <- Mean_tau_T_est_EM+1.964739*sqrt(var_restricted_mean_EM_est)
restricted_mean_CI_EM <- 0
which_out_CI <- numeric()
for(i in 1:nrow(Z_mu)){
  if(Mean_tau_T[i]>restricted_mean_EM_lower[i] & Mean_tau_T[i]<restricted_mean_EM_upper[i]){
    restricted_mean_CI_EM <- restricted_mean_CI_EM+1
  } else{
    which_out_CI <- append(which_out_CI,i)
  }
}
restricted_mean_CI_EM_empirical_indep <- restricted_mean_CI_EM/nsubj

#######################################
#MI
source("Scripts/MI_function.R") #run MI imputation and get MI_result
coef_MI <-MI_result[[1]]
var_MI<-MI_result[[2]]
se_MI<- sqrt(diag(MI_result[[2]]))

#calcute estimated restricted mean
mu_est_MI <- inv.logit(MI_result[[1]][1]+Z_mu%*%MI_result[[1]][2:(ncol(Z_mu)+1)])
pi_est_MI <- inv.logit(MI_result[[1]][(ncol(Z_mu)+2)]+Z_pi%*%MI_result[[1]][(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
Mean_tau_T_est_MI <- mu_est_MI*tau*(1-pi_est_MI)+tau*pi_est_MI

#calculate variance of restricted mean and CI (MI)
var_restricted_mean_MI_est<-Var_restricted_mean_func(var_MI,MI_result[[1]])[[1]]
restricted_mean_MI_lower <- Mean_tau_T_est_MI-1.964739*sqrt(var_restricted_mean_MI_est)
restricted_mean_MI_upper <- Mean_tau_T_est_MI+1.964739*sqrt(var_restricted_mean_MI_est)
restricted_mean_CI_MI <- 0
which_out_CI_MI <- numeric()
for(i in 1:nrow(Z_mu)){
  if(Mean_tau_T[i]>restricted_mean_MI_lower[i] & Mean_tau_T[i]<restricted_mean_MI_upper[i]){
    restricted_mean_CI_MI <- restricted_mean_CI_MI+1
  } else{
    which_out_CI_MI <- append(which_out_CI_MI,i)
  }
}
restricted_mean_CI_MI_empirical_indep <- restricted_mean_CI_MI/nsubj

######################################
#restricted mean model for censored data
pseudo <- pseudomean(Data_cens$X,Data_cens$Delta)
pseudo_fit <- lm(pseudo ~ Z_pi )
pseudo_RMST_coef<-pseudo_fit$coefficients
Pseudo_RMST_mean_tau_t_est <- pseudo_RMST_coef[1]+Z_pi%*%pseudo_RMST_coef[2:(ncol(Z_pi)+1)]
Pseudo_RMST_diff <- sum(Pseudo_RMST_mean_tau_t_est - Mean_tau_T)/length(Mean_tau_T)
Pseudo_RMST_MSE <- sum((Pseudo_RMST_mean_tau_t_est - Mean_tau_T)^2)/length(Mean_tau_T)

#estimates of the variance of restricted mean in RMST (when censoring is present)
RMST_prediction_pseudo <- predict.lm(pseudo_fit,se.fit = TRUE,interval = "confidence")
restricted_mean_CI_RMST_pseudo <- 0
RMST_which_out_CI <- numeric()
for(i in 1:nrow(Z_mu)){
  if(Mean_tau_T[i]>RMST_prediction_pseudo$fit[i,2] & Mean_tau_T[i]<RMST_prediction_pseudo$fit[i,3]){
    restricted_mean_CI_RMST_pseudo <- restricted_mean_CI_RMST_pseudo+1
  } else{
    RMST_which_out_CI <- append(RMST_which_out_CI,i)
  }
}
restricted_mean_CI_RMST_pseudo_empirical <- restricted_mean_CI_RMST_pseudo/nsubj

#########################
# current_path = rstudioapi::getActiveDocumentContext()$path 
# setwd(dirname(current_path ))
###############################
#set your model parameters for setting 1
#pi model parameters
beta_0_pi<- -1 #-1 for setting 1 and 0.5 for setting 2
beta_1_pi<- c(1,2,-1.5) #c(1,2,-1.5) for setting 1 and c(0,0,0) for setting 2
#mu model parameters
alpha_0<- -2
alpha_1<-c(1.2,2)

#number of subjects
nsubj<-100

source('Scripts/Biometrical_sim.R')
write.csv(results_data_table1[-nrow(results_data_table1),],file = "Results/Table_1_results_100_setting1.csv")
write.csv(results_data_table2,file = "Results/Table_2_results_100_setting1.csv")

#number of subjects
nsubj<-500

source('Scripts/Biometrical_sim.R')
write.csv(results_data_table1[-nrow(results_data_table1),],file = "Results/Table_1_results_500_setting1test.csv")
write.csv(results_data_table2,file = "Results/Table_2_results_500_setting1test.csv")

#number of subjects
nsubj<-1000

source('Scripts/Biometrical_sim.R')
write.csv(results_data_table1[-nrow(results_data_table1),],file = "Results/Table_1_results_1000_setting1.csv")
write.csv(results_data_table2,file = "Results/Table_2_results_1000_setting1.csv")

#number of subjects
nsubj<-1500

source('Scripts/Biometrical_sim.R')
write.csv(results_data_table1[-nrow(results_data_table1),],file = "Results/Table_1_results_1500_setting1.csv")
write.csv(results_data_table2,file = "Results/Table_2_results_1500_setting1.csv")

###############################
#set your model parameters for setting 2
#pi model parameters
beta_0_pi<- 0.5 
beta_1_pi<- c(0,0,0) 
#mu model parameters
alpha_0<- -2
alpha_1<-c(1.2,2)

#number of subjects
nsubj<-500

source('Scripts/Biometrical_sim.R')
write.csv(results_data_table2,file = "Results/Table_2_results_500_setting2.csv")

###############################
#assume covariates Z1 and Z3 following normial distribution
###############################
#set your model parameters for setting 1
#pi model parameters
beta_0_pi<- -1 #-1 for setting 1 and 0.5 for setting 2
beta_1_pi<- c(1,2,-1.5) #c(1,2,-1.5) for setting 1 and c(0,0,0) for setting 2
#mu model parameters
alpha_0<- -2
alpha_1<-c(1.2,2)

#number of subjects
nsubj<-500

source('Scripts/With_normal_covariate.R')
#write.csv(results_data_table1[-nrow(results_data_table1),],file = "Table_1_results_500_setting1_normal.csv")
write.csv(results_data_table2,file = "Results/Table_2_results_500_setting1_normal.csv")

###############################
#For different proportion of min(tau,T)=tau
###############################
#set your model parameters for setting 1
#pi model parameters
beta_0_pi<- -0.5 #-1 for setting 1 and 0.5 for setting 2
beta_1_pi<- c(1.5,2.5,-1) #c(1,2,-1.5) for setting 1 and c(0,0,0) for setting 2
#mu model parameters
alpha_0<- -2
alpha_1<-c(1.2,2)

#number of subjects
nsubj<-500

source('Scripts/Prop_tau.R')
#write.csv(results_data_table1[-nrow(results_data_table1),],file = "Table_1_results_500_setting1_75_tau.csv")
write.csv(results_data_table2,file = "Results/Table_2_results_500_setting1_75_tau.csv")

#set your model parameters for setting 1
#pi model parameters
beta_0_pi<- -1 #-1 for setting 1 and 0.5 for setting 2
beta_1_pi<- c(0.5,1.5,-1.5) #c(1,2,-1.5) for setting 1 and c(0,0,0) for setting 2
#mu model parameters
alpha_0<- -2
alpha_1<-c(1.2,2)

#number of subjects
nsubj<-500

source('Scripts/Prop_tau.R')
#write.csv(results_data_table1[-nrow(results_data_table1),],file = "Table_1_results_500_setting1_20_tau.csv")
write.csv(results_data_table2,file = "Results/Table_2_results_500_setting1_20_tau.csv")

###############################
#Assume Weibull distribution ofr T and censoring time
###############################
#number of subjects
nsubj<-500

source('Scripts/Weibull_sim.R')
write.csv(results_data_table2,file = "Results/Table_2_results_500_setting1_weibull_indep.csv")
################################################

###########Fit model
set.seed(1234)
tau=365
source("Scripts/EX_figure_source.R")
source("Scripts/MI_function.R")
MI_result_365<-MI_result
coef_MI<-MI_result_365[[1]]
var_MI<-MI_result_365[[2]]

EM_result_365<-MI_impute_converge()
w <- EM_result_365[[3]]
coef_EM_365 <-EM_result_365[[1]]
var_EM_365 <- EM_var(w,coef_EM_365)


############Fold change, CI and P values for unit regression using MI or EM
mu_model_results<-function(coef,var){
  fold_change_trt <- fold_change(coef[1:2])
  var_fold_change_trt <- fold_change_var(coef[1:2],var[1:2,1:2])
  fold_change_age <- fold_change(coef[c(1,3)])
  var_fold_change_age <- fold_change_var(coef[c(1,3)],var[c(1,3),c(1,3)])
  fold_change_gender <- fold_change(coef[c(1,4)])
  var_fold_change_gender <- fold_change_var(coef[c(1,4)],var[c(1,4),c(1,4)])
  fold_change_fev1 <- fold_change(coef[c(1,5)])
  var_fold_change_fev1 <- fold_change_var(coef[c(1,5)],var[c(1,5),c(1,5)])
  fold_change_smk <- fold_change(coef[c(1,6)])
  var_fold_change_smk <- fold_change_var(coef[c(1,6)],var[c(1,6),c(1,6)])
  fold_change_CI_lower<-c(fold_change_trt-1.96*sqrt(var_fold_change_trt),fold_change_age-1.96*sqrt(var_fold_change_age),
                          fold_change_gender-1.96*sqrt(var_fold_change_gender),fold_change_fev1-1.96*sqrt(var_fold_change_fev1),
                          fold_change_smk-1.96*sqrt(var_fold_change_smk))
  fold_change_CI_upper<-c(fold_change_trt+1.96*sqrt(var_fold_change_trt),fold_change_age+1.96*sqrt(var_fold_change_age),
                          fold_change_gender+1.96*sqrt(var_fold_change_gender),fold_change_fev1+1.96*sqrt(var_fold_change_fev1),
                          fold_change_smk+1.96*sqrt(var_fold_change_smk))
  fold_change_est <- c(fold_change_trt,fold_change_age,fold_change_gender,fold_change_fev1,fold_change_smk)
  P_mu<-numeric()
  for (i in c(2:6)){
    P_mu<-append(P_mu,(2*(1-pnorm(abs(coef[i]),mean=0,sd=sqrt(var[i,i])))))
  }
  
  beta_model_results<-rbind(fold_change_est,
                            fold_change_CI_lower,
                            fold_change_CI_upper,
                            P_mu)
  return(beta_model_results)
}
beta_model_results_MI<-mu_model_results(coef_MI,var_MI) ##unit regression results using MI
beta_model_results_EM<-mu_model_results(coef_EM_365,var_EM_365) ##unit regression results using EM


#####################################Odds ratio, CI and P values for logistic regression using MI or EM
pi_model_results<-function(coef,var){
  odds_ratio_est<-exp(coef[13:17])
  odds_ratio_lower <- numeric()
  odds_ratio_upper <- numeric()
  for (j in 13:17){
    odds_ratio_lower <- append(odds_ratio_lower,exp(coef[j]-1.96*sqrt(var[j,j])))
    odds_ratio_upper <- append(odds_ratio_upper,exp(coef[j]+1.96*sqrt(var[j,j])))
  }
  P_pi<-numeric()
  for (i in c(13:17)){
    P_pi<-append(P_pi,(2*(1-pnorm(abs(coef[i]),mean=0,sd=sqrt(var[i,i])))))
  }
  pi_model_result<-rbind(odds_ratio_est,
                         odds_ratio_lower,
                         odds_ratio_upper,
                         P_pi)
  return(pi_model_result)
}
pi_model_results_MI<-pi_model_results(coef_MI,var_MI) ##logistic regression results using MI
pi_model_results_EM<-pi_model_results(coef_EM_365,var_EM_365) ##logistic regression results using EM

###############################pseudo restriced mean model
pseudo <- pseudomean(Data_cens$X,Data_cens$Delta,tmax = tau)
pseudo_fit <- lm(pseudo~ trt+age_10_new+gender+fev1_10_new+nowsmk+
                   latitude_38+latitude_39+latitude_40+latitude_42+latitude_44,data=Data_cens) 
summary(pseudo_fit)
pseudo_fit$coefficients/tau
CI_RMST_lower<-pseudo_fit$coefficients-1.96*coef(summary(pseudo_fit))[, 2]
CI_RMST_upper<-pseudo_fit$coefficients+1.96*coef(summary(pseudo_fit))[, 2]
RMST_model_results<-rbind((pseudo_fit$coefficients/tau)[2:6],
                          (CI_RMST_lower/tau)[2:6],
                          (CI_RMST_upper/tau)[2:6],
                          as.numeric(summary(pseudo_fit)$coefficients[,4][2:6]) )
RMST_model_results ##RMST linear regression results using Pseudo obs

table3_result<-data.frame(rbind(unit_model_results_EM,pi_model_results_EM,unit_model_results_MI,pi_model_results_MI,RMST_model_results))
write.csv(table3_result,file = "Results/Table3_result.csv")
####################################

############Fold change, CI and P values for unit regression using MI or EM
mu_model_results<-function(coef,var){
  fold_change_trt <- fold_change(coef[1:2])
  var_fold_change_trt <- fold_change_var(coef[1:2],var[1:2,1:2])
  fold_change_CI_lower<-fold_change_trt-1.96*sqrt(var_fold_change_trt)
  fold_change_CI_upper<-fold_change_trt+1.96*sqrt(var_fold_change_trt)
  P_mu<-2*(1-pnorm(abs(coef[2]),mean=0,sd=sqrt(var[2,2])))
  unit_model_results<-rbind(fold_change_trt,
                            fold_change_CI_lower,
                            fold_change_CI_upper,
                            P_mu)
  return(unit_model_results)
}


##########################Odds ratio, CI and P values for logistic regression using MI or EM
pi_model_results<-function(coef,var){
  odds_ratio_est<-exp(coef[13])
  odds_ratio_lower <- exp(coef[13]-1.96*sqrt(var[13,13]))
  odds_ratio_upper <- exp(coef[13]+1.96*sqrt(var[13,13]))
  P_pi<-2*(1-pnorm(abs(coef[13]),mean=0,sd=sqrt(var[13,13])))
  pi_model_result<-rbind(odds_ratio_est,
                         odds_ratio_lower,
                         odds_ratio_upper,
                         P_pi)
  return(pi_model_result)
}


###########Fit model
results_table4<-vector()
for (tau in c(90,180,270,365)){
  set.seed(1234)
  source("Scripts/EX_figure_source.R")
  source("Scripts/MI_function.R") #run MI imputation and get MI_result
  #MI_result <- MI_impute()
  MI_result_365<-MI_result
  coef_MI<-MI_result_365[[1]]
  var_MI<-MI_result_365[[2]]
  
  EM_result_365<-MI_impute_converge()
  w <- EM_result_365[[3]]
  coef_EM_365 <-EM_result_365[[1]]
  var_EM_365 <- EM_var(w,coef_EM_365)
  
  unit_model_results_MI<-mu_model_results(coef_MI,var_MI) ##unit regression results using MI
  unit_model_results_EM<-mu_model_results(coef_EM_365,var_EM_365) ##unit regression results using EM
  
  pi_model_results_MI<-pi_model_results(coef_MI,var_MI) ##logistic regression results using MI
  pi_model_results_EM<-pi_model_results(coef_EM_365,var_EM_365) ##logistic regression results using EM
  
  ###############################pseudo restricted mean model
  pseudo <- pseudomean(Data_cens$X,Data_cens$Delta,tmax = tau)
  pseudo_fit <- lm(pseudo~ trt+age_10_new+gender+fev1_10_new+nowsmk+
                     latitude_38+latitude_39+latitude_40+latitude_42+latitude_44,data=Data_cens) 
  CI_RMST_lower<-pseudo_fit$coefficients-1.96*coef(summary(pseudo_fit))[, 2]
  CI_RMST_upper<-pseudo_fit$coefficients+1.96*coef(summary(pseudo_fit))[, 2]
  RMST_model_results<-rbind((pseudo_fit$coefficients/tau)[2],
                            (CI_RMST_lower/tau)[2],
                            (CI_RMST_upper/tau)[2],
                            as.numeric(summary(pseudo_fit)$coefficients[,4][2]) )
  RMST_model_results ##RMST linear regression results using Pseudo obs
  
  results_table4<-cbind(results_table4,rbind(unit_model_results_MI,pi_model_results_MI,unit_model_results_EM,pi_model_results_EM,RMST_model_results))
}
colnames(results_table4)<-c("3 months","6 months","9 months","12 months")
write.csv(results_table4,file = "Results/Table4_result.csv")

################################

registerDoParallel(6)

source("Scripts/Paper1_func.R")

#length of window
tau <-30
#number of subjects
nsubj<-500

initial_para_est<-c(-1,1,1,-1,1,1,0,2)
##########################################
#calculate bias MSE... based on 1000 sims
##########################################
sim <- 1000
diff <-numeric()
diff_abs <- numeric()
MSE<-numeric()
Mean_tau_T_est_no_censoring <-numeric()
ASE <- numeric()

RMST_diff <-numeric()
RMST_diff_abs <-numeric()
RMST_MSE<-numeric()
RMST_predicted <- numeric()
RMST_ASE<-numeric()

diff_MI<-numeric()
diff_MI_abs <-numeric()
MSE_MI <- numeric()
MI_predicted<-numeric()
MI_ASE<-numeric()

diff_MI_indep<-numeric()
diff_MI_abs_indep <-numeric()
MSE_MI_indep <- numeric()
MI_predicted_indep<-numeric()
MI_ASE_indep<-numeric()

Pseudo_RMST_diff <- numeric()
Pseudo_RMST_diff_abs <- numeric()
Pseudo_RMST_MSE<-numeric()
Pseudo_predicted<-numeric()
Pseudo_ASE <- numeric()

Pseudo_RMST_diff_indep <- numeric()
Pseudo_RMST_diff_abs_indep <- numeric()
Pseudo_RMST_MSE_indep<-numeric()
Pseudo_predicted_indep<-numeric()
Pseudo_ASE_indep <- numeric()

empirical_var_restricted_mean<-numeric()
restricted_mean_CI_empirical <- numeric()
restricted_mean_CI_RMST_empirical<-numeric()
restricted_mean_CI_MI_empirical<-numeric()
restricted_mean_CI_MI_empirical_indep<-numeric()
restricted_mean_CI_RMST_pseudo_empirical <- numeric()
restricted_mean_CI_RMST_pseudo_empirical_indep <- numeric()

bias_coef<- list()
bias_sqr <- list()
empirical_se<-list()
cp <- list()

bias_coef_MI <- list()
se_MI <- list()
cp_MI<-list()
bias_coef_MI_indep <- list()
se_MI_indep <- list()
cp_MI_indep<-list()

converge_time<-numeric()
converge_time_indep<-numeric()
cens_num<-numeric()
cens_num_indep<-numeric()

bias_coef_EM<-list()
se_EM<-list()
cp_EM<-list()

bias_coef_EM_1<-list()
se_EM_1<-list()
cp_EM_1<-list()

diff_EM_1_indep<-numeric()
diff_EM_1_abs_indep<-numeric()
MSE_EM_1_indep<-numeric()
EM_1_ASE_indep<- numeric()
restricted_mean_CI_EM_1_empirical_indep<-numeric()

diff_EM_indep<-numeric()
diff_EM_abs_indep<-numeric()
MSE_EM_indep<-numeric()
EM_ASE_indep<- numeric()
restricted_mean_CI_EM_empirical_indep<-numeric()

num_tau<-numeric()
test<-numeric()
for(j in 1:sim){
  print(j)
  set.seed(j)
  ####generate exponential distributed survival time w/o censoring
  Z1<-runif(nsubj,0,1)
  Z2<-rbinom(n=nsubj, size=1, prob=0.7)
  Z3<-runif(nsubj,0,1)
  
  Z_mu<-cbind(Z1,Z2)
  Z_pi<-cbind(Z1,Z2,Z3)
  
  
  lambda_0<-1/30
  #Y <- sapply(1:nsubj, function(x) rexp(1,rate = lambda_0*(runif(1,1,2))))
  Y<- sapply(1:nsubj, function(x) rgen.exp(1,scale=2/(lambda_0*(sum(Z_pi[x,][1:ncol(Z_pi)]))),shape=2))
  Y[Y>tau]<-tau
  num_tau[j]<-sum(Y>=tau)/nsubj
  Mean_tau_T<-numeric()
  for (i in 1:nsubj){
    Mean_tau_T[i]<-rmstw_f(ascale=2/(lambda_0*(sum(Z_pi[i,][1:ncol(Z_pi)]))), bshape=2, tau, low = 0)
  }
  Mean_tau_T <- as.numeric(Mean_tau_T)
  
  ######################################
  #fit proposed model without censoring
  ######################################
  est<-nlminb(objective=nll_1,start = initial_para_est,control = list(iter.max=200),z_mu=Z_mu,z_pi=Z_pi,Y=Y)
  coef <- est$par
  coef_vcov<-Var_MI(coef,Y)
  
  mu_est <- inv.logit(coef[1]+Z_mu%*%coef[2:(ncol(Z_mu)+1)])
  pi_est <- inv.logit(coef[(ncol(Z_mu)+2)] + Z_pi%*%coef[(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  Mean_tau_T_est <- mu_est*tau*(1-pi_est)+tau*pi_est
  Mean_tau_T_est_no_censoring <- append(Mean_tau_T_est_no_censoring,Mean_tau_T_est)
  diff[j]<- sum(Mean_tau_T_est - Mean_tau_T)/length(Mean_tau_T) #bias
  diff_abs[j]<- sum(abs(Mean_tau_T_est - Mean_tau_T))/length(Mean_tau_T)
  MSE[j] <- sum((Mean_tau_T_est - Mean_tau_T)^2)/length(Mean_tau_T) #MSE
  
  
  #calculate variance of restricted mean and CI
  var_restricted_mean_est<-Var_restricted_mean_func(coef_vcov,coef)[[1]]
  ASE <- append(ASE,mean(sqrt(var_restricted_mean_est)))
  restricted_mean_lower <- Mean_tau_T_est-1.964739*sqrt(var_restricted_mean_est)
  restricted_mean_upper <- Mean_tau_T_est+1.964739*sqrt(var_restricted_mean_est)
  restricted_mean_CI <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>restricted_mean_lower[i] & Mean_tau_T[i]<restricted_mean_upper[i]){
      restricted_mean_CI <- restricted_mean_CI+1
    }
  }
  restricted_mean_CI_empirical[j] <- restricted_mean_CI/nsubj
  
  ##########################################
  #fit restricted mean model 
  ##########################################
  mean_tau_t <- numeric()
  for (m in 1:length(Y)){
    mean_tau_t[m] <- min(Y[m],tau)
  } #used in restricted mean model
  
  RMST_data <- data.frame(mean_tau_t,Z_pi) #Z_pi includes all covariates
  RMST <- lm(mean_tau_t ~ Z_pi, data=RMST_data) #RMST model
  RMST_coef <- RMST$coefficients
  #estimates of response (RMST model)
  RMST_mean_tau_t_est <- RMST_coef[1]+Z_pi%*%RMST_coef[2:(ncol(Z_pi)+1)]
  
  #estimates of the variance of restricted mean in RMST and CI of restricted mean
  RMST_prediction <- predict.lm(RMST,se.fit = TRUE,interval = "confidence")
  restricted_mean_CI_RMST <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>RMST_prediction$fit[i,2] & Mean_tau_T[i]<RMST_prediction$fit[i,3]){
      restricted_mean_CI_RMST <- restricted_mean_CI_RMST+1
    }
  }
  restricted_mean_CI_RMST_empirical[j] <- restricted_mean_CI_RMST/nsubj
  
  RMST_predicted <- append(RMST_predicted,RMST_prediction$fit[,1])
  RMST_diff[j] <- sum(RMST_mean_tau_t_est - Mean_tau_T)/length(Mean_tau_T) #bias
  RMST_diff_abs[j] <- sum(abs(RMST_mean_tau_t_est - Mean_tau_T))/length(Mean_tau_T) #bias
  RMST_MSE[j] <- sum((RMST_mean_tau_t_est - Mean_tau_T)^2)/length(Mean_tau_T)
  RMST_ASE <- append(RMST_ASE,mean(RMST_prediction$se.fit))
  
  ##############################################################
  # Generate dependently censored data and fit proposed model using MI and EM
  ##############################################################
  Data_cens <- generate_de_cens_dataset_GexP(Y)
  row_MI <- which(Data_cens$X<tau & Data_cens$Delta==0)
  cens_num<- append(cens_num,length(row_MI))
  
  source("Scripts/MI_function.R") 
  se_MI[[j]] <- sqrt(diag(MI_result[[2]]))
  
  
  #calcute bias and EMSE of restricted mean
  mu_est_MI <- inv.logit(MI_result[[1]][1]+Z_mu%*%MI_result[[1]][2:(ncol(Z_mu)+1)])
  pi_est_MI <- inv.logit(MI_result[[1]][(ncol(Z_mu)+2)]+Z_pi%*%MI_result[[1]][(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  Mean_tau_T_est_MI <- mu_est_MI*tau*(1-pi_est_MI)+tau*pi_est_MI
  MI_predicted <- append(MI_predicted,Mean_tau_T_est_MI)
  diff_MI[j] <- sum(Mean_tau_T_est_MI - Mean_tau_T)/length(Mean_tau_T)
  diff_MI_abs[j] <- sum(abs(Mean_tau_T_est_MI - Mean_tau_T))/length(Mean_tau_T)
  MSE_MI[j] <- sum((Mean_tau_T_est_MI - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #calculate variance of restricted mean and CI (MI)
  var_restricted_mean_MI_est<-Var_restricted_mean_func(MI_result[[2]],MI_result[[1]])[[1]]
  MI_ASE<- append(MI_ASE,mean(sqrt(var_restricted_mean_MI_est)))
  restricted_mean_MI_lower <- Mean_tau_T_est_MI-1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_MI_upper <- Mean_tau_T_est_MI+1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_CI_MI <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>restricted_mean_MI_lower[i] & Mean_tau_T[i]<restricted_mean_MI_upper[i]){
      restricted_mean_CI_MI <- restricted_mean_CI_MI+1
    }
  }
  restricted_mean_CI_MI_empirical[j] <- restricted_mean_CI_MI/nsubj
  
  ################ EM results for dependent censoring
  EM_result_1<-MI_impute_converge()
  w_1 <- EM_result_1[[3]]
  coef_EM_1 <-EM_result_1[[1]]
  var_EM_1 <- EM_var(w_1,coef_EM_1)
  
  
  #calcute bias and EMSE of restricted mean
  mu_est_MI <- inv.logit(EM_result_1[[1]][1]+Z_mu%*%EM_result_1[[1]][2:(ncol(Z_mu)+1)])
  pi_est_MI <- inv.logit(EM_result_1[[1]][(ncol(Z_mu)+2)]+Z_pi%*%EM_result_1[[1]][(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  Mean_tau_T_est_MI <- mu_est_MI*tau*(1-pi_est_MI)+tau*pi_est_MI
  diff_EM_1_indep[j] <- sum(Mean_tau_T_est_MI - Mean_tau_T)/length(Mean_tau_T)
  diff_EM_1_abs_indep[j] <- sum(abs(Mean_tau_T_est_MI - Mean_tau_T))/length(Mean_tau_T)
  MSE_EM_1_indep[j] <- sum((Mean_tau_T_est_MI - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #calculate variance of restricted mean and CI (MI)
  var_restricted_mean_MI_est<-Var_restricted_mean_func(var_EM_1,EM_result_1[[1]])[[1]]
  EM_1_ASE_indep<- append(EM_1_ASE_indep,mean(sqrt(var_restricted_mean_MI_est)))
  restricted_mean_MI_lower <- Mean_tau_T_est_MI-1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_MI_upper <- Mean_tau_T_est_MI+1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_CI_MI <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>restricted_mean_MI_lower[i] & Mean_tau_T[i]<restricted_mean_MI_upper[i]){
      restricted_mean_CI_MI <- restricted_mean_CI_MI+1
    }
  }
  restricted_mean_CI_EM_1_empirical_indep[j] <- restricted_mean_CI_MI/nsubj
  
  
  ##############################################################
  # Fitted restricted mean model for data with dependent censoring
  ##############################################################
  pseudo <- pseudomean(Data_cens$X,Data_cens$Delta,tmax=tau)
  pseudo_fit <- lm(pseudo ~ Z_pi )
  pseudo_RMST_coef<-pseudo_fit$coefficients
  Pseudo_RMST_mean_tau_t_est <- pseudo_RMST_coef[1]+Z_pi%*%pseudo_RMST_coef[2:(ncol(Z_pi)+1)]
  Pseudo_predicted<-append(Pseudo_predicted,Pseudo_RMST_mean_tau_t_est)
  Pseudo_RMST_diff[j] <- sum(Pseudo_RMST_mean_tau_t_est - Mean_tau_T)/length(Mean_tau_T)
  Pseudo_RMST_diff_abs[j] <- sum(abs(Pseudo_RMST_mean_tau_t_est - Mean_tau_T))/length(Mean_tau_T)
  Pseudo_RMST_MSE[j] <- sum((Pseudo_RMST_mean_tau_t_est - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #estimates of the variance of restricted mean in RMST (when censoring is present)
  RMST_prediction_pseudo <- predict.lm(pseudo_fit,se.fit = TRUE,interval = "confidence")
  restricted_mean_CI_RMST_pseudo <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>RMST_prediction_pseudo$fit[i,2] & Mean_tau_T[i]<RMST_prediction_pseudo$fit[i,3]){
      restricted_mean_CI_RMST_pseudo <- restricted_mean_CI_RMST_pseudo+1
    }
  }
  Pseudo_ASE<- append(Pseudo_ASE,mean(RMST_prediction_pseudo$se.fit))
  restricted_mean_CI_RMST_pseudo_empirical[j] <- restricted_mean_CI_RMST_pseudo/nsubj
  
  ##############################################################################
  #Fit the proposed model for independently censored data using MI and EM
  ##############################################################################
  Data_cens <- generate_cens_dataset(Y)
  row_MI <- which(Data_cens$X<tau & Data_cens$Delta==0)
  
  cens_num_indep<-numeric()
  cens_num_indep <- append(cens_num_indep,length(row_MI))
  source("Scripts/MI_function.R") 
  bias_coef_MI_indep[[j]] <- MI_result[[1]]-para_set[-length(para_set)]
  se_MI_indep[[j]] <- sqrt(diag(MI_result[[2]]))
  #calculate cp (MI)
  cp_num_MI_indep<-numeric()
  for (i in 1:(length(para_set)-1)){
    if (para_set[i]>(MI_result[[1]][i]-1.96*se_MI_indep[[j]][i]) & para_set[i]<(MI_result[[1]][i]+1.96*se_MI_indep[[j]][i])){cp_num_MI_indep[i]<-1}
    else{cp_num_MI_indep[i]<-0}
  }
  cp_MI_indep[[j]]<-cp_num_MI_indep
  
  #calcute bias and EMSE of restricted mean
  mu_est_MI <- inv.logit(MI_result[[1]][1]+Z_mu%*%MI_result[[1]][2:(ncol(Z_mu)+1)])
  pi_est_MI <- inv.logit(MI_result[[1]][(ncol(Z_mu)+2)]+Z_pi%*%MI_result[[1]][(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  Mean_tau_T_est_MI <- mu_est_MI*tau*(1-pi_est_MI)+tau*pi_est_MI
  MI_predicted <- append(MI_predicted,Mean_tau_T_est_MI)
  diff_MI_indep[j] <- sum(Mean_tau_T_est_MI - Mean_tau_T)/length(Mean_tau_T)
  diff_MI_abs_indep[j] <- sum(abs(Mean_tau_T_est_MI - Mean_tau_T))/length(Mean_tau_T)
  MSE_MI_indep[j] <- sum((Mean_tau_T_est_MI - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #calculate variance of restricted mean and CI (MI)
  var_restricted_mean_MI_est<-Var_restricted_mean_func(MI_result[[2]],MI_result[[1]])[[1]]
  MI_ASE_indep<- append(MI_ASE_indep,mean(sqrt(var_restricted_mean_MI_est)))
  restricted_mean_MI_lower <- Mean_tau_T_est_MI-1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_MI_upper <- Mean_tau_T_est_MI+1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_CI_MI <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>restricted_mean_MI_lower[i] & Mean_tau_T[i]<restricted_mean_MI_upper[i]){
      restricted_mean_CI_MI <- restricted_mean_CI_MI+1
    }
  }
  restricted_mean_CI_MI_empirical_indep[j] <- restricted_mean_CI_MI/nsubj
  
  
  
  ########################################
  #Fit our proposed model using EM algorithm
  EM_result<-MI_impute_converge()
  w <- EM_result[[3]]
  coef_EM <-EM_result[[1]]
  bias_coef_EM[[j]] <- coef_EM-para_set
  var_EM <- EM_var(w,coef_EM)
  se_EM[[j]] <- sqrt(diag(var_EM))
  cp_num_EM<-numeric()
  for (i in 1:(length(para_set)-1)){
    if (para_set[i]>(EM_result[[1]][i]-1.96*se_EM[[j]][i]) & para_set[i]<(EM_result[[1]][i]+1.96*se_EM[[j]][i])){cp_num_EM[i]<-1}
    else{cp_num_EM[i]<-0}
  }
  cp_EM[[j]]<-cp_num_EM
  
  #calcute bias and EMSE of restricted mean
  mu_est_MI <- inv.logit(EM_result[[1]][1]+Z_mu%*%EM_result[[1]][2:(ncol(Z_mu)+1)])
  pi_est_MI <- inv.logit(EM_result[[1]][(ncol(Z_mu)+2)]+Z_pi%*%EM_result[[1]][(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  Mean_tau_T_est_MI <- mu_est_MI*tau*(1-pi_est_MI)+tau*pi_est_MI
  diff_EM_indep[j] <- sum(Mean_tau_T_est_MI - Mean_tau_T)/length(Mean_tau_T)
  diff_EM_abs_indep[j] <- sum(abs(Mean_tau_T_est_MI - Mean_tau_T))/length(Mean_tau_T)
  MSE_EM_indep[j] <- sum((Mean_tau_T_est_MI - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #calculate variance of restricted mean and CI (MI)
  var_restricted_mean_MI_est<-Var_restricted_mean_func(var_EM,EM_result[[1]])[[1]]
  EM_ASE_indep<- append(EM_ASE_indep,mean(sqrt(var_restricted_mean_MI_est)))
  restricted_mean_MI_lower <- Mean_tau_T_est_MI-1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_MI_upper <- Mean_tau_T_est_MI+1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_CI_MI <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>restricted_mean_MI_lower[i] & Mean_tau_T[i]<restricted_mean_MI_upper[i]){
      restricted_mean_CI_MI <- restricted_mean_CI_MI+1
    }
  }
  restricted_mean_CI_EM_empirical_indep[j] <- restricted_mean_CI_MI/nsubj
  
  ##############################################################
  # Fitted restricted mean model for data with independent censoring
  ##############################################################
  pseudo <- pseudomean(Data_cens$X,Data_cens$Delta,tmax=tau)
  pseudo_fit <- lm(pseudo ~ Z_pi )
  pseudo_RMST_coef<-pseudo_fit$coefficients
  Pseudo_RMST_mean_tau_t_est <- pseudo_RMST_coef[1]+Z_pi%*%pseudo_RMST_coef[2:(ncol(Z_pi)+1)]
  Pseudo_predicted<-append(Pseudo_predicted,Pseudo_RMST_mean_tau_t_est)
  Pseudo_RMST_diff_indep[j] <- sum(Pseudo_RMST_mean_tau_t_est - Mean_tau_T)/length(Mean_tau_T)
  Pseudo_RMST_diff_abs_indep[j] <- sum(abs(Pseudo_RMST_mean_tau_t_est - Mean_tau_T))/length(Mean_tau_T)
  Pseudo_RMST_MSE_indep[j] <- sum((Pseudo_RMST_mean_tau_t_est - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #estimates of the variance of restricted mean in RMST (when censoring is present)
  RMST_prediction_pseudo <- predict.lm(pseudo_fit,se.fit = TRUE,interval = "confidence")
  restricted_mean_CI_RMST_pseudo <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>RMST_prediction_pseudo$fit[i,2] & Mean_tau_T[i]<RMST_prediction_pseudo$fit[i,3]){
      restricted_mean_CI_RMST_pseudo <- restricted_mean_CI_RMST_pseudo+1
    }
  }
  Pseudo_ASE_indep<- append(Pseudo_ASE_indep,mean(RMST_prediction_pseudo$se.fit))
  restricted_mean_CI_RMST_pseudo_empirical_indep[j] <- restricted_mean_CI_RMST_pseudo/nsubj
}

RMST_two_part_no_censoring_result <-c(mean(diff),mean(MSE),mean(ASE),mean(restricted_mean_CI_empirical))
RMST_traditional_no_censoring_result <-c(mean(RMST_diff),mean(RMST_MSE),mean(RMST_ASE),mean(restricted_mean_CI_RMST_empirical))
RMST_two_part_indep_censoring_result <-c(mean(diff_MI_indep),mean(MSE_MI_indep), mean(MI_ASE_indep), mean(restricted_mean_CI_MI_empirical_indep))
RMST_traditional_indep_censoring_result <-c(mean(Pseudo_RMST_diff_indep),mean(Pseudo_RMST_MSE_indep),mean(Pseudo_ASE_indep),mean(restricted_mean_CI_RMST_pseudo_empirical_indep))
RMST_EM_indep_censoring_result <-c(mean(diff_EM_indep),mean(MSE_EM_indep), mean(EM_ASE_indep), mean(restricted_mean_CI_EM_empirical_indep))
RMST_two_part_dep_censoring_result <-c(mean(diff_MI),mean(MSE_MI), mean(MI_ASE), mean(restricted_mean_CI_MI_empirical))
RMST_traditional_dep_censoring_result <-c(mean(Pseudo_RMST_diff),mean(Pseudo_RMST_MSE),mean(Pseudo_ASE),mean(restricted_mean_CI_RMST_pseudo_empirical))
RMST_EM_dep_censoring_result <-c(mean(diff_EM_1_indep),mean(MSE_EM_1_indep),mean(EM_1_ASE_indep),mean(restricted_mean_CI_EM_1_empirical_indep))

results_data_table2 <- cbind(RMST_two_part_no_censoring_result,
                             RMST_traditional_no_censoring_result,
                             RMST_two_part_indep_censoring_result,
                             RMST_EM_indep_censoring_result,
                             RMST_traditional_indep_censoring_result,
                             RMST_two_part_dep_censoring_result,
                             RMST_EM_dep_censoring_result,
                             RMST_traditional_dep_censoring_result)

###########################

registerDoParallel(6)

source("Scripts/Paper1_func.R")


nu <-3
#paraset
para_set<-c(alpha_0,alpha_1,beta_0_pi,beta_1_pi,nu)
#length of window
tau <-30
# #number of subjects
# nsubj<-1500

#initial parameter sets used in estimation
initial_para_est <- c(-1,1,1,-1,1,1,0,2)

##########################################
#calculate bias MSE... based on 1000 sims
##########################################
sim <- 1000
diff <-numeric()
diff_abs <- numeric()
MSE<-numeric()
Mean_tau_T_est_no_censoring <-numeric()
ASE <- numeric()

RMST_diff <-numeric()
RMST_diff_abs <-numeric()
RMST_MSE<-numeric()
RMST_predicted <- numeric()
RMST_ASE<-numeric()

diff_MI<-numeric()
diff_MI_abs <-numeric()
MSE_MI <- numeric()
MI_predicted<-numeric()
MI_ASE<-numeric()

diff_MI_indep<-numeric()
diff_MI_abs_indep <-numeric()
MSE_MI_indep <- numeric()
MI_predicted_indep<-numeric()
MI_ASE_indep<-numeric()

Pseudo_RMST_diff <- numeric()
Pseudo_RMST_diff_abs <- numeric()
Pseudo_RMST_MSE<-numeric()
Pseudo_predicted<-numeric()
Pseudo_ASE <- numeric()

Pseudo_RMST_diff_indep <- numeric()
Pseudo_RMST_diff_abs_indep <- numeric()
Pseudo_RMST_MSE_indep<-numeric()
Pseudo_predicted_indep<-numeric()
Pseudo_ASE_indep <- numeric()

empirical_var_restricted_mean<-numeric()
restricted_mean_CI_empirical <- numeric()
restricted_mean_CI_RMST_empirical<-numeric()
restricted_mean_CI_MI_empirical<-numeric()
restricted_mean_CI_MI_empirical_indep<-numeric()
restricted_mean_CI_RMST_pseudo_empirical <- numeric()
restricted_mean_CI_RMST_pseudo_empirical_indep <- numeric()

bias_coef<- list()
bias_sqr <- list()
empirical_se<-list()
cp <- list()

bias_coef_MI <- list()
se_MI <- list()
cp_MI<-list()
bias_coef_MI_indep <- list()
se_MI_indep <- list()
cp_MI_indep<-list()

converge_time<-numeric()
converge_time_indep<-numeric()
cens_num<-numeric()
cens_num_indep<-numeric()

bias_coef_EM<-list()
se_EM<-list()
cp_EM<-list()

bias_coef_EM_1<-list()
se_EM_1<-list()
cp_EM_1<-list()

diff_EM_1_indep<-numeric()
diff_EM_1_abs_indep<-numeric()
MSE_EM_1_indep<-numeric()
EM_1_ASE_indep<- numeric()
restricted_mean_CI_EM_1_empirical_indep<-numeric()

diff_EM_indep<-numeric()
diff_EM_abs_indep<-numeric()
MSE_EM_indep<-numeric()
EM_ASE_indep<- numeric()
restricted_mean_CI_EM_empirical_indep<-numeric()

Y_30<-numeric()

for (j in 1:sim){
  #simulate covariates
  print(j)
  set.seed(j)
  Z1<-rnorm(n=nsubj,0,0.5)
  Z2<-rbinom(n=nsubj, size=1, prob=0.7)
  Z3<-runif(n=nsubj,0,1)
  
  Z_mu<-cbind(Z1,Z2)
  Z_pi<-cbind(Z1,Z2,Z3)
  
  mu <- inv.logit(alpha_0+Z_mu%*%alpha_1)
  logit_mu <- logit(mu)
  alpha_b <- mu*nu
  beta_b <-(1-mu)*nu
  logit_pi <- beta_0_pi+Z_pi%*%beta_1_pi
  pi <- inv.logit(logit_pi)
  mu<-as.vector(mu)
  pi<-as.vector(pi)
  Mean_tau_T <- mu*tau*(1-pi)+tau*pi
  Y<-Generate_T()
  Y_original <-Y
  Y_30<-append(Y_30,sum(Y==30))
  
  ######################################
  #fit proposed model without censoring
  ######################################
  est<-nlminb(objective=nll_1,start = initial_para_est,control = list(iter.max=200),z_mu=Z_mu,z_pi=Z_pi,Y=Y)
  coef <- est$par
  coef_vcov<-Var_MI(coef,Y)
  se<-sqrt(diag(coef_vcov))
  empirical_se[[j]]<-se
  
  bias_coef[[j]] <- coef-para_set #bias of coefficients
  bias_sqr[[j]] <- bias_coef[[j]]^2 #squared bias
  
  #calculate cp of coefficients
  cp_num<-numeric()
  for (i in 1:length(para_set)){
    if (para_set[i]>(coef[i]-1.96*se[i]) & para_set[i]<(coef[i]+1.96*se[i])){cp_num[i]<-1}
    else{cp_num[i]<-0}
  }
  cp[[j]]<-cp_num
  
  mu_est <- inv.logit(coef[1]+Z_mu%*%coef[2:(ncol(Z_mu)+1)])
  pi_est <- inv.logit(coef[(ncol(Z_mu)+2)] + Z_pi%*%coef[(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  Mean_tau_T_est <- mu_est*tau*(1-pi_est)+tau*pi_est
  Mean_tau_T_est_no_censoring <- append(Mean_tau_T_est_no_censoring,Mean_tau_T_est)
  diff[j]<- sum(Mean_tau_T_est - Mean_tau_T)/length(Mean_tau_T) #bias
  diff_abs[j]<- sum(abs(Mean_tau_T_est - Mean_tau_T))/length(Mean_tau_T)
  MSE[j] <- sum((Mean_tau_T_est - Mean_tau_T)^2)/length(Mean_tau_T) #MSE
  
  
  #calculate variance of restricted mean and CI
  var_restricted_mean_est<-Var_restricted_mean_func(coef_vcov,coef)[[1]]
  ASE <- append(ASE,mean(sqrt(var_restricted_mean_est)))
  restricted_mean_lower <- Mean_tau_T_est-1.964739*sqrt(var_restricted_mean_est)
  restricted_mean_upper <- Mean_tau_T_est+1.964739*sqrt(var_restricted_mean_est)
  restricted_mean_CI <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>restricted_mean_lower[i] & Mean_tau_T[i]<restricted_mean_upper[i]){
      restricted_mean_CI <- restricted_mean_CI+1
    }
  }
  restricted_mean_CI_empirical[j] <- restricted_mean_CI/nsubj
  
  ##########################################
  #fit restricted mean model 
  ##########################################
  mean_tau_t <- numeric()
  for (m in 1:length(Y)){
    mean_tau_t[m] <- min(Y[m],tau)
  } #used in restricted mean model
  RMST_data <- data.frame(mean_tau_t,Z_pi) #Z_pi includes all covariates
  RMST <- lm(mean_tau_t ~ Z_pi, data=RMST_data) #RMST model
  RMST_coef <- RMST$coefficients
  #estimates of response (RMST model)
  RMST_mean_tau_t_est <- RMST_coef[1]+Z_pi%*%RMST_coef[2:(ncol(Z_pi)+1)]
  
  #estimates of the variance of restricted mean in RMST and CI of restricted mean
  RMST_prediction <- predict.lm(RMST,se.fit = TRUE,interval = "confidence")
  restricted_mean_CI_RMST <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>RMST_prediction$fit[i,2] & Mean_tau_T[i]<RMST_prediction$fit[i,3]){
      restricted_mean_CI_RMST <- restricted_mean_CI_RMST+1
    }
  }
  restricted_mean_CI_RMST_empirical[j] <- restricted_mean_CI_RMST/nsubj
  
  RMST_predicted <- append(RMST_predicted,RMST_prediction$fit[,1])
  RMST_diff[j] <- sum(RMST_mean_tau_t_est - Mean_tau_T)/length(Mean_tau_T) #bias
  RMST_diff_abs[j] <- sum(abs(RMST_mean_tau_t_est - Mean_tau_T))/length(Mean_tau_T) #bias
  RMST_MSE[j] <- sum((RMST_mean_tau_t_est - Mean_tau_T)^2)/length(Mean_tau_T)
  RMST_ASE <- append(RMST_ASE,mean(RMST_prediction$se.fit))
  
  
  
  ##############################################################################
  #Fit the proposed model for independently censored data using MI and EM
  ##############################################################################
  Data_cens <- generate_cens_dataset(Y)
  row_MI <- which(Data_cens$X<tau & Data_cens$Delta==0)
  
  cens_num_indep<-numeric()
  cens_num_indep <- append(cens_num_indep,length(row_MI))
  source("Scripts/MI_function.R") 
  bias_coef_MI_indep[[j]] <- MI_result[[1]]-para_set[-length(para_set)]
  se_MI_indep[[j]] <- sqrt(diag(MI_result[[2]]))
  #calculate cp (MI)
  cp_num_MI_indep<-numeric()
  for (i in 1:(length(para_set)-1)){
    if (para_set[i]>(MI_result[[1]][i]-1.96*se_MI_indep[[j]][i]) & para_set[i]<(MI_result[[1]][i]+1.96*se_MI_indep[[j]][i])){cp_num_MI_indep[i]<-1}
    else{cp_num_MI_indep[i]<-0}
  }
  cp_MI_indep[[j]]<-cp_num_MI_indep
  
  #calcute bias and EMSE of restricted mean
  mu_est_MI <- inv.logit(MI_result[[1]][1]+Z_mu%*%MI_result[[1]][2:(ncol(Z_mu)+1)])
  pi_est_MI <- inv.logit(MI_result[[1]][(ncol(Z_mu)+2)]+Z_pi%*%MI_result[[1]][(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  Mean_tau_T_est_MI <- mu_est_MI*tau*(1-pi_est_MI)+tau*pi_est_MI
  MI_predicted <- append(MI_predicted,Mean_tau_T_est_MI)
  diff_MI_indep[j] <- sum(Mean_tau_T_est_MI - Mean_tau_T)/length(Mean_tau_T)
  diff_MI_abs_indep[j] <- sum(abs(Mean_tau_T_est_MI - Mean_tau_T))/length(Mean_tau_T)
  MSE_MI_indep[j] <- sum((Mean_tau_T_est_MI - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #calculate variance of restricted mean and CI (MI)
  var_restricted_mean_MI_est<-Var_restricted_mean_func(MI_result[[2]],MI_result[[1]])[[1]]
  MI_ASE_indep<- append(MI_ASE_indep,mean(sqrt(var_restricted_mean_MI_est)))
  restricted_mean_MI_lower <- Mean_tau_T_est_MI-1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_MI_upper <- Mean_tau_T_est_MI+1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_CI_MI <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>restricted_mean_MI_lower[i] & Mean_tau_T[i]<restricted_mean_MI_upper[i]){
      restricted_mean_CI_MI <- restricted_mean_CI_MI+1
    }
  }
  restricted_mean_CI_MI_empirical_indep[j] <- restricted_mean_CI_MI/nsubj
  
  
  
  ########################################
  #Fit our proposed model using EM algorithm
  EM_result<-MI_impute_converge()
  w <- EM_result[[3]]
  coef_EM <-EM_result[[1]]
  bias_coef_EM[[j]] <- coef_EM-para_set
  var_EM <- EM_var(w,coef_EM)
  se_EM[[j]] <- sqrt(diag(var_EM))
  cp_num_EM<-numeric()
  for (i in 1:(length(para_set)-1)){
    if (para_set[i]>(EM_result[[1]][i]-1.96*se_EM[[j]][i]) & para_set[i]<(EM_result[[1]][i]+1.96*se_EM[[j]][i])){cp_num_EM[i]<-1}
    else{cp_num_EM[i]<-0}
  }
  cp_EM[[j]]<-cp_num_EM
  
  #calcute bias and EMSE of restricted mean
  mu_est_MI <- inv.logit(EM_result[[1]][1]+Z_mu%*%EM_result[[1]][2:(ncol(Z_mu)+1)])
  pi_est_MI <- inv.logit(EM_result[[1]][(ncol(Z_mu)+2)]+Z_pi%*%EM_result[[1]][(ncol(Z_mu)+3):(ncol(Z_mu)+ncol(Z_pi)+2)])
  Mean_tau_T_est_MI <- mu_est_MI*tau*(1-pi_est_MI)+tau*pi_est_MI
  diff_EM_indep[j] <- sum(Mean_tau_T_est_MI - Mean_tau_T)/length(Mean_tau_T)
  diff_EM_abs_indep[j] <- sum(abs(Mean_tau_T_est_MI - Mean_tau_T))/length(Mean_tau_T)
  MSE_EM_indep[j] <- sum((Mean_tau_T_est_MI - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #calculate variance of restricted mean and CI (MI)
  var_restricted_mean_MI_est<-Var_restricted_mean_func(var_EM,EM_result[[1]])[[1]]
  EM_ASE_indep<- append(EM_ASE_indep,mean(sqrt(var_restricted_mean_MI_est)))
  restricted_mean_MI_lower <- Mean_tau_T_est_MI-1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_MI_upper <- Mean_tau_T_est_MI+1.964739*sqrt(var_restricted_mean_MI_est)
  restricted_mean_CI_MI <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>restricted_mean_MI_lower[i] & Mean_tau_T[i]<restricted_mean_MI_upper[i]){
      restricted_mean_CI_MI <- restricted_mean_CI_MI+1
    }
  }
  restricted_mean_CI_EM_empirical_indep[j] <- restricted_mean_CI_MI/nsubj
  
  ##############################################################
  # Fitted restricted mean model for data with independent censoring
  ##############################################################
  pseudo <- pseudomean(Data_cens$X,Data_cens$Delta)
  pseudo_fit <- lm(pseudo ~ Z_pi )
  pseudo_RMST_coef<-pseudo_fit$coefficients
  Pseudo_RMST_mean_tau_t_est <- pseudo_RMST_coef[1]+Z_pi%*%pseudo_RMST_coef[2:(ncol(Z_pi)+1)]
  Pseudo_predicted<-append(Pseudo_predicted,Pseudo_RMST_mean_tau_t_est)
  Pseudo_RMST_diff_indep[j] <- sum(Pseudo_RMST_mean_tau_t_est - Mean_tau_T)/length(Mean_tau_T)
  Pseudo_RMST_diff_abs_indep[j] <- sum(abs(Pseudo_RMST_mean_tau_t_est - Mean_tau_T))/length(Mean_tau_T)
  Pseudo_RMST_MSE_indep[j] <- sum((Pseudo_RMST_mean_tau_t_est - Mean_tau_T)^2)/length(Mean_tau_T)
  
  #estimates of the variance of restricted mean in RMST (when censoring is present)
  RMST_prediction_pseudo <- predict.lm(pseudo_fit,se.fit = TRUE,interval = "confidence")
  restricted_mean_CI_RMST_pseudo <- 0
  for(i in 1:nrow(Z_mu)){
    if(Mean_tau_T[i]>RMST_prediction_pseudo$fit[i,2] & Mean_tau_T[i]<RMST_prediction_pseudo$fit[i,3]){
      restricted_mean_CI_RMST_pseudo <- restricted_mean_CI_RMST_pseudo+1
    }
  }
  Pseudo_ASE_indep<- append(Pseudo_ASE_indep,mean(RMST_prediction_pseudo$se.fit))
  restricted_mean_CI_RMST_pseudo_empirical_indep[j] <- restricted_mean_CI_RMST_pseudo/nsubj
}


bias_coef_no_censoring_result <- rowMeans(data.frame(bias_coef)) 
bias_coef_MI_indep_result <- rowMeans(data.frame(bias_coef_MI_indep)) 
#bias_coef_MI_dep_result <- rowMeans(data.frame(bias_coef_MI)) 
bias_coef_EM_indep_result <- rowMeans(data.frame(bias_coef_EM)) 
#bias_coef_EM_dep_result <- rowMeans(data.frame(bias_coef_EM_1)) 

ase_coef_no_censoring_result <- rowMeans(data.frame(empirical_se)) 
ase_coef_MI_indep_result <- rowMeans(data.frame(se_MI_indep)) 
#ase_coef_MI_dep_result <- rowMeans(data.frame(se_MI)) 
ase_coef_EM_indep_result <- rowMeans(data.frame(se_EM)) 
#ase_coef_EM_dep_result <- rowMeans(data.frame(se_EM_1)) 

esd_coef_no_censoring_result <- rowSds(as.matrix(data.frame(bias_coef)))
esd_coef_MI_indep_result <- rowSds(as.matrix(data.frame(bias_coef_MI_indep)))
#esd_coef_MI_dep_result <- rowSds(as.matrix(data.frame(bias_coef_MI)))
esd_coef_EM_indep_result <- rowSds(as.matrix(data.frame(bias_coef_EM)))
#esd_coef_EM_dep_result <- rowSds(as.matrix(data.frame(bias_coef_EM_1)))

cp_coef_no_censoring_result <- rowMeans(data.frame(cp)) 
cp_coef_MI_indep_result <- rowMeans(data.frame(cp_MI_indep)) 
#cp_coef_MI_dep_result <- rowMeans(data.frame(cp_MI)) 
cp_coef_EM_indep_result <- rowMeans(data.frame(cp_EM)) 
#cp_coef_EM_dep_result <- rowMeans(data.frame(cp_EM_1)) 

RMST_two_part_no_censoring_result <-c(mean(diff),mean(MSE),mean(ASE),mean(restricted_mean_CI_empirical))
RMST_traditional_no_censoring_result <-c(mean(RMST_diff),mean(RMST_MSE),mean(RMST_ASE),mean(restricted_mean_CI_RMST_empirical))
RMST_two_part_indep_censoring_result <-c(mean(diff_MI_indep),mean(MSE_MI_indep), mean(MI_ASE_indep), mean(restricted_mean_CI_MI_empirical_indep))
RMST_traditional_indep_censoring_result <-c(mean(Pseudo_RMST_diff_indep),mean(Pseudo_RMST_MSE_indep),mean(Pseudo_ASE_indep),mean(restricted_mean_CI_RMST_pseudo_empirical_indep))
RMST_EM_indep_censoring_result <-c(mean(diff_EM_indep),mean(MSE_EM_indep), mean(EM_ASE_indep), mean(restricted_mean_CI_EM_empirical_indep))
# RMST_two_part_dep_censoring_result <-c(mean(diff_MI),mean(MSE_MI), mean(MI_ASE), mean(restricted_mean_CI_MI_empirical))
# RMST_traditional_dep_censoring_result <-c(mean(Pseudo_RMST_diff),mean(Pseudo_RMST_MSE),mean(Pseudo_ASE),mean(restricted_mean_CI_RMST_pseudo_empirical))
# RMST_EM_dep_censoring_result <-c(mean(diff_EM_1_indep),mean(MSE_EM_1_indep),mean(EM_1_ASE_indep),mean(restricted_mean_CI_EM_1_empirical_indep))

results_data_table1 <- cbind(c("alpha_0","alpha_1","alpha_2","beta_0","beta_1","beta_2","beta_3"),
                             bias_coef_no_censoring_result,
                             bias_coef_EM_indep_result,
                             bias_coef_MI_indep_result,
                             # bias_coef_EM_dep_result,
                             # bias_coef_MI_dep_result,
                             ase_coef_no_censoring_result,
                             ase_coef_EM_indep_result,
                             ase_coef_MI_indep_result,
                             # ase_coef_EM_dep_result,
                             # ase_coef_MI_dep_result,
                             esd_coef_no_censoring_result,
                             esd_coef_EM_indep_result,
                             esd_coef_MI_indep_result,
                             # esd_coef_EM_dep_result,
                             # esd_coef_MI_dep_result,
                             cp_coef_no_censoring_result,
                             cp_coef_EM_indep_result,
                             cp_coef_MI_indep_result)
# cp_coef_EM_dep_result,
# cp_coef_MI_dep_result )

results_data_table2 <- cbind(RMST_two_part_no_censoring_result,
                             RMST_traditional_no_censoring_result,
                             RMST_two_part_indep_censoring_result,
                             RMST_EM_indep_censoring_result,
                             RMST_traditional_indep_censoring_result)
# RMST_two_part_dep_censoring_result,
# RMST_EM_dep_censoring_result,
# RMST_traditional_dep_censoring_result)












