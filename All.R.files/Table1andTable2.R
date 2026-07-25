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

source('All.R.files/simulation.results.file.R')
write.csv(results_data_table1[-nrow(results_data_table1),],file = "Results/Table_1_results_100_setting1.csv")
write.csv(results_data_table2,file = "Results/Table_2_results_100_setting1.csv")


#number of subjects
nsubj<-500

source('All.R.files/simulation.results.file.R')
write.csv(results_data_table1[-nrow(results_data_table1),],file = "Results/Table_1_results_500_setting1test.csv")
write.csv(results_data_table2,file = "Results/Table_2_results_500_setting1test.csv")

#number of subjects
nsubj<-1000

source('All.R.files/simulation.results.file.R')
write.csv(results_data_table1[-nrow(results_data_table1),],file = "Results/Table_1_results_1000_setting1.csv")
write.csv(results_data_table2,file = "Results/Table_2_results_1000_setting1.csv")

#number of subjects
nsubj<-1500

source('All.R.files/simulation.results.file.R')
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

source('All.R.files/simulation.results.file.R')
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

source('All.R.files/adjusted.covariates.R')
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

source('All.R.files/paseado.obs.tau.R')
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

source('All.R.files/paseado.obs.tau.R')
#write.csv(results_data_table1[-nrow(results_data_table1),],file = "Table_1_results_500_setting1_20_tau.csv")
write.csv(results_data_table2,file = "Results/Table_2_results_500_setting1_20_tau.csv")

###############################
#Assume Weibull distribution ofr T and censoring time
###############################
#number of subjects
nsubj<-500

source('All.R.files/censoring.distt.code.R')
write.csv(results_data_table2,file = "Results/Table_2_results_500_setting1_weibull_indep.csv")
