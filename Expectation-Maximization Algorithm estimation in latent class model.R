###############################################################################
#   Script for Expectation-Maximization Algorithm estimation in latent class model
#   Khanh Le 15 May 2025
#   Yanchep data
#   3 Alternatives
#   6 Attributes
#   5 Choice occasion per individual
###############################################################################

# Preliminaries
rm(list = ls(all = TRUE))             # Clear workspace
Sys.setenv(LANG = "en")               # Set language
setwd("~/data analysis for projects /Yanchep data")# Set working directory             

# Loading R packages
library(apollo)                       
### Initialise code
apollo_initialise()

### Set core controls
apollo_control = list(
  modelName  ="Latent Yanchep",
  modelDescr ="MNL_3Alt_6Att_5Choice2",
  indivID    ="id",
  nCores = 9,
  noValidation = TRUE,
  noDiagnostics = TRUE
)
# ################################################################# #
#### LOAD DATA AND APPLY TRANSFORMATIONS                     ####
# ################################################################# #

database <- read.csv(file="yanchepwidedummy.csv",
                     header = TRUE)
head(database)

# ################################################################# #
#### DEFINE MODEL PARAMETERS                                     ####
# ################################################################# #
###Parameters to be estimated and their starting values
apollo_beta = c(# Class 1
  asc_1_1               =  0.01 ,
  asc_2_1              =  0.01 ,
  asc_3_1              =  0.01 ,
  b_costw_1          =  -0.01 ,
  b_sbw_1            =  0.01 ,
  b_ylw_1            =  0.01 ,
  b_tnrw_1           =  0.01 ,
  b_ba_average_1     =  0.01 ,
  b_ba_good_1        =  0.01 ,
  b_fac_present_1    =  0.01 ,
  # Class 2
  
  asc_1_2               =  0.0 ,
  asc_2_2               =  0.0 ,
  asc_3_2               =  0.0 ,
  b_costw_2          =  0.0 ,
  b_sbw_2            =  0.0 ,
  b_ylw_2            =  0.0 ,
  b_tnrw_2           =  0.0 ,
  b_ba_average_2     =  0.0 ,
  b_ba_good_2        =  0.0 ,
  b_fac_present_2    =  0.0 ,
  # Class membership parameters
  s_1     = 0,
  s_2     = 0)
###Fixed parameters: should be in quotes 
apollo_fixed = c("s_1", "asc_1_1", "asc_1_2")

###Grouping latent class parameters
apollo_lcPars = function(apollo_beta, apollo_inputs){
  lcpars = list()
  lcpars[["b_costw"]] = list(b_costw_1, b_costw_2)
  lcpars[["b_sbw"]] = list(b_sbw_1, b_sbw_2)
  lcpars[["b_ylw"]]  = list(b_ylw_1, b_ylw_2)
  lcpars[["b_tnrw"]]  = list(b_tnrw_1, b_tnrw_2)
  lcpars[["b_ba_average"]]  = list(b_ba_average_1, b_ba_average_2)
  lcpars[["b_ba_good"]]  = list(b_ba_good_1, b_ba_good_2)
  lcpars[["b_fac_present"]]  = list(b_fac_present_1, b_fac_present_2)
  lcpars[["asc_1"]] = list(asc_1_1, asc_1_2)
  lcpars[["asc_2"]] = list(asc_2_1, asc_2_2)
  lcpars[["asc_3"]] = list(asc_3_1, asc_3_2)
  ###Class membership probabilities based on s_1, s_2: use of MNL formula
  V=list()
  V[["class_1"]] = s_1
  V[["class_2"]] = s_2
  
  classAlloc_settings = list(
    classes      = c(class_1=1, class_2=2), 
    utilities    = V
  )
  
  lcpars[["pi_values"]] = apollo_classAlloc(classAlloc_settings)
  
  return(lcpars)
}

###Search the user work space for all necessary input 
apollo_inputs = apollo_validateInputs()
###Probability function
apollo_probabilities=function(apollo_beta, apollo_inputs, functionality="estimate"){
  
  ###Attaches parameters and data so that variables can be referred by name
  apollo_attach(apollo_beta, apollo_inputs)
  on.exit(apollo_detach(apollo_beta, apollo_inputs))
  ### Create list of probabilities P
  P = list()
  
  ### Define settings for MNL model component that are generic across classes
  mnl_settings = list(
    alternatives = c(alt1=1, alt2=2, alt3=3),
    avail        = list(alt1=1, alt2=1, alt3=1),
    choiceVar    = choicew
  )
  ### Loop over classes
  for(s in 1:length(pi_values)){
    ### Compute class-specific utilities
    V=list()
    V[['alt1']]  = asc_1[[s]] + b_costw[[s]] * costw1 + b_sbw[[s]] * sbw1 + 
      b_ylw[[s]] * ylw1 + b_tnrw[[s]] * tnrw1 + b_ba_average[[s]] * ba_average1 + 
      b_ba_good[[s]] *ba_good1+ b_fac_present[[s]]* fac_present1
    
    V[['alt2']]  = asc_2[[s]] + b_costw[[s]] * costw2 + b_sbw[[s]] * sbw2 + 
      b_ylw[[s]] * ylw2 + b_tnrw[[s]] * tnrw2 + b_ba_average[[s]] * ba_average2 + 
      b_ba_good[[s]] *ba_good2+ b_fac_present[[s]]* fac_present2
    
    V[['alt3']]  = asc_3[[s]] + b_costw[[s]] * costw3 + b_sbw[[s]] * sbw3 + 
      b_ylw[[s]] * ylw3 + b_tnrw[[s]] * tnrw3 + b_ba_average[[s]] * ba_average3 +
      b_ba_good[[s]] *ba_good3+ b_fac_present[[s]]* fac_present3
    
    ### MNL setting
    
    mnl_settings$utilities     = V
    mnl_settings$componentName = paste0("Class_",s)
    
    ### Compute within-class choice probabilities using MNL model
    P[[paste0("Class_",s)]] = apollo_mnl(mnl_settings, functionality)
    
    ### Take product across observation for same individual
    P[[paste0("Class_",s)]] = apollo_panelProd(P[[paste0("Class_",s)]], apollo_inputs ,functionality)
    
  }
  ### Compute latent class model probabilities
  lc_settings  = list(inClassProb = P, classProb=pi_values)
  P[["model"]] = apollo_lc(lc_settings, apollo_inputs, functionality)
  
  ### Prepare and return outputs of function
  P = apollo_prepareProb(P, apollo_inputs, functionality)
  return(P)
}

# ################################################################# #
#### MODEL ESTIMATION                                            ####
# ################################################################# #

### Using bgw method to estimate standard errors 
model = apollo_estimate(apollo_beta, 
                        apollo_fixed, 
                        apollo_probabilities, 
                        apollo_inputs,
                        estimate_settings = list(
                          writeIter = FALSE,
                          silent =    FALSE,
                          iterMax = 500, 
                          estimationRoutine = "bgw")
                        )


### Estimate model
model=apollo_lcEM(apollo_beta, 
                  apollo_fixed, 
                  apollo_probabilities, 
                  apollo_inputs, 
                  lcEM_settings = list(EMmaxIterations=500))

### Show output in screen
apollo_modelOutput(model,modelOutput_settings=list(printPVal=TRUE))






