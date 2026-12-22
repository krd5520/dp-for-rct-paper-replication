# Write output/liberia_utility.csv, the input of fig07_08_heatmaps.R, from the results
# of program/liberia_compare_methods_covariate_sets.R. Run from the repository root.
suppressPackageStartupMessages(library(dplyr))
source("user_defined_variables.R")
load(paste0("output/liberia/liberia_ITT_compare_methods_data_",liberia.file.suffix,".Rda"))

method.labels=c("Confidential"="Confidential","DP-Mb Same Privacy"="GenM-1",
                "DP-Mb_Eps2_Del0"="GenM-2","DP-Mb_Eps9_Del0"="GenM-9",
                "Hybrid"="Hybrid","MV Histogram"="MV Histogram")
covset.labels=c("Full Baseline"="Full Baseline Covariates","Subset"="Subset of Covariates",
                "Reduced Subset"="Reduced Subset of Covariates")
treatment.labels=c("cashassonly"="Cash Only","tpassonly"="Therapy Only","tpcashass"="Both Therapy and Cash")
stopifnot(all(full.comparison$data %in% names(method.labels)),
          all(full.comparison$Sim %in% names(covset.labels)))

long=full.comparison%>%
  mutate(covset=covset.labels[Sim],response=as.character(ModelName),method=method.labels[as.character(data)])%>%
  select(covset,response,method,
         all_of(paste0(rep(c("ci.overlap_","ITT_"),each=3),names(treatment.labels))))%>%
  tidyr::pivot_longer(cols=-c(covset,response,method),
                      names_to=c("measure","treatment"),names_sep="_",values_to="vals")%>%
  tidyr::pivot_wider(names_from=measure,values_from=vals)

conf=long%>%filter(method=="Confidential")%>%select(covset,response,treatment,conf_ITT=ITT)
utility=long%>%filter(method!="Confidential")%>%
  left_join(conf,by=c("covset","response","treatment"))%>%
  mutate(absdiff=abs(ITT-conf_ITT),treatment=treatment.labels[treatment])%>%
  select(covset,treatment,response,method,ci_overlap=ci.overlap,absdiff)
write.csv(utility,file="output/liberia_utility.csv",row.names=FALSE)
