####### Processing  Liberia Data
basepath = rprojroot::find_rstudio_root_file()
main.start=proc.time()

#renv::install("krd5520/DPrct",verbose=F)

########## Global for Model Variables ############
outputpath=paste0(basepath,"/output")
source(paste0(basepath,"/program/functions/directory_setup.R"))
source(paste0(basepath,"/program/functions/reg_assumptions_function.R"))


dir.set=directory_setup(basepath,outputpath,list("tables","figures","replicate_original_analysis"))

plot.params=list("pt.sz"=4,
                 "ln.sz"=2.5,
                 "bs.sz"=33,
                 "width"=3000,
                 "height"=2500,
                 "ncol"=2)
## To be used to subset replication data

#Replicating Table 2b in Original Paper using AER.do file as reference
# The AER.do and the data STYL_Final.dta file can be found in
# basepath/data/liberia_replication_data/AER.do and
# basepath/data/liberia_replication_data/STYL_Final.dta
# respectively or from the original source:
## Blattman, Christopher, Jamison, Julian C., and Sheridan, Margaret.
### Replication data for: Reducing Crime and Violence: Experimental Evidence from
### Cognitive Behavioral Therapy in Liberia. Nashville, TN: American Economic
### Association [publisher], 2025. Ann Arbor, MI: Inter-university Consortium for
### Political and Social Research [distributor], 2025-12-21. https://doi.org/10.3886/E113056V2

#'base' variable in AER_1.do
baseline.full=c('age_b', 'livepartner_b', 'mpartners_b', 'hhunder15_b', 'famseeoften_b',
                'muslim_b', 'school_b', 'schoolbasin_b', 'literacy_b', 'mathscore_b', 'health_resc_b',
                'disabled_b', 'depression_b', 'distress_b', 'rel_commanders_b', 'faction_b', 'warexper_b',
                'profitsump99avg7d_b', 'wealth_indexstd_b', 'homeless_b', 'slphungry7dx_b', 'savstockp99_b',
                'loan50_b', 'loan300_b', 'illicit7da_zero_b', 'agricul7da_zero_b', 'nonagwage7da_zero_b',
                'allbiz7da_zero_b', 'nonaghigh7da_zero_b', 'agriculeveramt_b', 'nonagbizeveramt_b',
                'nonaghigheveramt_b', 'drugssellever_b', 'drinkboozeself_b', 'druggrassself_b',
                'grassdailyuser_b', 'harddrugsever_b', 'harddrugsdailyuser_b', 'steals_b',
                'stealnb_nonviol_b', 'stealnb_felony_b', 'disputes_all_b', 'asbhostil_b',
                'conscientious_b', 'neurotic_b', 'grit_b', 'rewardresp_b', 'locuscontr_b', 'impulsive_b',
                'selfesteem_b', 'patient_game_real_b', 'inconsistent_game_resc_b', 'risk_game_resc_b',
                'timedecl_b', 'riskdecl_b', 'cognitive_score_b', 'ef_score_b')


#'dvs_t2' in AER_1.do
response.vars=c('fam_asb_lt',paste0(c('drugssellever','stealnb','disputes_all_z','carryweapon',
                'arrested','asbhostilstd','domabuse_z'),"_ltav"))
treat.vars=c("cashassonly","tpassonly","tpcashass") #treatment variables

#'strata' in AER_1.do
block.vars=c("tp_strata_alt","cg_strata") #block variables

#focusing on round==5 (term=lt in AER.do file)
#read in the liberia data
liberia.sub=readRDS(paste(basepath,"data/liberia_replication_data/LiberiaRound5.Rds",sep="/"))
#treatments and covariates enter the regressions as numbers, block variables as factors
liberia.sub[,c(treat.vars,"control",baseline.full)]=
  lapply(liberia.sub[,c(treat.vars,"control",baseline.full)],function(x)as.numeric(as.character(x)))

reg.formula=paste(response.vars,
                  paste(c(treat.vars,baseline.full,block.vars),collapse="+"),sep="~")


sterr.func=function(mod,std.type=sterr.type){
  sqrt(diag(sandwich::vcovHC(mod,type=std.type)))
}


sterr.type="HC1"
liberia.rep.tab=DPrct::ITTtable(data=liberia.sub,
                                families=rep("gaussian",length(reg.formula)),
                                reg.models=reg.formula,
                                treat.vars=treat.vars,
                                control.var = "control",
                                stderr.func = sterr.func,
                                add.pval.stars = TRUE,
                                mult.test.correct=NULL)


#ITT result tables

#adjust pvalues like the analysis of Table 2b by BJS
pvalcol.indic=grepl("Pvalue",colnames(liberia.rep.tab))
liberia.rep.tab[liberia.rep.tab$Response=="fam_asb_lt",pvalcol.indic]=
  liberia.rep.tab[liberia.rep.tab$Response=="fam_asb_lt",pvalcol.indic]*9
liberia.rep.tab[liberia.rep.tab$Response!="fam_asb_lt",pvalcol.indic]=
  liberia.rep.tab[liberia.rep.tab$Response!="fam_asb_lt",pvalcol.indic]*21
for(colidx in which(pvalcol.indic)){
  liberia.rep.tab[,colidx]=pmin(rep(1,sum(pvalcol.indic)),t(unlist(liberia.rep.tab[,colidx])))
}

mod.names=c("Anti-social Behaviors, z-score",
            "Usually Sells Drugs",
            "# of thefts/robberies in past 2 weeks",
            "Disputes and fights in past 2 weeks, z-score",
            "Carries a weapon on body",
            "Arrested in past 2 weeks",
            "Aggressive behaviors, z-score",
            "Verbal/physical abuse of partner, z-score")
liberia.rep.tab$Outcome=mod.names
liberia.rep.tab=liberia.rep.tab[,c("Outcome","ControlMean",
                                   paste0(c("ITT","StdErr","Pvalue"),"_tpassonly"),
                                   paste0(c("ITT","StdErr","Pvalue"),"_cashassonly"),
                                   paste0(c("ITT","StdErr","Pvalue"),"_tpcashass"))]

rep2btab=knitr::kable(liberia.rep.tab,digits=3,
                      col.names=c("Outcome","Control mean",rep(c("ITT","Std. Err","Adj.p-value"),3)),
                      format="latex",booktabs=TRUE)
rep2btab=kableExtra::add_header_above(rep2btab,header=c(" "=2,"Therapy Only"=3,"Cash Only"=3,"Both"=3))

writeLines(rep2btab,paste0(outputpath,"/tables/liberia_replicate2b.tex"))

list.diagnostic.liberia.plots= lapply(seq(1,length(response.vars)),
                                      function(idx)reg_assumptions(data=liberia.sub,
                                                                   reg.formula[idx],
                                                                   response.var=response.vars[idx],
                                                                   pt.sz=plot.params$pt.sz,
                                                                   ln.sz=plot.params$ln.sz,
                                                                   bs.sz=plot.params$bs.sz))
png(paste0(outputpath,"/figures/liberia_replicate_diagnosticFitPlots.png"),
    width=plot.params$width,height=plot.params$height)
print(cowplot::plot_grid(plotlist=list.diagnostic.liberia.plots,
                         ncol=plot.params$ncol))
dev.off()

time.liberia.rep2b.orig=(proc.time()-main.start)[[3]]
save(liberia.rep.tab,rep2btab,reg.formula,liberia.sub,
     list.diagnostic.liberia.plots,time.liberia.rep2b.orig,
     file=paste0(outputpath,"/replicate_original_analysis/liberia_replicate_2banalysis.Rda"))
print(cat("Time to replicate: ", time.liberia.rep2b.orig))
attr(liberia.sub,"liberia_replicate_time")=time.liberia.rep2b.orig

saveRDS(liberia.sub,paste(basepath,"data/liberia_replication_data/LiberiaRound5.Rds",sep="/"))


#liberia.sub$mpartners_b[(liberia.sub$mpartners_b>0)&(liberia.sub$mpartners_b<1)]=1
#fit=lm(reg.formula[1],liberia.sub)

###################################################################################
##### Uncomment the following to investigate how to replicate the analysis #####
###################################################################################
#
#                    #Data from:
# ##Blattman, Christopher, Jamison, Julian C., and Sheridan, Margaret. Replication
# ##data for: Reducing Crime and Violence: Experimental Evidence from Cognitive Behavioral
# ##Therapy in Liberia. Nashville, TN: American Economic Association [publisher], 2025.
# ##Ann Arbor, MI: Inter-university Consortium for Political and Social Research [distributor],
# ##2025-12-21. https://doi.org/10.3886/E113056V2
#
# #Change path below to STYL_Final.dta file from replication download
# liberia.full=haven::read_stata(paste0(basepath,"/data/liberia_replication_data/STYL_Final.dta")
# liberia.full=labelled::remove_attributes(liberia.full,"format.stata")
#
# #'dvs_t2' in AER_1.do
# response.vars=c('fam_asb','drugssellever','stealnb','disputes_all_z','carryweapon','arrested','asbhostilstd','domabuse_z')
#
# y.sub.data=liberia.full[,grepl(paste0(response.stem,collapse="|"),colnames(liberia.full))]
# # Instructions.pdf say "_st" and "_b" are short term and pretreatment values
# sapply(y.sub.data[,grepl("_lt",colnames(y.sub.data))],function(x)attr(x,"label"))
# #fam_asb_lt is the correct choice. The other repsonse variables have "_ltav"
#
# #list all possible response variables for round==5
# response.vars.allltav = c('fam_asb_lt',paste0(response.stem[-1],"_ltav"))
# treat.vars=c("cashassonly","tpassonly","tpcashass") #treatment variables
# ########
#
# ### If not investigating the choices of what variables are continuous and which
# ### are categorical, you can start with "LiberiaRound5.Rda" instead of "STYL_Final.dta"
# ### However, the following code shows how LiberiaRound5.Rda is created by subsetting
# ### and processing STYL_Final.dta.
#
# col.vars=c(response.vars.allltav,
#            treat.vars,block.vars,baseline.full,c("control"))
#
# #line 334 in AER.do shows the regression model to restruct to unfound_wave==0 and round==5 (for long term)
# row.conditions=((liberia.full$round==5)&(liberia.full$unfound_wave==0))
# #subset data
# liberia.sub=liberia.full[row.conditions,col.vars[!duplicated(col.vars)]]
#
#
# covariate.formula=paste(c(baseline.full,block.vars),collapse="+")
#
# #liberia.sub[,colnames(liberia.sub)]=
# #  apply(liberia.sub[,colnames(liberia.sub)],2,
# #        function(x)as.numeric(as.character(x)))
#
# #AER_1.do sets block variables to factors
# liberia.sub[,block.vars]=
#   apply(liberia.sub[,block.vars],2,
#         function(x)as.factor(as.character(x)))
#
# reg.formula=paste(response.vars,
#                   paste(c(treat.vars,baseline.full,block.vars),collapse="+"),sep="~")
#
# #in AER_1.do file the ",r" indicates that robust (sandwich estimator) of variance
# sterr.func=function(mod){
#   sqrt(diag(sandwich::vcovHC(mod)))
# }
#
# try(DPrct::ITTtable(data=liberia.sub,
#          families=rep("gaussian",length(reg.formula)),
#          reg.models=reg.formula,
#          treat.vars=treat.vars,
#          control.var="control",
#          stderr.func=sterr.func,
#          add.pval.stars = FALSE,
#          mult.test.correct=NULL))
#
# #The robust sandwich method does not work. However there are other types of it.
#
# sterr.type="HC0"
# sterr.func=function(mod,std.type=sterr.type){
#   sqrt(diag(sandwich::vcovHC(mod,type=std.type)))
# }
#
# type.list=c("HC0","HC1","HC2","HC3","HC4","HC4m","HC5","const")
# for(sterr.type in type.list){
#     tab=DPrct::ITTtable(data=liberia.sub,
#                    families=rep("gaussian",length(reg.formula)),
#                  reg.models=reg.formula,
#                  treat.vars=treat.vars,
#                  control.var = "control",
#                  stderr.func = sterr.func,
#                  add.pval.stars = FALSE,
#                  mult.test.correct=NULL)
#     if((sum(is.nan(tab$StdErr_cashassonly))==0)&&
#       (sum(abs(round(tab$StdErr_cashassonly,3)-
#              c(0.097,0.030,0.388,0.090,0.035,0.025,0.107,0.113)))<10^(-6))){ #cashonly standard errors in published Table2b from BJS(2017).
#       print(sterr.type)
#         tempdf=tab[,!grepl("Pvalue",colnames(tab))]
#         print(tempdf[,colnames(tempdf)!="nObs"])
#       }
#
#     }
# #### Anaylsis is done with additive block indicators, _ltav response variables,
# ## and robust HC type="HC1" errors.
# ## (Upon further investigation this corresponds to the default robust errors in Stata)
#
#
#
