####### GenModel: effect of the DPrct option se.normal
# Runs DPrct::dp_synthdata() on simulated data with known parameters (treatment effect 5, residual
# standard deviation 2), with se.normal=FALSE and TRUE, and compares the residual standard deviation
# of the synthetic data with that of the confidential data. Same privacy budget split as in
# functions/sim_compare_method_function.R, with epsilon=1 and delta=0.
#
# Environment variables: CHECK_REPS (default 20), CHECK_CORES (default 1)

basepath = rprojroot::find_rstudio_root_file()
library(DPrct)
n.reps=as.integer(Sys.getenv("CHECK_REPS","20"))
num.cores=as.integer(Sys.getenv("CHECK_CORES","1"))
Sys.setenv(MC_CORES=1); options(mc.cores=1)

nobs=1000; resid.sd=2; true.effect=5
eps=1; mv.prop.budget=0.5; win.y.resvar=0.05; win.y.trcoef=0.15
num.iters=1000 #number of proxies; the simulations use 5000
mod.formula="y~t1+x1+x2+x3+x4"

one_rep=function(rep,se.normal){
  set.seed(rep)
  dta=data.frame(t1=sample(rep(0:1,nobs/2)),x1=rnorm(nobs),x2=runif(nobs,0,0.2),
                 x3=factor(rbinom(nobs,1,0.5)),x4=factor(rbinom(nobs,1,0.3)))
  dta$y=true.effect*dta$t1+0.5*dta$x1+0.3*(dta$x3==1)+rnorm(nobs,0,resid.sd)
  n.x.coefs=ncol(model.matrix(~.,data=dta[,c("t1","x1","x2","x3","x4")]))-1
  budget.props=c(win.y.trcoef,rep((1-win.y.resvar-win.y.trcoef)/n.x.coefs,n.x.coefs),win.y.resvar)

  covariates=synthdata_perturb_mvhist(dta[,c("x1","x2","x3","x4")],epsilon=eps*mv.prop.budget,delta=0,
                                      continuous.vars=c("x1","x2"),bin.param=2/3,add.cont.variation=TRUE,
                                      treatment.colname="treatment",assign.type="complete",with.treatment=TRUE,
                                      within.blocks=FALSE,conditions=c("t1","control"))
  covariates$t1=ifelse(covariates$treatment=="t1",1,0)
  covariates=covariates[,c("t1","x1","x2","x3","x4")]
  out=dp_synthdata(mod.formula,dta,synth.data=covariates,synth.epsilon=NULL,synth.delta=NULL,
                   continuous.vars=c("x1","x2"),bin.param=2/3,assign.type="simple",within.blocks=FALSE,
                   epsilon.list=as.list(eps*(1-mv.prop.budget)*budget.props),
                   delta.list=as.list(0*budget.props),
                   bd.sd.list=c(2^-15,2^15),bd.mean.list=50,alphas.list=0.05,num.iters=num.iters,
                   treatment.var="t1",return.time=TRUE,return.san.summary=FALSE,return.treatment.pvalue=FALSE,
                   return.treatment.CI=FALSE,se.normal=se.normal)
  san=out[[1]]; san$t1=as.numeric(as.character(san$t1))
  conf.fit=lm(as.formula(mod.formula),dta); san.fit=lm(as.formula(mod.formula),san)
  ci=function(fit) coef(summary(fit))["t1",1]+c(-1,1)*qnorm(0.975)*coef(summary(fit))["t1",2]
  data.frame(rep=rep,se.normal=se.normal,conf.resid.sd=summary(conf.fit)$sigma,san.resid.sd=summary(san.fit)$sigma,
             conf.effect=coef(conf.fit)[["t1"]],san.effect=coef(san.fit)[["t1"]],
             abs.err=abs(coef(san.fit)[["t1"]]-true.effect),
             ci.overlap=CI_overlap(ci(conf.fit)[1],ci(conf.fit)[2],ci(san.fit)[1],ci(san.fit)[2]))
}

grid=expand.grid(rep=seq_len(n.reps),se.normal=c(FALSE,TRUE))
results=parallel::mclapply(seq_len(nrow(grid)),function(i)one_rep(grid$rep[i],grid$se.normal[i]),mc.cores=num.cores)
failed=sapply(results,inherits,"try-error")
if(any(failed)) stop("Failed runs: ",sum(failed),"\n",results[[which(failed)[1]]])
results=do.call(rbind,results)

dir.create(paste0(basepath,"/output/checks"),recursive=T,showWarnings=F)
write.csv(results,paste0(basepath,"/output/checks/genmodel_se_normal.csv"),row.names=F)
cat("Medians over",n.reps,"data sets; sd/n =",resid.sd/nobs,", its square root =",sqrt(resid.sd/nobs),"\n")
print(aggregate(cbind(conf.resid.sd,san.resid.sd,abs.err,ci.overlap)~se.normal,results,median),digits=3)
