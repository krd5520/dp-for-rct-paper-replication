####### Feasibility of the stability-based histogram on the BJS data
# Algorithm 1, Step 3, of the paper: how often does at least one sanitized proportion exceed
# the threshold c? Records the branch taken in each repetition, over a grid of delta and the
# bin parameter theta. Run after global-libraries.R and
# liberia_subset_process_data.R.
#
# Uses a later version of DPrct than the rest of the package, because the threshold is wrong in
# the version used there. It is installed in its own library, so the other programs do not see it.
#
# Environment variables: FEAS_REPS (repetitions, default 10000), FEAS_CORES (default 1)

basepath = rprojroot::find_rstudio_root_file()

################## PARAMETERS ##############################
dprct.fixed.sha="v12232026"#"ae20950c8d2d7b17f8b374bcc11db6a551f9d3f1"
n.reps=as.integer(Sys.getenv("FEAS_REPS","10000"))
n.check=min(100,n.reps) #repetitions per cell also run through DPrct::dp_perturbed_hist()
num.cores=as.integer(Sys.getenv("FEAS_CORES","1"))
seed.offset=20261221 #repetition r uses the seed seed.offset+r in every cell of the grid

#delta is set from public information only: the grid includes 1/n and 1/n^2
delta.grid=c(1e-2,1e-3,1e-4,1e-5,1e-6,1e-7,1e-8,1e-9,1e-10)
theta.grid=c(0.1,0.2,0.3,0.4,0.5,0.6,2/3,0.7,0.8,0.9) #the paper uses 2/3
epsilon.grid=c(0.5,1) #the paper uses 1 (MV Histogram, Hybrid) and 0.5 or 1 (GenModel covariates)

red.sub.covariates=c('age_b','asbhostil_b','drugssellever_b','drinkboozeself_b',
                     'druggrassself_b','harddrugsever_b','steals_b')
sub.covariates=c(red.sub.covariates,'wealth_indexstd_b','school_b','cognitive_score_b')
treat.vars=c("cashassonly","tpassonly","tpcashass")
block.vars=c("tp_strata_alt","cg_strata")

################## DPrct WITH THE CORRECT THRESHOLD ########
fixed.lib=paste0(basepath,"/renv/lib-dprct-",dprct.fixed.sha)
dir.create(fixed.lib,recursive=T,showWarnings=F)
if(!dir.exists(paste0(fixed.lib,"/DPrct"))){
  remotes::install_github(paste0("krd5520/DPrct@",dprct.fixed.sha),lib=fixed.lib,upgrade="never")
}
loadNamespace("DPrct",lib.loc=fixed.lib)
stopifnot(startsWith(packageDescription("DPrct",lib.loc=fixed.lib)$RemoteSha,dprct.fixed.sha),
          startsWith(getNamespaceInfo("DPrct","path"),normalizePath(fixed.lib)))
dp_perturbed_hist=getFromNamespace("dp_perturbed_hist","DPrct")
multivariate_histogram=getFromNamespace("multivariate_histogram","DPrct")

################## DATA ####################################
liberia=readRDS(paste0(basepath,"/data/liberia_replication_data/LiberiaRound5.Rds"))
col.class=attr(liberia,"column.classifications")
liberia=as.data.frame(liberia)
liberia$treatment="control"
for(tvar in treat.vars){liberia$treatment[unlist(liberia[,tvar])==1]=tvar}
response.vars=c('fam_asb_lt',paste0(c('drugssellever','stealnb','disputes_all_z','carryweapon',
                                      'arrested','asbhostilstd','domabuse_z'),"_ltav"))
baseline.full=setdiff(grep("_b$",colnames(liberia),value=T),block.vars)
stopifnot(length(baseline.full)==57) #as in main_liberia_compare_methods.R
covsets=list("Full Baseline"=baseline.full,"Subset"=sub.covariates,"Reduced Subset"=red.sub.covariates)
nobs=nrow(liberia)

# As in the paper: the MV Histogram sanitizes responses, treatment, and covariates together, and
# discretizes only continuous covariates. Hybrid and GenModel sanitize the covariates.
make_histogram=function(covset,method,theta){
  vars=c(covsets[[covset]],block.vars)
  if(method=="MV Histogram"){vars=c(vars,response.vars,"treatment")}
  dta=liberia[,vars]
  cont=intersect(covsets[[covset]],col.class$cont.as.cont)
  is.cat=!(colnames(dta) %in% cont)
  dta[,is.cat]=lapply(dta[,is.cat],function(x)as.factor(as.character(x)))
  dta[,cont]=lapply(dta[,cont,drop=F],as.numeric)
  nbins=ceiling(nobs^theta)
  hist.out=multivariate_histogram(dta,continuous.vars=cont,num.bin=nbins,
                                  continuous.limits=lapply(dta[,cont,drop=F],range,na.rm=T),
                                  which.cont.out=T,levels.out=T)
  list(Freq=hist.out$mv.histogram$Freq,nbins=nbins,ncont=length(cont),
       log10K=sum(log10(sapply(hist.out$levels.list[[1]],length))))
}

################## ONE CELL OF THE GRID ####################
run_cell=function(cell,hists){
  h=hists[[paste(cell$covset,cell$method,cell$theta)]]
  hist.df=data.frame(Freq=h$Freq)
  K=10^h$log10K
  c.count=2*log(2/cell$delta)/cell$epsilon+1 #threshold c times n
  noise.scale=2/cell$epsilon
  info=data.frame(cell,n=nobs,nbins=h$nbins,ncont=h$ncont,log10K=h$log10K,
                  n.observed=length(h$Freq),max.freq=max(h$Freq),c=c.count/nobs,c.count=c.count)
  if(cell$delta<=2/K){
    return(list(summary=cbind(info,share.above=NA,share.fallback=NA,share.nostability=1,
                              mean.n.above=NA,max.n.above=NA,analytic.share.above=NA),runs=NULL))
  }
  runs=t(vapply(seq_len(n.reps),function(r){
    set.seed(seed.offset+r)
    noisy=h$Freq/nobs+VGAM::rlaplace(length(h$Freq),0,scale=noise.scale/nobs)
    n.above=sum(noisy>c.count/nobs)
    if(r<=n.check){ #same noise, same result from DPrct, which returns NaN (0/0) if nothing exceeds c
      set.seed(seed.offset+r)
      out=dp_perturbed_hist(hist.df,epsilon=cell$epsilon,delta=cell$delta,possible.combos=K)
      n.dprct=if(all(is.nan(out$san.prop))) 0L else sum(out$san.prop>0)
      stopifnot(n.dprct==n.above)
    }
    c(n.above=n.above,max.noisy.prop=max(noisy))
  },c(n.above=0,max.noisy.prop=0)))
  p.none=sum(VGAM::plaplace(c.count-h$Freq,0,scale=noise.scale,log.p=T))
  above=runs[,"n.above"]>0
  list(summary=cbind(info,share.above=mean(above),share.fallback=mean(!above),share.nostability=0,
                     mean.n.above=mean(runs[,"n.above"]),max.n.above=max(runs[,"n.above"]),
                     analytic.share.above=-expm1(p.none)),
       #branch taken: "threshold" if n.above>0, otherwise "fallback" (c set to 0)
       runs=list(cell=cell,c=c.count/nobs,seed.offset=seed.offset,
                 n.above=as.integer(runs[,"n.above"]),max.noisy.prop=runs[,"max.noisy.prop"]))
}

################## RUN #####################################
outdir=paste0(basepath,"/output/mvhist_feasibility")
dir.create(outdir,recursive=T,showWarnings=F)
start=proc.time()

grid=expand.grid(delta=delta.grid,theta=theta.grid,epsilon=epsilon.grid,
                 method=c("MV Histogram","Covariates only"),covset=names(covsets),stringsAsFactors=F)
hist.grid=unique(grid[,c("covset","method","theta")])
hists=lapply(seq_len(nrow(hist.grid)),function(i)make_histogram(hist.grid$covset[i],hist.grid$method[i],hist.grid$theta[i]))
names(hists)=paste(hist.grid$covset,hist.grid$method,hist.grid$theta)

results=parallel::mclapply(seq_len(nrow(grid)),function(i)run_cell(grid[i,],hists),
                           mc.cores=num.cores,mc.preschedule=F)
failed=sapply(results,inherits,"try-error")
if(any(failed)) stop("Failed cells: ",sum(failed),"\n",results[[which(failed)[1]]])

feasibility=do.call(rbind,lapply(results,"[[","summary"))
runs=Filter(Negate(is.null),lapply(results,"[[","runs")) #one element per cell, one value per repetition
write.csv(feasibility,paste0(outdir,"/mvhist_feasibility.csv"),row.names=F)
saveRDS(runs,paste0(outdir,"/mvhist_feasibility_runs.Rds"),compress="xz")
save_hist=lapply(hists,function(h)table(count=h$Freq))
saveRDS(save_hist,paste0(outdir,"/mvhist_feasibility_cellcounts.Rds"))

################## FIGURE: FEASIBILITY SURFACE #############
library(ggplot2)
for(m in unique(feasibility$method)){
  plot.df=feasibility[feasibility$method==m,]
  plot.df$covset=factor(plot.df$covset,levels=names(covsets))
  plot.df$theta.lab=factor(sprintf("%.2f",plot.df$theta))
  plot.df$delta.lab=factor(plot.df$delta,levels=sort(delta.grid))
  plot.df$eps.lab=paste("epsilon ==",plot.df$epsilon)
  plot.df$covset.lab=factor(gsub(" ","~",plot.df$covset),levels=gsub(" ","~",names(covsets)))
  p=ggplot(plot.df,aes(theta.lab,delta.lab,fill=share.above))+
    geom_tile(colour="white",linewidth=0.4)+
    geom_text(aes(label=ifelse(share.above>0&share.above<0.005,"<1",round(100*share.above)),
                  colour=share.above>0.5),size=2.4)+
    facet_grid(eps.lab~covset.lab,labeller=label_parsed)+
    scale_fill_gradient("Runs where at least\none proportion\nexceeds c (%)",low="#F7FBFF",high="#08519C",
                        limits=c(0,1),labels=function(x)100*x,na.value="grey80")+
    scale_colour_manual(values=c("FALSE"="black","TRUE"="white"),guide="none")+
    labs(x=expression("Bin parameter "*theta),y=expression(delta))+
    theme_minimal(base_size=10)+theme(panel.grid=element_blank())
  ggsave(paste0(outdir,"/mvhist_feasibility_",gsub(" ","_",tolower(m)),".png"),p,width=10,height=5.5,dpi=300,bg="white")
}
print(paste("Computation time:",round((proc.time()-start)[[3]]),"seconds;",n.reps,"repetitions per cell"))
