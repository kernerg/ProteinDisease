#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE);if(length(a)<3)stop('Usage: pilot.R CONFIG plan|check|run|collect TAG [CODES]')
config<-normalizePath(a[1]);action<-a[2];tag<-a[3]
stopifnot(grepl('^[A-Za-z0-9_-]+$',tag))
e<-new.env(parent=baseenv());sys.source(config,e);cfg<-as.list(e);package<-dirname(config)
scriptdir<-file.path(package,'workflow/prediction/hybrid_pilot')
sources<-file.path(package,c('core/model/lowrank_multivariate_reml.R','workflow/prediction/prediction_engine.R','workflow/prediction/bivariate_prediction_engine.R'))
for(f in sources)source(f)
source(file.path(scriptdir,'hybrid_engine.R'))
root<-file.path(cfg$RESULTS_ROOT,'Prediction/secondary/hybrid_pilot',tag)
planfile<-file.path(root,'plan.rds');codes<-a[-seq_len(3)]
paths<-function(code)c(input=file.path(cfg$PREDICTION_BIVARIATE_PRIMARY_ROOT,'model_inputs',code,'full_k00.rds'),pred=file.path(cfg$PREDICTION_BIVARIATE_PRIMARY_ROOT,'fits',code,'full_k00/crossfit_predictions.tsv.gz'),summary=file.path(cfg$PREDICTION_BIVARIATE_PRIMARY_ROOT,'fits',code,'full_k00/summary.tsv'))
codehash<-function()tools::md5sum(c(config,sources,file.path(scriptdir,c('hybrid_engine.R','pilot.R'))))
if(action=='plan'){
 if(file.exists(planfile)||dir.exists(root))stop('Tag already exists; choose a new tag')
 if(!length(codes))codes<-c('E03','N40','E11','I10','D50','K29')
 stopifnot(!anyDuplicated(codes),all(grepl('^[A-Z][0-9]{2}$',codes)))
 for(code in codes)if(!all(file.exists(paths(code))))stop('Missing primary inputs: ',code)
 plan<-list(codes=codes,grid=c(0L,1L,2L,5L,10L),maxit=if(is.null(cfg$PREDICTION_BIVARIATE_MAXIT))1000L else cfg$PREDICTION_BIVARIATE_MAXIT,hash=codehash(),created=as.character(Sys.time()))
 dir.create(root,recursive=TRUE);saveRDS(plan,planfile)
 fwrite(data.table(code=codes),file.path(root,'planned_diseases.tsv'),sep='\t')
 writeLines(c('0-10 years only; existing population, covariates, five folds and kernel denominator.', 'Grid: 0,1,2,5,10. Rank individual proteins by training partial R2 conditional on covariates.', 'Four inner folds within each outer training set. Maximize pooled inner partial R2; ties use smaller k.', 'Primary endpoint: paired delta liability R2; recovery uses the existing primary PDV.', 'Incident-case weights fixed within the planned panel. Bootstrap is conditional evaluation uncertainty only.'),file.path(root,'protocol.txt'))
 cat('Created plan:',root,'\n');quit(save='no')
}
plan<-readRDS(planfile);if(!identical(plan$hash,codehash()))stop('Code/config changed since plan; create a new tag')
if(action=='check'){
 for(code in plan$codes){p<-paths(code);stopifnot(all(file.exists(p)));s<-fread(p['summary']);stopifnot(nrow(s)==1,s$status=='ok');cat(code,'primary ready\n')}
 quit(save='no')
}
if(action=='run'){
 stopifnot(length(codes)==1,codes%in%plan$codes);code<-codes;out<-file.path(root,code);dir.create(out,showWarnings=FALSE)
 lock<-file.path(out,'.lock');if(!dir.create(lock,showWarnings=FALSE))stop('Run locked. Check for an active job before removing a stale .lock directory.')
 # Explicit try/finally releases the lock on ordinary errors; killed jobs leave a protective lock.
 tryCatch({
 p<-paths(code);obj<-readRDS(p['input']);s<-fread(p['summary']);stopifnot(nrow(s)==1,s$status=='ok',obj$framework=='bivariate_cumulative_C0_C10',obj$k==0,obj$mode=='full')
 fingerprint<-tools::md5sum(c(p,obj$input_files$canonical_X));fp<-file.path(out,'fingerprint.rds')
 if(file.exists(fp)){if(!identical(readRDS(fp),fingerprint))stop('Inputs changed; use a new tag')}else saveRDS(fingerprint,fp)
 if(file.exists(file.path(out,'COMPLETE')))stop('Already complete; do not overwrite')
 X0<-readRDS(obj$input_files$canonical_X);X<-X0[obj$canonical_row_index,obj$protein_column_index,drop=FALSE];rm(X0)
 stopifnot(identical(as.character(rownames(X)),as.character(obj$eid)),identical(colnames(X),obj$protein_names),all(is.finite(X)))
 Y<-obj$Y_cumulative;C<-obj$C;fold<-obj$fold;y<-Y[,2]-Y[,1];fs<-sort(unique(fold));grid<-plan$grid
 stopifnot(length(fs)==5,!anyNA(fold),all(grid<ncol(X)),!anyDuplicated(obj$eid),all(y%in%c(0,1)),all(is.finite(C)))
 old<-fread(p['pred']);stopifnot(!anyDuplicated(old$eid));j<-match(as.character(obj$eid),as.character(old$eid));stopifnot(!anyNA(j),nrow(old)==length(j),all(old$fold[j]==fold),all(old$y_incident[j]==y))
 cache<-file.path(out,'cache');dir.create(cache,showWarnings=FALSE);ranks<-new.env();diagnostics<-list()
 getfit<-function(trainfolds,k){
  key<-paste(sort(trainfolds),collapse='_');tr<-which(fold%in%trainfolds);f<-file.path(cache,paste0(key,'_k',k,'.rds'))
  if(file.exists(f))return(readRDS(f))
  if(!exists(key,ranks,inherits=FALSE))assign(key,rank_proteins_partial_r2(Y[tr,,drop=FALSE],X[tr,,drop=FALSE],C[tr,,drop=FALSE]),ranks)
  t<-proc.time()[3];z<-tryCatch(fit_top_protein_hybrid(Y[tr,,drop=FALSE],X[tr,,drop=FALSE],C[tr,,drop=FALSE],k,obj$kernel_denominator,plan$maxit,get(key,ranks)),error=function(e)list(error=conditionMessage(e)))
  z$elapsed_seconds<-unname(proc.time()[3]-t);saveRDS(z,paste0(f,'.tmp'));file.rename(paste0(f,'.tmp'),f);z
 }
 score<-function(z,idx){if(!is.null(z$error))stop(z$error);predict_top_protein_hybrid(z,X[idx,,drop=FALSE])}
 pred<-matrix(NA_real_,length(y),2,dimnames=list(NULL,c('vanilla','hybrid')))
 for(f in fs){te<-which(fold==f);pred[te,1]<-score(getfit(setdiff(fs,f),0L),te)}
 err<-max(abs(pred[,1]-old$score_incident[j]));tol<-1e-6*max(1,max(abs(old$score_incident[j])))
 z<-compute_partial_r2(y,pred[,1],C);stopifnot(is.finite(err),err<=tol,is.finite(z$r),abs(z$r-s$score_partial_r)<1e-6,abs(z$r2-s$R2_obs_predictor)<1e-6)
 mult<-s$liability_multiplier_bivariate;pdv<-s$PDV_observed_bivariate
 stopifnot(is.finite(mult),mult>0,is.finite(pdv),pdv>0,abs(z$r2*mult-s$R2_liab_predictor_bivariate)<1e-6)
 fwrite(data.table(max_absolute_score_difference=err,tolerance=tol,baseline_partial_r=z$r,baseline_R2=z$r2),file.path(out,'baseline_audit.tsv'),sep='\t')
 choices<-list();validation<-list()
 for(f in fs){
  message(code,': outer fold ',f);tr<-which(fold!=f);te<-which(fold==f);inner<-matrix(NA_real_,length(y),length(grid))
  for(v in setdiff(fs,f))for(h in seq_along(grid)){
   fit<-getfit(setdiff(fs,c(f,v)),grid[h]);va<-which(fold==v);ok<-is.null(fit$error)
   if(ok)inner[va,h]<-score(fit,va)
   diagnostics[[length(diagnostics)+1]]<-data.table(outer_fold=f,inner_fold=v,k=grid[h],fit_ok=ok,error=if(ok)''else fit$error,elapsed_seconds=fit$elapsed_seconds)
  }
  r2<-vapply(seq_along(grid),function(h)if(all(is.finite(inner[tr,h])))compute_partial_r2(y[tr],inner[tr,h],C[tr,,drop=FALSE])$r2 else NA_real_,numeric(1))
  stopifnot(is.finite(r2[1]));valid<-which(is.finite(r2));h<-valid[order(-r2[valid],grid[valid])][1];k<-grid[h]
  fit<-getfit(setdiff(fs,f),k);pred[te,2]<-score(fit,te)
  choices[[length(choices)+1]]<-data.table(outer_fold=f,selected_k=k,selected_proteins=paste(colnames(X)[fit$selected],collapse=';'))
  validation[[length(validation)+1]]<-data.table(outer_fold=f,k=grid,inner_R2=r2)
  fwrite(rbindlist(choices),file.path(out,'choices.tsv'),sep='\t');fwrite(rbindlist(validation),file.path(out,'inner_validation.tsv'),sep='\t');fwrite(rbindlist(diagnostics),file.path(out,'diagnostics.tsv'),sep='\t')
 }
 stopifnot(all(is.finite(pred)))
 saveRDS(list(eid=obj$eid,C=C,y=y,pred=pred,mult=mult,pdv=pdv),file.path(out,'PRIVATE_predictions.rds'))
 summary<-rbindlist(lapply(colnames(pred),function(m){z<-compute_partial_r2(y,pred[,m],C);data.table(code=code,method=m,n=z$n,n_cases=z$n_cases,partial_r=z$r,R2_liability=z$r2*mult,recovery=z$r2/pdv,negative_direction=z$r<0,recovery_over_one=z$r2/pdv>1)}))
 fwrite(summary,file.path(out,'summary.tsv'),sep='\t');capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'));writeLines('complete',file.path(out,'COMPLETE'))
 },finally=unlink(lock,recursive=TRUE))
 quit(save='no')
}
if(action=='collect'){
 available<-vapply(plan$codes,function(code)file.exists(file.path(root,code,'COMPLETE')),logical(1))
 fwrite(data.table(code=plan$codes,complete=available),file.path(root,'availability.tsv'),sep='\t')
 if(!all(available))stop('Planned panel incomplete. See availability.tsv; no pooled result produced.')
 ds<-lapply(plan$codes,function(code)readRDS(file.path(root,code,'PRIVATE_predictions.rds')))
 for(d in ds)stopifnot(identical(d$eid,ds[[1]]$eid),identical(d$C,ds[[1]]$C))
 C<-ds[[1]]$C;q<-ncol(C);nd<-length(ds);weights<-vapply(ds,function(d)sum(d$y),numeric(1));weights<-weights/sum(weights)
 Z<-do.call(cbind,lapply(ds,function(d)cbind(d$y,d$pred)));A<-cbind(C,Z);n<-nrow(A)
 metrics<-function(w){G<-crossprod(A*sqrt(w));S<-G[-seq_len(q),-seq_len(q),drop=FALSE]-G[-seq_len(q),seq_len(q),drop=FALSE]%*%solve(G[seq_len(q),seq_len(q),drop=FALSE],G[seq_len(q),-seq_len(q),drop=FALSE]);ans<-numeric()
  for(i in seq_len(nd)){b<-(i-1)*3;rr<-S[b+1,b+c(2,3)]^2/(S[b+1,b+1]*diag(S)[b+c(2,3)]);ans<-c(ans,rr*ds[[i]]$mult,rr/ds[[i]]$pdv,(rr[2]-rr[1])*c(ds[[i]]$mult,1/ds[[i]]$pdv))}
  M<-matrix(ans,ncol=6,byrow=TRUE);c(ans,colSums(M*weights))}
 point<-metrics(rep(1,n));set.seed(41010);B<-500L
 boot<-replicate(B,tryCatch(metrics(tabulate(sample.int(n,n,replace=TRUE),nbins=n)),error=function(e)rep(NA_real_,length(point))))
 if(any(!is.finite(boot)))stop('Bootstrap had degenerate resamples; inspect panel before inference')
 namesmetric<-c('baseline_R2_liability','hybrid_R2_liability','baseline_recovery','hybrid_recovery','delta_R2_liability','delta_recovery')
 result<-data.table(code=rep(c(plan$codes,'INCIDENT_WEIGHTED_MEAN'),each=6),metric=rep(namesmetric,nd+1),estimate=point,SE=apply(boot,1,sd),CI_lower=apply(boot,1,quantile,.025),CI_upper=apply(boot,1,quantile,.975),bootstrap_replicates=B,uncertainty='paired participant bootstrap of fixed OOF scores; covariates refitted; fixed incident weights and PDV; excludes training/selection and PDV uncertainty; no hypothesis test')
 fwrite(result,file.path(root,'paired_comparison.tsv'),sep='\t');cat('Collected:',file.path(root,'paired_comparison.tsv'),'\n');quit(save='no')
}
stop('Unknown action')
