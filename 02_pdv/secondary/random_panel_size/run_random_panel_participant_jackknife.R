#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE);stopifnot(length(a)>=2);source(a[1]);P<-PACKAGE_ROOT
for(n in c('lowrank_multivariate_reml.R','unbounded_lowrank_reml.R'))source(file.path(P,'core/model',n))
root<-file.path(Sys.getenv('PD_RUN_ROOT'),'02_pdv/secondary/random_panel_size')
cache<-file.path(Sys.getenv('PD_RUN_ROOT'),'shared/intermediates/random_panel_size')
base<-file.path(INTERMEDIATE_DATA_ROOT,'pdv/bivariate_unbounded_lowrank_reml_group_jackknife/50groups_seed20261007')
atomic<-function(x,p){tmp<-paste0(p,'.tmp.',Sys.getpid());saveRDS(x,tmp,compress=FALSE);stopifnot(file.rename(tmp,p))}
if(a[2]=='prepare'){
 for(n in c('collect_random_panel_participant_jackknife.R','check_random_panel_jackknife_pilot.R'))invisible(parse(file=file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'02_pdv/secondary/random_panel_size',n)))
 dir.create(root,recursive=TRUE,showWarnings=FALSE);dir.create(cache,recursive=TRUE,showWarnings=FALSE)
 if(file.exists(file.path(cache,'PREPARED')))quit(save='no')
 f<-readRDS(file.path(base,'frozen.rds'));cal<-readRDS(file.path(base,'calibration_v2/inputs.rds'))
 mroot<-file.path(INTERMEDIATE_DATA_ROOT,'secondary/random_protein_panels');m<-fread(file.path(mroot,'panel_manifest.tsv'));members<-fread(file.path(mroot,'panel_membership.tsv'))
 m<-m[panel_id!='full'];stopifnot(nrow(m)==15,all(table(m$size)==5))
 X0<-readRDS(file.path(INPUT_BUILD_ROOT,'01_canonical_proteome/X_normalized_unresidualized.rds'));idx<-match(as.character(f$eid),rownames(X0));stopifnot(!anyNA(idx));X<-X0[idx,,drop=FALSE];rm(X0)
 C<-f$C;codes<-f$codes;Y<-do.call(cbind,lapply(codes,function(cc)cal$Y[[cc]][,c('C0','C10'),drop=FALSE]));colnames(Y)<-as.vector(rbind(paste0(codes,'_C0'),paste0(codes,'_C10')))
 stopifnot(nrow(X)==f$N,nrow(Y)==f$N,all(is.finite(X)),all(is.finite(Y)))
 design<-rbindlist(lapply(seq_len(nrow(m)),function(k){id<-m$panel_id[k];sel<-members[panel_id==id][order(draw_order)]$protein;j<-match(sel,colnames(X));stopifnot(!anyNA(j),length(j)==m$size[k]);data.table(panel_id=id,protein=sel,column=j,draw_order=seq_along(j))}))
 full<-list(XX=crossprod(X),XC=crossprod(X,C),CC=crossprod(C),CY=crossprod(C,Y),XY=crossprod(X,Y),YY=crossprod(Y))
 raw<-full$XX-full$XC%*%solve(full$CC,t(full$XC));norms<-setNames(vapply(m$panel_id,function(id){j<-design[panel_id==id,column];sum(diag(raw)[j])/length(j)/(f$N-ncol(C))},0.),m$panel_id)
 stopifnot(all(norms>0))
 atomic(list(X=X,C=C,Y=Y,codes=codes,eid=f$eid,group=f$group,N=f$N,full=full,panels=m,members=design,norms=norms),file.path(cache,'frozen.rds'))
 fwrite(m,file.path(root,'panel_manifest.tsv'),sep='\t');fwrite(design,file.path(root,'panel_membership.tsv'),sep='\t');fwrite(data.table(eid=f$eid,delete_group=f$group),file.path(root,'participant_groups.tsv'),sep='\t')
 writeLines(c('15 frozen SourceData random panels: five draws at each of 1500/2000/2500 proteins.','Full-panel reference reuses fresh primary shared-group replicates; no full-panel fits are recomputed.','Protein normalization and per-panel full-cohort kernel normalization frozen across deletions.','Same 50 participant groups, traits, retained weights and liability-scale registry as primary PDV.','Cached geometry is separate from historical PSD panel geometry; no legacy result inputs.'),file.path(root,'provenance.txt'))
 fwrite(data.table(path=c(file.path(mroot,'panel_manifest.tsv'),file.path(mroot,'panel_membership.tsv'),file.path(P,'core/model/unbounded_lowrank_reml.R')),md5=as.character(tools::md5sum(c(file.path(mroot,'panel_manifest.tsv'),file.path(mroot,'panel_membership.tsv'),file.path(P,'core/model/unbounded_lowrank_reml.R'))))),file.path(root,'source_hashes.tsv'),sep='\t');writeLines('complete',file.path(cache,'PREPARED'));quit(save='no')
}
id<-as.integer(a[3]);stopifnot(id%in%0:50);gf<-file.path(cache,sprintf('delete_%02d.rds',id))
if(a[2]=='geometry'){
 if(file.exists(gf))quit(save='no')
 f<-readRDS(file.path(cache,'frozen.rds'));F<-f$full;gone<-which(f$group==id);if(id==0)gone<-integer()
 if(length(gone)){X<-f$X[gone,,drop=FALSE];C<-f$C[gone,,drop=FALSE];Y<-f$Y[gone,,drop=FALSE];F$XX<-F$XX-crossprod(X);F$XC<-F$XC-crossprod(X,C);F$CC<-F$CC-crossprod(C);F$CY<-F$CY-crossprod(C,Y);F$XY<-F$XY-crossprod(X,Y);F$YY<-F$YY-crossprod(Y)}
 G<-F$XX-F$XC%*%solve(F$CC,t(F$XC));GY<-F$XY-F$XC%*%solve(F$CC,F$CY);YY<-F$YY-t(F$CY)%*%solve(F$CC,F$CY);YY<-(YY+t(YY))/2
 keep<-if(id==0)rep(TRUE,f$N)else f$group!=id;ne<-sum(keep)-ncol(f$C);counts<-colSums(f$Y[keep,seq(2,ncol(f$Y),2),drop=FALSE]-f$Y[keep,seq(1,ncol(f$Y),2),drop=FALSE]);names(counts)<-f$codes
 panels<-list()
 for(pid in f$panels$panel_id){j<-f$members[panel_id==pid,column];GG<-(G[j,j,drop=FALSE]+t(G[j,j,drop=FALSE]))/2;ee<-eigen(GG,symmetric=TRUE);ok<-ee$values>max(ee$values)*(if(exists('EIGEN_TOLERANCE'))EIGEN_TOLERANCE else 1e-10);stopifnot(sum(pmax(ee$values[!ok],0))/sum(pmax(ee$values,0))<1e-9)
  Z<-crossprod(ee$vectors[,ok,drop=FALSE],GY[j,,drop=FALSE]);Z<-sweep(Z,1,sqrt(ee$values[ok]),'/');lam<-ee$values[ok]/(length(j)*f$norms[pid]);stopifnot(all(lam>0),ne>=length(lam))
  panels[[pid]]<-list(Z=Z,lambda=lam,n_perp=ne-length(lam),n_eff=ne,protein_count=length(j),kernel_trace=sum(lam)/ne)
 }
 atomic(list(replicate=id,panels=panels,Ycross=YY,codes=f$codes,n_incident=counts,N=sum(keep)),gf);quit(save='no')
}
stopifnot(a[2]=='fit');g<-readRDS(gf);reg<-fread(file.path(Sys.getenv('PD_SOURCE_ROOT'),'intermediate/secondary/random_protein_panels/scale_registry.tsv'))[replicate==id & interval==PRIMARY_INTERVAL];m<-fread(file.path(root,'panel_manifest.tsv'))
codes<-if(length(a)>3)a[4]else g$codes
od<-file.path(root,sprintf('delete_%02d',id));dir.create(od,recursive=TRUE,showWarnings=FALSE)
for(cc in codes){i<-match(cc,g$codes);stopifnot(!is.na(i));jj<-c(2*i-1,2*i);ss<-reg[code==cc];stopifnot(nrow(ss)==3,all(ss$scale_valid))
 for(pid in names(g$panels)){dest<-file.path(od,paste0(pid,'_',cc,'.tsv'));if(file.exists(dest))next
  sp<-g$panels[[pid]];Z<-sp$Z[,jj,drop=FALSE];YP<-g$Ycross[jj,jj,drop=FALSE]-crossprod(Z);YP<-(YP+t(YP))/2;colnames(Z)<-c('C0','C10');dimnames(YP)<-list(c('C0','C10'),c('C0','C10'))
  meta<-list(code=cc,model_type='bivariate',traits=c('C0','C10'),mode='full',k=0L,n=g$N,n_eff=sp$n_eff,kernel_trace_remainder=sp$kernel_trace)
  input<-list(Z=Z,Yperp=YP,lambda=sp$lambda,n_perp=sp$n_perp,A_removed=matrix(numeric(0),length(sp$lambda),0L),Q_fixed=matrix(numeric(0),length(sp$lambda),0L),metadata=meta)
  rr<-tryCatch({fit<-fit_bivariate_unbounded_lowrank_reml(input,maxit=4000L);stopifnot(isTRUE(fit$fit$fit_ok));S<-fit$fit$Sigma_P;E<-fit$fit$Sigma_E;vp<-sp$kernel_trace*S[1,1];ve<-E[1,1];stopifnot(vp+ve>0)
   ss[,.(replicate=id,panel_id=pid,code=cc,liability_model,estimate=scale*vp/(vp+ve),observed_PDV=vp/(vp+ve),n_incident=as.numeric(g$n_incident[cc]),N=g$N,protein_count=sp$protein_count,kernel_trace=sp$kernel_trace,fit_ok=TRUE,error='',convergence=fit$fit$convergence,nll=fit$fit$nll)]
  },error=function(e)ss[,.(replicate=id,panel_id=pid,code=cc,liability_model,estimate=NA_real_,n_incident=as.numeric(g$n_incident[cc]),N=g$N,protein_count=sp$protein_count,fit_ok=FALSE,error=conditionMessage(e))])
  fwrite(rr,dest,sep='\t');if(!all(rr$fit_ok))message('Panel fit failed and retained: ',pid,' ',cc,' deletion ',id,'; see ',dest)
 }
}
