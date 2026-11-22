CODE<-Sys.getenv('CROSS_MODALITY_FAST_CODE_ROOT',unset=file.path(Sys.getenv("CANONICAL_PAPER_ROOT"), "workflow/cross_modality/fast_weighted_bivariate"))
source(file.path(CODE,'common.R'))
JK_CODE<-file.path(CODE,'jackknife');JK_ROOT<-file.path(ROOT,'participant_jackknife')
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'), '05_cross_modality/secondary/binary_validation/simulation_functions.R'))
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'), '05_cross_modality/secondary/binary_validation/liability_scales.R'))
# An equivalent feature-factor draw, with common random numbers across deletions.
# Full-cohort feature columns and participant random-number rows stay aligned;
# deletion-specific spectral rotations cannot introduce fresh trace noise.
sample_working<-function(g,w,s){
 E0<-matrix(rnorm(g$N_full*2*s),g$N_full,2*s)[g$keep,,drop=FALSE];P0<-matrix(rnorm(ncol(g$FP)*2*s),ncol(g$FP),2*s);D0<-matrix(rnorm(ncol(g$FD)*2*s),ncol(g$FD),2*s)
 root<-function(S){e<-eigen((S+t(S))/2,symmetric=TRUE);e$vectors%*%(sqrt(pmax(e$values,0))*t(e$vectors))}
 add<-function(Z,S,F=NULL){L<-root(S);x<-Z[,seq_len(s),drop=FALSE];y<-Z[,s+seq_len(s),drop=FALSE];if(!is.null(F)){x<-F%*%x;y<-F%*%y};list(x*L[1,1]+y*L[1,2],x*L[2,1]+y*L[2,2])}
 e<-add(E0,w$E);p<-add(P0,w$SP,g$FP);d<-add(D0,w$SD,g$FD);weight_apply(g,w,e[[1]]+p[[1]]+d[[1]],e[[2]]+p[[2]]+d[[2]])
}
specF<-function(F){e<-eigen(crossprod(F),symmetric=TRUE);ii<-which(e$values>max(e$values)*1e-10);l<-e$values[ii];list(U=F%*%sweep(e$vectors[,ii,drop=FALSE],2,sqrt(l),'/'),lambda=l)}
