TCODE<-file.path(Sys.getenv('CROSS_MODALITY_FAST_CODE_ROOT',unset=file.path(Sys.getenv("CANONICAL_PAPER_ROOT"), "workflow/cross_modality/fast_weighted_bivariate")),'treatment')
BASE_ROOT<-Sys.getenv('CROSS_MODALITY_FAST_REFERENCE_ROOT',unset=file.path(Sys.getenv("PROTEINDISEASE_PAPER_RESULTS_ROOT"), "Cross-modality/primary/fast_weighted_bivariate"))
TROOT<-Sys.getenv('CROSS_MODALITY_TREATMENT_OUTPUT_ROOT',unset=paste0(BASE_ROOT,'_with_treatment'))
Sys.setenv(CROSS_MODALITY_FAST_OUTPUT_ROOT=BASE_ROOT)
source(file.path(dirname(TCODE),'jackknife/common.R'))
BASE_JK<-file.path(BASE_ROOT,'participant_jackknife');ROOT<-TROOT;JK_ROOT<-file.path(ROOT,'participant_jackknife')
for(n in c('inputs','geometry','results','weights','fits','logs','figures'))dir.create(file.path(ROOT,n),recursive=TRUE,showWarnings=FALSE)
for(n in c('results','fits','logs','calibrations'))dir.create(file.path(JK_ROOT,n),recursive=TRUE,showWarnings=FALSE)
orth_span<-function(A){A<-as.matrix(A);v<-colSums(A^2);A<-A[,v>max(1,max(v))*1e-14,drop=FALSE];if(!ncol(A))return(matrix(0,nrow(A),0));q<-qr(A,tol=1e-8);if(!q$rank)return(matrix(0,nrow(A),0));qr.Q(q)[,seq_len(q$rank),drop=FALSE]}
project_span<-function(A,Q){if(!ncol(Q))A else A-Q%*%crossprod(Q,A)}
fixed_contribution<-function(Q,Y,residual,ne){(sum(crossprod(Q,Y)[,1]^2)-ncol(Q)*residual)/ne}
expected_bars<-function(){data.table(model=c('protein','snp','icd','metabolomics','treatment',rep('protein_snp',2),rep('protein_icd',2),rep('protein_metabolomics',2),rep('protein_treatment',2),rep('full',5)),component=c('protein','snp','icd','metabolomics','treatment','protein','snp','protein','icd','protein','metabolomics','protein','treatment','protein','snp','icd','metabolomics','treatment'))}
