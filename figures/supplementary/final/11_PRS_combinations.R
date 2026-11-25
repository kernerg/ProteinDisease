#!/usr/bin/env Rscript
# Read the saved inputs, assemble the named panels, then save the figure.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'common.R'))

paths <- figure_paths('s11')
clinical <- read_input(paths,'disease_results.tsv')
residual <- read_input(paths,'residual_disease_results.tsv')
stopifnot(all(grepl('^Clinical_',clinical$method)),all(residual$method%in%c('PRS_Hybrid','PRS_Sparse')))
x <- rbindlist(list(clinical,residual),use.names=TRUE,fill=TRUE)
scatter <- function(prefix,total=FALSE){
 z <- x[method%in%paste0(prefix,c('Sparse','Hybrid'))]
 z[,score:=ifelse(grepl('Hybrid$',method),'BLUP+FE','CZ')]
 z <- dcast(z,code~score,value.var='R2_liability');stopifnot(nrow(z)==5)
 identity_scatter(z,'CZ','BLUP+FE',if(total)'Clinical + PRS + CZ: total-liability r²' else 'PRS + CZ: residual-liability r²',if(total)'Clinical + PRS + BLUP+FE: total-liability r²' else 'PRS + BLUP+FE: residual-liability r²')+geom_text(aes(label=code),nudge_y=.012,size=3)
}
a <- scatter('PRS_');b <- scatter('Clinical_PRS_',TRUE)
# c: Include clinical+PRS alone as the reference, on the SAME total scale.
w <- read_input(paths,'weighted_summary.tsv')
w[,score:=factor(method,levels=c('Clinical_PRS','Clinical_PRS_Sparse','Clinical_PRS_Hybrid'),labels=c('Clinical + PRS','+ CZ','+ BLUP+FE'))]
c <- ggplot(w,aes(score,estimate))+geom_point(colour=purple,size=3)+geom_errorbar(aes(ymin=estimate-1.96*se,ymax=estimate+1.96*se),width=.12)+percent_y()+labs(x=NULL,y='Weighted total-liability prediction r²')+figure_theme
save_figure(paths,11,'PRS_combinations',list(a,b,c),height=8.5)
