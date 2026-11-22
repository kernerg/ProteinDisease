#!/usr/bin/env Rscript
# Reproduce the figure AND supplementary table from the bundled aggregate inputs.
# Usage: Rscript render_medication_network.R [input_directory] [output_directory]
# R >= 4.0; only non-base dependency: ragg (install.packages('ragg')).
# No participant data, SSH connection or model refits are needed for rendering.
args<-commandArgs(TRUE)
script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
here<-dirname(normalizePath(script))
indir<-if(length(args)>=1)normalizePath(args[1])else here
outdir<-if(length(args)>=2)args[2]else here
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
if(!requireNamespace('ragg',quietly=TRUE))stop("Install ragg: install.packages('ragg')")
readtab<-function(name)read.delim(file.path(indir,name),check.names=FALSE,stringsAsFactors=FALSE)
pred<-readtab('group_fixed_prediction.tsv');pdv<-readtab('heldout_PDV_source.tsv');ann<-readtab('disease_annotations.tsv')
stopifnot(nrow(pred)==12,!anyDuplicated(pred$code),!anyDuplicated(pdv$code),!anyDuplicated(ann$code))
tab<-merge(merge(pred,pdv,by='code'),ann,by='code')
order_codes<-c('B37','K20','K21','K22','K30','K31','K44','D50','K92','M75','E11','N18')
tab<-tab[match(order_codes,tab$code),];stopifnot(!anyNA(tab$code),all(tab$PDV_heldout_0to10>0))
stopifnot(max(abs(tab$R2_liability-tab$R2_observed*tab$liability_multiplier))<1e-10)
tab$protein_group<-ifelse(tab$code=='E11','GDF15',ifelse(tab$code=='N18','REN','CHGA + GAST'))
tab$function_group<-ifelse(tab$code=='E11','Metabolic stress response',ifelse(tab$code=='N18','Renin-angiotensin regulation','Gastric acid regulation'))
tab$recovery_fraction_heldout<-tab$R2_liability/tab$PDV_heldout_0to10
tab$group_R2_percent<-100*tab$R2_liability
tab$heldout_PDV_percent<-100*tab$PDV_heldout_0to10
tab$PDV_recovered_percent<-100*tab$recovery_fraction_heldout
# Alternative denominator is explicitly labelled as sensitivity, not primary.
tab$recovery_fraction_full_sample_sensitivity<-tab$R2_liability/tab$PDV_0to10
tab$denominator_definition<-'Mean full-proteome PDV across five held-out folds, as in Fig4c'
tab$leading_protein_rank_each_fold<-'1;1;1;1;1'
tab$group_definition<-'Gastric group contains CHGA+GAST jointly; both are not assumed to occupy ranks 1 and 2 for every disease'
tab$uncertainty<-'Point estimates; no uncertainty interval estimated for these group-only R2 or recovery ratios'
width_factor<-40/max(tab$R2_liability)
tab$link_width<-width_factor*tab$R2_liability
keep<-c('code','disease','leading_protein','protein_group','function_group','n','n_cases',
        'partial_r','R2_observed','liability_multiplier','R2_liability','PDV_heldout_0to10',
        'recovery_fraction_heldout','leading_protein_rank_each_fold','group_definition','group_R2_percent','heldout_PDV_percent','PDV_recovered_percent',
        'PDV_0to10','recovery_fraction_full_sample_sensitivity','link_width','denominator_definition','uncertainty')
tab<-tab[,keep]
write.csv(tab,file.path(outdir,'SuppTable_medication_protein_groups.csv'),row.names=FALSE,na='')
write.table(tab,file.path(outdir,'SuppTable_medication_protein_groups.tsv'),sep='\t',row.names=FALSE,quote=FALSE,na='')

# Shared geometry for raster (grid/ragg) and editable SVG: virtual pixels.
W<-1840;H<-900;svg<-character()
esc<-function(x){x<-gsub('&','&amp;',x,fixed=TRUE);x<-gsub('<','&lt;',x,fixed=TRUE);gsub('>','&gt;',x,fixed=TRUE)}
add<-function(x)svg<<-c(svg,x)
txt<-function(x,y,label,size=23,col='#202630',bold=FALSE,anchor='middle'){
 add(sprintf('<text x="%s" y="%s" text-anchor="%s" dominant-baseline="middle" font-family="Arial,Helvetica,sans-serif" font-size="%s" font-weight="%s" fill="%s">%s</text>',x,y,anchor,size,if(bold)700 else 400,col,esc(label)))
 grid::grid.text(label,x=grid::unit(x/W,'npc'),y=grid::unit(1-y/H,'npc'),just=if(anchor=='start')'left'else if(anchor=='end')'right'else 'centre',gp=grid::gpar(fontfamily='Arial',fontsize=size*.75,fontface=if(bold)'bold'else 'plain',col=col))
}
rect<-function(x,y,w,h,fill,col='none',radius=14,lwd=1.4){
 add(sprintf('<rect x="%s" y="%s" width="%s" height="%s" rx="%s" fill="%s" stroke="%s" stroke-width="%s"/>',x,y,w,h,radius,fill,col,lwd))
 grid::grid.roundrect(x=grid::unit((x+w/2)/W,'npc'),y=grid::unit(1-(y+h/2)/H,'npc'),width=grid::unit(w/W,'npc'),height=grid::unit(h/H,'npc'),r=grid::unit(radius*.75,'points'),gp=grid::gpar(fill=fill,col=if(col=='none')NA else col,lwd=lwd))
}
circle<-function(x,y,r,col){
 add(sprintf('<circle cx="%s" cy="%s" r="%s" fill="%s"/>',x,y,r,col))
 grid::grid.circle(x=grid::unit(x/W,'npc'),y=grid::unit(1-y/H,'npc'),r=grid::unit(r*.75,'points'),gp=grid::gpar(fill=col,col=NA))
}
stroke<-function(x,y,col,width){
 add(sprintf('<polyline points="%s" fill="none" stroke="%s" stroke-width="%.6f" stroke-linejoin="round"/>',paste(sprintf('%.3f,%.3f',x,y),collapse=' '),col,width))
 # Fill a constant-width ribbon to avoid device-dependent stroke joins.
 ii<-seq_along(x);left<-pmax(1L,ii-1L);right<-pmin(length(x),ii+1L)
 dx<-x[right]-x[left];dy<-y[right]-y[left]
 ll<-sqrt(dx^2+dy^2);nx<--dy/ll*width/2;ny<-dx/ll*width/2
 grid::grid.polygon(x=grid::unit(c(x+nx,rev(x-nx))/W,'npc'),y=grid::unit(1-c(y+ny,rev(y-ny))/H,'npc'),gp=grid::gpar(fill=col,col=NA))
}
bezier<-function(y,ty,col,width,endpoint=1250){
 t<-seq(0,1,length.out=151);u<-1-t
 x<-u^3*800+3*u^2*t*990+3*u*t^2*1030+t^3*endpoint
 yy<-u^3*y+3*u^2*t*y+3*u*t^2*ty+t^3*ty
 stroke(x,yy,col,width)
}
purple<-'#6B4196';blue<-'#397EAD';teal<-'#25806E'
names_short<-c(B37='Candidiasis',K20='Oesophagitis',K21='Gastro-oesophageal reflux',K22='Other oesophageal diseases',K30='Dyspepsia',K31='Other stomach / duodenal disease',K44='Diaphragmatic hernia',D50='Iron deficiency anaemia',K92='Other digestive-system diseases',M75='Shoulder lesions',E11='Type 2 diabetes',N18='Chronic kidney disease')
ys<-c(130,177,224,271,318,365,412,483,530,577,690,797)
ragg::agg_png(file.path(outdir,'Medication_protein_groups.png'),width=W*2,height=H*2,res=192,background='white')
grid::grid.newpage()
add(sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%s" height="%s" viewBox="0 0 %s %s">',W,H,W,H));add('<rect width="100%" height="100%" fill="white"/>')
if(Sys.getenv('FIG4_PANEL_MODE')=='1')txt(8,27,'b',34,bold=TRUE,anchor='start')else txt(40,27,'Prediction recovery by medication-compatible protein groups',28,bold=TRUE,anchor='start')
txt(40,75,'Disease',24,bold=TRUE,anchor='start');txt(585,75,'Group R²',22,bold=TRUE);txt(720,64,'PDV',21,bold=TRUE);txt(720,87,'recovered',21,bold=TRUE)
txt(1480,75,'Protein function',24,bold=TRUE)
rect(1195,105,610,520,'#FBF9FD','#E5DEED',24)
rect(1195,645,610,90,'#F8FBFD','#DCE7EF',24)
rect(1195,752,610,90,'#F7FBFA','#D9E9E5',24)
txt(1510,145,'Gastric acid regulation',26,purple,TRUE)
for(i in seq_len(nrow(tab))){
 r<-tab[i,];p<-r$leading_protein;y<-ys[i];col<-if(r$code=='E11')blue else if(r$code=='N18')teal else purple
 ty<-if(r$code=='E11')690 else if(r$code=='N18')797 else 370
 bezier(y,ty,col,r$link_width,if(r$code%in%c("E11","N18"))1255 else 1250)
 rect(40,y-20,760,40,'white',col)
 txt(58,y,names_short[r$code],21,anchor='start')
 txt(585,y,sprintf('%.2f%%',r$group_R2_percent),22,col,TRUE)
 txt(720,y,sprintf('%.1f%%',r$PDV_recovered_percent),22,col,TRUE)
}
circle(1300,370,50,purple);txt(1300,355,'CHGA',24,'white',TRUE);txt(1300,388,'+ GAST',22,'white',TRUE)
txt(1550,350,'Chromogranin A + gastrin',22,purple,TRUE);txt(1550,390,'Joint two-protein group',20,'#77618b')
circle(1300,690,45,blue);txt(1300,690,'GDF15',27,'white',TRUE)
txt(1580,690,'Metabolic stress response',23,blue,TRUE)
circle(1300,797,45,teal);txt(1300,797,'REN',28,'white',TRUE)
txt(1580,797,'Renin–angiotensin regulation',22,teal,TRUE)
txt(40,865,'Link width proportional to group R²',23,bold=TRUE,anchor='start')
for(i in 1:3){x<-c(640,900,1180)[i];v<-c(.01,.05,.1)[i];stroke(c(x,x+85),c(865,865),'#858d98',width_factor*v);txt(x+105,865,sprintf('%.0f%%',v*100),22,'#515966',anchor='start')}
dev.off();add('</svg>');writeLines(svg,file.path(outdir,'Medication_protein_groups.svg'))
caption<-paste('Each disease is connected to CHGA+GAST, GDF15 or REN. The invariant leading individual protein and its rank in each fold are provided in the supplementary table.',
 'Group R² is five-fold held-out, covariate-adjusted group-only prediction R² transformed using the frozen primary fixed-effect-aware multiplier.',
 'PDV recovered is group R² divided by the mean full-proteome PDV from the five held-out folds, matching the denominator convention of Fig. 4c.',
 'Link widths are proportional to group R², not the recovery ratio or total PDV. These metrics quantify prediction recovery, not variance causally attributable to medication.',
 'PDV estimates and ratios are unbounded and are not clipped in the table. No uncertainty intervals are included.',
 'Only candidiasis and K31 have CHGA and GAST in ranks 1 and 2 in every fold; one member of the gastric group is rank 1 for each of its ten diseases. The pair is fitted jointly as a functionally defined group, not because both universally lead.',
 'No across-disease average is computed. A future aggregate must use a ratio of matched weighted means, not an average of these ratios.',
 'The full-sample-denominator ratio is provided only as an explicitly labelled sensitivity column in the supplementary table.')
writeLines(caption,file.path(outdir,'figure_legend.txt'))
writeLines(capture.output(sessionInfo()),file.path(outdir,'R_sessionInfo.txt'))
message('Created PNG, SVG, supplementary CSV/TSV, legend and session information in ',normalizePath(outdir))
