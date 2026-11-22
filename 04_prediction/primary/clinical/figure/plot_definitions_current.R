H<-read_highlight_diseases()
placeholder<-function(tag,text,xlab="",ylab="") main_panel_tag(ggplot()+annotate("text",0,0,label=text,size=4.1,color="grey40")+xlim(-1,1)+ylim(-1,1)+labs(x=xlab,y=ylab)+main_figure_theme()+theme(panel.grid=element_blank(),axis.text=element_blank(),axis.ticks=element_blank()),tag)
pct1<-label_percent(accuracy=1); pct5<-label_percent(accuracy=5)
frozen_tables <- SRC_DIR
fp <- fread(file.path(frozen_tables,'prediction_vs_PDV.tsv'));setnames(fp,'R2','HYBRID_R2_liab')
fl <- fread(file.path(frozen_tables,'localization.tsv')); hcols <- c('highlight_order','highlight_color','fig5c_role','is_highlight','highlight_label'); for(hd in hcols){if(hd%in%names(fp))fp[,(hd):=NULL];if(hd%in%names(fl))fl[,(hd):=NULL]}; current <- list(L0=fl,P=fp,CZ=data.table(),M=data.table())
L <- current$L0; P <- current$P; CZ <- current$CZ; M <- current$M

# ============================================================
# a. Localization / P50
# ============================================================
if(nrow(L)&&"P50_final"%in%names(L)&&any(is.finite(L$P50_final))) {
  A<-L[is.finite(P50_final)&P50_final>0]; setorder(A,P50_final); A[,disease_rank:=seq_len(.N)]; A<-attach_highlights(A,H)
  if (!"P50_bootstrap_low" %in% names(A)) A[,P50_bootstrap_low:=NA_real_]
  if (!"P50_bootstrap_high" %in% names(A)) A[,P50_bootstrap_high:=NA_real_]
  wA<-if("n_incident"%in%names(A)) A$n_incident else rep(1,nrow(A)); muA<-weighted_mean_safe(A$P50_final,wA)
  pA<-ggplot(A,aes(disease_rank,P50_final))+
    geom_hline(yintercept=muA,linetype="dashed",linewidth=.60,color=MAIN_COLORS[["protein"]])+
    geom_point(data=A[is_highlight == FALSE],size=2.8,alpha=.84,color=MAIN_COLORS[["protein"]])+
    geom_point(data=A[is_highlight == TRUE],aes(color=code),size=2.8,alpha=.98)+
    scale_x_continuous(breaks=NULL)+
    scale_y_log10(breaks=c(5,10,20,50,100,200,500,1000,2000,3000),labels=label_number(accuracy=1,big.mark=","))+
    labs(x="Diseases ranked by localization",y=expression(P[50]*" (proteins)"))+
    main_figure_theme()+theme(plot.margin=margin(7,34,7,7))
  pA<-add_direct_highlight_labels(pA,A,H,"disease_rank","P50_final",label_size=2.8,seed=3301,ring=FALSE)
  pA<-main_panel_tag(pA,"a"); fwrite(A,file.path(TABLE_DIR,"Fig4a_localization.tsv"),sep="\t")
} else pA<-placeholder("a","Full-proteome localization results pending","Diseases",expression(P[50]))

# ============================================================
# c. Prospective prediction versus full-proteome PDV
# ============================================================
if(nrow(P)&&all(c("PDV_0to10","HYBRID_R2_liab")%in%names(P))) {
  BB<-P[is.finite(PDV_0to10)&is.finite(HYBRID_R2_liab),.(code,description,PDV_0to10,R2=HYBRID_R2_liab,method="Full-proteome hybrid")]
  CC<-data.table()
  if(nrow(CZ)&&all(c("PDV_0to10","CZ_R2_liab")%in%names(CZ))) {
    if(!"description"%in%names(CZ)) CZ[,description:=NA_character_]
    CC<-CZ[is.finite(PDV_0to10)&is.finite(CZ_R2_liab),.(code,description,PDV_0to10,R2=CZ_R2_liab,method="CZ sparse score")]
  }
  X<-copy(BB); X[,method:=factor(method,levels=c("Full-proteome hybrid","CZ sparse score"))]; X<-attach_highlights(X,H)
  # Direct disease labels point to the full-proteome predictor only, avoiding duplicate labels where a CZ point also exists.
  X[method!="Full-proteome hybrid",is_highlight:=FALSE]
  # Use the same held-out full-proteome calibration as localization; keep
  # the primary full-sample PDV in a distinct column for provenance.
  X <- merge(X,L[,.(code,full_sample_Vp,heldout_calibration_Vp)],by='code',all.x=TRUE,sort=FALSE)
  stopifnot(nrow(X)==nrow(BB),all(is.finite(X$full_sample_Vp)),all(X$full_sample_Vp>0),all(is.finite(X$heldout_calibration_Vp)),all(X$heldout_calibration_Vp>0))
  X[,PDV_heldout_0to10:=PDV_0to10*heldout_calibration_Vp/full_sample_Vp]
  X[,prediction_recovery_heldout:=R2/PDV_heldout_0to10]
  r1<-safe_cor_test(X$PDV_heldout_0to10,X$R2)
  limmax<-max(c(X$PDV_heldout_0to10,X$R2),na.rm=TRUE); lim<-c(0,max(.01,1.05*limmax))
  ann<-sprintf("Hybrid r = %.2f",r1$r)
  pC<-ggplot(X,aes(PDV_heldout_0to10,R2,shape=method,fill=method))+
    annotate("segment",x=0,y=0,xend=lim[2],yend=lim[2],linetype="22",color=MAIN_COLORS[["reference"]],linewidth=.45)+
    geom_smooth(method="lm",formula=y~x,se=FALSE,color="grey35",linewidth=.6)+
    geom_point(data=X[is_highlight %in% FALSE],size=2.75,alpha=.84,color="white",stroke=.35)+
    geom_point(data=X[is_highlight %in% TRUE],aes(x=PDV_heldout_0to10,y=R2,color=code),inherit.aes=FALSE,shape=16,size=2.75,alpha=1)+
    scale_fill_manual(values=c("Full-proteome hybrid"=MAIN_COLORS[["protein"]],"CZ sparse score"=MAIN_COLORS[["cz"]]))+
    scale_shape_manual(values=c("Full-proteome hybrid"=21,"CZ sparse score"=24))+
    scale_x_continuous(labels=pct1,limits=lim,expand=expansion(mult=c(0,.005)))+
    scale_y_continuous(labels=pct1,limits=lim,expand=expansion(mult=c(0,.005)))+
    coord_cartesian(clip="off")+
    labs(x="PDV\n(averaged across held-out folds)",y=expression("BLUP+FE prediction "*R^2),fill=NULL,shape=NULL)+
    main_figure_theme()+theme(legend.position="none",plot.margin=margin(7,28,7,7))
  prediction_label_nudges<-data.table(code=c('B37','K21','K76','J96','I10','N17','E03','E11'),
    dx_frac=c(.05,-.016,.107,.15,-.118,.155,.017,-.03),
    dy_frac=c(.184,.094,-.137,.042,.14,.101,.129,.112))
  pC<-add_direct_highlight_labels(pC,X,H,"PDV_heldout_0to10","R2",nudge_table=prediction_label_nudges,label_size=2.75,seed=3302,ring=FALSE)
  pC<-pC+theme(legend.position="none"); pC<-main_panel_tag(pC,"b"); fwrite(X,file.path(TABLE_DIR,"Fig4b_prediction_vs_fullK_PDV.tsv"),sep="\t")
  fwrite(data.table(n_diseases=nrow(X),pearson_r=r1$r,pearson_p=r1$p,calibration_above_1=sum(X$PDV_heldout_0to10>1),x_definition='Primary liability PDV times average held-out/full-sample observed protein-component ratio; same calibration as localization',R2_changed=FALSE),file.path(TABLE_DIR,'Fig4b_heldout_calibration_summary.tsv'),sep='\t')
  writeLines('c, Hybrid prediction R2 versus proteomic disease variance averaged across the five held-out folds, using the same full-proteome calibration as the localization analysis. The x coordinate equals the primary full-sample liability-scale PDV multiplied by the ratio of the average held-out to full-sample observed-scale protein component. This expresses that calibration on the same liability scale; it is not the primary full-sample PDV estimate. Prediction R2 is unchanged. All 125 diseases are included, and highlighted disease colors match the other main figures. Dashed line: equality; solid line: unweighted linear regression. Values are not clipped; two calibration estimates exceed 100%. Pearson r and all calculations use unbounded values. The primary full-sample PDV remains in the source table as PDV_0to10; the plotted x variable is PDV_heldout_0to10.',file.path(TABLE_DIR,'Fig4b_legend.txt'))
  ggsave(file.path(FIGURE_DIR,'Fig4b.pdf'),pC,width=5.3,height=4.5,device=cairo_pdf,bg='white')
  ggsave(file.path(FIGURE_DIR,'Fig4b.png'),pC,width=5.3,height=4.5,dpi=300,bg='white')
} else pC<-placeholder("c","Prediction results pending","PDV","Prediction R²")

