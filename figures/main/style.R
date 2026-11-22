# Shared disease palette, label placement and file output for Figures 3–6.
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales);library(patchwork)})
read <- function(name) fread(file.path(input_dir,name))
H <- read('highlight_diseases.tsv')
purple <- '#673E97'
pal <- setNames(H$color,H$code)
disease_labels <- setNames(H$label,H$code)
stopifnot(nrow(H)==6L,!anyDuplicated(H$color))
axis_pct <- label_percent(accuracy=1)
base <- theme_classic(base_size=12)+theme(panel.grid.major.y=element_line(color='grey92',linewidth=.3),
  plot.tag=element_text(face='bold',size=17),legend.position='top',legend.text=element_text(size=9),
  plot.margin=margin(8,10,7,8),axis.title=element_text(size=12))
colors <- c(pal,Other=purple,weighted_average='#18202B')
point <- function(d) {
  d[,color_key:=ifelse(code%in%H$code|code=='weighted_average',code,'Other')]
  d
}
make_labels <- function(d,spec) {
  d <- merge(d,as.data.table(spec),by='code',sort=FALSE)
  d[,text:=ifelse(code=='weighted_average','Weighted average',disease_labels[code])]
  stopifnot(!anyNA(d$text))
  d
}
labels_layer <- function(p,d,spec) {
  L <- make_labels(d,spec)
  if(any(L$arrow)) p <- p+geom_segment(data=L[arrow==TRUE],aes(x=lx,y=ly,xend=x,yend=y,color=color_key),
    inherit.aes=FALSE,linewidth=.38,arrow=grid::arrow(length=grid::unit(1.25,'mm')),show.legend=FALSE)
  p+geom_text(data=L,aes(lx,ly,label=text,color=color_key,hjust=align),inherit.aes=FALSE,
      size=3.15,fontface='bold',show.legend=FALSE)+scale_color_manual(values=colors,guide='none')
}
pos <- function(code,lx,ly,align,arrow=FALSE) data.table(code,lx,ly,align,arrow)
dot <- function(d) {
  list(geom_point(data=d[color_key=='Other'],aes(x,y),color=purple,size=2.3,alpha=.7),
       geom_point(data=d[color_key!='Other'],aes(x,y,color=color_key),size=3,shape=16))
}
save <- function(n,p,w,h=4.7) {
  ggsave(file.path(output_dir,paste0('Fig',n,'.pdf')),p,width=w,height=h,bg='white',useDingbats=FALSE)
  ggsave(file.path(output_dir,paste0('Fig',n,'.png')),p,width=w,height=h,bg='white',dpi=250)
}
