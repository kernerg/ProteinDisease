# Shared plotting conventions for the supplementary figures.
# All inputs are saved aggregate estimates. These scripts never fit a model.
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales);library(patchwork)})
purple <- '#6A3D9A'
clinical_colour <- '#7C878E'
comparison_colour <- '#2B8C85'
figure_theme <- theme_classic(base_size=12) + theme(
  panel.grid.major=element_line(colour='grey94',linewidth=.25),
  strip.background=element_blank(),strip.text=element_text(face='bold'),
  legend.position='bottom',legend.title=element_blank(),
  plot.margin=margin(8,12,8,8),plot.tag=element_text(face='bold',size=17))
figure_paths <- function(section) {
  args <- commandArgs(trailingOnly=TRUE)
  if(length(args)!=2L) stop('Supply the aggregate source_data directory and output directory.')
  list(input=file.path(normalizePath(args[1]),section),output=args[2])
}
read_input <- function(paths,name) {
  path <- file.path(paths$input,name)
  if(!file.exists(path))stop('Missing saved aggregate input: ',path)
  fread(path)
}
percent_x <- function(accuracy=1) scale_x_continuous(labels=label_percent(accuracy=accuracy))
percent_y <- function(accuracy=1) scale_y_continuous(labels=label_percent(accuracy=accuracy))
identity_scatter <- function(data,x,y,xlab,ylab) {
  ggplot(data,aes(.data[[x]],.data[[y]])) +
    geom_abline(slope=1,intercept=0,linetype=2,colour='grey60') +
    geom_point(colour=purple,size=1.8,alpha=.75) + percent_x()+percent_y()+
    labs(x=xlab,y=ylab)+figure_theme
}
# Save vector PDFs for submission and PNGs for convenient insertion into Word.
# Panel letters are assigned only here, after the final panel order is known.
save_figure <- function(paths,number,stem,plots,ncol=2,width=12,height=9,heights=NULL,tag_levels='a') {
  dir.create(paths$output,recursive=TRUE,showWarnings=FALSE)
  figure <- wrap_plots(plots,ncol=ncol,heights=heights) + plot_annotation(tag_levels=tag_levels)
  file <- file.path(paths$output,sprintf('SuppFig%02d_%s',number,stem))
  pdf_device <- if(Sys.info()[['sysname']]=='Darwin') {
    function(filename,width,height,...) grDevices::quartz(type='pdf',file=filename,width=width,height=height)
  } else grDevices::cairo_pdf
  ggsave(paste0(file,'.pdf'),figure,width=width,height=height,device=pdf_device,bg='white')
  ggsave(paste0(file,'.png'),figure,width=width,height=height,dpi=180,bg='white')
  message('Saved ',basename(file))
}
jackknife_se <- function(values) {
  stopifnot(length(values)==50L,all(is.finite(values)))
  sqrt(49/50*sum((values-mean(values))^2))
}
