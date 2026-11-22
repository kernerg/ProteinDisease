suppressPackageStartupMessages({library(data.table); library(ggplot2);library(scales)})
save_grid <- function(file,plots,nrow=1,width=10,height=4.2) {
  pdf(file.path(out,file),width,height,useDingbats=FALSE)
  grid::grid.newpage()
  cols <- ceiling(length(plots)/nrow)
  grid::pushViewport(grid::viewport(layout=grid::grid.layout(nrow,cols)))
  for (i in seq_along(plots)) print(plots[[i]],vp=grid::viewport(layout.pos.row=(i-1)%/%cols+1,layout.pos.col=(i-1)%%cols+1))
  grid::popViewport()
  invisible(dev.off())
}
theme <- theme_classic(base_size=11)+theme(plot.title=element_text(size=11,face='bold'),legend.position='top',legend.text=element_text(size=9))
purple <- '#604087'
pct <- scale_y_continuous(labels=label_percent())
