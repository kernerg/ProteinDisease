# Shared disease-highlighting helpers.
# All explicit disease labels/colors in main figures should come from the
# single configuration file reference_inputs/highlight_diseases.tsv.

suppressPackageStartupMessages(library(data.table))

empty_highlight_table <- function() data.table(
  order=integer(), code=character(), label=character(), color=character(),
  fig5c_role=character(), note=character()
)

read_highlight_diseases <- function(path = HIGHLIGHT_DISEASE_FILE, max_n = 8L) {
  if (!file.exists(path)) return(empty_highlight_table())
  H <- fread(path, na.strings=c("", "NA"))
  need <- c("order","code","label","color","fig5c_role","note")
  for (nm in setdiff(need,names(H))) H[, (nm) := NA_character_]
  H[, code := trimws(as.character(code))]
  H <- H[grepl("^[A-Z][0-9]{2}$", code)]
  if (!nrow(H)) return(empty_highlight_table())
  H[, order := suppressWarnings(as.integer(order))]
  H[!is.finite(order), order := seq_len(.N)[!is.finite(order)]]
  setorder(H, order)
  if (anyDuplicated(H$code)) stop("Duplicate code in highlight disease file: ", path)
  if (nrow(H) > max_n) stop("Highlight file contains ", nrow(H), " diseases; maximum is ", max_n)
  if (any(is.na(H$color) | !grepl("^#[0-9A-Fa-f]{6}$", H$color))) {
    stop("Every configured highlight disease must have a six-digit hex color in ", path)
  }
  if (anyDuplicated(H$color)) warning("Highlight disease colors are not unique", call.=FALSE)
  H[, label := trimws(as.character(label))]
  H[is.na(label) | !nzchar(label), label := code]
  H[, fig5c_role := trimws(as.character(fig5c_role))]
  H
}

attach_highlights <- function(D, H, code_col="code", description_col="description") {
  D <- as.data.table(copy(D))
  if (!code_col %in% names(D)) stop("Missing code column: ", code_col)
  D[, .join_code := as.character(get(code_col))]
  if (!nrow(H)) {
    D[, `:=`(is_highlight=FALSE, highlight_order=NA_integer_,
             highlight_label=NA_character_, highlight_color=NA_character_,
             fig5c_role=NA_character_)]
    D[, .join_code := NULL]
    return(D)
  }
  HH <- H[,.(.join_code=code, highlight_order=order,
             configured_label=label, highlight_color=color, fig5c_role)]
  D <- merge(D,HH,by=".join_code",all.x=TRUE,sort=FALSE)
  D[, is_highlight := is.finite(highlight_order)]
  if (description_col %in% names(D)) {
    auto <- main_disease_label(D[[code_col]], D[[description_col]])
  } else {
    auto <- as.character(D[[code_col]])
  }
  D[, highlight_label := fifelse(is_highlight & !is.na(configured_label) & nzchar(configured_label),
                                 configured_label,
                                 fifelse(is_highlight, auto, NA_character_))]
  D[, configured_label := NULL]
  D[, .join_code := NULL]
  D
}

highlight_color_values <- function(H) {
  if (!nrow(H)) return(character())
  setNames(H$color, H$code)
}

highlight_label_values <- function(H) {
  if (!nrow(H)) return(character())
  setNames(H$label, H$code)
}

# Add direct disease labels to a scatter/rank plot. Highlighted diseases are
# identified by color in the plot itself rather than through a disease legend.
# Labels are connected to their points by leader arrows and repelled into open
# plot space. Optional nudge_table columns: code, dx_frac, dy_frac, where the
# offsets are fractions of the observed x/y data ranges.
add_direct_highlight_labels <- function(p, D, H, xvar, yvar,
                                        nudge_table=NULL,
                                        label_size=3.0,
                                        point_size=4.2,
                                        seed=20260929L,
                                        ring=TRUE) {
  D <- as.data.table(copy(D))
  if (!nrow(D) || !nrow(H) || !"is_highlight" %in% names(D)) return(p)
  lab <- D[is_highlight %in% TRUE]
  if (!nrow(lab) || !all(c(xvar,yvar) %in% names(lab))) return(p)
  lab <- lab[is.finite(as.numeric(get(xvar))) & is.finite(as.numeric(get(yvar)))]
  if (!nrow(lab)) return(p)
  if (!"highlight_label" %in% names(lab)) lab[,highlight_label:=as.character(code)]

  xr <- range(as.numeric(D[[xvar]])[is.finite(as.numeric(D[[xvar]]))],na.rm=TRUE)
  yr <- range(as.numeric(D[[yvar]])[is.finite(as.numeric(D[[yvar]]))],na.rm=TRUE)
  xs <- diff(xr); ys <- diff(yr)
  if (!is.finite(xs) || xs<=0) xs <- 1
  if (!is.finite(ys) || ys<=0) ys <- 1
  lab[,`:=`(.nudge_x=0,.nudge_y=0)]
  if (!is.null(nudge_table) && nrow(nudge_table)) {
    N <- as.data.table(copy(nudge_table))
    if (all(c("code","dx_frac","dy_frac") %in% names(N))) {
      lab <- merge(lab,N[,.(code,dx_frac,dy_frac)],by="code",all.x=TRUE,sort=FALSE)
      lab[!is.finite(dx_frac),dx_frac:=0]
      lab[!is.finite(dy_frac),dy_frac:=0]
      lab[,`:=`(.nudge_x=dx_frac*xs,.nudge_y=dy_frac*ys)]
    }
  }

  if (ring) {
    p <- p + ggplot2::geom_point(
      data=lab,
      ggplot2::aes_string(x=xvar,y=yvar,color="code"),
      shape=1,size=point_size,stroke=1.05,
      inherit.aes=FALSE,show.legend=FALSE
    )
  }
  p +
    ggrepel::geom_text_repel(
      data=lab,
      ggplot2::aes_string(x=xvar,y=yvar,label="highlight_label",color="code"),
      seed=seed,size=label_size,fontface="bold",
      nudge_x=lab$.nudge_x,nudge_y=lab$.nudge_y,
      box.padding=.42,point.padding=.48,
      min.segment.length=0,segment.size=.30,segment.alpha=.82,
      arrow=grid::arrow(length=grid::unit(.012,"npc"),type="closed"),
      force=2.0,force_pull=.04,max.time=4,max.iter=30000,max.overlaps=Inf,
      inherit.aes=FALSE,show.legend=FALSE
    ) +
    ggplot2::scale_color_manual(
      values=highlight_color_values(H),breaks=H$code,drop=FALSE,guide="none"
    )
}
