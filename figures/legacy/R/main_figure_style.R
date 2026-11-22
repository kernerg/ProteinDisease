# Shared visual conventions for all main manuscript figures.
# Keep modality colors here so a modality never changes color between figures.

MAIN_COLORS <- c(
  protein     = "#6A3D9A",
  metabolomics= "#D89000",
  snp         = "#2E8B57",
  history     = "#C44E52",
  cz          = "#31859B",
  neutral     = "#BEC7CD",
  positive    = "#368675",
  negative    = "#C4776A",
  gain        = "#368675",
  loss        = "#C4776A",
  fit         = "#596770",
  reference   = "#A2A9AE"
)

MAIN_MODALITY_LABELS <- c(
  protein = "Proteins",
  snp = "Common SNPs",
  history = "Disease history",
  metabolomics = "Metabolomics"
)

MAIN_MODALITY_ORDER <- c("protein", "snp", "history", "metabolomics")

# Visual hierarchy for model stages in the multimodal bar plot. Color always
# encodes modality; opacity encodes how much conditioning has been added.
MAIN_MODEL_STAGE_ALPHA <- c(
  marginal = 0.55,
  pairwise = 0.78,
  intermediate = 0.90,
  full = 1.00
)

# Shared typography. Individual panels can override this only when required by
# unusually dense content (for example the PPC heatmap).
MAIN_BASE_SIZE <- 11.7
MAIN_PANEL_TAG_SIZE <- 17

main_disease_label <- function(code, description) {
  code <- as.character(code)
  special <- c(
    E11="T2D", E03="Hypothyroidism", I10="Hypertension",
    J44="COPD", D50="Iron-deficiency anemia", N17="Acute kidney injury",
    N18="Chronic kidney disease", K21="GERD", I95="Hypotension",
    F10="Alcohol-related disorders", I50="Heart failure", J96="Respiratory failure",
    B37="Candidiasis", A41="Sepsis", B34="Viral infection", B96="Bacterial infection",
    G20="Parkinson's disease", H26="Cataract", M16="Hip osteoarthritis",
    K22="Esophageal disorders", K56="Intestinal obstruction", K76="Other diseases of liver", M23="Knee derangement",
    A09="Gastroenteritis"
  )
  d <- as.character(description)
  d <- sub("^Diagnoses - main ICD10:[[:space:]]*", "", d)
  d <- sub("^[A-Z][0-9][0-9][[:space:]:-]+", "", d)
  d <- trimws(d)
  missing <- is.na(d) | !nzchar(d)
  d[missing] <- code[missing]
  mapped <- unname(special[code])
  ifelse(!is.na(mapped), mapped, d)
}

main_figure_theme <- function(base_size=MAIN_BASE_SIZE) {
  ggplot2::theme_classic(base_size=base_size, base_family="sans") +
    ggplot2::theme(
      axis.text=ggplot2::element_text(color="black", size=base_size-0.8),
      axis.title=ggplot2::element_text(size=base_size),
      axis.title.x=ggplot2::element_text(margin=ggplot2::margin(t=6)),
      axis.title.y=ggplot2::element_text(margin=ggplot2::margin(r=6)),
      axis.line=ggplot2::element_line(linewidth=0.4, color="grey25"),
      axis.ticks=ggplot2::element_line(linewidth=0.4, color="grey25"),
      panel.grid.major=ggplot2::element_line(linewidth=0.30,color="grey92"),
      panel.grid.minor=ggplot2::element_blank(),
      legend.title=ggplot2::element_text(size=base_size-0.3),
      legend.text=ggplot2::element_text(size=base_size-0.8),
      legend.key.size=grid::unit(0.42,"cm"),
      legend.spacing.x=grid::unit(0.18,"cm"),
      legend.spacing.y=grid::unit(0.10,"cm"),
      plot.title=ggplot2::element_blank(),
      plot.subtitle=ggplot2::element_blank(),
      plot.tag=ggplot2::element_text(face="bold",size=MAIN_PANEL_TAG_SIZE,color="black"),
      plot.tag.position=c(0,1),
      plot.margin=ggplot2::margin(6,7,6,7)
    )
}

main_panel_tag <- function(p, tag) {
  p + ggplot2::labs(tag=tag) +
    ggplot2::theme(
      plot.tag=ggplot2::element_text(face="bold", size=MAIN_PANEL_TAG_SIZE, color="black"),
      plot.tag.position=c(0,1)
    )
}
