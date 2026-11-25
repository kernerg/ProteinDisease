#!/usr/bin/env Rscript
# Annotate recomputed PPC GWAS leads using the frozen published-reference release.
# No live API call is needed; GWAS statistics are always read from generated results.
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
stopifnot(length(a) %in% c(1L,2L))
e <- new.env(parent=baseenv())
sys.source(normalizePath(a[1]),e)
cfg <- as.list(e)
model <- if(length(a)==2L)a[2]else'no_covariates'
stopifnot(model %in% c('no_covariates','full_non_disease_covariates'))
OUT <- file.path(cfg$ANNEX_PPC_GWAS_ROOT,model)
P_THRESHOLD <- cfg$ANNEX_PPC_GWAS_P_THRESHOLD
LOCUS_WINDOW <- cfg$ANNEX_PPC_GWAS_LOCUS_WINDOW
all_hits <- list()
all_loci <- list()

for (ppc in 1:10) {

  message("Processing PPC", ppc)

  f <- file.path(
    OUT,
    paste0(
      "PPC", ppc,
      ".all_chr.glm.linear.tsv.gz"
    )
  )

  if (!file.exists(f)) {
    warning("Missing: ", f)
    next
  }

  d <- fread(f)

  d <- d[
    TEST == "ADD" &
      is.finite(P) &
      P < P_THRESHOLD
  ]

  if (!nrow(d)) {
    message("  No genome-wide significant hits")
    next
  }

  d[, PPC := paste0("PPC", ppc)]
  d[, CHR := as.integer(`#CHROM`)]

  setorder(
    d,
    CHR,
    POS
  )

  # ----------------------------------------------------------
  # Define approximate loci
  # ----------------------------------------------------------

  d[, new_locus :=
      CHR != shift(CHR, fill = first(CHR)) |
      POS - shift(POS, fill = first(POS)) > LOCUS_WINDOW
  ]

  d[1, new_locus := TRUE]

  d[, locus_id := cumsum(new_locus)]

  # ----------------------------------------------------------
  # Lead SNP per locus
  # ----------------------------------------------------------

  loci <- d[
    order(P),
    .SD[1],
    by = locus_id
  ]

  loci[, locus := paste0(
    "PPC", ppc,
    "_chr", CHR,
    "_", POS
  )]

  # ----------------------------------------------------------
  # Locus boundaries
  # ----------------------------------------------------------

  locus_summary <- d[
    ,
    .(
      CHR = first(CHR),
      start = min(POS),
      end = max(POS),
      n_significant_snps = .N
    ),
    by = locus_id
  ]

  loci <- merge(
    loci,
    locus_summary,
    by = c(
      "locus_id",
      "CHR"
    ),
    all.x = TRUE
  )

  fwrite(
    d,
    file.path(
      OUT,
      paste0(
        "PPC", ppc,
        ".genomewide_significant_hits.tsv"
      )
    ),
    sep = "\t"
  )

  fwrite(
    loci,
    file.path(
      OUT,
      paste0(
        "PPC", ppc,
        ".lead_loci.tsv"
      )
    ),
    sep = "\t"
  )

  all_hits[[ppc]] <- d
  all_loci[[ppc]] <- loci
}

# ============================================================
# 2. Combine PPCs
# ============================================================

hits_all <- rbindlist(
  all_hits,
  fill = TRUE
)

loci_all <- rbindlist(
  all_loci,
  fill = TRUE
)

if (!nrow(loci_all)) {
  stop("No genome-wide significant loci found.")
}

fwrite(
  hits_all,
  file.path(
    OUT,
    "PPC1_PPC10.genomewide_significant_hits.tsv"
  ),
  sep = "\t"
)

fwrite(
  loci_all,
  file.path(
    OUT,
    "PPC1_PPC10.lead_loci.tsv"
  ),
  sep = "\t"
)

# ============================================================
# 3. Compact PPC summary
# ============================================================

summary_dt <- loci_all[
  ,
  .(
    n_loci = .N,
    best_P = min(P),
    strongest_chr = CHR[which.min(P)],
    strongest_pos = POS[which.min(P)]
  ),
  by = PPC
]

fwrite(
  summary_dt,
  file.path(
    OUT,
    "PPC1_PPC10.locus_summary.tsv"
  ),
  sep = "\t"
)

print(summary_dt)

# ============================================================

# Reference rows contain only external variant annotations, not our GWAS P or beta.
reference <- fread(file.path(cfg$SOURCE_DATA_ROOT,
 'raw/reference/ppc_hubs/ppc_gwas_variant_annotations.tsv'))
stopifnot(!anyDuplicated(reference$rsid),
 all(c('rsid','nearest_gene','best_L2G_gene','pQTL_genes') %in% names(reference)))
loci_all[,rsid:=as.character(ID)]
annotated_all <- merge(loci_all,reference,by='rsid',all.x=TRUE,sort=FALSE)
fwrite(annotated_all,file.path(OUT,'PPC1_PPC10.lead_loci.reference_coverage.tsv'),sep='\t')
annotated <- merge(loci_all,reference,by='rsid',all.x=FALSE,sort=FALSE)
# This frozen reference covers the reported annotated PPC1 loci. Other loci retain NA
# rather than acquiring annotations from a changing online database.
if(model=='no_covariates')stopifnot(all(reference$rsid %in% loci_all[PPC=='PPC1',rsid]))
setorder(annotated,PPC,P)
fwrite(annotated,file.path(OUT,'PPC1_PPC10.lead_loci.annotation_summary.tsv'),sep='\t')
message('Recomputed GWAS loci joined to the frozen annotation release; no network access.')
