# Combine verified leading pairs, reviewed evidence and current numerical results.
library(data.table)
args <- commandArgs(TRUE)
stopifnot(length(args) == 4L)
stable <- fread(args[1])[stable_all_five == TRUE]
prediction <- fread(args[2])
annotations <- fread(args[3])
stopifnot(nrow(stable) == 41L, !anyDuplicated(stable$code))
stable[, leading_protein := modal_leading_protein]
if (!"BLUP_direction" %in% names(stable)) stable[, BLUP_direction := fold_signs]

# Annotations are attached to exact disease–protein pairs. Fail if a changed
# ranking would silently inherit the annotation of another protein.
keys <- c("code", "leading_protein")
stopifnot(!anyDuplicated(prediction[, ..keys]), !anyDuplicated(annotations[, ..keys]))
table <- merge(merge(stable[, .(code, leading_protein, BLUP_direction)], prediction, by = keys),
               annotations, by = keys)
stopifnot(nrow(table) == 41L)
stopifnot(all(table$BLUP_direction %in% c("+;+;+;+;+", "-;-;-;-;-")))
table[, BLUP_direction := substr(BLUP_direction, 1, 1)]
blocks <- c("Human genetic disease-pathway evidence", "Clinical or tissue-marker evidence",
            "Pathway or exposure-compatible evidence", "Medication-response-compatible evidence", "Unresolved")
table[, block_order := match(evidence_block, blocks)]
stopifnot(!anyNA(table$block_order))
setorder(table, block_order, leading_protein, -BLUP_FE_R2_percent, code)
metrics <- c("BLUP_FE_R2_percent", "leading_protein_R2_percent", "full_sample_PDV_percent")
table[, (metrics) := lapply(.SD, round, digits = 2), .SDcols = metrics]
columns <- c("evidence_block", "leading_protein", "protein_name", "code", "disease", "BLUP_direction",
             "BLUP_FE_R2_percent", "biological_interpretation", "genetic_evidence_scope", "evidence_scope",
             "evidence_links", "N", "n_incident", "leading_protein_R2_percent", "full_sample_PDV_percent")
dir.create(dirname(args[4]), recursive = TRUE, showWarnings = FALSE)
writeLines("Table 1. Proteins consistently ranked first across five training folds", args[4])
fwrite(table[, ..columns], args[4], append = TRUE, col.names = TRUE)
