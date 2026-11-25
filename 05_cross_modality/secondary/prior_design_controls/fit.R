#!/usr/bin/env Rscript
# Retained prior-design moment controls; frozen input geometry is supplied privately.
# Current-design Fig5b is a separate workflow; these controls validate computation only.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))

pd_require_compute()

pd_work_directory("05_cross_modality/secondary/prior_design_controls")

Sys.setenv(CROSS_MODALITY_FAST_OUTPUT_ROOT = getwd())

source(pd_code_file("shared/legacy/workflow/cross_modality/fast_weighted_bivariate/common.R"))

reference <- pd_source_file("intermediate/cross_modality/prior_design_validation")

for (folder in c("results", "weights", "fits")) dir.create(folder, showWarnings = FALSE)

a <- commandArgs(TRUE)

idx <- as.integer(a[1])

cd <- readLines(pd_result_file("fold_jobs/codes.txt"))[idx]

dest <- file.path(ROOT, "results", paste0(cd, ".tsv"))

if (file.exists(dest)) quit(status = 0)

c <- readRDS(file.path(reference, "common_geometry.rds"))

gp <- readRDS(file.path(reference, "geometry_K27.rds"))

hh <- readRDS(file.path(reference, "history_features.rds"))

o <- readRDS(pd_source_file("intermediate/cross_modality/gaussian_validation/geometry.rds"))

N <- c$N

ne <- c$ne0

Q <- c$UM[, 1:27, drop = FALSE]

Qc <- qr.Q(c$qrC)[, seq_len(c$qrC$rank), drop = FALSE]

tr <- readRDS(file.path(cfg$DISEASE_TRAIT_ROOT, paste0(cd, ".rds")))

j <- match(c$ids, as.character(tr$eid))

rawY <- cbind(tr$C10[j] - tr$C0[j], tr$C0[j])

Y <- qr.resid(c$qrC, rawY)

YY <- crossprod(Y)

YM <- Y - Q %*% crossprod(Q, Y)

YYM <- crossprod(YM)

p <- mean(rawY[, 1])

sc <- fread(file.path(reference, "liability_calibration.tsv"))[code == cd]

stopifnot(abs(sc$sample_fraction - p) < 1e-10)

fac <- sc$scale/(p * (1 - p))

rows <- list()

add <- function(model, component, v, ve = NA_real_, cond = NA_real_, half = v, trace = "exact") {
    rows[[length(rows) + 1]] <<- data.table(code = cd, model, component, N = N, n_incident = sum(rawY[, 
        1]), H = fac * v, raw_variance = v, residual_variance = ve, condition = cond, H_half = fac * 
        half, trace, liability_factor = fac)
}

wp <- learn_single(c$lambda0, crossprod(c$U0, Y), YY, ne)

wpm <- learn_single(gp$lambda, crossprod(gp$U, YM), YYM, ne - 27)

f <- wp$estimate

add("protein", "protein", f$SD[1, 1], f$SE[1, 1], f$condition)

f <- wpm$estimate

add("protein_metabolomics", "protein", f$SD[1, 1] * sum(gp$lambda)/ne, f$SE[1, 1], f$condition)

add("protein_metabolomics", "metabolomics", (sum(crossprod(Q, Y)[, 1]^2) - 27 * f$SE[1, 1])/ne, 
    f$SE[1, 1])

add("metabolomics", "metabolomics", (sum(crossprod(Q, Y)[, 1]^2) - 27 * YYM[1, 1]/(ne - 27))/ne)

ret <- readLines(pd_source_file('intermediate/expanded_release/reference_inputs/disease_history',cd,'retained_history_features.txt'))

ix <- match(ret, hh$names)

stopifnot(!anyNA(ix), !cd %in% ret)

FD <- hh$F[, ix, drop = FALSE]

FD <- FD/sqrt(sum(FD^2)/ne)

FDM <- FD - Q %*% crossprod(Q, FD)

rm(hh)

eigenD <- function(F, Y) {
    e <- eigen(crossprod(F), symmetric = TRUE)
    k <- which(e$values > max(e$values) * 1e-10)
    l <- e$values[k]
    Z <- crossprod(e$vectors[, k, drop = FALSE], crossprod(F, Y))/sqrt(l)
    list(l = l, Z = Z)
}

d <- eigenD(FD, Y)

dm <- eigenD(FDM, YM)

wd <- learn_single(d$l, d$Z, YY, ne)

wdm <- learn_single(dm$l, dm$Z, YYM, ne - 27)

f <- wd$estimate

add("icd", "icd", f$SD[1, 1], f$SE[1, 1], f$condition)

saveRDS(list(protein = wp, protein_given_M = wpm, history = wd, history_given_M = wdm, definition = "PSD working covariance obtained from each single-modality fit; joint models do not refit or retune working coefficients."), 
    file.path(ROOT, "weights", paste0(cd, ".rds")), compress = FALSE)

pr <- readRDS(pd_source_file('intermediate/cross_modality/nightingale/bivariate_lowrank_geometry/disease_projections',paste0(cd,'.rds')))

TT <- matrix(c(-1, 1, 1, 0), 2, 2)

ZG <- as.matrix(pr$Z$snp) %*% TT

ZP <- as.matrix(pr$Z$protein) %*% TT

stopifnot(max(abs(crossprod(o$B, ZG) - ZP)) < 1e-06)

Gquad_reference <- crossprod(ZG, ZG * o$lambdaG)

f <- fit_history_weight(make_history_weight(o$lambdaG, ne, 0.01 * diag(2), diag(2)), o$lambdaG, 
    ZG, YY)

add("snp", "snp", f$SD[1, 1], f$SE[1, 1], f$condition)

pgw <- pg_geometry(o, wp$SP, wp$E)

stopifnot(identical(pgw$SP, wp$SP), identical(pgw$E, wp$E))

f <- pg_fit(pgw, ZG, ZP)

for (nm in c("protein", "snp")) add("protein_snp", nm, f$Sigmas[[nm]][1, 1], f$Sigmas$residual[1, 
    1], f$condition)

rm(pgw, pr, ZG, ZP, o)

gc()

for (model in c("protein_icd", "full")) {
    withM <- model == "full"
    pw <- if (withM) 
        wpm
    else wp
    dw <- if (withM) 
        wdm
    else wd
    UP <- if (withM) 
        gp$U
    else c$U0
    lp <- if (withM) 
        gp$lambda
    else c$lambda0
    DD <- if (withM) 
        FDM
    else FD
    g <- list(N = N, ne0 = ne, Qall = if (withM) cbind(Qc, Q) else Qc, UP = UP, lambdaP = lp, 
        FD = DD, centerG = 0, active = c("protein", if (withM) "snp", "icd"))
    tf <- c(protein = sum(lp)/ne, icd = sum(DD^2)/ne)
    if (withM) {
        g$KG <- readRDS(file.path(reference, "KG.rds"))
        stopifnot(max(abs(crossprod(Y, g$KG %*% Y) - Gquad_reference)) < 1e-05)
        tf <- c(tf, snp = (sum(diag(g$KG)) - sum(Q * (g$KG %*% Q)))/ne)
        g$centerG <- tf[["snp"]] * ne/(ne - 27)
    }
    w <- make_joint_weight(g, pw$SP, dw$SP, pw$E)
    stopifnot(identical(w$SP, pw$SP), identical(w$SD, dw$SP), identical(w$E, pw$E))
    nprobe <- if (withM) 
        2048L
    else 1024L
    traces <- build_traces(g, w, nprobe = nprobe, batch = 16L, seed = 202610300L + 100L * idx)
    fit <- fit_active(g, w, traces, if (withM) 
        YM
    else Y)
    f <- fit$main
    fh <- fit$half
    for (nm in g$active) add(model, nm, f$Sigmas[[nm]][1, 1] * tf[[nm]], f$Sigmas$residual[1, 
        1], f$condition, fh$Sigmas[[nm]][1, 1] * tf[[nm]], paste(nprobe, "independent per-disease trace probes"))
    if (withM) 
        add(model, "metabolomics", (sum(crossprod(Q, Y)[, 1]^2) - 27 * f$Sigmas$residual[1, 
            1])/ne, f$Sigmas$residual[1, 1], f$condition, (sum(crossprod(Q, Y)[, 1]^2) - 27 * 
            fh$Sigmas$residual[1, 1])/ne, paste(nprobe, "independent per-disease trace probes"))
    saveRDS(list(fit = fit, trace_main = traces$G, trace_half = traces$G_half, working_coefficients = list(SP = w$SP, 
        SD = w$SD, E = w$E), weight_source = paste(cd, "single-modality fits"), unchanged_weight_check = TRUE, 
        probe_seed = 202610300L + 100L * idx), file.path(ROOT, "fits", paste0(cd, "_", model, 
        ".rds")), compress = FALSE)
    cat("DONE ", cd, " ", model, "\n")
    flush.console()
    rm(g, w, traces)
    gc()
}

z <- rbindlist(rows)

stopifnot(nrow(z) == 14, all(is.finite(z$H)))

fwrite(z, dest, sep = "\t")

cat("COMPLETE ", cd, "\n")

