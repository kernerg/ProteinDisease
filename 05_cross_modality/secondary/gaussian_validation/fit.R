#!/usr/bin/env Rscript
# Validate the covariance-moment estimator using the original frozen Gaussian geometry.
# Simulated phenotypes are created here; no fitted disease components are used as truth.
# Each full chunk has 1,000 replicates. Seeds and calculations match the original producer.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))

pd_require_compute()

pd_work_directory("05_cross_modality/secondary/gaussian_validation")

source(pd_code_file("shared/legacy/workflow/cross_modality/fast_weighted_bivariate/common.R"))

ROOT <- getwd()

dir.create(file.path(ROOT, "simulations"), showWarnings = FALSE)

dir.create(file.path(ROOT, "validation"), showWarnings = FALSE)

# A chunk identifies one generating scenario; an optional small count supports replay checks.
id <- as.integer(commandArgs(TRUE)[1])

stopifnot(id %in% 1:7)

o <- readRDS(pd_source_file("intermediate/cross_modality/gaussian_validation/geometry.rds"))

nrep <- if (length(commandArgs(TRUE)) > 1L) as.integer(commandArgs(TRUE)[2]) else 1000L

stopifnot(nrep >= 1L, nrep <= 1000L)

rp <- length(o$lambdaP)

noise <- function(n, S) if (max(abs(S)) == 0) matrix(0, n, 2) else matrix(rnorm(n * 2), n, 
    2) %*% chol(S)

makeS <- function(v, rho = 0.4) matrix(c(v, rho * v, rho * v, v), 2)

rows <- list()

# Single-modality scenarios vary true protein variance. Joint scenarios vary which modality is present.
if (id <= 4) {
    h <- c(0, 0.05, 0.2, 0.5)[id]
    set.seed(202610300L + round(h * 1000))
    for (i in 1:nrep) {
        Z <- noise(rp, makeS(h)) * sqrt(o$lambdaP) + noise(rp, makeS(1 - h, 0.15))
        R <- noise(o$n_eff - rp, makeS(1 - h, 0.15))
        l <- learn_single(o$lambdaP, Z, crossprod(Z) + crossprod(R), o$n_eff)
        rows[[i]] <- data.table(truth = h, replicate = i, estimate = l$estimate$SD[1, 1], learning_iterations = l$learning$iterations, 
            learning_converged = l$learning$converged)
    }
} else {
    setting <- c("protein_only", "snp_only", "both")[id - 4]
    hp <- if (setting == "snp_only") 
        0
    else 0.2
    hg <- if (setting == "protein_only") 
        0
    else 0.1
    set.seed(202610390L + match(setting, c("both", "protein_only", "snp_only")))
    for (i in 1:nrep) {
        Y <- o$B %*% (noise(rp, makeS(hp)) * sqrt(o$lambdaP)) + noise(o$n_eff, makeS(hg)) * 
            sqrt(o$lambdaG) + noise(o$n_eff, makeS(1 - hp - hg, 0.15))
        Z <- crossprod(o$B, Y)
        l <- learn_single(o$lambdaP, Z, crossprod(Y), o$n_eff)
        w <- pg_geometry(o, l$SP, l$E)
        f <- pg_fit(w, Y, Z)
        for (nm in c("protein", "snp")) rows[[length(rows) + 1]] <- data.table(setting, replicate = i, 
            component = nm, truth = if (nm == "protein") 
                hp
            else hg, estimate = f$Sigmas[[nm]][1, 1], learning_iterations = l$learning$iterations, 
            learning_converged = l$learning$converged)
        if (i%%100 == 0) {
            cat("JOINT ", setting, " ", i, "\n")
            flush.console()
        }
    }
}

# Save every replicate, keeping short replay tests separate from the full campaign.
z <- rbindlist(rows)

stopifnot(all(is.finite(z$estimate)))

fwrite(z, file.path(ROOT, if (nrep == 1000L) "simulations" else "validation", paste0("chunk_", 
    id, ".tsv")), sep = "\t")

cat("COMPLETE CHUNK ", id, "\n")

