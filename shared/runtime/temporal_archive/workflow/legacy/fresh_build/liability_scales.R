# Unchanged function extracted from the bundled historical rebuild script.
make_scales_v5 <- function(dt, age_fit, all_fixed_fit=NULL, all_fixed_X=NULL) {

  K <- c(
    mean(dt$C0),
    mean(dt$C5),
    mean(dt$C10)
  )

  times <- c(0, 5, 10)

  contrasts <- list(
    prevalent=c(1,0,0),
    "0-5 years"=c(-1,1,0),
    "5-10 years"=c(0,-1,1),
    "0-10 years"=c(-1,0,1)
  )

  starts <- c(NA,0,5,0)
  ends <- c(0,5,10,10)

  ans <- list()

  for (i in seq_along(contrasts)) {

    for (model in c("age_invariant", "age_linear", if(!is.null(all_fixed_fit)) "all_fixed_effects" else NULL)) {

      y <- as.vector(
        as.matrix(dt[, .(C0,C5,C10)]) %*%
          contrasts[[i]]
      )

      Psample <- mean(y)

      if (model == "age_invariant") {

        Ke <- K[match(ends[i], times)]
        de <- dnorm(qnorm(1-Ke))

        if (i == 1) {

          Kg <- Ke
          D <- de

        } else {

          Ks <- K[match(starts[i], times)]
          Kg <- Ke-Ks
          D <- de-dnorm(qnorm(1-Ks))
        }

      } else if (model == "age_linear") {

        be <- age_fit$T -
          age_fit$gamma*(dt$AGE+ends[i])

        if (i == 1) {

          Kg <- mean(
            pnorm(
              be,
              lower.tail=FALSE
            )
          )

          D <- mean(dnorm(be))

        } else {

          bs <- age_fit$T -
            age_fit$gamma*(dt$AGE+starts[i])

          Kg <- mean(
            pnorm(bs) -
              pnorm(be)
          )

          D <- mean(
            dnorm(be) -
              dnorm(bs)
          )
        }
      } else {
        if (is.null(all_fixed_X))
          stop("all_fixed_X is required when all_fixed_fit is supplied")
        be <- all_fixed_effects_threshold(
          all_fixed_fit,dt$AGE,ends[i],all_fixed_X
        )
        if (i == 1) {
          Kg <- mean(pnorm(be,lower.tail=FALSE))
          D <- mean(dnorm(be))
        } else {
          bs <- all_fixed_effects_threshold(
            all_fixed_fit,dt$AGE,starts[i],all_fixed_X
          )
          Kg <- mean(pnorm(bs)-pnorm(be))
          D <- mean(dnorm(be)-dnorm(bs))
        }
      }

      scale <- Kg^2*(1-Kg)^2 /
        (
          Psample*(1-Psample)*D^2
        )

      valid <-
        is.finite(scale) &&
        scale > 0 &&
        Psample > 0 &&
        Psample < 1 &&
        (
          model == "age_invariant" ||
          (model == "age_linear" && age_fit$convergence == 0) ||
          (model == "all_fixed_effects" && isTRUE(all_fixed_fit$fit_ok))
        )

      ans[[length(ans)+1L]] <- data.table(
        interval=names(contrasts)[i],
        liability_model=model,
        sample_fraction=Psample,
        K=Kg,
        D=D,
        scale=if(valid) scale else NA_real_,
        scale_valid=valid,
        transform_convergence=if(model=="age_invariant") NA_integer_ else
          if(model=="age_linear") as.integer(age_fit$convergence) else as.integer(all_fixed_fit$convergence),
        n_transform_parameters=if(model=="age_invariant") 0L else
          if(model=="age_linear") 2L else length(all_fixed_fit$par)
      )
    }
  }

  list(
    table=rbindlist(ans),
    contrasts=contrasts
  )
}

