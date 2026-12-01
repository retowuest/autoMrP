library(autoMrP)

local({
  # Exercise auto_MrP's real input checks, preprocessing and fold creation.
  # Capture the inputs to model fitting so this regression needs no model fits.
  auto_mrp <- auto_MrP
  test_env <- new.env(parent = environment(auto_mrp))
  test_env$run_classifiers <- function(cv.data, census, ...) {
    stop(structure(
      list(message = "Prepared data", call = NULL,
           survey = cv.data, census = census),
      class = c("prepared_data", "error", "condition")
    ))
  }
  environment(auto_mrp) <- test_env

  old_options <- options(lifecycle_verbosity = "error")
  on.exit(options(old_options))

  for (unit_name in c("state", "geographic unit", "L2.unit")) {
    for (factor_unit in c(FALSE, TRUE)) {
      survey <- data.frame(
        unit = rep(c("a", "b", "c"), c(7, 7, 4)),
        outcome = c(rep(0, 5), rep(1, 2), rep(0, 2), rep(1, 5), 0, 0, 1, 1),
        x = rep(c("low", "high"), 9),
        row_id = seq_len(18)
      )
      if (factor_unit) {
        survey$unit <- factor(survey$unit, levels = c("c", "b", "a", "unused"))
      }
      names(survey)[1] <- unit_name
      # A column named L2.unit must not mask the function argument.
      if (unit_name != "L2.unit") survey$L2.unit <- "decoy"
      census <- survey[c(unit_name, "x")]
      census$size <- 10

      prepare <- function(oversampling) {
        set.seed(42)
        tryCatch(
          auto_mrp(
            y = "outcome", L1.x = "x", L2.x = NULL, L2.unit = unit_name,
            survey = survey, census = census, bin.size = "size",
            L2.x.scale = FALSE, ebma.size = 0, k.folds = 2,
            best.subset = FALSE, lasso = FALSE, pca = FALSE,
            gb = FALSE, svm = FALSE, knn = FALSE,
            oversampling = oversampling
          ),
          prepared_data = function(e) e
        )
      }

      original <- prepare(FALSE)
      balanced <- prepare(TRUE)
      stopifnot(
        inherits(original, "prepared_data"),
        inherits(balanced, "prepared_data"),
        nrow(original$survey) == 18L,
        nrow(balanced$survey) == 24L,
        identical(original$census, balanced$census),
        identical(levels(original$survey[[unit_name]]),
                  levels(balanced$survey[[unit_name]])),
        !dplyr::is_grouped_df(balanced$survey)
      )

      # Both majority directions are balanced within each geographic unit;
      # the already balanced unit receives no extra rows.
      counts <- table(as.character(balanced$survey[[unit_name]]),
                      balanced$survey$outcome)
      stopifnot(
        identical(as.integer(counts[, "0"]), c(5L, 5L, 2L)),
        identical(as.integer(counts[, "1"]), c(5L, 5L, 2L))
      )

      # Originals retain their order and values. Replicas must retain their
      # outcome, covariates and geographic unit, even with unusual column names.
      observed <- balanced$survey[names(original$survey)]
      expected <- original$survey[match(observed$row_id, original$survey$row_id), ]
      stopifnot(
        identical(observed[seq_len(18), ], original$survey),
        identical(observed, expected),
        identical(balanced$survey, prepare(TRUE)$survey)
      )
    }
  }
})
