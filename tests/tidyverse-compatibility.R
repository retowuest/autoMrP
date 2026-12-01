library(autoMrP)

local({
  old_options <- options(lifecycle_verbosity = "error")
  on.exit(options(old_options))

  # Check the public plot and summary methods, including the column names
  # consumed by those methods after replacing summarise_all() with across().
  summarize_table <- function(object, classifiers = NULL) {
    summarize <- summary.autoMrP
    test_env <- new.env(parent = environment(summarize))
    test_env$output_table <- function(object, col.names, ...) {
      stop(structure(
        list(message = "Summary table", call = NULL, data = object),
        class = c("summary_table", "error", "condition")
      ))
    }
    environment(summarize) <- test_env
    invisible(capture.output(result <- tryCatch(
      summarize(object, classifiers = classifiers, ci.lvl = 0.8),
      summary_table = function(e) e
    )))
    result$data
  }

  for (unit_name in c("state", "geographic unit")) {
    classifiers <- tibble::tibble(
      unit = rep(c("a", "b"), each = 3),
      mrp = c(0.1, 0.2, 0.3, 0.4, 0.6, 0.8),
      svm = c(0.7, 0.8, 0.9, 0.2, 0.4, 0.6)
    )
    names(classifiers)[1] <- unit_name
    class(classifiers) <- c("autoMrP", "classifiers", class(classifiers))
    model <- structure(
      list(classifiers = classifiers,
           ebma = "EBMA step skipped (only 1 classifier run)"),
      class = c("autoMrP", "list")
    )

    all_estimates <- summarize_table(classifiers)
    stopifnot(
      identical(names(all_estimates), c(unit_name, "mrp", "svm")),
      isTRUE(all.equal(all_estimates$mrp, c(0.2, 0.6))),
      isTRUE(all.equal(all_estimates$svm, c(0.8, 0.4)))
    )
    intervals <- summarize_table(classifiers, "mrp")
    stopifnot(
      identical(summarize_table(classifiers, c(ignored = "mrp")), intervals),
      identical(names(intervals), c(unit_name, "min", "lb", "median", "ub", "max")),
      isTRUE(all.equal(unname(intervals$lb), c(0.12, 0.44))),
      isTRUE(all.equal(unname(intervals$ub), c(0.28, 0.76)))
    )
    multiple <- summarize_table(model)
    stopifnot(
      identical(names(multiple), c(unit_name, "mrp_median", "svm_median")),
      identical(multiple$mrp_median, all_estimates$mrp),
      identical(multiple$svm_median, all_estimates$svm),
      identical(summarize_table(model, "mrp"), intervals)
    )

    # Exercise both classifier and ensemble plots, with and without intervals.
    model$ebma <- classifiers[c(unit_name, "mrp")]
    class(model$ebma) <- c("tbl_df", "tbl", "data.frame")
    names(model$ebma)[2] <- "ebma"
    stopifnot(identical(summarize_table(model), intervals))
    for (algorithm in c("mrp", "ebma")) {
      p <- plot(model, algorithm = algorithm, ci.lvl = 0.8)
      built <- ggplot2::ggplot_build(p)
      stopifnot(
        length(built$data) == 2L,
        isTRUE(all.equal(unname(p$data$median), c(0.2, 0.6))),
        isTRUE(all.equal(unname(built$data[[2]]$xmin), c(0.12, 0.44))),
        isTRUE(all.equal(unname(built$data[[2]]$xmax), c(0.28, 0.76)))
      )
    }
    model$classifiers$mrp <- rep(c(0.2, 0.6), each = 3)
    stopifnot(length(ggplot2::ggplot_build(plot(model, algorithm = "mrp"))$data) == 1L)
  }

  # Missing stacking predictions must be excluded from the matrix without
  # changing the column order associated with the remaining model weights.
  stacked <- autoMrP:::apply_stack_weights(
    ebma_out = list(
      ebma = "EBMA step skipped",
      classifiers = tibble::tibble(
        state = c("a", "b"), x = c("low", "high"), prop = c(0.5, 0.5),
        mrp = c(0.2, 0.6), svm = c(0.8, 0.4)
      ), weights = NULL
    ),
    stack_out = list(
      stack_preds = tibble::tibble(id = 1:2, state = c("a", "b"), y = c(0, 1)),
      stack_weights = list(
        stack_nnls = c(0.5, 0.5), stack_optim = c(0.25, 0.75),
        stack_qp = c(0.5, 0.5), stack_ornstein = c(NA_real_, NA_real_),
        stack_of_stacks = rep(1 / 3, 3)
      )
    ),
    L2.unit = "state", L1.x = "x", y = "outcome",
    preds_all = tibble::tibble(state = c("a", "b"), y = c(0, 1))
  )
  stopifnot(
    all(is.na(stacked$stacking$stack_ornstein)),
    isTRUE(all.equal(stacked$stacking$stack_of_stacks, c(0.55, 1.45 / 3))),
    identical(names(stacked$individual_level_predictions), c("state", "outcome"))
  )

  # Capture actual EBMA bootstrap input before model prediction. Expected rows
  # come from base sampling, including the existing minimum-one-row rule.
  sample_ebma <- autoMrP:::ebma_mc_tol
  test_env <- new.env(parent = environment(sample_ebma))
  test_env$predict <- function(object, newdata, ...) {
    stop(structure(
      list(message = "Bootstrap sample", call = NULL, data = newdata),
      class = c("bootstrap_sample", "error", "condition")
    ))
  }
  environment(sample_ebma) <- test_env
  for (unused in c(1L, 10L)) {
    fold <- tibble::tibble(
      unit = factor(c("a", "a", "b", "b", "b", "b"),
                    levels = c("b", "a", paste0("unused", seq_len(unused)))),
      x = c("low", "high", "low", "high", "low", "high"),
      row_id = seq_len(6)
    )
    n_per_group <- max(1L, as.integer(nrow(fold) / nlevels(fold$unit)))
    set.seed(42)
    expected_ids <- unlist(lapply(c("b", "a"), function(unit) {
      ids <- which(fold$unit == unit)
      ids[sample.int(length(ids), n_per_group, replace = TRUE)]
    }), use.names = FALSE)
    set.seed(42)
    sampled <- tryCatch(
      sample_ebma(ebma.fold = fold, n.draws = 1, L2.unit = "unit",
                  L1.x = "x", L2.reg = NULL, model.bs = list(),
                  best.subset.deep = FALSE),
      bootstrap_sample = function(e) e$data
    )
    stopifnot(
      identical(sampled$row_id, expected_ids),
      is.factor(sampled$x),
      identical(levels(sampled$unit), levels(fold$unit)),
      !dplyr::is_grouped_df(sampled)
    )
  }

  # Supplied folds use a scalar column name, not a multi-column predicate.
  # Grouped inputs must still have their geographic grouping keys factorized.
  prepare <- auto_MrP
  test_env <- new.env(parent = environment(prepare))
  test_env$run_classifiers <- function(cv.data, cv.folds, ebma.fold, census, ...) {
    stop(structure(
      list(message = "Prepared folds", call = NULL, data = cv.data,
           folds = cv.folds, holdout = ebma.fold, census = census),
      class = c("prepared_folds", "error", "condition")
    ))
  }
  environment(prepare) <- test_env
  survey <- tibble::tibble(
    state = rep(c("a", "b", "c"), each = 6),
    outcome = rep(c(0, 1), 9), x = rep(c("low", "high"), 9),
    `survey fold` = rep(1:3, 6), row_id = seq_len(18)
  )
  census <- survey[c("state", "x")]
  census$size <- 10
  for (grouped in c(FALSE, TRUE)) {
    input_survey <- if (grouped) dplyr::group_by(survey, state) else survey
    input_census <- if (grouped) dplyr::group_by(census, state) else census
    prepared <- tryCatch(
      prepare(
        y = "outcome", L1.x = "x", L2.x = NULL, L2.unit = "state",
        survey = input_survey, census = input_census, bin.size = "size",
        L2.x.scale = FALSE, folds = "survey fold", k.folds = 2,
        best.subset = FALSE, lasso = FALSE, pca = FALSE,
        gb = FALSE, svm = FALSE, knn = FALSE
      ),
      prepared_folds = function(e) e
    )
    stopifnot(
      identical(prepared$data$row_id, survey$row_id[survey$`survey fold` != 3]),
      identical(prepared$holdout$row_id, survey$row_id[survey$`survey fold` == 3]),
      length(prepared$folds) == 2L,
      all(prepared$folds[[1]]$`survey fold` == 1),
      all(prepared$folds[[2]]$`survey fold` == 2),
      is.factor(prepared$data$state), is.factor(prepared$census$state)
    )
  }
})
