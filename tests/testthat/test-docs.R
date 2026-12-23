test_that("lmtp_tmle and lmtp_sdr document 'estimate' rather than 'estimates'", {
  rds <- if (dir.exists(testthat::test_path("../../man"))) {
    tools::Rd_db(dir = testthat::test_path("../.."))
  } else {
    tools::Rd_db("lmtp")
  }

  for (rd_name in c("lmtp_tmle.Rd", "lmtp_sdr.Rd")) {
    rd <- rds[[rd_name]]
    value_sec <- Filter(function(x) identical(attr(x, "Rd_tag"), "\\value"), rd)[[1]]
    items <- Filter(function(x) identical(attr(x, "Rd_tag"), "\\item"), value_sec)
    item_names <- vapply(items, function(x) paste(unlist(x[[1]]), collapse = ""), character(1))

    expect_true("estimate" %in% item_names, info = rd_name)
    expect_false("estimates" %in% item_names, info = rd_name)
  }

  estimators_path <- testthat::test_path("../../R/estimators.R")
  if (file.exists(estimators_path)) {
    estimators_src <- readLines(estimators_path, warn = FALSE)
    expect_false(any(grepl("\\\\item\\{estimates\\}\\{", estimators_src)))
    expect_equal(sum(grepl("\\\\item\\{estimate\\}\\{", estimators_src)), 2L)
  }
})
