test_that("French and English define the same keys", {
  expect_setequal(names(i18n$fr), names(i18n$en))
})

test_that("every key used in app.R exists in the translations", {
  code <- paste(readLines(file.path(root, "app.R"), encoding = "UTF-8"), collapse = "\n")
  m <- regmatches(code, gregexpr("\\b(tl|tr|tr_iso)\\(\"[a-z_0-9]+\"", code))[[1]]
  keys <- unique(sub(".*\\(\"([a-z_0-9]+)\"", "\\1", m))
  expect_gt(length(keys), 50)
  expect_equal(setdiff(keys, names(i18n$fr)), character(0))
})

test_that("choice helpers return one label per value", {
  expect_length(ch_datatype("fr"), 2)
  expect_equal(unname(ch_enr_dir("en")), c("up", "down", "both"))
  expect_equal(unname(ch_batch("fr", c("a", "b"))), c("__none__", "a", "b"))
})
