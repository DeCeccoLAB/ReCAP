test_that("invalid input_mode throws error", {

  expect_error(
    run_unsupervised_pipeline(
      out_dir = tempdir(),
      input_mode = "wrong"
    )
  )

})

test_that("invalid similarity_method throws error", {

  expect_error(
    run_unsupervised_pipeline(
      out_dir = tempdir(),
      input_mode = "existing",
      similarity_method = "abc"
    )
  )

})


test_that("invalid plot_mode throws error", {

  expect_error(
    run_unsupervised_pipeline(
      out_dir = tempdir(),
      input_mode = "existing",
      plot_mode = "abc"
    )
  )

})


test_that("invalid composition_by throws error", {

  expect_error(
    run_unsupervised_pipeline(
      out_dir = tempdir(),
      input_mode = "existing",
      composition_by = "abc"
    )
  )

})


test_that("bulk mode requires script_run", {

  expect_error(
    run_unsupervised_pipeline(
      out_dir = tempdir(),
      input_mode = "bulk",
      bulk_dir = tempdir()
    ),
    "script_run required"
  )

})


test_that("bulk mode requires bulk_dir", {

  expect_error(
    run_unsupervised_pipeline(
      out_dir = tempdir(),
      input_mode = "bulk",
      script_run = "dummy.py"
    ),
    "bulk_dir required"
  )

})
