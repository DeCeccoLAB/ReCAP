test_that("run_bulk2space fails when report is missing", {

  skip_if_not_installed("processx")
  skip_if_not_installed("jsonlite")

  out_dir <- tempfile()

  expect_error(
    run_bulk2space(
      bulk_dir = tempdir(),
      sc_data = "sc.csv",
      sc_meta = "meta.csv",
      st_data = "st.csv",
      st_meta = "st_meta.csv",
      out_dir = out_dir,
      python_path = "echo",
      script_run = "fake_script.py"
    ),
    "Bulk2Space failed"
  )

})





test_that("run_bulk2space creates output directory", {

  skip_if_not_installed("processx")

  out_dir <- tempfile()

  expect_error(
    run_bulk2space(
      bulk_dir = tempdir(),
      sc_data = "sc.csv",
      sc_meta = "meta.csv",
      st_data = "st.csv",
      st_meta = "st_meta.csv",
      out_dir = out_dir,
      python_path = "echo",
      script_run = "fake_script.py"
    )
  )

  expect_true(dir.exists(out_dir))

})
