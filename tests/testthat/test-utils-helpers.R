test_that("vech_diag_index gives the leading-diagonal positions of vech(S)", {
  expect_equal(vech_diag_index(1), 1L)
  expect_equal(vech_diag_index(2), c(1L, 3L))
  expect_equal(vech_diag_index(3), c(1L, 4L, 6L))
  expect_equal(vech_diag_index(4), c(1L, 5L, 8L, 10L))
})

test_that("vech_diag_index length matches k", {
  for (k in 1:8) expect_length(vech_diag_index(k), k)
})

test_that("vech_diag_index rejects k < 1", {
  expect_error(vech_diag_index(0))
})
