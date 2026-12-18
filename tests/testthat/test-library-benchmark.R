make_library_benchmark_inputs <- function() {
  empty_loss <- matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("mz", "intensity")))

  query <- list(
    df_spec = data.frame(
      id = c("q1", "q2"),
      inchikey = c("AAAAAAAAAAAAAA-111", "BBBBBBBBBBBBBB-222"),
      stringsAsFactors = FALSE
    ),
    frag_list = list(
      q1 = matrix(c(50, 0.6, 100, 0.4), ncol = 2, byrow = TRUE),
      q2 = matrix(c(70, 0.7, 150, 0.3), ncol = 2, byrow = TRUE)
    ),
    loss_list = list(q1 = empty_loss, q2 = empty_loss),
    loss_typ_list = NULL,
    loss_anchor_list = NULL,
    loss_pair_list = NULL,
    loss_anchor_typ_list = NULL,
    loss_pair_typ_list = NULL,
    mref_confidence = c(q1 = 1, q2 = 1),
    ri = c(q1 = 100, q2 = 220)
  )

  library <- list(
    df_spec = data.frame(
      id = c("l1", "l2", "l3"),
      inchikey = c("AAAAAAAAAAAAAA-XYZ", "BBBBBBBBBBBBBB-XYZ", "CCCCCCCCCCCCCC-XYZ"),
      stringsAsFactors = FALSE
    ),
    frag_list = list(
      l1 = matrix(c(50, 0.62, 100, 0.38), ncol = 2, byrow = TRUE),
      l2 = matrix(c(70, 0.68, 150, 0.32), ncol = 2, byrow = TRUE),
      l3 = matrix(c(200, 1.0), ncol = 2, byrow = TRUE)
    ),
    loss_list = list(l1 = empty_loss, l2 = empty_loss, l3 = empty_loss),
    loss_typ_list = NULL,
    loss_anchor_list = NULL,
    loss_pair_list = NULL,
    loss_anchor_typ_list = NULL,
    loss_pair_typ_list = NULL,
    mref_confidence = c(l1 = 1, l2 = 1, l3 = 1),
    ri = c(l1 = 110, l2 = 215, l3 = 600)
  )

  list(query = query, library = library)
}

test_that("benchmark_library_search summarizes query-library retrieval", {
  inputs <- make_library_benchmark_inputs()
  params <- ppmWass::eihrms_default_params()

  res <- ppmWass::benchmark_library_search(
    query_spectra = inputs$query,
    library_spectra = inputs$library,
    methods = "cosine",
    params = params,
    top_k = c(1, 2),
    keep_search_results = TRUE,
    search_top_n = 2,
    progress = FALSE
  )

  expect_true(is.list(res))
  expect_equal(nrow(res$summary), 1)
  expect_equal(res$summary$method, "cosine")
  expect_equal(res$summary$n_queries, 2)
  expect_true(res$summary$p_at_1 >= 0.5)
  expect_true("hits" %in% names(res$cosine))
})
