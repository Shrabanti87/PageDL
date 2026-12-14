test_that("Shiny curates for a new disease without using the ovarian example", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("DT")
  app <- new.env()
  sys.source(
    system.file("shiny", "pagedl-demo", "app.R", package = "PageDL", mustWork = TRUE),
    envir = app
  )

  genes <- paste0("PAGEDLTEST", seq_len(5))
  pathway <- names(app$demo_pathways)[1]
  expect_false(any(genes %in% colnames(app$demo_data)))
  prompt <- NULL
  local_mocked_bindings(pagedl_openai_response = function(text, ...) {
    prompt <<- text
    signatures <- if (grepl("Existing user pathway names: none", text, fixed = TRUE)) {
      list(
        list(name = "candidate_signature", genes = c(genes, genes[1]), prior = 0.875),
        list(name = "undersized_signature", genes = genes[1:2], prior = 0.75)
      )
    } else {
      list(list(name = pathway, prior = 0.75))
    }
    as.character(jsonlite::toJSON(list(signatures = signatures), auto_unbox = TRUE))
  })

  shiny::testServer(app$server, {
    disease <- "atopic dermatitis or food allergy"
    outcome <- "first diagnosis in the infant's first year"
    session$setInputs(
      disease = disease,
      outcome_context = outcome,
      llm_provider_ui = "openai",
      llm_prior_method = "llm",
      llm_mode = "prior",
      llm_min_genes = 5,
      llm_pubmed = FALSE,
      pathways = character(),
      iter = 1,
      folds = 2
    )
    session$setInputs(run_llm_demo = 1)
    result <- llm_demo_result()
    expect_identical(result$demo.mode, "curate")
    expect_identical(result$literature.features, list(candidate_signature = genes))
    expect_equal(unname(result$pathway.prior["candidate_signature"]), 0.875)
    expect_match(prompt, paste("Disease:", disease), fixed = TRUE)
    expect_match(prompt, paste("Outcome:", outcome), fixed = TRUE)

    code <- output$llm_demo_code
    expect_match(code, "features = NULL", fixed = TRUE)
    expect_match(code, "valid.genes = NULL", fixed = TRUE)
    expect_false(grepl("pagedl_example", code, fixed = TRUE))
    expect_identical(eval(parse(text = code), envir = new.env()), result$literature.features)

    session$setInputs(llm_demo_mode = "prior", pathways = pathway)
    expect_identical(llm_demo_result()$demo.mode, "curate")
    session$setInputs(run_llm_demo = 2)
    expect_match(prompt, paste("Existing user pathway names:", pathway), fixed = TRUE)
    expect_identical(llm_demo_result()$demo.mode, "prior")
    expect_equal(unname(llm_demo_result()$pathway.prior[pathway]), 0.75)
    expect_length(llm_demo_result()$literature.features, 0)
    expect_match(output$llm_demo_code, "pagedl_example$pathways", fixed = TRUE)

    session$setInputs(llm_demo_mode = "curate", llm_provider_ui = "ollama")
    ollama_code <- output$llm_demo_code
    expect_match(ollama_code, "llm.fn = ollama_llm", fixed = TRUE)
    expect_match(ollama_code, "http://localhost:11434/api/generate", fixed = TRUE)
    expect_no_error(parse(text = ollama_code))
  })
})
