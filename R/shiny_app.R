#' Launch The PageDL Shiny Demo
#'
#' Opens a lightweight Shiny application with standalone literature
#' curation for any disease and outcome, and a separate prediction
#' walkthrough using the bundled `pagedl_example` dataset. Standalone
#' curation requires an LLM provider but does not filter genes against
#' the example data. The app is not intended for long production analyses.
#'
#' @param ... Additional arguments passed to `shiny::runApp()`, for example
#' `port`, `host`, or `launch.browser`.
#'
#' @return Invisibly returns the result of `shiny::runApp()`.
#'
#' @examples
#' \dontrun{
#' launch_pagedl_demo()
#' launch_pagedl_demo(port = 3838, launch.browser = TRUE)
#' }
#'
#' @export
launch_pagedl_demo <- function(...) {
  if (!requireNamespace("shiny", quietly = TRUE)) {
    stop("The shiny package is required. Install it with install.packages('shiny').")
  }
  app.dir <- system.file("shiny", "pagedl-demo", package = "PageDL")
  if (!nzchar(app.dir)) {
    stop("Could not find the packaged PageDL Shiny demo app.")
  }
  shiny::runApp(app.dir, ...)
}
