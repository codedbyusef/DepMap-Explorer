app_env <- new.env()
have_app <- tryCatch({
  repo <- normalizePath(file.path(getwd(), "..", ".."))
  old <- setwd(repo)
  on.exit(setwd(old))
  suppressMessages(suppressWarnings(sys.source(file.path(repo, "app.R"), envir = app_env)))
  TRUE
}, error = function(e) {
  message("Skipping app-dependent tests: ", conditionMessage(e))
  FALSE
})
get_app <- function(name) get(name, envir = app_env)
