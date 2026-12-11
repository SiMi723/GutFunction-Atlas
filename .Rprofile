local({
  user_lib <- "C:/Users/simi/AppData/Local/R/win-library/4.6"
  if (dir.exists(user_lib)) {
    .libPaths(unique(c(user_lib, .libPaths())))
  }
  options(
    timeout = 600,
    repos = c(CRAN = "https://cloud.r-project.org")
  )
})
