load_fixture <- function(name) {
  jsonlite::read_json(test_path("fixtures", name), simplifyVector = TRUE)
}
