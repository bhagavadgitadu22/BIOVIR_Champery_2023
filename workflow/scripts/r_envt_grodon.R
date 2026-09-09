expected_version <- package_version("2.7.2")

if (!requireNamespace("gRodon", quietly = TRUE) ||
    packageVersion("gRodon") != expected_version) {
  devtools::install_github("jlw-ecoevo/gRodon2", upgrade = "never")
}

if (packageVersion("gRodon") != expected_version) {
  stop(
    "Expected gRodon 2.7.2, installed ",
    as.character(packageVersion("gRodon"))
  )
}
