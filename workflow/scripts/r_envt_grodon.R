args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: r_envt_grodon.R VERSION REVISION")
expected_version <- package_version(args[1])
revision <- args[2]
installed <- requireNamespace("gRodon", quietly = TRUE)
installed_sha <- if (installed) packageDescription("gRodon")$RemoteSha else NULL
if (!installed || packageVersion("gRodon") != expected_version ||
    !identical(installed_sha, revision)) {
    devtools::install_github(paste0("jlw-ecoevo/gRodon2@", revision),
                            upgrade = "never", force = TRUE)
}
if (packageVersion("gRodon") != expected_version ||
    !identical(packageDescription("gRodon")$RemoteSha, revision)) {
    stop("Installed gRodon does not match the configured gRodon2 version/revision")
}
