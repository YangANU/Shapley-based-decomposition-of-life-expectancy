########################################################################################
# Prepare the HCD reconstructed short- and intermediate-list inputs for the paper.
# From the repository root:
#   Rscript 1_download_hcd_data.R                     # verify an extracted snapshot
#   Rscript 1_download_hcd_data.R --archive <zip>      # extract a local HCD archive
#   Rscript 1_download_hcd_data.R --download          # request the historical archive
# HCD_DATA_DIR points to the directory containing CAN/, CZE/, etc.
# Only the online option needs httr and a registered HMD account.
########################################################################################

hcd_base <- "https://www.mortality.org"
# We cite July 13, 2026 HCD data, which is listed as the last release as the time of writing the paper.
hcd_archive_url <- paste0(hcd_base, "/File/Download/hcd/zip/all/all_data_20250909.zip")

hcd_inputs <- function(root = Sys.getenv("HCD_DATA_DIR", "data/all_data")) {
  manifest <- read.csv("reference/hcd_inputs.csv", stringsAsFactors = FALSE)
  country <- sub("_.*", "", manifest$file)
  manifest$path <- file.path(root, country, "Reconstructed", manifest$file)
  manifest
}

check_hcd_hashes <- function(paths, expected, labels) {
  if (!length(paths)) return(invisible(TRUE))
  got <- unname(tools::md5sum(paths))
  bad <- is.na(got) | got != expected
  if (any(bad)) {
    stop("HCD file(s) differ from the paper's input snapshot: ",
         paste(labels[bad], collapse = ", "),
         ". Check the archive version and original CSV line endings.", call. = FALSE)
  }
  invisible(TRUE)
}

# Carry the form's verification token and authentication cookie in a dedicated handle.
hcd_login <- function(email = Sys.getenv("HMD_EMAIL"), password = Sys.getenv("HMD_PASSWORD")) {
  if (!requireNamespace("httr", quietly = TRUE))
    stop("Install the httr package to use --download.", call. = FALSE)
  if (interactive() && !nzchar(email)) email <- readline("HMD email: ")
  if (interactive() && !nzchar(password) && requireNamespace("askpass", quietly = TRUE))
    password <- askpass::askpass("HMD password")
  if (!nzchar(email) || is.null(password) || !nzchar(password))
    stop("Set HMD_EMAIL and HMD_PASSWORD in your private environment.", call. = FALSE)

  handle <- httr::handle(hcd_base)
  login_url <- paste0(hcd_base, "/Account/Login")
  page <- httr::GET(login_url, handle = handle, httr::timeout(60))
  httr::stop_for_status(page, task = "load the HMD login page")
  html <- httr::content(page, as = "text", encoding = "UTF-8")
  tag <- regmatches(html, regexpr('<input[^>]*name="__RequestVerificationToken"[^>]*>', html))
  value <- regmatches(tag, regexec('value="([^"]+)"', tag))
  if (length(value) != 1L || length(value[[1]]) != 2L)
    stop("HMD login form has no verification token.", call. = FALSE)
  response <- httr::POST(
    login_url, handle = handle, httr::timeout(60), encode = "form",
    body = list(Email = email, Password = password, ReturnUrl = "/",
                `__RequestVerificationToken` = value[[1]][2])
  )
  httr::stop_for_status(response, task = "log in to HMD")
  if (grepl("/Account/Login", response$url, ignore.case = TRUE))
    stop("Login did not complete. Check your HMD account and credentials.", call. = FALSE)
  handle
}

# Read only the required CSVs. Check every extracted file before updating the cache.
install_hcd_archive <- function(archive, missing_inputs) {
  members <- utils::unzip(archive, list = TRUE)$Name
  # Some macOS archives also contain metadata with the same basenames.
  members <- members[!grepl("(^|/)__MACOSX/", members)]
  available <- basename(members)
  if (anyDuplicated(available[available %in% missing_inputs$file]))
    stop("The archive contains ambiguous HCD filenames.", call. = FALSE)
  idx <- match(missing_inputs$file, available)
  if (anyNA(idx))
    stop("Missing from HCD archive: ", paste(missing_inputs$file[is.na(idx)], collapse = ", "),
         call. = FALSE)
  scratch <- tempfile("hcd-inputs-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  utils::unzip(archive, files = members[idx], exdir = scratch, junkpaths = TRUE)
  staged <- file.path(scratch, missing_inputs$file)
  check_hcd_hashes(staged, missing_inputs$md5, missing_inputs$file)

  for (i in seq_along(staged)) {
    dest <- missing_inputs$path[i]
    parent <- dirname(dest)
    if (!dir.exists(parent) && !dir.create(parent, recursive = TRUE) && !dir.exists(parent))
      stop("Could not create ", parent, call. = FALSE)
    # Stage on the same filesystem to avoid leaving a partially written input.
    tmp <- tempfile(".hcd-", tmpdir = parent)
    on.exit(unlink(tmp), add = TRUE, after = FALSE)
    if (!file.copy(staged[i], tmp)) stop("Could not stage ", dest, call. = FALSE)
    if (!file.exists(dest) && !file.rename(tmp, dest) && !file.exists(dest))
      stop("Could not install ", dest, call. = FALSE)
    unlink(tmp)
  }
}

prepare_hcd <- function(args = character()) {
  from_web <- identical(args, "--download")
  from_zip <- length(args) == 2L && identical(args[1], "--archive")
  if (length(args) && !from_web && !from_zip)
    stop("Usage: Rscript 1_download_hcd_data.R [--archive <zip> | --download]", call. = FALSE)
  inputs <- hcd_inputs()
  present <- file.exists(inputs$path)
  check_hcd_hashes(inputs$path[present], inputs$md5[present], inputs$file[present])
  if (!all(present)) {
    if (!from_web && !from_zip) {
      stop(sum(!present), " HCD files missing. First expected path: ", inputs$path[!present][1],
           ". Set HCD_DATA_DIR, supply --archive <zip>, or run with --download.", call. = FALSE)
    }
    if (from_web) {
      handle <- hcd_login()
      archive <- tempfile(fileext = ".zip")
      on.exit(unlink(archive), add = TRUE)
      response <- httr::GET(hcd_archive_url, handle = handle, httr::timeout(900),
                            httr::write_disk(archive, overwrite = TRUE))
      httr::stop_for_status(response, task = "download the HCD archive")
      if (grepl("/Account/Login", response$url, ignore.case = TRUE) ||
          grepl("text/html", httr::headers(response)[["content-type"]], fixed = TRUE))
        stop("HMD did not return a ZIP file. Check your account access.", call. = FALSE)
    } else {
      archive <- normalizePath(args[2], mustWork = TRUE)
    }
    install_hcd_archive(archive, inputs[!present, ])
    check_hcd_hashes(inputs$path, inputs$md5, inputs$file)
  }
  message(nrow(inputs), " HCD input files match the paper's local snapshot.")
  invisible(inputs)
}

if (sys.nframe() == 0L) prepare_hcd(commandArgs(trailingOnly = TRUE))
