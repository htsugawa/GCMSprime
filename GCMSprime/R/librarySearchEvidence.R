search_chemical_key <- function(meta) {
  cas <- trimws(as.character(meta$cas))
  digits <- sub("^0+", "", gsub("-", "", cas, fixed = TRUE))
  shape <- !is.na(cas) & grepl("^[0-9-]+$", cas) & grepl("^[0-9]{5,10}$", digits)
  raw <- unique(digits[shape])
  valid <- vapply(strsplit(raw, "", fixed = TRUE), function(s) {
    d <- as.integer(s)
    sum(rev(head(d, -1L)) * seq_len(length(d)-1L)) %% 10L == tail(d, 1L)
  }, logical(1))
  name <- tolower(trimws(gsub("[[:space:]]+", " ", as.character(meta$name))))
  fallback <- ifelse(is.na(name) | !nzchar(name), paste0("id:", meta$id), paste0("name:", name))
  ifelse(shape & digits %in% raw[valid], paste0("cas:", digits), fallback)
}

#' Compare phase-specific and unrestricted spectral library evidence
#'
#' The two searches rank candidates independently. A better spectral match
#' without a measured index for the selected phase remains available for review.
#' @inheritParams librarySearch
#' @param ... Other options for [librarySearch()], including method, n_matches,
#'   distinct, min_shared, ncores and unknown_phase.
#' @return A list with phase and spectral (GCMSmatches objects). Each returned
#'   match has ri_status: compatible, outside_tolerance, missing_reference_ri,
#'   or missing_query_ri. The latter takes precedence for an uncalibrated query.
#'   An unknown phase explicitly mapped by the caller is recorded in ri_assumed.
#'   No RI is imputed across columns or from an unrelated library record.
#' @examples
#' f <- tempfile(fileext = ".msp")
#' writeLines(c("Name: A", "RI_DB5: 1000", "Num Peaks: 2", "43 100; 57 50;",
#'              "Name: B", "Num Peaks: 2", "43 100; 57 75;"), f)
#' x <- matrix(c(100, 75), 1, dimnames = list(NULL, c("43", "57")))
#' librarySearchEvidence(x, readMSP(f), ri = 1001, method = "cosine")$spectral$matches
#' @export
librarySearchEvidence <- function(x, library, calibration = NULL, ri = NULL,
                                  phase = c("DB5", "DB1", "DBWAX"), ri_tolerance = 30, ...) {
  phase <- match.arg(phase)
  if (length(ri_tolerance) != 1L || !is.numeric(ri_tolerance) ||
      !is.finite(ri_tolerance) || ri_tolerance < 0) stop("Supply a finite nonnegative RI tolerance.")
  spectral <- librarySearch(x, library, calibration = calibration, ri = ri, phase = phase,
                            ri_tolerance = Inf, ...)
  constrained <- librarySearch(x, library, calibration = spectral$calibration,
                               ri = spectral$queries$query_RI, phase = phase,
                               ri_tolerance = ri_tolerance, ...)
  for (field in intersect(c("retention_coordinate", "peak_onset", "narrow_width"), names(spectral$queries)))
    constrained$queries[[field]] <- spectral$queries[[field]]
  label <- function(result) {
    h <- result$matches
    status <- rep("compatible", nrow(h))
    if (nrow(h)) {
      status[which(abs(h$delta_RI) > ri_tolerance)] <- "outside_tolerance"
      status[is.na(h$library_RI)] <- "missing_reference_ri"
      status[is.na(h$query_RI)] <- "missing_query_ri"
    }
    result$matches$ri_status <- status
    result
  }
  list(phase = label(constrained), spectral = label(spectral))
}
