test_that("distinct rankings survive batch boundaries and distinguish missing RI", {
  f <- tempfile(fileext = ".msp")
  writeLines(c("Name: A", "CAS: 64-17-5", "RI_DB5: 1002", "Num Peaks: 3", "43 100; 57 70; 71 20;", "",
    "Name: alias", "CAS: 64-17-5", "RI_DB5: 1001", "Num Peaks: 3", "43 100; 57 70; 71 20;", "",
    "Name: B", "RI_DBWAX: 1500", "Num Peaks: 3", "43 100; 57 69; 71 20;", "",
    "Name: C", "RI_DB5: 1350", "Num Peaks: 3", "43 100; 57 67; 71 20;", "",
    "Name: D", "Num Peaks: 1", "43 100;"), f)
  q <- matrix(rep(c(100,70,20),2), 2, byrow=TRUE, dimnames=list(NULL,c("43","57","71")))
  check <- function(lib, batch) {
    x <- librarySearchEvidence(q, lib, ri=c(1000, NA), phase="DB5", method="cosine",
      n_matches=3, distinct=TRUE, min_shared=3, batch_size=batch, ncores=1)
    m <- x$spectral$matches
    expect_equal(m$name[m$query==1], c("alias","B","C"))
    expect_equal(m$ri_status[m$query==1], c("compatible","missing_reference_ri","outside_tolerance"))
    expect_true(all(m$ri_status[m$query==2]=="missing_query_ri"))
    expect_equal(x$phase$matches$name, "alias")
    expect_true(all(m$shared_ions==3))
    m
  }
  lib <- readMSP(f)
  expect_equal(check(lib,1),check(lib,5))
  if (requireNamespace("RSQLite",quietly=TRUE)) {
    db <- readMSP(f,backend="sqlite",db_file=tempfile(fileext=".sqlite"))
    expect_equal(check(db,2)$name,check(lib,3)$name)
    con <- DBI::dbConnect(RSQLite::SQLite(),db$path)
    DBI::dbExecute(con,"ALTER TABLE retentionIndices RENAME TO retention_indices")
    DBI::dbDisconnect(con)
    expect_equal(check(db,2)$name,check(lib,3)$name)
    expect_equal(nrow(retentionIndices(db,phase="DB5")),3L)
  }
})
