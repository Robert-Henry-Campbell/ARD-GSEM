# R/codemap_lib.R (copied from the cause-count project): token grammar and code assignments for the benchmarks' outcomes.
source(file.path(project_root, "R/codemap_lib.R"))
cfg <- read_config(file.path(project_root, "config/pipeline.yaml")); cm <- cfg$benchmarks$codemap

test_that("GBD's ICD-10-CM style tokens become WHO 4-character intervals, and malformed or CM-only tokens are handled", {
  skip_if_not(file.exists(cfg$refs$ukb_codings_csv)); c19 <- build_coding19(cfg$refs$ukb_codings_csv)
  cats_between <- function(a, b) sort(unique(c19$cat[c19$pos >= icd_pos(a) & c19$pos <= icd_pos(b)]))
  explode <- function(s, choice = list()) { nt <- normalise_tokens(s, cm, choice); iv <- token_intervals(nt$tokens, TRUE); sort(unique(c19$cat[match_intervals(c19, iv, cm$unspecific_codes)])) }
  expect_identical(explode("C8-D24.9"), c(cats_between("C80", "C99"), cats_between("D00", "D24")))
  expect_identical(explode("E90-E998"), "E90"); expect_length(explode("E47-E49."), 0)
  nt <- normalise_tokens("C4A, C7A00-C7B8, D3A00-D3A8", cm); expect_equal(nrow(nt$tokens), 0); expect_true(all(nt$issues$action == "drop_icd10cm"))
  expect_identical(explode("J60-J60.0"), "J60"); expect_identical(explode("C56-C56.2, C56.9"), "C56")          # bare categories without children
  expect_true(all(c("E10", "E11", "E14") %in% explode("E10-E10.11, E10.3-E11.1, E11.3-E12.1, E12.3-E13.11, E13.3-E14.1, E14.3-E14.9")))
})

test_that("the outcome map sends known codes to the right GBD cause", {
  m <- file.path(project_root, "nonukb/map_draft/ukb_outcome_map.tsv"); skip_if_not(file.exists(m)); m <- fread(m, colClasses = "character")
  cause_of <- function(cd) { u <- m$cause[m$code == cd]; if (length(u)) u else "" }
  for (f in list(c("I21", "Ischemic heart disease"), c("I219", "Ischemic heart disease"), c("E11", "Diabetes mellitus"), c("C56", "Ovarian cancer"),
                 c("C61", "Prostate cancer"), c("N40", "Benign prostatic hyperplasia"), c("I639", "Stroke"), c("M160", "Osteoarthritis"), c("I48", "Atrial fibrillation and flutter"),
                 c("J449", "Chronic obstructive pulmonary disease"), c("C349", "Tracheal, bronchus, and lung cancer"), c("G309", "Alzheimer's disease and other dementias")))
    expect_identical(cause_of(f[1]), f[2], info = f[1])
  expect_identical(cause_of("I10"), ""); expect_identical(cause_of("R074"), ""); expect_identical(cause_of("S720"), "")     # hypertension, a symptom, an injury: not causes on the list
  k <- fread(file.path(project_root, "nonukb/map_draft/ukb_outcome_causes.tsv")); expect_equal(nrow(k), 58); expect_equal(as.vector(table(k$role)[c("in the model", "analysed, not in the model", "never in discovery")]), c(19, 22, 17))
})
