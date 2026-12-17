# Outcomes of the benchmarks (plan 9.5) from the UK Biobank extract, by the outcome map (nonukb/map_draft/ukb_outcome_map.tsv):
# every GBD cause each participant has, with the date it was first recorded. Sources: hospital diagnoses (41270, dated by 41280),
# causes of death (40001, 40002; dated by 40000) and the first cancer-registry record (40006; the extract has no date for it).

# Extract columns: one row per participant (eid, character) with the fields the benchmarks use.
bm_read_extract <- function(path, ids = NULL) {
  hdr <- names(fread(path, nrows = 0)); f <- function(p) hdr[grepl(p, hdr)]
  want <- c(age = "21022.0.0", sex = "31.0.0", genetic_sex = "22001.0.0", assess = "53.0.0", death_date = "40000.0.0", icd = "41270.0.0", icd_dates = "41280.0.all",
            cancer = "40006.0.0", eth = "21000.0.0", white_british = "22006.0.0", relatives = "22021.0.0", aneuploidy = "22019.0.0", het_miss = "22027.0.0")
  if (!all(want %in% hdr)) log_fatal("benchmarks", sprintf("extract lacks %s", paste(setdiff(want, hdr), collapse = ", ")))
  dc <- f("^4000[12]\\."); pcs <- f("^22009\\.0\\.([1-9]|10)$")
  d <- fread(path, select = c("eid", unname(want), dc, pcs), colClasses = "character", na.strings = "")
  setnames(d, unname(want), names(want)); setnames(d, dc, paste0("death_cause_", seq_along(dc))); setnames(d, pcs, paste0("gpc", sub("^22009\\.0\\.", "", pcs)))
  if (!is.null(ids)) d <- d[eid %in% as.character(ids)]
  d[]
}

# One row per (eid, cause_id) with the first dated record (NA when the cause is recorded only in the undated cancer registry).
bm_cause_records <- function(ph, map, c19_codes, censor = list(hes = "2022-10-31", death = "2022-12-19")) {
  hes <- pe_parse_icd(ph$eid, ph$icd, ph$icd_dates)[is.na(date) | date <= as.IDate(censor$hes), .(eid, code, date, source = "hospital")]
  can <- ph[!is.na(cancer), .(eid = as.character(eid), code = cancer, date = as.IDate(NA), source = "cancer registry")]
  dcols <- grep("^death_cause_", names(ph), value = TRUE); dd <- as.IDate(as.Date(ph$death_date))
  dth <- if (length(dcols)) melt(ph[, c("eid", dcols), with = FALSE][, eid := as.character(eid)], id.vars = "eid", value.name = "code", na.rm = TRUE)[, .(eid, code)] else data.table(eid = character(), code = character())
  dth[, `:=`(date = dd[match(eid, ph$eid)], source = "death")]; dth <- dth[!is.na(date) & date <= as.IDate(censor$death)]
  x <- rbind(hes, can, dth); x[, code := normalise_41270(code)]
  u <- lookup_units(x$code, map, c19_codes); ok <- !is.na(u); sp <- strsplit(u[ok], "|", fixed = TRUE)
  y <- x[ok][rep(seq_len(.N), lengths(sp))][, cause_id := unlist(sp)]
  y[, .(first_date = if (all(is.na(date))) as.IDate(NA) else min(date, na.rm = TRUE), dated = any(!is.na(date))), by = .(eid, cause_id)]
}

# Per participant: count of causes ever recorded (B1), of organ systems (B3), injuries (chapter S, negative control), death, the causes
# first recorded after the baseline visit with the years of follow-up (B3, accumulation), and hospital contact. causes: ukb_outcome_causes.tsv.
bm_outcomes <- function(ph, rec, causes, censor = list(hes = "2022-10-31", death = "2022-12-19"), injury_chapters = "S") {
  out <- data.table(eid = as.character(ph$eid), age = as.numeric(ph$age), sex = as.integer(round(as.numeric(ph$sex))), assess = as.IDate(as.Date(ph$assess)),
                    death_date = as.IDate(as.Date(ph$death_date)))
  out[, `:=`(age2 = age^2, death = as.integer(!is.na(death_date) & death_date <= as.IDate(censor$death)))]
  out[, fu_end := pmin(fifelse(death == 1L, death_date, as.IDate(censor$hes)), as.IDate(censor$hes))]
  out[, `:=`(fu_years = pmax(as.numeric(fu_end - assess), 1) / 365.25, age_exit_death = age + pmax(as.numeric(fifelse(death == 1L, death_date, as.IDate(censor$death)) - assess), 1) / 365.25)]
  r <- merge(rec, causes[, .(cause_id = as.character(cause_id), organ_system)], by = "cause_id")
  r <- merge(r, out[, .(eid, assess)], by = "eid"); r[, new := !is.na(first_date) & first_date > assess]
  cnt <- function(col, tab) { set(out, j = col, value = 0L); i <- match(tab$eid, out$eid); set(out, i = i[!is.na(i)], j = col, value = as.integer(tab$N[!is.na(i)])) }
  cnt("n_causes", r[, .(N = uniqueN(cause_id)), by = eid]); cnt("n_systems", r[, .(N = uniqueN(organ_system)), by = eid])
  cnt("n_new_causes", r[new == TRUE, .(N = uniqueN(cause_id)), by = eid])
  hes <- pe_parse_icd(ph$eid, ph$icd, ph$icd_dates)[is.na(date) | date <= as.IDate(censor$hes)]
  cnt("injury_count", hes[substr(code3, 1, 1) %in% injury_chapters, .(N = uniqueN(code3)), by = eid])
  cnt("n_hes_dates", hes[!is.na(date), .(N = uniqueN(date)), by = eid]); out[]       # hospital contact: distinct dates of a first inpatient diagnosis
}

# Per participant, how many of each factor's own diseases were ever recorded, by the FinnGen definitions of discovery (rec: bm_cause_records
# with nonukb/map_draft/ukb_indicator_map.tsv; factors: named list of endpoints). Adds columns own_<factor>.
bm_own_counts <- function(out, rec, factors) {
  for (f in names(factors)) { x <- rec[cause_id %in% factors[[f]], .(N = uniqueN(cause_id)), by = eid]; col <- paste0("own_", f)
    set(out, j = col, value = 0L); i <- match(x$eid, out$eid); set(out, i = i[!is.na(i)], j = col, value = as.integer(x$N[!is.na(i)])) }
  out[]
}

# Incident first diagnosis of one cause after baseline (B2): entry = age at baseline, exit = age at diagnosis or end of follow-up; NULL rows for
# participants who had it at baseline or only in the undated registry. sex_only: 1 or 2 to keep one sex, NA for both.
bm_incident <- function(out, rec, cause, sex_only = NA_integer_) {
  rc <- rec[cause_id == as.character(cause)]; d <- copy(out); i <- match(d$eid, rc$eid); d[, `:=`(first_date = rc$first_date[i], has = !is.na(i))]
  d <- d[!(has & (is.na(first_date) | first_date <= assess))]
  if (!is.na(sex_only)) d <- d[sex == sex_only]
  d[, event := as.integer(has & !is.na(first_date) & first_date <= fu_end)]
  d[, exit := age + pmax(as.numeric(fifelse(event == 1L, first_date, fu_end) - assess), 1) / 365.25]; d[]
}
