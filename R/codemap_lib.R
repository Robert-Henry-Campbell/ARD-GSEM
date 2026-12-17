# Copied on 17 Dec 2026 from /mnt/sdg/robert/ardmr/GWAS/R/codemap_lib.R (the UK Biobank cause-count project, not under git), unchanged
# below this note. Used by nonukb/scripts/build_ukb_outcome_map.R for the outcomes of the benchmarks (plan 9.5).

# codemap_lib.R — rolling UKB ICD-10 codes (coding 19) up into GBD ARD causes.
#
# The GBD mapping strings (column `ICD10` of the ARD tables) are written in ICD-10-CM style
# (ranges such as "I20-I21.6, I21.9-I25.9", sub-code endpoints with 2-3 decimals, spinal-region
# tokens such as "M47.25-M47.28"). UKB hospital codes are WHO ICD-10 (3-5 characters, no dots).
# Codes are matched at the resolution both share: the WHO 4-character subcategory, plus the
# 5th-character spinal region where a token specifies one. Pure functions; used by
# R/03_codemap.R, R/04_unit_counts.R, R/06_review_apply.R, R/07_scores.R and tests/t00_codemap.R.

# ---- coding 19 -------------------------------------------------------------------------------
# Returns one row per ICD-10 code of UKB data-coding 19 with the fields the matcher needs.
build_coding19 <- function(codings_csv) {
  cod <- data.table::fread(codings_csv, colClasses = "character", showProgress = FALSE)
  c19 <- cod[coding_name == "data_coding_19", .(code = trimws(code), meaning, parent_code = trimws(parent_code))]
  # chapter / block by walking the parent chain (codes -> 3-char -> "Block Axx-Ayy" -> "Chapter N")
  par <- setNames(c19$parent_code, c19$code)
  up <- function(x) { p <- par[x]; ifelse(is.na(p), "", p) }
  block <- chapter <- rep("", nrow(c19))
  cur <- c19$code
  for (i in 1:6) {
    cur <- up(cur)
    block[startsWith(cur, "Block") & block == ""] <- cur[startsWith(cur, "Block") & block == ""]
    chapter[startsWith(cur, "Chapter")] <- cur[startsWith(cur, "Chapter")]
  }
  c19[, block := block][, chapter := chapter]
  c19 <- c19[grepl("^[A-Z][0-9]{2}", code)]                # drop the chapter/block rows
  c19[, cat := substr(code, 1, 3)]
  c19[, pos := icd_pos(cat)]
  ch4 <- substr(c19$code, 4, 4); ch5 <- substr(c19$code, 5, 5)
  c19[, d1 := ifelse(grepl("^[0-9]$", ch4), suppressWarnings(as.integer(ch4)), NA_integer_)]
  c19[, region := ifelse(grepl("^[0-9]$", ch5), suppressWarnings(as.integer(ch5)), NA_integer_)]
  c19[, sub := pos + d1 / 10]
  c19[, is_bare := is.na(d1)]                              # 3-character codes and 'X' placeholders (I21X, M45X0)
  kids <- c19[!is.na(d1) & nchar(code) == 4, unique(cat)]
  c19[, has_kids := cat %in% kids]
  c19[, title := sub("^[A-Z][0-9]{2}(\\.[0-9A-Z]+)?\\s+", "", meaning)]
  c19[]
}

icd_pos <- function(code3) (match(substr(code3, 1, 1), LETTERS) - 1L) * 100L + as.integer(substr(code3, 2, 3))

# ---- GBD cause tables ------------------------------------------------------------------------
# Standardise one ARD list (long table from the .rda / .csv) to one row per selected cause.
read_ard_causes <- function(rda_path, mapping_column = "ICD10") {
  e <- new.env(); nm <- load(rda_path, envir = e); d <- data.table::as.data.table(get(nm[1], envir = e))
  setnames(d, c("Cause Name", "Cause ID", "Cause Hierarchy Level", mapping_column, "cause_level_1", "cause_level_2", "cause_level_3", "cause_level_4"),
           c("name", "id", "level", "icd10", "parent1", "parent2", "parent3", "parent4"), skip_absent = TRUE)
  keep <- c("name", "id", "level", "icd10", "parent1", "parent2", "parent3", "parent4", "MK_Tau_opt", "MK_p_value_opt", "q_bh", "prop_sig", "p_one")
  keep <- intersect(keep, names(d))
  causes <- unique(d[, ..keep])
  setnames(causes, c("MK_Tau_opt", "MK_p_value_opt"), c("tau", "mk_p"), skip_absent = TRUE)
  causes <- causes[!is.na(level)]
  causes[, level := as.integer(level)]
  causes[, id := as.character(id)]
  causes[, mappable := !is.na(icd10) & nzchar(trimws(icd10))]
  setorder(causes, level, name)
  causes[]
}

# ---- tokens ---------------------------------------------------------------------------------
# Split one mapping string into normalised tokens; every transformation is logged in `issues`.
# token_rule_choice: named list, token -> "default" | "alternative" (review-page setting).
normalise_tokens <- function(icd10_string, cm, token_rule_choice = list()) {
  toks <- trimws(unlist(strsplit(unlist(strsplit(icd10_string, ",")), "\\s+")))
  toks <- unique(toks[nzchar(toks)])
  rows <- list(); issues <- list()
  add_issue <- function(token, endpoint, action, detail = "") issues[[length(issues) + 1]] <<- data.table(token = token, endpoint = endpoint, action = action, detail = detail)
  for (t in toks) {
    ends <- trimws(unlist(strsplit(t, "-")))
    if (length(ends) > 2 || !length(ends)) stop("Cannot parse token: ", t)
    # explicit per-token rules (review-page decisions)
    if (t %in% names(cm$token_rules)) {
      rule <- cm$token_rules[[t]]
      choice <- if (!is.null(token_rule_choice[[t]])) token_rule_choice[[t]] else "default"
      if (choice == "default" && identical(rule$default, "drop_token")) { add_issue(t, NA, "token_rule_drop", "dropped (default rule)"); next }
      if (choice == "alternative" && !is.null(rule$alternative$override_endpoint)) {
        ov <- rule$alternative$override_endpoint
        for (k in names(ov)) if (k %in% ends) { ends[ends == k] <- ov[[k]]; add_issue(t, k, "token_rule_override", paste0(k, " -> ", ov[[k]])) }
      }
    }
    if (isTRUE(cm$strip_trailing_dot)) for (k in seq_along(ends)) if (grepl("\\.$", ends[k])) { add_issue(t, ends[k], "strip_dot", sub("\\.$", "", ends[k])); ends[k] <- sub("\\.$", "", ends[k]) }
    for (k in seq_along(ends)) if (ends[k] %in% names(cm$endpoint_overrides)) { add_issue(t, ends[k], "override", paste0(ends[k], " -> ", cm$endpoint_overrides[[ends[k]]])); ends[k] <- cm$endpoint_overrides[[ends[k]]] }
    if (isTRUE(cm$drop_icd10cm_endpoints) && any(grepl("^[A-Z][0-9]?[A-Z]", ends))) { add_issue(t, paste(ends, collapse = "-"), "drop_icd10cm", "ICD-10-CM-only code"); next }
    bad <- !grepl(cm$endpoint_grammar, ends)
    if (any(bad)) stop(sprintf("Endpoint '%s' of token '%s' does not match the grammar; add a rule to config", paste(ends[bad], collapse = ","), t))
    rows[[length(rows) + 1]] <- data.table(token = t, start = ends[1], end = ends[length(ends)])
  }
  list(tokens = if (length(rows)) rbindlist(rows) else data.table(token = character(), start = character(), end = character()),
       issues = if (length(issues)) rbindlist(issues) else data.table(token = character(), endpoint = character(), action = character(), detail = character()))
}

# Closed intervals at WHO 4-character resolution (extra decimals truncated outward) + spinal regions.
token_intervals <- function(tokens, spinal_region_tokens = TRUE) {
  if (!nrow(tokens)) return(data.table(lo = numeric(), hi = numeric(), spinal = logical(), rl = integer(), rh = integer(), token = character()))
  dec <- function(e) ifelse(grepl("\\.", e), sub("^[A-Z][0-9]{2}\\.", "", e), "")
  d1  <- function(e) { d <- dec(e); ifelse(nzchar(d), suppressWarnings(as.integer(substr(d, 1, 1))), NA_integer_) }
  last <- function(d) suppressWarnings(as.integer(substr(d, nchar(d), nchar(d))))
  ds <- dec(tokens$start); de <- dec(tokens$end)
  spinal <- spinal_region_tokens & substr(tokens$start, 1, 1) == "M" & nchar(ds) >= 2 & nchar(de) >= 2
  data.table(lo = icd_pos(tokens$start) + ifelse(is.na(d1(tokens$start)), 0L, d1(tokens$start)) / 10,
             hi = icd_pos(tokens$end)   + ifelse(is.na(d1(tokens$end)),   9L, d1(tokens$end))   / 10,
             spinal = spinal,
             rl = ifelse(spinal, last(ds), NA_integer_), rh = ifelse(spinal, last(de), NA_integer_),
             token = tokens$token)
}

# Logical vector over c19 rows: which codes one cause's intervals capture (before the majority rule).
match_intervals <- function(c19, iv, unspecific = list(whole_category = TRUE, no_children_any_touch = TRUE)) {
  hit <- rep(FALSE, nrow(c19)); eps <- 1e-9
  for (k in seq_len(nrow(iv))) {
    h <- !is.na(c19$sub) & c19$sub >= iv$lo[k] - eps & c19$sub <= iv$hi[k] + eps
    if (iv$spinal[k]) {
      h <- h & (is.na(c19$region) | (c19$region >= iv$rl[k] & c19$region <= iv$rh[k]))
    } else {
      if (isTRUE(unspecific$whole_category))
        h <- h | (c19$is_bare & iv$lo[k] <= c19$pos + eps & iv$hi[k] >= c19$pos + 0.9 - eps)
      if (isTRUE(unspecific$no_children_any_touch))
        h <- h | (c19$is_bare & !c19$has_kids & iv$lo[k] <= c19$pos + 0.9 + eps & iv$hi[k] >= c19$pos - eps)
    }
    hit <- hit | h
  }
  hit
}

# ---- membership matrix ----------------------------------------------------------------------
# M[code, cause] = TRUE when the code belongs to the cause's mapping (after all rules).
build_membership <- function(c19, causes, cm, token_rule_choice = list()) {
  causes <- causes[mappable == TRUE]
  nC <- nrow(causes); nK <- nrow(c19)
  M <- matrix(FALSE, nK, nC, dimnames = list(c19$code, causes$id))
  issues <- list(); ntok <- integer(nC); ntok_raw <- integer(nC)
  for (j in seq_len(nC)) {
    nt <- normalise_tokens(causes$icd10[j], cm, token_rule_choice)
    ntok_raw[j] <- length(unique(trimws(unlist(strsplit(unlist(strsplit(causes$icd10[j], ",")), "\\s+")))))
    ntok[j] <- nrow(nt$tokens)
    if (nrow(nt$issues)) issues[[length(issues) + 1]] <- cbind(cause_id = causes$id[j], cause_name = causes$name[j], nt$issues)
    iv <- token_intervals(nt$tokens, isTRUE(cm$spinal_region_tokens))
    M[, j] <- match_intervals(c19, iv, cm$unspecific_codes)
  }
  # unspecific codes (3-character or 'X') whose category has 4-character children: majority rule
  maj <- list(); thr <- cm$unspecific_codes$majority_of_children
  if (!is.null(thr)) {
    kid_idx <- split(which(!c19$is_bare & nchar(c19$code) == 4), c19$cat[!c19$is_bare & nchar(c19$code) == 4])
    for (i in which(c19$is_bare & c19$has_kids)) {
      kids <- kid_idx[[c19$cat[i]]]; if (is.null(kids)) next
      frac <- colMeans(M[kids, , drop = FALSE])
      add <- which(frac > thr & !M[i, ])
      if (length(add)) { M[i, add] <- TRUE; maj[[length(maj) + 1]] <- data.table(code = c19$code[i], cause_id = causes$id[add], cause_name = causes$name[add], share_of_children = round(frac[add], 3)) }
    }
  }
  # chapters excluded from level-2 (aggregate) memberships, e.g. symptom codes (R)
  excl <- cm$residual_exclude_chapters
  if (length(excl)) for (ch in excl) M[startsWith(c19$code, ch), causes$level == 2] <- FALSE
  list(M = M, causes = causes, ntok = ntok, ntok_raw = ntok_raw,
       issues = if (length(issues)) rbindlist(issues) else data.table(),
       majority = if (length(maj)) rbindlist(maj) else data.table(code = character(), cause_id = character(), cause_name = character(), share_of_children = numeric()))
}

# ---- units ----------------------------------------------------------------------------------
# Most specific selected cause: drop any member that is an ancestor of another member; surviving
# level-2 members become residual units. Returns one row per mapped code.
resolve_units <- function(M, causes, c19) {
  idx <- which(rowSums(M) > 0)
  out <- vector("list", length(idx))
  lvl <- causes$level; nm <- causes$name; p2 <- causes$parent2; p3 <- causes$parent3; id <- causes$id
  for (n in seq_along(idx)) {
    i <- idx[n]; mem <- which(M[i, ])
    keep <- rep(TRUE, length(mem))
    if (length(mem) > 1) for (a in seq_along(mem)) for (b in seq_along(mem)) if (a != b && lvl[mem[a]] < lvl[mem[b]] && nm[mem[a]] %in% c(p2[mem[b]], p3[mem[b]])) keep[a] <- FALSE
    u <- mem[keep]
    out[[n]] <- data.table(code = c19$code[i],
                           unit_id = paste(ifelse(lvl[u] == 2, paste0("R", id[u]), id[u]), collapse = "|"),
                           unit = paste(ifelse(lvl[u] == 2, paste0("[residual] ", nm[u]), nm[u]), collapse = "|"),
                           unit_level = max(lvl[u]), n_units = length(u),
                           memberships = paste(sprintf("%s [L%d]", nm[mem], lvl[mem]), collapse = "|"))
  }
  res <- rbindlist(out)
  res[, shared := n_units > 1]
  res[]
}

# Table of units (one row per unit) from a resolved code table.
unit_table <- function(res, causes) {
  u <- res[, .(unit_id = unlist(strsplit(unit_id, "|", fixed = TRUE)), unit = unlist(strsplit(unit, "|", fixed = TRUE))), by = code]
  ut <- u[, .(n_codes = .N, n_categories = length(unique(substr(code, 1, 3))), categories = paste(sort(unique(substr(code, 1, 3))), collapse = " ")), by = .(unit_id, unit)]
  ut[, cause_id := sub("^R", "", unit_id)][, residual := startsWith(unit_id, "R")]
  ut <- merge(ut, causes[, .(cause_id = id, level, parent2, parent3, tau, mk_p, q_bh, prop_sig)], by = "cause_id", all.x = TRUE)
  setorder(ut, residual, level, unit)
  ut[]
}

# ---- participant codes ----------------------------------------------------------------------
# Normalise raw 41270 values: trim, upper-case, 'X' placeholder 4th character -> bare category.
normalise_41270 <- function(x) {
  x <- toupper(trimws(x))
  ifelse(nchar(x) >= 4 & substr(x, 4, 4) == "X", substr(x, 1, 3), x)
}

# Look up unit ids for a vector of (normalised) codes against an approved map (data.table with
# columns code, unit_id where unit_id may be "a|b"). The map was built over every coding-19 code, so a
# valid coding-19 code that the map leaves out stays unmapped; only a value outside coding 19 (never
# observed in field 41270) falls back to its bare 3-character category when that is mapped. Returns a
# character vector aligned with `codes` ("a|b" strings; NA when unmapped) with attribute "n_fallback"
# (codes resolved through the fallback). Vectorised: safe for millions of codes.
lookup_units <- function(codes, map, c19_codes) {
  key <- map$unit_id; names(key) <- map$code
  hit <- unname(key[codes])
  miss <- is.na(hit) & !(codes %in% c19_codes)
  if (any(miss)) hit[miss] <- unname(key[substr(codes[miss], 1, 3)])
  attr(hit, "n_fallback") <- sum(miss & !is.na(hit))
  hit
}

# Explode a (IID, code) table into distinct (IID, unit_id) rows using an approved map.
units_per_participant <- function(dt, map, c19_codes, id_cols = "IID") {
  hit <- lookup_units(dt$code, map, c19_codes)
  ok <- !is.na(hit)
  sp <- strsplit(hit[ok], "|", fixed = TRUE); n <- lengths(sp)
  out <- dt[ok, ..id_cols][rep(seq_len(.N), n)]
  out[, unit_id := unlist(sp)]
  unique(out)
}
