#!/usr/bin/env Rscript
# Outcomes of the benchmarks (plan 9.5): every UK Biobank ICD-10 code (coding 19) -> the 58 age-related GBD causes of the rule (section 2.3),
# with GBD's ICD-10 list (its hospital list where the main one is empty) and the cause-count project's rules (R/codemap_lib.R). Each cause
# carries its organ system (GBD level 2) and its place in this analysis: in the model (19), analysed but not modelled (22), never in discovery (17).
#   Rscript nonukb/scripts/build_ukb_outcome_map.R <config>  -> nonukb/map_draft/ukb_outcome_map.tsv, ukb_outcome_causes.tsv
suppressPackageStartupMessages(library(data.table)); for (f in c("utils", "codemap_lib")) source(sprintf("R/%s.R", f))
cfg <- read_config(commandArgs(TRUE)[1]); cm <- cfg$benchmarks$codemap; o <- function(...) file.path(cfg$paths$output_dir, "bothsex_meta", ...)
c19 <- build_coding19(cfg$refs$ukb_codings_csv)
ind <- fread("nonukb/map_draft/indicator_list.tsv", colClasses = "character"); g <- fread("nonukb/map_draft/gbd_causes.tsv", colClasses = "character")
causes <- g[match(ind$indicator, name), .(name, id, level = as.integer(level), icd10 = fifelse(nzchar(trimws(icd10)), icd10, icd10_hospital), parent2, parent3)]
causes[, `:=`(mappable = nzchar(trimws(icd10)), list_used = fifelse(nzchar(trimws(g$icd10[match(name, g$name)])), "main", "hospital"))]
env <- new.env(); load(file.path(cfg$paths$manifest_dir, "bothsex_meta_manifest.rda"), envir = env); analysed <- as.data.table(get(ls(env)[1], envir = env))$phenotype
model <- readRDS(o("cfa/model_spec.rds"))$general_traits; ep <- ind$finngen_endpoint[match(causes$name, ind$indicator)]
causes[, role := fcase(ep %in% model, "in the model", ep %in% analysed, "analysed, not in the model", default = "never in discovery")]
bm <- build_membership(c19, causes, cm); res <- resolve_units(bm$M, bm$causes, c19)
causes[, n_codes := colSums(bm$M)[id]]; causes[, n_categories := vapply(id, function(k) length(unique(c19$cat[bm$M[, k]])), 0L)]
stopifnot(nrow(causes) == 58L, all(causes$n_codes > 0))
fwrite(res[, .(code, cause_id = unit_id, cause = unit, n_causes = n_units)], "nonukb/map_draft/ukb_outcome_map.tsv", sep = "\t")
fwrite(causes[order(parent2, name), .(cause_id = id, cause = name, gbd_level = level, organ_system = parent2, role, icd10_list = list_used, n_codes, n_categories)], "nonukb/map_draft/ukb_outcome_causes.tsv", sep = "\t")
cat("codes mapped:", nrow(res), "| shared by two causes:", res[n_units > 1, .N], "\n"); print(causes[, .N, by = role]); print(causes[, .N, by = parent2][order(-N)])
if (nrow(bm$issues)) { cat("token issues:\n"); print(unique(bm$issues[, .(cause_name, token, action)])) }
