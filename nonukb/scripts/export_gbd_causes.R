# The 285 GBD causes tested for an age trend in incidence (both sexes), one row each, from the table this
# project's age-related cause list was built in. Statistics and ICD-10 lists are GBD's; nothing is computed.
#   Rscript scripts/export_gbd_causes.R <bothsex_all.rda> map_draft/gbd_causes.tsv
a <- commandArgs(TRUE); e <- new.env(); load(a[1], envir = e); d <- as.data.frame(e$bothsex_all)
d <- d[!duplicated(d[["Cause ID"]]), ]
o <- data.frame(id = d[["Cause ID"]], name = d[["Cause Name"]], level = d[["Cause Hierarchy Level"]], group = d$cause_level_1,
                parent2 = d$cause_level_2, parent3 = d$cause_level_3, tau = round(d$MK_Tau_opt, 4), q = signif(d$q_bh, 3),
                prop_countries = round(d$prop_sig, 4), trend = d$ARD_BH %in% TRUE, selected = d$ARD_selected %in% TRUE,
                icd10 = d[["ICD10"]], icd10_hospital = d[["ICD10 Used in Hospital/Claims Analyses"]])
stopifnot(nrow(o) == 285, sum(o$selected) == 123)
write.table(o[order(o$id), ], a[2], sep = "\t", quote = FALSE, row.names = FALSE, na = "")
