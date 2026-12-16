"""The disease rule (scripts/build_indicator_list.py) and the overlap measure.  python3 -I nonukb/tests/test_indicator_list.py"""
import csv, os, sys, unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
sys.dont_write_bytecode = True
import build_indicator_list as B, check_mapping as K, code_sets as X, match_cohorts as M  # noqa: E402


def cause(name, level, parent3="", selected=True, group="Non-communicable diseases"):
    return dict(name=name, level=str(level), parent3=parent3 or name, selected="TRUE" if selected else "FALSE", group=group)


class Rule(unittest.TestCase):
    def test_subtypes_fold_into_a_listed_disease(self):
        g = B.group_causes([cause("Stroke", 3), cause("Ischemic stroke", 4, "Stroke"), cause("Other stroke", 4, "Stroke")])
        self.assertEqual(g, {"Stroke": {"Stroke", "Ischemic stroke", "Other stroke"}})

    def test_subtype_stands_alone_without_a_usable_parent(self):
        g = B.group_causes([cause("Urinary diseases", 3, selected=False), cause("Prostatic hyperplasia", 4, "Urinary diseases"),
                            cause("Other neoplasms", 3), cause("Intestinal neoplasms", 4, "Other neoplasms"), cause("Other benign neoplasms", 4, "Other neoplasms")])
        self.assertEqual(g, {"Prostatic hyperplasia": {"Prostatic hyperplasia"}, "Intestinal neoplasms": {"Intestinal neoplasms"}})

    def test_broad_groups_communicable_and_unselected_causes_never_enter(self):
        g = B.group_causes([cause("Cardiovascular diseases", 2), cause("Pneumonia", 3, group="Communicable"), cause("Asthma", 3, selected=False)])
        self.assertEqual(g, {})

    def test_infections_never_enter_not_even_through_a_subtype(self):
        g = B.group_causes([cause("Endocarditis", 3), cause("Fungal skin diseases", 3), cause("Bacterial skin diseases", 3),
                            cause("Cellulitis", 4, "Bacterial skin diseases"), cause("Psoriasis", 3)])
        self.assertEqual(g, {"Psoriasis": {"Psoriasis"}})

    def test_symptoms_and_diseases_defined_by_an_exposure_never_enter(self):
        g = B.group_causes([cause("Pruritus", 3), cause("Low back pain", 3), cause("Neck pain", 3), cause("Pneumoconiosis", 3), cause("Silicosis", 4, "Pneumoconiosis"),
                            cause("Coal workers pneumoconiosis", 4, "Pneumoconiosis"), cause("Interstitial lung disease and pulmonary sarcoidosis", 3)])
        self.assertEqual(set(g), {"Interstitial lung disease and pulmonary sarcoidosis"})
        self.assertEqual([B.excluded(cause(*c)) for c in (("Silicosis", 4, "Pneumoconiosis"), ("Pruritus", 3), ("Endocarditis", 3), ("Gout", 3))],
                         ["defined by an exposure", "a symptom or sign", "an infection", None])

    def test_both_thresholds(self):
        self.assertTrue(B.passes({"jw": 0.5, "precision": 0.75}))
        self.assertFalse(B.passes({"jw": 0.499, "precision": 1.0}))
        self.assertFalse(B.passes({"jw": 0.7, "precision": 0.749}))

    def test_choice_prefers_overlap_then_published_then_size_and_skips_variants(self):
        w = {c: 1.0 for c in ("A00", "A01", "A02")}
        e = lambda codes, n: dict(codes=set(codes), neff12=n)
        eps = {"WIDER_INCLAVO": e(["A00", "A01"], 9e5), "SMALL": e(["A00", "A01"], 10), "BIG": e(["A00", "A01"], 1000), "PART": e(["A00"], 1e6)}
        self.assertEqual(B.choose({"A00", "A01"}, eps, w, ())[0], "BIG")
        self.assertEqual(B.choose({"A00", "A01"}, eps, w, {"SMALL": "1"})[0], "SMALL")
        self.assertFalse(B.choose({"A02"}, eps, w, ())[2])

    def test_overlap_weights_codes_by_frequency(self):
        o = X.overlap({"I63", "I61"}, {"I63", "I60"}, {"I63": 90.0, "I61": 9.0, "I60": 1.0})
        self.assertAlmostEqual(o["jw"], 0.90)
        self.assertAlmostEqual(o["recall"], 90 / 99)
        self.assertAlmostEqual(o["precision"], 90 / 91)

    def test_overlap_takes_shares_of_a_code(self):
        o = X.overlap({"C50", "Z85"}, {"C50": 0.5, "D05": 1.0}, {"C50": 80.0, "Z85": 10.0, "D05": 10.0})
        self.assertAlmostEqual(o["jw"], 40 / 100)
        self.assertAlmostEqual(o["recall"], 40 / 90)
        self.assertAlmostEqual(o["precision"], 40 / 50)
        self.assertIsNone(X.overlap({"C50"}, {}, {}))

    def test_us_codes_fold_by_share_of_their_most_detailed_codes(self):
        pairs = [("Z85.0", "any gut"), ("Z85.00", "any gut"), ("Z85.07", "any gut"), ("Z85.07", "pancreas"), ("C50.011", "female"),
                 ("C50.021", "male"), ("E11.3211", "T2D"), ("E11.3212", "T2D"), ("N40", "prostate"), ("Q99.9", "not in the universe")]
        g = X.us_groups(pairs, {"Z850", "C500", "E113", "N40"})
        self.assertEqual(g, {"any gut": {"Z850": 1.0}, "pancreas": {"Z850": 0.5}, "female": {"C500": 0.5}, "male": {"C500": 0.5},
                             "T2D": {"E113": 1.0}, "prostate": {"N40": 1.0}})

    def test_a_chapter_range_does_not_hide_its_first_code(self):
        self.assertEqual(X.us_groups([("G20", "Parkinson's"), ("G20-G26", "movement")], {"G20"}), {"Parkinson's": {"G20": 1.0}})

    def test_a_match_is_scored_on_both_code_lists_and_the_larger_counts(self):
        w = {"M17": 6.0, "M19": 4.0}
        r = M.rank({"M17", "M19"}, {"hip": {"M19"}, "all": {"M17"}}, {"all": {"M17": 1.0, "M19": 1.0}, "none": {"X99": 1.0}}, w)
        self.assertEqual([(x[1], round(x[0], 3), round(x[2], 3), round(x[3], 3)) for x in r], [("all", 1.0, 0.6, 1.0), ("hip", 0.4, 0.4, 0.0)])

    def test_the_other_code_list_settles_a_tie(self):
        w = {"C43": 9.0, "Z85": 1.0}
        r = M.rank({"C43"}, {"a, dx or hx": {"C43"}, "b, dx": {"C43"}}, {"a, dx or hx": {"C43": 1.0, "Z85": 1.0}, "b, dx": {"C43": 1.0}}, w)
        self.assertEqual([x[1] for x in r], ["b, dx", "a, dx or hx"])
        self.assertEqual([x[1] for x in M.rank({"C43"}, {"b": {"C43"}, "a": {"C43"}}, {}, w)], ["a", "b"])      # still tied: by code

    def test_no_two_diseases_share_more_than_one_code(self):
        codes = {"hernia": {"K400", "K409", "K429"}, "obstruction": {"K400", "K429", "K566"}, "ileus": {"K567"}, "t2d": {"E112", "E119"}, "ckd": {"E112", "N189"}}
        r = {"Hernia": [(1.0, "hernia")], "Obstruction": [(0.6, "obstruction"), (0.5, "ileus")], "Diabetes": [(1.0, "t2d")], "Kidney": [(0.9, "ckd")], "Empty": []}
        self.assertEqual(M.drop_shared(r, codes.get), {"Hernia": "hernia", "Obstruction": "ileus", "Diabetes": "t2d", "Kidney": "ckd", "Empty": ""})
        r["Obstruction"].pop()
        self.assertEqual(M.drop_shared(r, codes.get)["Obstruction"], "")          # nothing left: no match in this cohort
        self.assertEqual(M.drop_shared(r, codes.get, limit=0)["Kidney"], "")      # the weaker overlap gives way

    def test_code_list_parser(self):
        leaves = {"I350", "I351", "I270", "G12"}
        self.assertEqual(B.icd_leaves("I35-I35.9, I27.0", leaves), {"I350", "I351", "I270"})


class MappingChecks(unittest.TestCase):
    """scripts/check_mapping.py"""
    def test_finngen_pattern_follows_included_endpoints_and_survives_a_loop(self):
        d = {"PARENT": dict(HD_ICD_9="", INCLUDE="CHILD|PARENT"), "CHILD": dict(HD_ICD_9="3320A", INCLUDE="$!$"), "UNUSED": dict(HD_ICD_9="$!$", INCLUDE="")}
        self.assertEqual(set(K.pattern("PARENT_EXALLC", d, "HD_ICD_9")), {"3320A"})
        self.assertEqual(K.pattern("UNUSED", d, "HD_ICD_9"), [])

    def test_finnish_letter_suffixes_are_dropped_but_icd10_letters_kept(self):
        self.assertEqual(K.matching({"3320", "3321"}, ["3320A"]), {"3320"})
        self.assertEqual(K.matching({"I200", "J200"}, ["I2[0-5]"]), {"I200"})
        self.assertEqual(K.matching({"I200"}, []), set())

    def test_only_the_most_detailed_codes_are_compared(self):
        self.assertEqual(K.detailed({"E11", "E112", "E1122", "N40"}), {"E1122", "N40"})

    def test_groups_roll_up_and_ranges_are_left_out(self):
        rows = [dict(vocabulary_id="ICD10CM", code="B35.1", phecode="nail"), dict(vocabulary_id="ICD10CM", code="B35-B49", phecode="nail"), dict(vocabulary_id="ICD9CM", code="110.1", phecode="nail")]
        g = K.us_groups(rows, {"nail": {"nail", "skin"}})
        self.assertEqual((g["ICD10CM"]["skin"], g["ICD9CM"]["nail"]), ({"B351"}, {"1101"}))

    def test_a_code_common_in_clinics_lowers_the_us_overlap(self):
        leaf, size = {"L03": {"cellulitis"}, "B35": {"fungal"}}, {"cellulitis": 1, "fungal": 1}
        a, b = K.profile({"L03"}, leaf, size), K.profile({"L03", "B35"}, leaf, size)
        self.assertAlmostEqual(K.us_overlap(a, b, {"cellulitis": 100.0, "fungal": 300.0}), 0.25)
        self.assertAlmostEqual(K.us_overlap(a, a, {}), 1.0)

    def test_shared_codes_count_once_per_four_characters(self):
        g = {"hernia": {"K4000", "K4001", "K429"}, "obstruction": {"K4000", "K4001", "K560"}, "gout": {"M109"}}
        self.assertEqual(K.shared(g), [("hernia", "obstruction", ["K400"])])


class CommittedList(unittest.TestCase):
    """The tracked tables obey the rule."""
    def setUp(self):
        with open(os.path.join(HERE, "..", "map_draft", "indicator_list.tsv"), newline="") as f:
            self.rows = list(csv.DictReader(f, delimiter="\t"))
        self.yes = [r for r in self.rows if r["candidate"] == "yes"]

    def test_counts(self):
        self.assertEqual((len(self.rows), len(self.yes)), (62, 49))
        self.assertFalse({r["indicator"] for r in self.rows} & set().union(*B.EXCLUDED.values()))

    def test_every_candidate_passes_and_phenotypes_are_unique(self):
        for r in self.yes:
            self.assertGreaterEqual(float(r["overlap"]), 0.5, r["indicator"])
            self.assertGreaterEqual(float(r["endpoint_within_cause"]), 0.75, r["indicator"])
        self.assertEqual(len({r["finngen_endpoint"] for r in self.yes}), len(self.yes))

    def cohorts(self):
        with open(os.path.join(HERE, "..", "map_draft", "candidate_cohorts.tsv"), newline="") as f:
            return {r["indicator"]: r for r in csv.DictReader(f, delimiter="\t")}

    def test_every_cohort_in_use_has_its_cases_and_controls(self):
        for k, r in self.cohorts().items():
            tot = 0
            for used, ca, co, neff in ((True, "fg_cases", "fg_controls", "fg_neff"), (r["mvp_phecode"], "mvp_cases_EUR", "mvp_controls_EUR", "mvp_neff_EUR"),
                                       (r["allofus_phecodeX"], "allofus_cases_EUR", "allofus_controls_EUR", "allofus_neff_EUR")):
                if used:
                    a, b, n = int(r[ca]), int(r[co]), int(r[neff]); tot += n
                    self.assertLess(abs(4 * a * b / (a + b) - n), 2, (k, ca))
            self.assertLess(abs(tot - int(r["neff_all_cohorts"])), 4, k)

    def test_decisions_of_16_december(self):
        c = self.cohorts(); pah, ileus = c["Pulmonary Arterial Hypertension"], c["Paralytic ileus and intestinal obstruction"]
        self.assertEqual(sum(r["meets_floor"] == "yes" for r in c.values()), 42)
        self.assertNotIn("Pruritus", c)
        self.assertNotIn("Decubitus ulcer", c)          # defined by an exposure, pressure (Robert, after the first models)
        self.assertEqual((c["Contact dermatitis"]["allofus_phecodeX"], c["Contact dermatitis"]["neff_all_cohorts"]), ("", c["Contact dermatitis"]["fg_neff"]))
        self.assertEqual((pah["mvp_phecode"], pah["meets_floor"]), ("", "no"))
        self.assertEqual((ileus["mvp_phecode"], ileus["allofus_phecodeX"], ileus["meets_floor"]), ("560", "", "yes"))
        self.assertEqual(c["Malignant skin melanoma"]["mvp_phecode"], "172.11")
        self.assertEqual((c["Upper digestive system diseases"]["mvp_phecode"], c["Upper digestive system diseases"]["allofus_phecodeX"]), ("", ""))

    def test_no_shared_codes_in_the_tracked_check(self):
        with open(os.path.join(HERE, "..", "checks", "mapping_shared_codes.tsv"), newline="") as f:
            self.assertLessEqual(max(int(r["n_four_character_codes"]) for r in csv.DictReader(f, delimiter="\t")), M.MAX_SHARED)

    def test_one_sex_diseases_take_one_sex_analyses(self):
        got = {k: (r["mvp_phecode"], r["allofus_phecodeX"]) for k, r in self.cohorts().items() if r["sex"] != "both" and r["meets_floor"] == "yes"}
        self.assertEqual(got, {"Benign prostatic hyperplasia": ("600", "GU_602.1"), "Prostate cancer": ("185", "CA_107.2"), "Genital prolapse": ("618", "GU_623"),
                               "Breast cancer": ("174.11", "CA_105.1"), "Uterine cancer": ("", "CA_106.21"), "Ovarian cancer": ("", "CA_106.3")})


    def test_the_rule_still_picks_finngens_own_pairs(self):
        with open(os.path.join(HERE, "..", "checks", "mapping_finngen_pairs.tsv"), newline="") as f:
            r = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual((len(r), sum(x["finngen_phecode"] == x["our_pick"] for x in r)), (327, 306))


if __name__ == "__main__":
    unittest.main()
