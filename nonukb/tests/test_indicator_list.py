"""The disease rule (scripts/build_indicator_list.py) and the overlap measure.  python3 -I nonukb/tests/test_indicator_list.py"""
import csv, os, sys, unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
sys.dont_write_bytecode = True
import build_indicator_list as B, code_sets as X, match_cohorts as M  # noqa: E402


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

    def test_code_list_parser(self):
        leaves = {"I350", "I351", "I270", "G12"}
        self.assertEqual(B.icd_leaves("I35-I35.9, I27.0", leaves), {"I350", "I351", "I270"})


class CommittedList(unittest.TestCase):
    """The tracked tables obey the rule."""
    def setUp(self):
        with open(os.path.join(HERE, "..", "map_draft", "indicator_list.tsv"), newline="") as f:
            self.rows = list(csv.DictReader(f, delimiter="\t"))
        self.yes = [r for r in self.rows if r["candidate"] == "yes"]

    def test_counts(self):
        self.assertEqual((len(self.rows), len(self.yes)), (70, 54))

    def test_every_candidate_passes_and_phenotypes_are_unique(self):
        for r in self.yes:
            self.assertGreaterEqual(float(r["overlap"]), 0.5, r["indicator"])
            self.assertGreaterEqual(float(r["endpoint_within_cause"]), 0.75, r["indicator"])
        self.assertEqual(len({r["finngen_endpoint"] for r in self.yes}), len(self.yes))

    def test_one_sex_diseases_take_one_sex_analyses(self):
        with open(os.path.join(HERE, "..", "map_draft", "candidate_cohorts.tsv"), newline="") as f:
            got = {r["indicator"]: (r["mvp_phecode"], r["allofus_phecodeX"]) for r in csv.DictReader(f, delimiter="\t") if r["sex"] != "both" and r["meets_floor"] == "yes"}
        self.assertEqual(got, {"Benign prostatic hyperplasia": ("600", "GU_602.1"), "Prostate cancer": ("185", "CA_107.2"), "Genital prolapse": ("618", "GU_623"),
                               "Breast cancer": ("174.11", "CA_105.1"), "Uterine cancer": ("", "CA_106.21"), "Ovarian cancer": ("", "CA_106.3")})


if __name__ == "__main__":
    unittest.main()
