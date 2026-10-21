"""No biology generation: unit tests for measurement coverage and leakage gates."""
import importlib.util
import pathlib
import unittest

P=pathlib.Path(__file__).with_name("assay_audit.py")
spec=importlib.util.spec_from_file_location("assay_audit",P)
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

class CoverageTests(unittest.TestCase):
    def test_substitution_validation(self):
        self.assertEqual(m.mutations("A3C:F9Y"),("A3C","F9Y"))
        self.assertEqual(m.mutations("WT"),())
        with self.assertRaises(ValueError): m.mutations("A3C:A3G")
        with self.assertRaises(ValueError): m.mutations("A3A")
        with self.assertRaises(ValueError): m.mutations("A-3G")

    def test_20_substitution_requires_measured_labels(self):
        rows=[{"muts":(),"n":0,"log_signal":1.0},
              {"muts":("A3C",),"n":1,"log_signal":1.2},
              {"muts":("A3C","F9Y"),"n":2,"log_signal":1.25}]
        r=m.evaluate_family(rows)
        self.assertEqual(r["measured_variants_at_or_above_target"],0)
        self.assertFalse(r["target_20_mutant_claim_validated"])

    def test_20_substitution_can_be_counted_not_imputed(self):
        rows=[{"muts":tuple(f"A{i}C" for i in range(1,21)),"n":20,"log_signal":1.0}]
        result=m.evaluate_family(rows)
        self.assertTrue(result["target_20_mutant_measurements_exist"])
        self.assertFalse(result["target_20_mutant_claim_validated"])
        self.assertEqual(result["measured_variants_at_or_above_target"],1)

    def test_no_cross_homolog_v49_shortcut(self):
        p={"raw_sha256":"fake","valid_rows":2}
        r=m.audit([{"gene":"a","n":0,"muts":(),"log_signal":1.0},
                   {"gene":"b","n":0,"muts":(),"log_signal":1.0}],p)
        self.assertIn("NOT ELIGIBLE",r["v49_applicability"])
        self.assertFalse(r["claims"]["internal_v49_improvement"])

    def test_av_gfp_requires_gene_tag_and_parses_existing_log10_measurement(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            p=pathlib.Path(d)/"native.csv"
            p.write_text("aa_genotype_native,log_brightness\nwt,3.7\nA5C,3.2\n")
            with self.assertRaises(ValueError):
                m.load(p)
            rec, meta=m.load(p, "avGFP")
            self.assertEqual(meta["valid_rows"], 2)
            self.assertEqual(rec[0]["gene"], "avGFP")
            self.assertAlmostEqual(rec[0]["log_signal"],3.7)
            self.assertEqual(rec[1]["n"],1)
    def test_spearman_and_const(self):
        self.assertAlmostEqual(m.spearman([1,2,3],[2,4,6]),1.0)
        self.assertEqual(m.spearman([1,2,3],[3,2,1]),-1.0)
        self.assertIsNone(m.spearman([1,2,3],[2,2,2]))

    def test_observed_single_effect_not_inferred_twenty_effect(self):
        base={"muts":(),"n":0,"log_signal":2.0}
        s=[{"muts":("A1C",),"n":1,"log_signal":2.2},
           {"muts":("F2Y",),"n":1,"log_signal":2.1}]
        h=[{"muts":("A1C","F2Y","G3V"),"n":3,"log_signal":2.2}]
        r=m.evaluate_family([base]+s+h)
        self.assertEqual(r["fully_supported_heldout_count"],0)

if __name__=="__main__":
    unittest.main()
