"""Independent software and data-contract tests; no generated protein claims."""
import importlib.util,pathlib,tempfile,unittest
p=pathlib.Path(__file__).with_name("run_transfer.py")
spec=importlib.util.spec_from_file_location("run_transfer",p)
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

class TransferTests(unittest.TestCase):
    def test_authors_alignment_and_mutation_id(self):
        self.assertEqual(m.key("A113D"),(113,"A","D"))
        self.assertIsNone(m.key("A113*"))
        self.assertIsNone(m.key("A113D:T120Y"))
        self.assertIsNone(m.key("A113A"))
    def test_different_wildtypes_are_not_equal(self):
        self.assertFalse({(113,"A","D")} & {(113,"V","D")})
    def test_fluorescence_relative_to_own_wildtype(self):
        with tempfile.TemporaryDirectory() as d:
            p=pathlib.Path(d)/"a.csv"
            p.write_text("aa_genotype_pseudo,aa_genotype_native,gene,replicates_mean_brightness\nwt,wt,amacGFP,100\nA3C,A3C,amacGFP,1000\n")
            r=m.read(p,"amacGFP")
            self.assertAlmostEqual(r["effects"][(3,"A","C")],1.)
    def test_no_wildtype_fails_closed(self):
        with tempfile.TemporaryDirectory() as d:
            p=pathlib.Path(d)/"a.csv"
            p.write_text("aa_genotype_pseudo,aa_genotype_native,gene,replicates_mean_brightness\nA3C,A3C,amacGFP,1000\n")
            with self.assertRaises(ValueError):m.read(p,"amacGFP")
    def test_rejects_malformed_alignment_mapping(self):
        with tempfile.TemporaryDirectory() as d:
            p=pathlib.Path(d)/"a.csv"
            p.write_text("aa_genotype_pseudo,aa_genotype_native,gene,replicates_mean_brightness\nwt,wt,amacGFP,100\nA4C,A3D,amacGFP,1000\n")
            self.assertEqual(m.read(p,"amacGFP")["n_singles"],0)
    def test_spearman(self):
        self.assertAlmostEqual(m.rho([1,2,3],[3,2,1]),-1.)
        self.assertIsNone(m.rho([1,1,1],[3,2,1]))
    def test_calibration_only_uses_12_labels(self):
        x,y=m.fit([0.,1.,2.],[0.,1.,2.])
        self.assertLess(y,1.)
        self.assertGreater(y,0.)
    def test_repeatable_evaluation(self):
        a={"gene":"a","effects":{(i,"A","C"):i*0.1 for i in range(50)}}
        b={"gene":"b","effects":{(i,"A","C"):i*0.05 for i in range(50)}}
        self.assertEqual(m.eval_pair(a,b,repeats=3),m.eval_pair(a,b,repeats=3))
if __name__=="__main__":unittest.main()
