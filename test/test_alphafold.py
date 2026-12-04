import unittest
import os
import sys
import shutil
import tempfile
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(sys.path[0]), "src"))
from resdy import alphafold as af

class Test_Alphafold(unittest.TestCase):
    def setUp(self):
        self.outdir = tempfile.mkdtemp(prefix='resdy_test_')

    def tearDown(self):
        shutil.rmtree(self.outdir, ignore_errors=True)

    def test_af(self):
        print('-> Testing downloading AF structures')
        af_code = 'AF-P0CG48-F1-model_v6'
        af.download_AF_struc(af_code, outfolder=self.outdir)
        self.assertTrue(os.path.isfile(f'{self.outdir}{os.sep}curated{os.sep}{af_code}.pdb'))

        print('-> Testing extracting AF data on a given AF structure')
        plddt_dict = af.find_af_plddt(af_code, outfolder=self.outdir)
        self.assertTrue(os.path.isfile(f'{self.outdir}{os.sep}curated{os.sep}{af_code}_PLDDT.json'))
        plddt_keys = plddt_dict[af_code].keys()
        plddt_vals = [float(a) for a in plddt_dict[af_code].values()]
        self.assertTrue(all(0 <= a <= 100 for a in plddt_vals))

        print('-> Testing reporting PLDDT data to the file AF_PLDDT_Output.csv')
        af.report_af_plddt(outfolder=self.outdir)
        self.assertTrue(os.path.isfile(f'{self.outdir}{os.sep}curated{os.sep}AF_PLDDT_Output.csv'))
        df_plddt = pd.read_csv(f'{self.outdir}{os.sep}curated{os.sep}AF_PLDDT_Output.csv')
        self.assertTrue(len(df_plddt['PDB_Code']) > 0)

if __name__ == "__main__":
    unittest.main()
