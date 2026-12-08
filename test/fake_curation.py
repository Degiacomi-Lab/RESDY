'''
A curation class for the tests of the pool of gather_proteins, with no download and no
patching. It lives in its own module so that the worker processes of a parallel run can
import it.

The PDB code of an input row says what happens to it:

- a code starting with 'SLOW' writes the beginning of a curated file and does not return,
  so the worker reaches its time limit
- a code starting with 'DIED' writes the beginning of a curated file and ends the worker
- a code starting with 'FAIL' raises a ValueError
- any other code writes one curated file
'''
import os
import time
import resdy as RD


class FakeCurationPDB(RD.PDB):

    def clean_and_split_pdb(self, pdb, uniprot_code='', chains=[], **kwargs):
        path = os.path.join(self.curated_dir, f'{pdb}-alt1A.pdb')

        if pdb.startswith('FAIL'):
            raise ValueError('the fake curation was told to fail')

        with open(path, 'w') as handle:
            handle.write('ATOM      1  N   LYS A   1       0.000   0.000   0.000  1.00  0.00\n')
            handle.flush()
            if pdb.startswith('SLOW'):
                time.sleep(3600)
            if pdb.startswith('DIED'):
                os._exit(1)
            handle.write('END\n')

        return 0, {}
