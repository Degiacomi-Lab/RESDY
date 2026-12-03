'''
A feature for the tests of the measurement, which can be told to fail in a chosen way on a
chosen structure file. It lives in its own module so that the worker processes of a
parallel run can import it.

The environment variable RESDY_FAKE_FEATURE holds a JSON dictionary from the name of a
structure file, without its extension, to one of:

- 'sleep': the feature does not return, so the worker reaches its time limit
- 'raise': the feature raises a ValueError
- 'empty': the feature returns a table with no rows

On any other file it returns the value 1.0 for every lysine.
'''
import json
import os
import time
import pandas as pd
import biobox as bb


def calculate(path, M=None):
    stem = os.path.splitext(os.path.basename(path))[0]
    actions = json.loads(os.environ.get('RESDY_FAKE_FEATURE', '{}'))
    action = actions.get(stem, '')

    if action == 'sleep':
        time.sleep(3600)
    if action == 'raise':
        raise ValueError('the fake feature was told to fail')
    if action == 'empty':
        return pd.DataFrame(columns=['Chain', 'Resid', 'fakefeat'])

    if M is None:
        M = bb.Molecule()
        M.import_pdb(path, include_hetatm=True)
    idx = M.atomselect('*', ['LYS'], ['NZ'], use_resname=True, get_index=True)[1]
    return pd.DataFrame({'Chain': list(M.data['chain'][idx]),
                         'Resid': list(M.data['resid'][idx]),
                         'fakefeat': [1.0] * len(idx)})


def add_to(measure):
    '''
    Make a Measure object measure the fake feature, as the column 'fakefeat', besides the
    features it was built with.
    '''
    measure.measures.append(['fakefeat', calculate])
    measure.features.append('fakefeat')
