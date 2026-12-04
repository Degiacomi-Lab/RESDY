'''
A feature for the tests of the measurement, which can be told to fail in a chosen way on a
chosen structure file. It lives in its own module so that the worker processes of a
parallel run can import it.

The file fake_feature.json, in the folder of the structure files, holds a JSON dictionary
from the name of a structure file, without its extension, to one of the words below. The
instructions are in a file, and not in an environment variable, because the workers of a
parallel run do not all see the environment of the test: with the 'forkserver' start
method they have the environment of the moment the server was started.

- 'sleep': the feature does not return, so the worker reaches its time limit
- 'raise': the feature raises a ValueError
- 'empty': the feature returns a table with no rows

On any other file, or when there is no fake_feature.json, it returns the value 1.0 for
every lysine.
'''
import json
import os
import time
import pandas as pd
import biobox as bb


INSTRUCTIONS_FILE = 'fake_feature.json'


def tell(folder, actions):
    '''
    Say what the fake feature does on the structure files of a folder.

    :param folder: the folder of the structure files.
    :param actions: dictionary from the name of a structure file, without its extension, to
        'sleep', 'raise' or 'empty'.
    '''
    with open(os.path.join(folder, INSTRUCTIONS_FILE), 'w') as handle:
        json.dump(actions, handle)


def forget(folder):
    '''
    Remove the instructions of a folder: the fake feature then returns values for every file.
    '''
    path = os.path.join(folder, INSTRUCTIONS_FILE)
    if os.path.exists(path):
        os.remove(path)


def calculate(path, M=None):
    stem = os.path.splitext(os.path.basename(path))[0]
    actions = {}
    instructions = os.path.join(os.path.dirname(path), INSTRUCTIONS_FILE)
    if os.path.exists(instructions):
        with open(instructions) as handle:
            actions = json.load(handle)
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
