import unittest
import json
import os
import re
import sys
import shutil
import logging
import tempfile
import importlib
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(sys.path[0]), "src"))
import resdy as RD

# the fake feature of the tests, importable by the worker processes too
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fake_features

def _backend_available(module):
    '''
    Test if the packages are available for a feature in order to run tests on this feature.
    '''
    try:
        importlib.import_module(module)
        return True
    except Exception:
        return False

BACKENDS = {'aev': 'torchani',
            'melodia': 'melodia_py',
            'evolution': 'esm',
            'frustration': 'frustratometer',
            'propka': 'propka'}

class Test_Measure(unittest.TestCase):
    def setUp(self):
        print('-> Setting up measures tests')
        self.outdir = tempfile.mkdtemp(prefix='resdy_test_')
        shutil.copytree(os.path.join('demo', 'curated'),
                        os.path.join(self.outdir, 'curated'))
        shutil.copyfile(os.path.join('demo', 'demo_input.csv'),
                        os.path.join(self.outdir, 'demo_input.csv'))
        shutil.copyfile(os.path.join('demo', 'proteins.csv'),
                        os.path.join(self.outdir, 'proteins.csv'))
        shutil.copyfile(os.path.join('demo', 'measure_log.txt'),
                        os.path.join(self.outdir, 'measure_log.txt'))
        self.df_input = pd.read_csv(f'{self.outdir}{os.sep}demo_input.csv')
        self.df_prot = pd.read_csv(f'{self.outdir}{os.sep}proteins.csv')
        self.all_features = ['propka', 'sasa', 'depth', 'aev',
                             'das', 'seqcharge', 'melodia']
        self.features_dict = {k: {} for k in self.all_features}
        self.df_pdb_only_test = pd.DataFrame({'PDB_Code': ['1A6M-alt1A.pdb',
                                                           '1A6M-alt1A_relaxed.pdb']})

    def tearDown(self):
        shutil.rmtree(self.outdir, ignore_errors=True)

    def test_full_standardtrack_series(self):
        # test full setup of measures class
        # standard track
        print('-> Testing full setup')
        M = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict=self.features_dict,
                        parallel=False,
                        parallel_timeout=40)
        expected = {f for f in self.features_dict if
                    _backend_available(BACKENDS.get(f, 'biobox'))}
        self.assertEqual({m[0] for m in M.measures}, expected)
        M.measure_data()
        self.assertTrue(len(M.df) > 0)

    def test_full_standardtrack_parallel(self):
        # test full setup of measures class
        # standard track
        print('-> Testing full setup')
        M = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict=self.features_dict,
                        parallel=True,
                        parallel_timeout=40)
        expected = {f for f in self.features_dict if
                    _backend_available(BACKENDS.get(f, 'biobox'))}
        self.assertEqual({m[0] for m in M.measures}, expected)
        M.measure_data()
        self.assertTrue(len(M.df) > 0)

    def test_full_standardtrack_parallel_big_prot_mode(self):
        # test full setup of measures class
        # standard track, big protein mode
        print('-> Testing full setup')
        M = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict=self.features_dict,
                        parallel=True,
                        parallel_timeout=40,
                        big_protein_mode=True)
        expected = {f for f in self.features_dict if
                    _backend_available(BACKENDS.get(f, 'biobox'))}
        self.assertEqual({m[0] for m in M.measures}, expected)
        M.measure_data()
        self.assertTrue(len(M.df) > 0)

    def test_full_pdbonly_series(self):
        # pdb only
        M = RD.Measure(df_input=self.df_pdb_only_test[:2],
                        outdir=self.outdir,
                        features_dict=self.features_dict,
                        parallel=False,
                        parallel_timeout=40)
        expected = {f for f in self.features_dict if
                    _backend_available(BACKENDS.get(f, 'biobox'))}
        self.assertEqual({m[0] for m in M.measures}, expected)
        M.measure_data()
        self.assertTrue(len(M.df) > 0)

    def test_full_pdbonly_series_cpuonly(self):
        # pdb only, cpu only
        M = RD.Measure(df_input=self.df_pdb_only_test[:2],
                        outdir=self.outdir,
                        features_dict={'sasa': {}},
                        parallel=False,
                        parallel_timeout=40)
        M.measure_data()
        self.assertTrue(len(M.df) > 0)

    @unittest.skipUnless(_backend_available('torchani'), 'torchani is not installed')
    def test_full_pdbonly_series_gpuonly(self):
        # pdb only, gpu only
        M = RD.Measure(df_input=self.df_pdb_only_test[:2],
                        outdir=self.outdir,
                        features_dict={'aev': {}},
                        parallel=False,
                        parallel_timeout=40)
        M.measure_data()
        self.assertTrue(len(M.df) > 0)

    def test_full_pdbonly_parallel(self):
        # pdb only
        M = RD.Measure(df_input=self.df_pdb_only_test[:2],
                        outdir=self.outdir,
                        features_dict=self.features_dict,
                        parallel=True,
                        parallel_timeout=40)
        reg_feats = {m[0] for m in M.measures}
        dereg_feats = set(self.features_dict) - reg_feats - set(M.features)
        self.assertEqual(dereg_feats, set(),
                         f'> Some features vanished without being removed: {dereg_feats}')
        M.measure_data()
        self.assertTrue(len(M.df) > 0)

    @unittest.skipUnless(_backend_available('propka'), 'propka is not installed')
    def test_propka(self):
        print('-> Test measuring PROPKA')
        M_propka = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'propka': {'cache_policy': 'never'}},
                        parallel=True,
                        include_modified=False)
        M_propka.measure_data()
        print(M_propka.df)
        print('len propka', len(M_propka.df))
        self.assertTrue(len(M_propka.df) > 0)

    def test_sasa(self):
        print('-> Test measuring SASA')
        M_sasa = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'sasa': {}},
                        parallel=True,
                        include_modified=False)
        M_sasa.measure_data()
        print(M_sasa.df)
        print('len sasa', len(M_sasa.df))
        self.assertTrue(len(M_sasa.df) > 0)

    def test_depth(self):
        print('-> Test measuring DEPTH')
        M_depth = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'depth': {}},
                        parallel=True,
                        include_modified=False)
        M_depth.measure_data()
        print(M_depth.df)
        print('len depth', len(M_depth.df))
        self.assertTrue(len(M_depth.df) > 0)

    @unittest.skipUnless(_backend_available('torchani'), 'torchani is not installed')
    def test_aev(self):
        print('-> Test measuring AEV')
        M_aev = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'aev': {}},
                        parallel=True,
                        include_modified=False)
        M_aev.measure_data()
        print(M_aev.df)
        print('len aev', len(M_aev.df))
        self.assertTrue(len(M_aev.df) > 0)

    def test_das(self):
        print('-> Test measuring DAS')
        M_das = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'das': {}},
                        parallel=True,
                        include_modified=False)
        M_das.measure_data()
        print(M_das.df)
        print('len das', len(M_das.df))
        self.assertTrue(len(M_das.df) > 0)

    def test_charge(self):
        print('-> Test measuring CHARGE')
        M_seqcharge = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'seqcharge': {}},
                        parallel=True,
                        include_modified=False)
        M_seqcharge.measure_data()
        print(M_seqcharge.df)
        print('len seqcharge', len(M_seqcharge.df))
        self.assertTrue(len(M_seqcharge.df) > 0)

    def test_flexibility(self):
        print('-> Test measuring FLEXIBILITY')
        M_flex = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'flexibility': {}},
                        parallel=True,
                        include_modified=False)
        M_flex.measure_data()
        print(M_flex.df)
        print('len flexibility', len(M_flex.df))

    def test_legolas(self):
        print('-> Test measuring LEGOLAS')
        M_legolas = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'legolas': {}},
                        parallel=False,
                        include_modified=False)
        M_legolas.measure_data()
        print(M_legolas.df)
        print('len legolas:', len(M_legolas.df))

    @unittest.skipUnless(_backend_available('frustratometer'), 'frustratometer is not installed')
    def test_frustration(self):
        print('-> Test measuring FRUSTRATION')
        M_frustration = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'frustration': {}, 'density': {}},
                        parallel=False,
                        include_modified=False)
        M_frustration.measure_data()
        print(M_frustration.df)
        print('len frustration', len(M_frustration.df))

    @unittest.skipUnless(_backend_available('melodia_py'), 'melodia_py is not installed')
    def test_melodia(self):
        print('-> Test measuring MELODIA')
        M_melodia = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'melodia': {}},
                        parallel=False,
                        include_modified=False)
        M_melodia.measure_data()
        print(M_melodia.df)
        print('len melodia', len(M_melodia.df))
        self.assertTrue(len(M_melodia.df) > 0)

    @unittest.skipUnless(_backend_available('melodia_py'), 'melodia_py is not installed')
    def test_phi(self):
        print('-> Test measuring PHI')
        M_phi = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'phi': {}},
                        parallel=False,
                        include_modified=False)
        M_phi.measure_data()
        print(M_phi.df)
        print('len phi', len(M_phi.df))
        self.assertTrue(len(M_phi.df) > 0)

    @unittest.skipUnless(_backend_available('esm'), 'esm is not installed')
    def test_evolution(self):
        print('-> Test measuring EVOLUTION')
        M_evolution = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'evolution': {}},
                        parallel=True,
                        include_modified=False)
        M_evolution.measure_data()
        print(M_evolution.df)
        print('len evolution', len(M_evolution.df))
        self.assertTrue(len(M_evolution.df) > 0)

    def test_rmsf(self):
        print('-> Test measuring RMSF')
        M_rmsf = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'rmsf': {}},
                        parallel=True,
                        include_modified=False)
        M_rmsf.measure_data()
        print(M_rmsf.df)
        print('len rmsf', len(M_rmsf.df))
        self.assertTrue(len(M_rmsf.df) > 0)

    def test_pkaani(self):
        print('-> Test measuring PKAANI')
        M_pkaani = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'pkaani': {}},
                        parallel=True,
                        include_modified=False)
        M_pkaani.measure_data()
        print(M_pkaani.df)
        print('len pkaani', len(M_pkaani.df))

    def test_secondarystructure(self):
        print('-> Test measuring SECONDARYSTRUCTURE')
        M_ss = RD.Measure(df_input=self.df_prot[:2],
                        outdir=self.outdir,
                        features_dict={'secondarystructure': {}},
                        parallel=True,
                        include_modified=False)
        M_ss.measure_data()
        print(M_ss.df)
        print('len secondarystructure', len(M_ss.df))

    def test_restart_measure_data(self):
        print('-> Test restarting measures')
        M = RD.Measure(df_input=self.df_prot,
                        outdir=self.outdir,
                        features_dict={'das': {}},
                        parallel=True,
                        include_modified=False)
        M.restart_measure_data()
        # every file of the demo is in its log: nothing is measured
        saved = pd.read_csv(os.path.join('demo', 'measures.csv'))
        self.assertEqual(len(M.df), len(saved))
        self.assertFalse(os.path.exists(os.path.join(self.outdir,
                                                     'unmeasured_pdb_files.csv')))

    def test_recovery(self):
        '''
        The log shipped with the demo, read back, gives the table that the same run saved
        (demo/measures.csv). That log holds the frames of the CPU features first and then
        those of aev, so the two frames of each file have to end up in one row per residue.
        '''
        print('-> Test recovering data')
        M = RD.Measure(df_input=self.df_prot,
                        outdir=self.outdir,
                        features_dict={'das': {}},
                        parallel=True,
                        include_modified=False)
        key = ['PDB_Code', 'Chain', 'Resid']
        recovered = M.recover_from_log('measure_log.txt')
        recovered = recovered.sort_values(key).reset_index(drop=True)
        saved = pd.read_csv(os.path.join('demo', 'measures.csv'))
        saved = saved.sort_values(key).reset_index(drop=True)

        self.assertEqual(len(recovered), len(saved))
        self.assertEqual(recovered[key].values.tolist(), saved[key].values.tolist())
        self.assertEqual(len(set(recovered['Uniprot_Entry'])), 5)

        doubled_columns = [c for c in recovered.columns if c.endswith(('_x', '_y'))]
        self.assertEqual(doubled_columns, [])

        # the log keeps 10 decimals, hence the tolerance
        for feature in ['sasa', 'propka', 'das', 'depth', 'rmsf']:
            np.testing.assert_allclose(recovered[feature].to_numpy(float),
                                       saved[feature].to_numpy(float),
                                       rtol=1e-9, atol=1e-9, equal_nan=True)
        self.assertTrue((recovered['aev'] == saved['aev']).all())

    def test_recovery_leaves_out_an_unfinished_frame(self):
        '''A frame that was being written when the run stopped is not read.'''
        log_path = os.path.join(self.outdir, 'measure_log.txt')
        with open(log_path) as handle:
            text = handle.read()
        # frame, line of dashes, frame, line of dashes, ...
        pieces = re.split(r'(^-{10,}\s*$)', text, flags=re.MULTILINE)
        two_whole_frames = ''.join(pieces[:4])
        half_of_the_third = pieces[4][: len(pieces[4]) // 2]
        with open(log_path, 'w') as handle:
            handle.write(two_whole_frames + half_of_the_third)

        rows_in_two_frames = 0
        for line in two_whole_frames.splitlines():
            if line.startswith('{'):
                rows_in_two_frames += 1

        M = RD.Measure(df_input=self.df_prot,
                        outdir=self.outdir,
                        features_dict={'das': {}},
                        include_modified=False)
        recovered = M.recover_from_log('measure_log.txt')
        self.assertEqual(len(recovered), rows_in_two_frames)
        self.assertEqual(len(set(recovered['PDB_Code'])), 2)

    def test_each_frame_is_logged_once_and_to_one_log(self):
        '''
        Several Measure objects in one process share the logger. Each writes its frames
        once, to its own log file.
        '''
        frame = pd.DataFrame({'PDB_Code': ['XXXX'], 'Chain': ['A'], 'Resid': [1], 'sasa': [1.5]})
        other_outdir = tempfile.mkdtemp(prefix='resdy_test_')
        try:
            first = RD.Measure(df_input=self.df_prot[:1], outdir=self.outdir,
                               features_dict={'sasa': {}}, activate_log=True,
                               log_path='log_a.txt', include_modified=False)
            # a second object on the same log, and a third on another one
            second = RD.Measure(df_input=self.df_prot[:1], outdir=self.outdir,
                                features_dict={'sasa': {}}, activate_log=True,
                                log_path='log_a.txt', include_modified=False)
            third = RD.Measure(df_input=self.df_prot[:1], outdir=other_outdir,
                               features_dict={'sasa': {}}, activate_log=True,
                               log_path='log_b.txt', include_modified=False)

            second._log_frame(frame)
            third._log_frame(frame)
            first._log_frame(frame)

            def frames_in(path):
                with open(path) as handle:
                    return len(re.findall(r'^-{10,}\s*$', handle.read(), flags=re.MULTILINE))

            self.assertEqual(frames_in(os.path.join(self.outdir, 'log_a.txt')), 2)
            self.assertEqual(frames_in(os.path.join(other_outdir, 'log_b.txt')), 1)
            self.assertEqual(len(logging.getLogger('MeasureLog').handlers), 1)
        finally:
            # close the log files, so that the folders can be deleted
            logger = logging.getLogger('MeasureLog')
            for handler in list(logger.handlers):
                logger.removeHandler(handler)
                handler.close()
            shutil.rmtree(other_outdir, ignore_errors=True)

    def _frames_in_log(self, log_name='measure_log.txt'):
        with open(os.path.join(self.outdir, log_name)) as handle:
            return len(re.findall(r'^-{10,}\s*$', handle.read(), flags=re.MULTILINE))

    def _unmeasured(self):
        path = os.path.join(self.outdir, 'unmeasured_pdb_files.csv')
        if not os.path.exists(path):
            return pd.DataFrame(columns=['Uniprot_Entry', 'PDB_Code', 'Feature', 'Reason'])
        return pd.read_csv(path, dtype=str, keep_default_na=False)

    def _close_log(self):
        # close the log file, so that the folder can be deleted
        logger = logging.getLogger('MeasureLog')
        for handler in list(logger.handlers):
            logger.removeHandler(handler)
            handler.close()

    def test_series_and_parallel_give_the_same_table(self):
        print('-> Test series against parallel')
        key = ['PDB_Code', 'Chain', 'Resid']
        tables = []
        for parallel in (False, True):
            M = RD.Measure(df_input=self.df_prot[:2], outdir=self.outdir,
                           features_dict={'sasa': {}, 'seqcharge': {}},
                           parallel=parallel, include_modified=False)
            M.measure_data()
            tables.append(M.df.sort_values(key).reset_index(drop=True))
        self.assertTrue(len(tables[0]) > 0)
        pd.testing.assert_frame_equal(tables[0], tables[1])

    def test_unmeasured_structures_are_listed(self):
        '''
        A structure over its time limit, a file that cannot be read, a feature that raises,
        a feature that returns nothing and a structure with no residue of interest each get
        a row in unmeasured_pdb_files.csv, and the other structures are measured.
        '''
        print('-> Test the table of unmeasured structures')
        df = self.df_prot[self.df_prot['PDB_Code'].isin(['1A6M', '13LD'])].copy()
        # a second input row on 13LD, for a chain that does not exist: nothing to measure
        no_residue = df[df['PDB_Code'] == '13LD'].copy()
        no_residue['Uniprot_Entry'] = 'NOCHAIN'
        no_residue['Chains'] = 'Z'
        df = pd.concat([df, no_residue], ignore_index=True)

        curated = os.path.join(self.outdir, 'curated')
        with open(os.path.join(curated, '1A6M-altBAD.pdb'), 'w') as handle:
            handle.write('this is not a structure\n')
        n_files_13ld = len([f for f in os.listdir(curated)
                            if f.startswith('13LD') and f.endswith('.pdb')])
        n_files_1a6m = len([f for f in os.listdir(curated)
                            if f.startswith('1A6M') and f.endswith('.pdb')]) - 1

        os.environ['RESDY_FAKE_FEATURE'] = json.dumps({'1A6M-alt1A': 'sleep',
                                                       '1A6M-alt1B': 'raise',
                                                       '13LD-alt1A': 'empty'})
        try:
            M = RD.Measure(df_input=df, outdir=self.outdir, features_dict={'sasa': {}},
                           parallel=True, parallel_timeout=30, activate_log=True,
                           include_modified=False)
            fake_features.add_to(M)
            M.measure_data()
        finally:
            del os.environ['RESDY_FAKE_FEATURE']
            self._close_log()

        table = self._unmeasured()
        rows = {(r['Uniprot_Entry'], r['PDB_Code'], r['Feature']): r['Reason']
                for _, r in table.iterrows()}
        self.assertEqual(rows[('P02185', '1A6M-alt1A', '(all)')], 'time limit of 30 s reached')
        self.assertTrue(rows[('P02185', '1A6M-altBAD', '(all)')]
                        .startswith('file could not be read'))
        self.assertIn('ValueError', rows[('P02185', '1A6M-alt1B', 'fakefeat')])
        self.assertEqual(rows[('P10724', '13LD-alt1A', 'fakefeat')],
                         'the feature returned an empty table')
        no_residue_rows = table[table['Feature'] == '(no residue)']
        self.assertEqual(len(no_residue_rows), n_files_13ld)
        self.assertEqual(set(no_residue_rows['Uniprot_Entry']), {'NOCHAIN'})
        self.assertEqual(len(table), 4 + n_files_13ld)

        measured = set(M.df['PDB_Code'])
        self.assertNotIn('1A6M-alt1A', measured)
        self.assertNotIn('1A6M-altBAD', measured)
        self.assertEqual(len(measured), n_files_1a6m - 1 + n_files_13ld)
        # one frame in the log for each file measured, written by the main process
        self.assertEqual(self._frames_in_log(), len(measured))

        # where the fake feature failed, its value is missing and the other feature is there
        for stem in ('1A6M-alt1B', '13LD-alt1A'):
            of_file = M.df[M.df['PDB_Code'] == stem]
            self.assertTrue(len(of_file) > 0)
            self.assertTrue(of_file['fakefeat'].isna().all())
            self.assertTrue(of_file['sasa'].notna().all())
        elsewhere = M.df[~M.df['PDB_Code'].isin(['1A6M-alt1B', '13LD-alt1A'])]
        self.assertTrue(elsewhere['fakefeat'].notna().all())
        self.assertEqual([os.path.basename(f) for f in M.wrong_pdb_file], ['1A6M-altBAD.pdb'])

    def test_new_run_starts_from_an_empty_log_and_table(self):
        print('-> Test that a new run empties the log and the table')
        df = self.df_prot[self.df_prot['PDB_Code'] == '1A6M']
        curated = os.path.join(self.outdir, 'curated')
        bad_file = os.path.join(curated, '1A6M-altBAD.pdb')
        with open(bad_file, 'w') as handle:
            handle.write('this is not a structure\n')
        try:
            M = RD.Measure(df_input=df, outdir=self.outdir, features_dict={'sasa': {}},
                           activate_log=True, log_path='new_run_log.txt',
                           include_modified=False)
            M.measure_data()
            n_files = len(set(M.df['PDB_Code']))
            self.assertEqual(self._frames_in_log('new_run_log.txt'), n_files)
            self.assertEqual(len(self._unmeasured()), 1)

            os.remove(bad_file)
            M.measure_data()
            self.assertEqual(self._frames_in_log('new_run_log.txt'), n_files)
            self.assertEqual(len(self._unmeasured()), 0)
            self.assertEqual(len(set(M.df['PDB_Code'])), n_files)
        finally:
            self._close_log()

    def test_restart_measures_only_what_is_missing(self):
        '''
        A log cut in the middle of a frame is continued: the whole frames are kept, the
        other files are measured, and the table is that of the uninterrupted run. A second
        restart finds nothing to measure.
        '''
        print('-> Test restarting from a log that was cut')
        df = self.df_prot[self.df_prot['PDB_Code'].isin(['1A6M', '13LD'])]
        key = ['PDB_Code', 'Chain', 'Resid']
        log_path = os.path.join(self.outdir, 'measure_log.txt')

        def new_measure():
            return RD.Measure(df_input=df, outdir=self.outdir, features_dict={'sasa': {}},
                              parallel=True, activate_log=True, include_modified=False)

        try:
            M = new_measure()
            M.measure_data()
            whole_run = M.df.sort_values(key).reset_index(drop=True)
            n_files = len(set(whole_run['PDB_Code']))
            self.assertEqual(self._frames_in_log(), n_files)
            self._close_log()

            # keep three whole frames and half of the fourth
            with open(log_path) as handle:
                text = handle.read()
            pieces = re.split(r'(^-{10,}\s*$)', text, flags=re.MULTILINE)
            with open(log_path, 'w') as handle:
                handle.write(''.join(pieces[:6]) + pieces[6][: len(pieces[6]) // 2])
            kept = set()
            for line in ''.join(pieces[:6]).splitlines():
                if line.startswith('{'):
                    kept.add(json.loads(line)['PDB_Code'])
            self.assertEqual(len(kept), 3)

            M = new_measure()
            M.restart_measure_data()
            restarted = M.df.sort_values(key).reset_index(drop=True)
            # one frame per file: the three kept, and one for each file measured now
            self.assertEqual(self._frames_in_log(), n_files)
            # the log keeps 10 decimals, hence the tolerance
            pd.testing.assert_frame_equal(restarted, whole_run, check_like=True,
                                          check_dtype=False, check_exact=False,
                                          rtol=1e-9, atol=1e-9)

            M = new_measure()
            M.restart_measure_data()
            self.assertEqual(self._frames_in_log(), n_files)
            self.assertEqual(len(M.df), len(whole_run))
        finally:
            self._close_log()

    def test_restart_leaves_failures_unless_asked(self):
        '''
        A restart does not measure again what the table of unmeasured structures lists.
        With retry_failed=True it measures again the structures with no measurements at
        all, and only those.
        '''
        print('-> Test restarting with structures that failed')
        df = self.df_prot[self.df_prot['PDB_Code'].isin(['1A6M', '13LD'])].copy()
        # a second input row on 13LD, for a chain that does not exist: nothing to measure
        no_residue = df[df['PDB_Code'] == '13LD'].copy()
        no_residue['Uniprot_Entry'] = 'NOCHAIN'
        no_residue['Chains'] = 'Z'
        df = pd.concat([df, no_residue], ignore_index=True)

        curated = os.path.join(self.outdir, 'curated')
        bad_file = os.path.join(curated, '1A6M-altBAD.pdb')
        with open(bad_file, 'w') as handle:
            handle.write('this is not a structure\n')

        def new_measure():
            M = RD.Measure(df_input=df, outdir=self.outdir, features_dict={'sasa': {}},
                           activate_log=True, include_modified=False)
            fake_features.add_to(M)
            return M

        try:
            os.environ['RESDY_FAKE_FEATURE'] = json.dumps({'1A6M-alt1B': 'raise'})
            try:
                M = new_measure()
                M.measure_data()
            finally:
                del os.environ['RESDY_FAKE_FEATURE']
            n_frames = self._frames_in_log()
            first_table = self._unmeasured()
            self.assertEqual(n_frames, len(set(M.df['PDB_Code'])))
            self.assertEqual(sorted(first_table['Feature']),
                             sorted(['(all)', 'fakefeat'] + ['(no residue)'] * 4))

            # the file can now be read and the fake feature no longer fails
            shutil.copyfile(os.path.join(curated, '1A6M-alt1A.pdb'), bad_file)

            M = new_measure()
            M.restart_measure_data()
            self.assertEqual(self._frames_in_log(), n_frames)
            pd.testing.assert_frame_equal(self._unmeasured(), first_table)
            self.assertNotIn('1A6M-altBAD', set(M.df['PDB_Code']))

            M = new_measure()
            M.restart_measure_data(retry_failed=True)
            self.assertEqual(self._frames_in_log(), n_frames + 1)
            self.assertIn('1A6M-altBAD', set(M.df['PDB_Code']))
            table = self._unmeasured()
            self.assertEqual(sorted(table['Feature']),
                             sorted(['fakefeat'] + ['(no residue)'] * 4))
            # the feature that failed on a structure is not measured again
            of_file = M.df[M.df['PDB_Code'] == '1A6M-alt1B']
            self.assertTrue(of_file['fakefeat'].isna().all())
            self.assertTrue(of_file['sasa'].notna().all())
        finally:
            self._close_log()

    def test_a_file_is_done_for_each_pass_separately(self):
        '''
        A parallel run measures the CPU features and then the GPU features. A file whose
        frame of GPU features is not in the log is done for the first pass only.
        '''
        M = RD.Measure(df_input=self.df_prot[:1], outdir=self.outdir,
                       features_dict={'sasa': {}}, include_modified=False)
        M.features_logged = {('P1', 'both'): {'PDB_Code', 'Chain', 'Resid', 'sasa', 'aev'},
                             ('P1', 'cpu_only'): {'PDB_Code', 'Chain', 'Resid', 'sasa'}}
        M.pass_columns = ['sasa']
        self.assertTrue(M._file_is_done(('P1', 'both')))
        self.assertTrue(M._file_is_done(('P1', 'cpu_only')))
        self.assertFalse(M._file_is_done(('P1', 'not_in_the_log')))
        M.pass_columns = ['aev']
        self.assertTrue(M._file_is_done(('P1', 'both')))
        self.assertFalse(M._file_is_done(('P1', 'cpu_only')))

    def test_pdbonly_series_and_parallel_give_the_same_table(self):
        '''
        In PDB_only mode a file that several input rows name is measured once, and a series
        and a parallel run give the same table.
        '''
        print('-> Test PDB_only, series against parallel')
        # the first row names the four files of 1A6M, the two others name two of them again
        df = pd.DataFrame({'PDB_Code': ['1A6M', '1A6M-alt1A.pdb', '1A6M-alt1A_relaxed.pdb']})
        key = ['PDB_Code', 'Chain', 'Resid']
        tables = []
        try:
            for parallel in (False, True):
                M = RD.Measure(df_input=df.copy(), outdir=self.outdir,
                               features_dict={'sasa': {}, 'seqcharge': {}},
                               parallel=parallel, activate_log=True, include_modified=False)
                M.measure_data()
                self.assertEqual(len(set(M.df['PDB_Code'])), 4)
                self.assertEqual(self._frames_in_log(), 4)
                self.assertFalse(M.df.duplicated(subset=key).any())
                self.assertNotIn('Uniprot_Entry', M.df.columns)
                tables.append(M.df.sort_values(key).reset_index(drop=True))
        finally:
            self._close_log()
        pd.testing.assert_frame_equal(tables[0], tables[1])

    def test_pdbonly_unmeasured_structures_and_restart(self):
        '''
        In PDB_only mode too, a structure over its time limit, a file that cannot be read
        and a feature that raises are listed while the other structures are measured, and
        a restart measures the failed structures again only with retry_failed=True.
        '''
        print('-> Test PDB_only, table of unmeasured structures and restart')
        df = pd.DataFrame({'PDB_Code': ['1A6M', '13LD']})
        curated = os.path.join(self.outdir, 'curated')
        bad_file = os.path.join(curated, '1A6M-altBAD.pdb')
        with open(bad_file, 'w') as handle:
            handle.write('this is not a structure\n')

        def new_measure():
            M = RD.Measure(df_input=df.copy(), outdir=self.outdir, features_dict={'sasa': {}},
                           parallel=True, parallel_timeout=30, activate_log=True,
                           include_modified=False)
            fake_features.add_to(M)
            return M

        try:
            os.environ['RESDY_FAKE_FEATURE'] = json.dumps({'1A6M-alt1A': 'sleep',
                                                           '1A6M-alt1B': 'raise'})
            try:
                M = new_measure()
                M.measure_data()
            finally:
                del os.environ['RESDY_FAKE_FEATURE']

            table = self._unmeasured()
            rows = {(r['Uniprot_Entry'], r['PDB_Code'], r['Feature']): r['Reason']
                    for _, r in table.iterrows()}
            self.assertEqual(len(table), 3)
            self.assertEqual(rows[('', '1A6M-alt1A', '(all)')], 'time limit of 30 s reached')
            self.assertTrue(rows[('', '1A6M-altBAD', '(all)')]
                            .startswith('file could not be read'))
            self.assertIn('ValueError', rows[('', '1A6M-alt1B', 'fakefeat')])
            # eight files of the two entries, one of them over its time limit
            self.assertEqual(len(set(M.df['PDB_Code'])), 7)
            self.assertEqual(self._frames_in_log(), 7)

            # the file can now be read and the fake feature no longer fails
            shutil.copyfile(os.path.join(curated, '1A6M-alt1B.pdb'), bad_file)

            M = new_measure()
            M.restart_measure_data()
            self.assertEqual(self._frames_in_log(), 7)
            pd.testing.assert_frame_equal(self._unmeasured(), table)

            M = new_measure()
            M.restart_measure_data(retry_failed=True)
            self.assertEqual(self._frames_in_log(), 9)
            self.assertEqual(len(set(M.df['PDB_Code'])), 9)
            self.assertEqual(list(self._unmeasured()['Feature']), ['fakefeat'])
            of_file = M.df[M.df['PDB_Code'] == '1A6M-alt1B']
            self.assertTrue(of_file['fakefeat'].isna().all())
            self.assertTrue(of_file['sasa'].notna().all())
        finally:
            self._close_log()

    def test_min_dist_other_chain(self):
        # metadata column: NaN for one chain, a distance otherwise, no row without an anchor
        print('-> Testing Min_Dist_Other_Chain')
        import numpy as np
        import biobox as bb
        rows = self.df_prot[self.df_prot['PDB_Code'].isin(['AF-P40616-F1-model_v6',
                                                           '1UPT', '8Y8Y'])]
        M = RD.Measure(df_input=rows, outdir=self.outdir, features_dict={'sasa': {}},
                       parallel=False)
        M.measure_data()
        df = M.df
        self.assertIn('Min_Dist_Other_Chain', df.columns)
        self.assertNotIn('Min_Dist_Other_Chain', M.features)

        single = df[df['PDB_Code'].str.startswith(('AF-', '8Y8Y'))]
        self.assertGreater(len(single), 0)
        self.assertTrue(single['Min_Dist_Other_Chain'].isna().all())
        multi = df[df['PDB_Code'].str.startswith('1UPT')]
        self.assertGreater(len(multi), 0)
        self.assertTrue((multi['Min_Dist_Other_Chain'] > 0).all())

        # brute force on one 1UPT lysine
        r = multi.iloc[0]
        S = bb.Molecule(os.path.join(self.outdir, 'curated', f"{r['PDB_Code']}.pdb"))
        d = S.data
        nz = S.points[((d['chain'] == r['Chain']) & (d['resid'] == int(r['Resid']))
                       & (d['name'] == 'NZ')).to_numpy()][0]
        other = S.points[(d['chain'] != r['Chain']).to_numpy()]
        self.assertAlmostEqual(r['Min_Dist_Other_Chain'],
                               np.linalg.norm(other - nz, axis=1).min(), places=6)

    def test_residue_preset(self):
        # a three-letter code of any standard residue resolves to its preset
        print('-> Testing a residue preset other than lysine')
        M = RD.Measure(df_input=self.df_prot,
                       outdir=self.outdir,
                       features_dict={'sasa': {}},
                       residue_of_interest='tyr')
        self.assertEqual(M.aa_properties['non_modified_codes'], ['TYR'])
        self.assertEqual(M.aa_properties['atom_select_names_nonmod'], ['OH'])

    def test_lysine_preset_unchanged(self):
        # the shipped lysine behaviour has to survive the move into residues.py
        print('-> Testing that the lysine default is unchanged')
        M = RD.Measure(df_input=self.df_prot,
                       outdir=self.outdir,
                       features_dict={'sasa': {}})
        self.assertEqual(M.aa_properties['atom_select_names_nonmod'], ['NZ'])
        self.assertEqual(M.aa_properties['atom_select_names_modified'], ['NZ', 'N07'])
        self.assertIn('LYS', M.aa_properties['non_modified_codes'])
        self.assertIn('KCX', M.aa_properties['modified_codes'])
        self.assertIn('LYE', M.aa_properties['modified_codes'])

    def test_unsupported_features_dropped(self):
        # alanine has no pKa from either backend and no half-sphere shells
        print('-> Testing that features that cannot act on the residue are dropped')
        M = RD.Measure(df_input=self.df_prot,
                       outdir=self.outdir,
                       features_dict={'propka': {}, 'pkaANI': {}, 'das': {}, 'sasa': {}},
                       residue_of_interest='ALA')
        self.assertEqual(set(M.features_dict), {'sasa'})
        self.assertEqual({m[0] for m in M.measures}, {'sasa'})

    def test_supported_features_kept(self):
        print('-> Testing that the pKa backends survive for a residue they support')
        M = RD.Measure(df_input=self.df_prot,
                       outdir=self.outdir,
                       features_dict={'propka': {}, 'pkaANI': {}, 'das': {}},
                       residue_of_interest='TYR')
        self.assertEqual(set(M.features_dict), {'propka', 'pkaANI', 'das'})

    def test_das_radii_injected(self):
        # the residue's own shells reach the feature, and a user setting wins over them
        print('-> Testing that the DAS shells of the residue are passed through')
        features_dict = {'das': {}}
        M = RD.Measure(df_input=self.df_prot,
                       outdir=self.outdir,
                       features_dict=features_dict,
                       residue_of_interest='TRP')
        self.assertEqual(M.features_dict['das']['radii'], [4.7, 4.4, 4.0, 3.6])
        # the caller's own dictionary must not have been written into
        self.assertEqual(features_dict['das'], {})

        M_user = RD.Measure(df_input=self.df_prot,
                            outdir=self.outdir,
                            features_dict={'das': {'radii': [5.0, 4.0, 3.0]}},
                            residue_of_interest='TRP')
        self.assertEqual(M_user.features_dict['das']['radii'], [5.0, 4.0, 3.0])

    def test_custom_dict_any_key_order(self):
        print('-> Testing a custom residue dictionary given in a different key order')
        M = RD.Measure(df_input=self.df_prot,
                       outdir=self.outdir,
                       features_dict={'sasa': {}},
                       residue_of_interest={'atom_select_names_nonmod': ['SG'],
                                            'modified_codes': '',
                                            'non_modified_codes': ['CYS'],
                                            'atom_select_names_modified': ['SG']})
        self.assertEqual(M.aa_properties['modified_codes'], [])
        self.assertEqual(M.aa_properties['atom_select_names_nonmod'], ['SG'])

    def test_plugin_feature_declarations_are_honoured(self):
        '''
        A feature the core has never heard of should be able to declare which residues it can
        act on, and its per-residue settings, without an edit to measure.py or residues.py.
        '''
        print('-> Testing that a new feature can declare its own residue support')
        import resdy.measure as measure_module

        class PLUGINPROBE():
            SUPPORTED_RESIDUES = {'TYR', 'TRP'}
            RESIDUE_KWARGS = {'TYR': {'window': 11}, 'TRP': {'window': 7}}
            UNSUPPORTED_REASON = {'LYS': 'it was written for aromatics'}

            def __init__(self, include_modified=False, aa_properties=None,
                         error_filename='measure_errors.txt', window=0):
                self.window = window

            def calculate(self, path):
                return pd.DataFrame(columns=['Chain', 'Resid', 'pluginprobe'])

        measure_module.PLUGINPROBE = PLUGINPROBE
        try:
            # the residue it supports: kept, and given the settings of that residue
            M = RD.Measure(df_input=self.df_prot, outdir=self.outdir,
                           features_dict={'pluginprobe': {}}, residue_of_interest='TYR')
            self.assertEqual(M.features_dict['pluginprobe'], {'window': 11})
            self.assertIn('pluginprobe', {m[0] for m in M.measures})

            # a residue it excludes: dropped, quoting its own reason
            M_out = RD.Measure(df_input=self.df_prot, outdir=self.outdir,
                               features_dict={'pluginprobe': {}, 'sasa': {}},
                               residue_of_interest='LYS')
            self.assertEqual(set(M_out.features_dict), {'sasa'})

            # what the user asks for still wins over the settings of the residue
            M_user = RD.Measure(df_input=self.df_prot, outdir=self.outdir,
                                features_dict={'pluginprobe': {'window': 99}},
                                residue_of_interest='TRP')
            self.assertEqual(M_user.features_dict['pluginprobe'], {'window': 99})
        finally:
            del measure_module.PLUGINPROBE

    def test_unknown_residue_raises(self):
        print('-> Testing that an unknown residue of interest raises')
        with self.assertRaises(KeyError):
            RD.Measure(df_input=self.df_prot,
                       outdir=self.outdir,
                       features_dict={'sasa': {}},
                       residue_of_interest='ZZZ')


class Test_Flexibility_Built_Atoms(unittest.TestCase):
    """
    Atoms with occupancy 0 were built by Modeller and have no measured B-factor: they are
    left out of the normalisation and of each residue's average.
    """

    def setUp(self):
        self.outdir = tempfile.mkdtemp(prefix='resdy_test_')
        self.path = os.path.join(self.outdir, 'built.pdb')
        names = ['N', 'CA', 'C', 'O', 'CB', 'CG', 'CD', 'CE', 'NZ']
        lines, serial = [], 1
        # LYS 1 measured; LYS 2 with a built side chain; LYS 3 built entirely; GLY 4-6 measured
        for resid, resname in [(1, 'LYS'), (2, 'LYS'), (3, 'LYS'),
                               (4, 'GLY'), (5, 'GLY'), (6, 'GLY')]:
            for k, name in enumerate(names if resname == 'LYS' else names[:4]):
                built = resid == 3 or (resid == 2 and k >= 4)
                occ, b = (0.0, 0.0) if built else (1.0, 10.0 * resid + k)
                lines.append(f'ATOM  {serial:5d}  {name:<3s} {resname} A{resid:4d}    '
                             f'{float(serial):8.3f}{0.0:8.3f}{0.0:8.3f}{occ:6.2f}{b:6.2f}'
                             f'           {name[0]}\n')
                serial += 1
        with open(self.path, 'w') as fh:
            fh.write(''.join(lines) + 'END\n')

    def tearDown(self):
        shutil.rmtree(self.outdir, ignore_errors=True)

    def test_built_atoms_are_ignored(self):
        from resdy.features.FLEXIBILITY import FLEXIBILITY
        import numpy as np
        df = FLEXIBILITY(error_filename='no_record').calculate(self.path).set_index('Resid')

        b = {}
        for line in open(self.path):
            if line.startswith('ATOM') and float(line[54:60]) > 0:
                b.setdefault(int(line[22:26]), []).append(float(line[60:66]))
        measured = np.concatenate([np.array(v) for v in b.values()])
        z = lambda v: (np.array(v) - measured.mean()) / measured.std(ddof=1)

        self.assertAlmostEqual(df.loc[1, 'flexibility'], z(b[1]).mean(), places=10)
        self.assertAlmostEqual(df.loc[2, 'flexibility'], z(b[2]).mean(), places=10)
        self.assertTrue(np.isnan(df.loc[3, 'flexibility']))


class Test_Feature_Settings(unittest.TestCase):
    """
    The geometric constants of the features are settable, validated, and recorded with the
    measurement in measure_settings.json.
    """
    SOURCE = os.path.join('demo', 'conformations', '1A6M-alt1A.pdb')
    SOURCE_CURATE = os.path.join('demo', 'curated', '1A6M-alt1A.pdb')
    KEY = ['Uniprot_Entry', 'Chain', 'Resid', 'Anchor']

    def setUp(self):
        self.outdir = tempfile.mkdtemp(prefix='resdy_test_')

    def tearDown(self):
        shutil.rmtree(self.outdir, ignore_errors=True)

    def test_multi_anchors(self):
        # test that multiple rows are created when multiple anchor atoms are requested
        shutil.copyfile(os.path.join('demo', 'proteins.csv'),
                        os.path.join(self.outdir, 'proteins.csv'))
        df = pd.read_csv(os.path.join(self.outdir, 'proteins.csv'))
        df = df[df['PDB_Code'] == '1A6M']
        M = RD.Measure(df_input=df, outdir=self.outdir,
                       features_dict={'sasa': {}, 'das': {}})
        M.measure_data()
        self.assertTrue(len(M.df) == len(M.df.drop_duplicates(subset=self.KEY)) * 2)


    def test_settings_are_recorded_and_checked_on_restart(self):
        import json
        from resdy.measure import MEASURE_SETTINGS_FILE
        df = pd.DataFrame({'PDB_Code': ['1A6M']})
        M = RD.Measure(df_input=df, outdir=self.outdir,
                       features_dict={'sasa': {'probe': 1.2}, 'das': {}})
        settings = M.measurement_settings()
        self.assertEqual(settings['features']['sasa'],
                         {'probe': 1.2, 'n_sphere_point': 960, 'threshold': 0})
        # the radii DAS is given for the residue of interest are recorded, not its None default
        self.assertEqual(settings['features']['das']['radii'], [6.3, 5.9, 5.4, 4.8])
        self.assertEqual(settings['residue_of_interest']['non_modified_codes'][0], 'LYS')

        M._write_settings()
        with open(os.path.join(self.outdir, MEASURE_SETTINGS_FILE)) as fh:
            meas_json = json.load(fh)
            self.assertEqual(meas_json['measurements'], settings)
        M._check_settings()
        changed = RD.Measure(df_input=df, outdir=self.outdir,
                             features_dict={'sasa': {'probe': 1.4}, 'das': {}})
        with self.assertRaises(ValueError):
            changed._check_settings()

    def test_sasa_cut_out_matches_the_whole_structure(self):
        """At the default probe, the cut-out gives the area computed on the whole structure."""
        import biobox as bb
        import numpy as np
        from resdy.features.SASA import SASA
        df = SASA(error_filename='no_record').calculate(self.SOURCE)
        M = bb.Molecule()
        M.import_pdb(self.SOURCE, include_hetatm=True)
        for _, row in df.iterrows():
            sel = ((M.data['chain'] == row['Chain']) & (M.data['resid'] == row['Resid'])
                   & ~M.data['name'].isin(['CA', 'C', 'N', 'O'])).to_numpy()
            whole = bb.sasa(M, indices=np.where(sel)[0], threshold=0)[0]
            self.assertAlmostEqual(row['sasa'], whole, places=6)

    def test_sasa_cut_out_grows_with_the_probe(self):
        """
        An atom 16 A from NZ, beyond a fixed 15 A cut-out, still occludes part of the side
        chain when the probe is 7 A: the cut-out has to grow with the probe to include it.
        """
        import biobox as bb
        import numpy as np
        from resdy.features.SASA import SASA
        names = ['N', 'CA', 'C', 'O', 'CB', 'CG', 'CD', 'CE', 'NZ']
        x = [-6.0, -4.5, -4.5, -4.5, -3.0, -1.5, 0.0, 1.5, 3.0]
        y = [0.0, 0.0, 1.5, 2.7, 0.0, 0.0, 0.0, 0.0, 0.0]
        lines = [f'ATOM  {k + 1:5d}  {n:<3s} LYS A   1    {xx:8.3f}{yy:8.3f}{0.0:8.3f}'
                 f'{1.0:6.2f}{20.0:6.2f}           {n[0]}\n' for k, (n, xx, yy) in enumerate(zip(names, x, y))]
        lines.append(f'ATOM     10  CA  GLY A   2    {3.0 + 16.0:8.3f}{0.0:8.3f}{0.0:8.3f}'
                     f'{1.0:6.2f}{20.0:6.2f}           C\n')
        path = os.path.join(self.outdir, 'far_occluder.pdb')
        with open(path, 'w') as fh:
            fh.write(''.join(lines) + 'END\n')

        probe = 7.0
        got = SASA(error_filename='no_record', probe=probe).calculate(path)['sasa'].iloc[0]
        M = bb.Molecule()
        M.import_pdb(path)
        side_chain = np.arange(4, 9)
        whole = bb.sasa(M, indices=side_chain, probe=probe, threshold=0)[0]
        without = bb.sasa(M.get_subset(indices=np.arange(9)), indices=side_chain,
                          probe=probe, threshold=0)[0]
        self.assertLess(whole, without)              # the far atom does occlude
        self.assertAlmostEqual(got, whole, places=6)

    def test_feature_settings_are_validated(self):
        from resdy.features.SASA import SASA
        from resdy.features.DAS import DAS
        from resdy.features.FLEXIBILITY import FLEXIBILITY
        for kwargs in ({'probe': 0}, {'n_sphere_point': 0}, {'threshold': 1.5}):
            with self.assertRaises(ValueError):
                SASA(**kwargs)
        for bad in ({'radii': [5.0, 4.0]}, {'i': 3}, {'pts': 2.0}):
            with self.assertRaises(ValueError):
                DAS(half_sphere_kwargs=bad)
        with self.assertRaises(ValueError):
            FLEXIBILITY(outlier_z=0)

    def test_das_half_sphere_kwargs_are_used(self):
        from resdy.features.DAS import DAS
        coarse = DAS(error_filename='no_record').calculate(self.SOURCE)['das']
        fine = DAS(error_filename='no_record',
                   half_sphere_kwargs={'pts_surf': 2.0}).calculate(self.SOURCE)['das']
        self.assertGreater(fine.sum(), coarse.sum())

    def test_flexibility_raw_b_factors_and_flat_column(self):
        import numpy as np
        from resdy.features.FLEXIBILITY import FLEXIBILITY
        raw = FLEXIBILITY(error_filename='no_record', normalise=False).calculate(self.SOURCE_CURATE)
        b = {}
        for line in open(self.SOURCE_CURATE):
            if line.startswith('ATOM') and float(line[54:60]) > 0:
                b.setdefault((line[21], int(line[22:26])), []).append(float(line[60:66]))
        for _, row in raw.head(5).iterrows():
            self.assertAlmostEqual(row['flexibility'],
                                   np.mean(b[(row['Chain'], row['Resid'])]),
                                   places=6)

        # more than half of the B-factors equal: the median absolute deviation is zero
        flat = os.path.join(self.outdir, 'flat.pdb')
        lines = [l for l in open(self.SOURCE) if l.startswith('ATOM')]
        with open(flat, 'w') as fh:
            for k, l in enumerate(lines):
                fh.write(f'{l[:54]}{1.0:6.2f}{(20.0 if k % 3 else 20.0 + k):6.2f}{l[66:]}')
        out = FLEXIBILITY(error_filename='no_record', remove_outliers=True).calculate(flat)
        self.assertGreater(out['flexibility'].notna().sum(), 0)

    def test_aev_cutoff_beyond_model_radius_changes_nothing(self):
        try:
            from resdy.features.AEV import AEV
            default = AEV(error_filename='no_record')
        except ImportError:
            self.skipTest('torchani is not installed')
        wider = AEV(error_filename='no_record', cutoff=8.0)
        a = default.calculate(self.SOURCE)['aev']
        b = wider.calculate(self.SOURCE)['aev']
        import numpy as np
        from ast import literal_eval
        for x, y in zip(a, b):
            np.testing.assert_allclose(literal_eval(x), literal_eval(y), atol=1e-5)
        with self.assertRaises(ValueError):
            AEV(cutoff=0)


class Test_External_Programs(unittest.TestCase):
    '''
    Features launch external programs through resdy/features/external.py, which gives each
    program a time limit.
    '''

    def test_program_is_run(self):
        from resdy.features.external import run_program
        done = run_program([sys.executable, '-c', 'print("hello")'],
                           capture_output=True, text=True)
        self.assertEqual(done.returncode, 0)
        self.assertEqual(done.stdout.strip(), 'hello')

    def test_program_over_its_time_limit_is_ended(self):
        import subprocess
        import time
        from resdy.features.external import run_program
        start = time.time()
        with self.assertRaises(subprocess.TimeoutExpired):
            run_program([sys.executable, '-c', 'import time; time.sleep(600)'], timeout=2)
        self.assertLess(time.time() - start, 60)

    def test_error_code_raises_unless_told_otherwise(self):
        import subprocess
        from resdy.features.external import run_program
        command = [sys.executable, '-c', 'import sys; sys.exit(3)']
        with self.assertRaises(subprocess.CalledProcessError):
            run_program(command)
        self.assertEqual(run_program(command, check=False).returncode, 3)

    def test_default_time_limit(self):
        import inspect
        from resdy.features.external import DEFAULT_PROGRAM_LIMIT, run_program
        self.assertEqual(DEFAULT_PROGRAM_LIMIT, 100)
        self.assertEqual(inspect.signature(run_program).parameters['timeout'].default, 100)

    def test_features_do_not_launch_programs_themselves(self):
        '''
        No feature file uses subprocess or os.system: a program launched that way has no
        time limit. external.py is the one place that does.
        '''
        folder = os.path.join(os.path.dirname(os.path.abspath(RD.__file__)), 'features')
        launchers = re.compile(r'import\s+subprocess|from\s+subprocess|subprocess\.\w'
                               r'|os\.system|os\.popen|os\.spawn|os\.exec')
        offenders = []
        for name in sorted(os.listdir(folder)):
            if not name.endswith('.py') or name == 'external.py':
                continue
            with open(os.path.join(folder, name), encoding='utf-8') as handle:
                for number, line in enumerate(handle, start=1):
                    if launchers.search(line):
                        offenders.append(f'{name}:{number}')
        self.assertEqual(offenders, [], 'use run_program from external.py in these lines')

    def test_features_with_a_program_take_program_timeout(self):
        import ast
        folder = os.path.join(os.path.dirname(os.path.abspath(RD.__file__)), 'features')
        for name in ('PROPKA.py', 'PKAANI.py', 'LEGOLAS.py'):
            with open(os.path.join(folder, name), encoding='utf-8') as handle:
                tree = ast.parse(handle.read())
            arguments = []
            for node in ast.walk(tree):
                if isinstance(node, ast.FunctionDef) and node.name == '__init__':
                    arguments = [a.arg for a in node.args.args]
            self.assertIn('program_timeout', arguments, name)

    @unittest.skipUnless(_backend_available('propka'), 'propka is not installed')
    def test_propka_over_its_time_limit_is_listed(self):
        '''
        PROPKA with a time limit it cannot meet: the value is missing, the reason is in the
        table of unmeasured structures, and the other feature is measured.
        '''
        outdir = tempfile.mkdtemp(prefix='resdy_test_')
        try:
            shutil.copytree(os.path.join('demo', 'curated'), os.path.join(outdir, 'curated'))
            df = pd.read_csv(os.path.join('demo', 'proteins.csv'))
            df = df[df['PDB_Code'] == '1A6M']
            M = RD.Measure(df_input=df, outdir=outdir,
                           features_dict={'propka': {'program_timeout': 0.01}, 'sasa': {}},
                           include_modified=False, cache_policy='always')
            M.measure_data()

            self.assertTrue(M.df['propka'].isna().all())
            self.assertTrue(M.df['sasa'].notna().all())
            table = pd.read_csv(os.path.join(outdir, 'unmeasured_pdb_files.csv'))
            self.assertEqual(len(table), len(set(M.df['PDB_Code'])))
            self.assertEqual(set(table['Feature']), {'propka'})
            for reason in table['Reason']:
                self.assertIn('timed out', reason)
        finally:
            shutil.rmtree(outdir, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
