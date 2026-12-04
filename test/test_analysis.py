import unittest
from unittest.mock import Mock, patch
import sys
import os
import shutil
import tempfile
import pandas as pd
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(sys.path[0]), "src"))
import resdy as RD

class Test_Analysis(unittest.TestCase):
    def setUp(self):
        self.outdir = tempfile.mkdtemp(prefix='resdy_test_')
        shutil.copyfile(os.path.join('demo', 'measures.csv'),
                        os.path.join(self.outdir, 'measures.csv'))
        shutil.copyfile(os.path.join('demo', 'minimisation_log.csv'),
                        os.path.join(self.outdir, 'minimisation_log.csv'))
        shutil.copyfile(os.path.join('demo', 'curation_geometry.csv'),
                        os.path.join(self.outdir, 'curation_geometry.csv'))
        shutil.copyfile(os.path.join('demo', 'assembly_log.csv'),
                        os.path.join(self.outdir, 'assembly_log.csv'))
        self.df_measures = f'{self.outdir}{os.sep}measures.csv'
        self.features_to_analyse = ['depth', 'sasa', 'propka', 'das', 'curvature']
        self.A = RD.Analysis(df=self.df_measures,
                              outdir=self.outdir,
                              features_to_analyse=self.features_to_analyse)

    def tearDown(self):
        shutil.rmtree(self.outdir, ignore_errors=True)

    def test_auxiliary(self):
        print('-> Testing auxiliary functions within analysis.py')
        df_spec = self.A.get_data(uniprot_entry='P02185',
                                  resid=17)
        self.assertEqual(len(df_spec), 4)

        df_af = self.A.get_data_alphafold()
        self.assertEqual(list(set(list(df_af['Method']))), ['Predicted'])

        df_outlier = self.A.get_outliers(uniprot_entry='P02185',
                                         resid=17,
                                         feature='propka')

        df_extreme = self.A.get_extreme_values(feature='propka',
                                               lower=1,
                                               upper=14)

    def test_remove_unimportant_resids(self):
        print('-> Testing removal of unwanted residues from a measurements csv')
        df_req_res = pd.read_csv(f'demo{os.sep}demo_input.csv')
        df_cut = self.A.remove_not_important_residues(df_req_res).drop_duplicates(subset=['Uniprot_Entry', 'Resid'])
        self.assertEqual(len(df_cut), 5)

    def test_add_extra_measures(self):
        print('-> Testing adding measurements csv files together')
        responses = {'Enter old or new for data to keep: ': 'old'}
        fake_input = Mock(side_effect=responses.get)

        with patch('builtins.input', fake_input):
            self.A.add_extra_measures(extra_measures_filename=self.df_measures,
                                    write_new_file=False)
            self.assertEqual(len(self.A.df.drop_duplicates(subset=['Uniprot_Entry'])), 5)

    def test_GO_enrichment(self):
        print('-> Testing analysis GO terms over a measurements csv file')
        df_enrichment = self.A.enrichment_analysis(feature_one = ['propka', 7, 11],
                                                   feature_two = ['sasa', 0, 10],
                                                   uniprot_cnt_cutoff=1)
        self.assertTrue(len(df_enrichment) > 0)

    def test_relative_best(self):
        print('-> Testing extracting relative best rows of a measures csv based on best scenarios for features')
        resp_base = 'Enter bias towards min or max for '
        resp_end = ' (enter "min" or "max"): '
        responses = {f'{resp_base}curvature{resp_end}': 'min'}
        fake_input = Mock(side_effect=responses.get)
        df_m = pd.read_csv(self.df_measures)

        with patch('builtins.input', fake_input):
            df_sub = self.A.relative_best(weights=0.5,
                                features=['depth', 'sasa', 'propka', 'das', 'curvature'])
            self.assertTrue(len(df_sub) > 0)
            self.assertEqual(set(list(df_sub['Uniprot_Entry'].unique())),
                             set(list(df_m['Uniprot_Entry'].unique())))
            self.assertTrue(all(a in df_sub.columns for a in self.features_to_analyse))

            df_sub = self.A.relative_best(weights=[0.5, 0.3, 0.1, 0.4],
                                features=['depth', 'sasa', 'propka', 'das', 'curvature'])
            self.assertTrue(len(df_sub) > 0)
            self.assertEqual(set(list(df_sub['Uniprot_Entry'].unique())),
                            set(list(df_m['Uniprot_Entry'].unique())))
            self.assertTrue(all(a in df_sub.columns for a in self.features_to_analyse))

    def test_plotting(self):
        print('-> Testing plotting feature histograms and violin plots')
        self.A.plot_feature_histogram(plot_type='single',
                                      feature='depth',
                                      save_name='hist_depth.svg',
                                      show_graph=False)
        self.assertTrue(os.path.exists(os.path.join(self.outdir, 'hist_depth.svg')))

        self.A.plot_feature_histogram(plot_type='agg',
                                      feature='depth',
                                      save_name='hist_agg.svg',
                                      show_graph=False)
        self.assertTrue(os.path.exists(os.path.join(self.outdir, 'hist_agg.svg')))

        with self.assertRaises(ValueError):
            self.A.plot_feature_histogram(plot_type='all',
                                        agg_type='madeup',
                                        feature='depth',
                                        save_name='breaking.svg',
                                        show_graph=False)

        agg_meths_to_test = ['avg', 'random', 'median', 'max', 'min']

        for agg in agg_meths_to_test:
            self.A.plot_feature_histogram(plot_type='single',
                                          agg_type=agg,
                                        feature='depth',
                                        save_name=f'hist_depth_{agg}.svg',
                                        show_graph=False)
            self.assertTrue(os.path.exists(os.path.join(self.outdir, f'hist_depth_{agg}.svg')))

            self.A.plot_feature_histogram(plot_type='all',
                                        agg_type=agg,
                                        save_name=f'hist_all_{agg}.svg',
                                        show_graph=False)
            self.assertTrue(os.path.exists(os.path.join(self.outdir, f'hist_all_{agg}.svg')))

        self.A.plot_feature_violins(features='depth',
                                    save_name='violin_depth_allagg.svg',
                                    show_graph=False)
        self.assertTrue(os.path.exists(os.path.join(self.outdir, 'violin_depth_allagg.svg')))

        self.A.plot_feature_violins(agg_type='all',
                                    save_name='violin_all_features_all.svg',
                                    show_graph=False)
        self.assertTrue(os.path.exists(os.path.join(self.outdir, 'violin_all_features_all.svg')))

    def test_class_labels(self):
        print('-> Testing adding/removing/managing class labels on a measurements csv')
        if 'class' in self.A.df.columns:
            self.A.df = self.A.df.drop('class')
        label_df = pd.DataFrame({'Uniprot_Entry': ['P02185', 'P02185', 'P02185',
                                                   'P0CG48', 'P0CG48'],
                                'Resid': [48, 79, 141, 27, 33]})
        self.A.df = self.A.add_class_labels(self.A.df, label_df, label='1')
        self.assertTrue('class' in self.A.df.columns)
        self.assertEqual(len(self.A.df[self.A.df['class'] == '1']
                             .drop_duplicates(subset=['Uniprot_Entry', 'Resid'])), 5)
        self.assertTrue(np.array_equal(self.A.df.loc[self.A.df['class'] == '1',
                                                     ['Uniprot_Entry', 'Resid']]
                                       .drop_duplicates().values,
                        label_df.values))

        self.A.df = self.A.rename_class_label(self.A.df, '1', '2')
        self.assertEqual(len(self.A.df[self.A.df['class'] == '2']
                             .drop_duplicates(subset=['Uniprot_Entry', 'Resid'])), 5)
        self.assertTrue(np.array_equal(self.A.df.loc[self.A.df['class'] == '2',
                                                     ['Uniprot_Entry', 'Resid']]
                                                     .drop_duplicates().values,
                        label_df.values))

        self.A.df = self.A.remove_class_from_df(self.A.df, '2')
        for i, r in label_df.iterrows():
            self.assertEqual(len(self.A.df[(self.A.df['Uniprot_Entry'] == r['Uniprot_Entry']) &
                                           (self.A.df['Resid'] == r['Resid'])]), 0)

    def test_data_to_ml_measures(self):
        print('-> Testing converting measures csv file to ML ready data')
        X, y, metadata, feature_names, go_terms = self.A.data_to_ml(self.A.df, output_goterms=True)
        self.assertEqual(len(X), len(y))
        self.assertEqual(set(feature_names), set(self.features_to_analyse))
        unis_in_go_terms = []
        for v in go_terms.values():
            for u in v:
                if u not in unis_in_go_terms:
                    unis_in_go_terms.append(u)
        self.assertEqual(set(metadata['Uniprot_Entry']), set(unis_in_go_terms))

    def test_data_to_ml_aggregated(self):
        print('-> Testing converting aggregated measures csv file to ML ready data')
        df_agg = self.A.aggregate_data()
        agg_suffixes = ['min', 'max']
        feat_agg_names = []
        for suff in agg_suffixes:
            feat_agg_names = feat_agg_names + [f'{a}_{suff}' for a in self.features_to_analyse]
        X, y, metadata, feature_names, go_terms = self.A.data_to_ml(df_agg, output_goterms=True)
        self.assertEqual(len(X), len(y))
        self.assertEqual(set(feature_names), set(feat_agg_names))
        unis_in_go_terms = []
        for v in go_terms.values():
            for u in v:
                if u not in unis_in_go_terms:
                    unis_in_go_terms.append(u)
        self.assertEqual(set(metadata['Uniprot_Entry']), set(unis_in_go_terms))

    def test_aggregate_data_proxy(self):
        print('-> Testing the proxy aggregate_data function')
        df_agg = self.A.aggregate_data(agg_type='minmaxavg', aev_red_method='pca')
        self.assertTrue(any('_avg' in a for a in df_agg.columns))
        self.assertEqual(len(df_agg), len(df_agg.drop_duplicates(subset=['Uniprot_Entry',
                                                                         'Resid'])))
        with self.assertRaises(ValueError):
            self.A.aggregate_data(features=['propka', 'das', 'sasa'])

    def test_collate_metadata(self):
        print('-> Testing collating metadata files together')
        df_collated = self.A.collate_metadata()

        self.assertTrue(os.path.isfile(os.path.join(self.outdir, 'collated_metadata.csv')))
        self.assertTrue(set(['structure', 'biomolecule', 'inter_chain', 'openmm_version'])
                        .issubset(df_collated.columns))

        # columns the logs share are told apart by the name of their log, not by a suffix
        self.assertFalse([c for c in df_collated.columns if c.endswith(('_x', '_y'))])
        self.assertTrue(set(['geometry_n_atoms', 'assembly_n_atoms']).issubset(df_collated.columns))

        # one row per structure file, and a relaxed copy carries the record of its minimisation
        self.assertFalse(df_collated['structure'].duplicated().any())
        relaxed = df_collated[df_collated['structure'].str.endswith('_relaxed')]
        self.assertTrue(len(relaxed) > 0)
        self.assertTrue(relaxed['heavy_atom_rmsd_a'].notna().all())

    def test_add_metadata_to_measures(self):
        print('-> Testing combining metadata files into the measures csv file')
        df_meas_meta = self.A.add_metadata_to_measures()

        self.assertTrue(os.path.isfile(os.path.join(self.outdir, 'measures_metadata.csv')))
        self.assertTrue(set(['PDB_Code', 'assembly_biomolecule', 'geometry_inter_chain',
                             'minimisation_openmm_version']).issubset(df_meas_meta.columns))
        self.assertEqual(len(df_meas_meta), len(pd.read_csv(self.df_measures)))

        # a row carries the geometry record of the file it was measured on
        with_geometry = df_meas_meta[df_meas_meta['geometry_stage'].notna()]
        relaxed = with_geometry['PDB_Code'].str.endswith('_relaxed')
        self.assertTrue(relaxed.any())
        self.assertEqual(set(with_geometry.loc[relaxed, 'geometry_stage']), {'relaxed'})
        self.assertNotIn('relaxed', set(with_geometry.loc[~relaxed, 'geometry_stage']))

        # the table written reads back without an index column and can be aggregated, the
        # provenance columns not being taken for features
        df_read = pd.read_csv(os.path.join(self.outdir, 'measures_metadata.csv'))
        self.assertFalse([c for c in df_read.columns if c.startswith('Unnamed')])
        A_meta = RD.Analysis(df=df_read, outdir=self.outdir)
        self.assertFalse([c for c in A_meta.features_to_analyse
                          if c.startswith(('geometry_', 'minimisation_', 'assembly_'))])
        df_agg = A_meta.aggregate_data(agg_type='avg', features_to_include=['sasa', 'propka'])
        self.assertTrue(len(df_agg) > 0)


if __name__ == "__main__":
    unittest.main()
