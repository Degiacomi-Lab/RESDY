import re
import os
import io
import sys
import copy
import logging
import datetime
import glob
import time
import inspect
import json
from datetime import date
from functools import partial
import multiprocessing as mp
from multiprocessing import cpu_count
from contextlib import redirect_stdout
import pandas as pd
import numpy as np
import biobox as bb
from .helper import require_biobox, get_worker_lock, mp_hide_main_from_children, parallel_context, METADATA_COLUMNS
from .features import *
from .residues import residue_key, resolve_residue, PROTEIN_RESNAMES
from .geometry import distance_to_other_chains, distance_to_modified, distance_to_nearest_termini
from .assembly import measured_chains
require_biobox(bb)

#: File, in the output directory, that records the settings a measurement was made with.
MEASURE_SETTINGS_FILE = 'measure_settings.json'

#: Constructor arguments of a feature that are not settings of the measurement: they are
#: filled in by Measure from its own arguments, or are data rather than parameters.
_NOT_SETTINGS = ('self', 'include_modified', 'error_filename', 'aa_properties', 'outdir',
                 'df_proteins')


def _resolved_settings(cls, kwargs):
    '''
    The settings a feature class is constructed with: its defaults, overridden by the
    arguments given.

    :param cls: feature class.
    :type cls: type
    :param kwargs: keyword arguments passed to the constructor.
    :type kwargs: dict
    :returns: {argument: value}, in a form json can write.
    :rtype: dict
    '''
    settings = {}
    for name, par in inspect.signature(cls.__init__).parameters.items():
        if name in _NOT_SETTINGS or par.kind in (par.VAR_POSITIONAL, par.VAR_KEYWORD):
            continue
        settings[name] = kwargs.get(name, None if par.default is par.empty else par.default)
    return json.loads(json.dumps(settings, default=str))


def _accepts_molecule(calculate):
    '''
    Whether the ``calculate`` method of a feature takes the loaded structure as ``M`` which
    is done to reduce the reloading of a structure for each feature.

    A feature class written for ``calculate(path)`` alone keeps working: it is called with
    the path and reads the file itself.

    :param calculate: bound ``calculate`` method of a feature.
    :returns: True when ``calculate`` has a parameter named ``M``.
    :rtype: bool
    '''
    try:
        return 'M' in inspect.signature(calculate).parameters
    except (TypeError, ValueError):
        return False


#: Features requested by the 'all' shorthand in ``features_dict``.
ALL_FEATURES = ['propka', 'pkaANI', 'sasa', 'depth', 'aev', 'seqcharge', 'legolas',
                'melodia', 'frustration', 'density', 'das', 'flexibility', 'evolution',
                'rmsf']


class Measure(object):
    '''
    Class to handle functions used in calling feature functions; returns a dataframe
    containing the results at the end.
    '''

    def __init__(self, df_input, outdir="result", activate_log=False, log_path='measure_log.txt',
                 features_dict={'propka': {}, 'sasa': {}, 'aev': {}, 'das': {},
                                'seqcharge': {}, 'depth': {'calculation_type': 'ResidDepth'}},
                 residue_of_interest='LYS', parallel=False, include_modified=False,
                 report_errors= True, only_relaxed=False, require_relaxed=False, num_cores=0,
                 parallel_timeout=1800, big_protein_mode=False, struc_dir='',
                 cache_policy='auto'):
        '''
        Initialisation of the Measure class. This class provides all the resources to measure
        specific quantities for the protein structures given as input

        Every residue is featurised at its anchor atom (see residue_of_interest). A residue whose
        anchor atom is absent from the structure cannot be featurised and is left out of the
        output, and the number left out is reported per file. Beside the features, every row
        carries the metadata column 'Min_Dist_Other_Chain': the distance, in A, from the anchor
        atom to the closest heavy atom of a protein residue in any other chain of the measured
        file, or NaN when the file holds a single protein chain. Ions, waters and ligands are not
        counted as a chain. The chains are those of the curated file, which is the biological
        assembly when :class:`PDB <resdy.protein.PDB>` built one. Copies made by the assembly
        operators take part in every feature, but only residues of the original chains are
        reported (see :func:`resdy.assembly.measured_chains`). The column is computed whatever
        features_dict holds, and is listed in ``METADATA_COLUMNS`` in resdy/helper.py.

        :param df_input: The input dataframe containing information on the structures over which the
            measurements will be done. This is usually the output given from the curation steps
            (pdb.df). The format of this file depends on if running PDB_only or not. If running PDB
            only you will just need to give one column which is a list of paths to the pdb
            files. If running fully the dataframe will contain columns of 'Uniprot_Entry',
            'PDB_Code', 'Method', 'Resolution', 'Chains'
        :type df_input: pandas.DataFrame
        :param outdir: The name of the directory where the measurement output will be written to.
        :type outdir: str
        :param activate_log: By default a log is produced for the measurements, the option here
            enables a more detailed log of the measurements work for debugging.
        :type activate_log: bool
        :param log_path: The name of the output file which contains the log of the measurements.
            This file can be used to create the measurement csv file through using the
            recover_from_log() function.
        :type log_path: str
        :param features_dict: The list of measurements that you wish to use on the given structures.
            Select which of the following options to use: 'propka', 'pkaANI', 'sasa', 'depth',
            'aev', 'das', 'seqcharge', 'flexibility', 'legolas', 'melodia',
            'curvature', 'writhing', 'torsion', 'arc_length', 'phi', 'psi', 'frustration',
            'density', 'evolution', 'rmsf', 'secondarystructure'. Any class defined in a script
            added to the features folder can also be requested by its class name. 'all' is a
            shorthand for the preset list defined in _setup_measures(). A dict should be given
            here with a dict per feature included eg {'depth': {}, etc...}, inside the dict per
            feature should house any optional arguments available for that specific feature class,
            if defaults are okay, leave as {}.
        :type features_dict: dict
        :param residue_of_interest: The residue of interest to calculate measurements for. The
            three-letter code of any of the twenty standard amino acids can be given as a
            string, and is matched against the presets in :data:`resdy.residues.AA_PRESETS`,
            which name the codes of the modified forms and the atom the features are computed
            at. If you are investigating a non-standard residue, or would like more control
            over a preset, please enter a dictionary of the following format (the keys may be
            given in any order):
            {'non_modified_codes': [residue codes of standard state, canonical code first],
            'modified_codes': [codes of modfified state, can be left as [] if not investigating],
            'atom_select_names_nonmod': [atom names of interest in standard state],
            'atom_select_names_modified': [atom names of interest in modified residues]}
            A feature that cannot act on the residue given is dropped from features_dict with a
            message quoting its own reason, and one that has per-residue settings is given
            them. Both are declared by the feature class, not listed here; see
            :mod:`resdy.residues`.
        :type residue_of_interest: str, dict
        :param parallel: Option to run the measurements in parallel.
        :type parallel: bool
        :param include_modified: Option to include residues of interest that have been seen to be
            modified in the measurements analysis. If False, only residues of interest of their
            standard 3 letter code will be included in the measurements. If True, residues of
            interest of with alternative 3 letter codes denoted in aa_properties will be included
            in the measurements as well as all the residues of interest in the standard 3 letter
            name format. In either case, a column will be included stating if the measured residue
            is a modified one.
        :type include_modified: bool
        :param report_errors: Option to record any of the protein files which are giving errors when
            measures calculations are being performed. This will write the file and the error to a
            separate text document labelled "measures_errors_{date}.txt".
        :type report_errors: bool
        :param only_relaxed: Option to only calculate measurements for structures that are relaxed
            if there is a relaxed structure available for the structure. If set to False, measures
            will be calculated to both original and relaxed form. Default is False.
        :type only_relaxed: bool
        :param require_relaxed: Option to only calculate measurements for structures that are
            relaxed. If there is not a relaxed structure available for this structure, this
            structures are skipped. To allow a fallback using the non-relaxed structure, see
            only_relaxed parameter. Default is False.
        :type require_relaxed: bool
        :param num_cores: Number of cores to use when running parallel, if this is not set (or
            equal to 0) and parallel set to true, then 0.75 times the maximum number of cores
            available will be used. Otherwise it will try and use the number of cores given
            if this is possible.
        :type num_cores: int
        :param parallel_timeout: Seconds a set of structures for a given Uniprot Code may
            take in a parallel worker before the run is treated as stalled. The timeout is
            on the wait for the next result rather than on the run as a whole, so a long
            measurement campaign is not interrupted as long as it keeps producing results.
            A worker that stops making progress raises a RuntimeError instead of blocking
            the run forever, which is what a bare ``Pool`` does when a worker deadlocks or
            is killed. Raise it for features that are slow per structure, or set it to None
            to wait indefinitely. Ignored when not running in parallel.
        :type parallel_timeout: int, float, None
        :param big_protein_mode: Toggleable option to help machines cope with measuring features
            for many large proteins at the same time which would all need to be loaded into memory.
            This feature separates out protein files by their size as reported into
            curation_geometry.csv after protein curation through checking the number of atoms in
            the system. More than 10,000 atoms will take the protein into a separate list and
            this list will run in series after the parallel run over most proteins has been
            completed. This option is only available when running in parallel and not running in
            PDB_only mode.
        :type big_protein_mode: bool
        :param struc_dir: If you are running multiple sets of measurements on the same set of
            structures, you may wish to separate calculations into different folders. This allows
            you to point to the folder containing the structures separate to the place you want
            to save the measures data to. If this is left as '', then struc_dir will default
            to the curated directory within outdir.
        :type struc_dir: str
        :param cache_policy: Policy for reusing the output of a previous PROPKA or LEGOLAS run
            when one is available. 'auto' (default) reuses it unless it is older than the
            curated pdb file, in which case it is recalculated. 'always' always runs the
            calculation again. 'never' never runs it again when a previous output exists, and
            takes that output whatever its age.
        :type cache_policy: str
        '''
        self.outdir = outdir
        os.makedirs(outdir, exist_ok=True)

        self.activate_log = False
        if activate_log:
            self.activate_log = activate_log
            self.log_path = os.path.join(outdir, log_path)

            self.logger = logging.getLogger('MeasureLog')
            self.logger.setLevel(level = logging.DEBUG)

            formatter = logging.Formatter('%(message)s') # as simple as possible
            handler = logging.FileHandler(self.log_path, encoding = 'UTF-8')
            handler.setLevel(logging.INFO)
            handler.setFormatter(formatter)

            self.logger.addHandler(handler)

        self.df_input = df_input
        if struc_dir == '' or struc_dir is None:
            self.folder = os.path.join(outdir, "curated")
        else:
            self.folder = struc_dir
        self.only_relaxed = only_relaxed
        self.require_relaxed = require_relaxed

        self.include_mod = include_modified

        # document failed pdb files
        self.wrong_pdb_file = []
        self.report_errors = report_errors
        if self.report_errors:
            self.error_filename = self._setup_report_errors_file()
        else:
            self.error_filename = 'no_record'

        self.residue_of_interest = residue_of_interest
        self.features_dict = features_dict.copy()

        if 'all' in self.features_dict:
            self.features_dict = {k: {} for k in ALL_FEATURES}

        self.cache_policy = cache_policy
        if self.cache_policy not in ['auto', 'always', 'never']:
            print(f'>> Cache policy ({self.cache_policy}) given to Measures class not recognised, '
                    f'using default setting of auto instead.')
            self.cache_policy = 'auto'

        self.aa_properties = self._setup_aa_properties(residue_of_interest)
        self._setup_measures(self.features_dict.copy())
        pd.set_option("display.max_columns", None)
        pd.reset_option('display.max_rows')

        # for restarting
        self.current_index = 0
        self.pdb_only_files_to_ignore = []

        # for parallel measurements
        self.parallel = parallel
        self.num_cores = num_cores
        self.parallel_timeout = parallel_timeout
        self.n_cores_to_use = 1
        if self.parallel:
            print('>> Measurements running in parallel')
            if isinstance(self.num_cores, int):
                if self.num_cores == 0:
                    self.n_cores_to_use = max(1, int(round(cpu_count() * 0.75)))
                else:
                    if self.num_cores <= os.cpu_count():
                        self.n_cores_to_use = self.num_cores
                    else:
                        print(f'>> Given number of cores for parallel running ({self.num_cores}) '
                              f'is not possible on current setup; defaulting to 0.75 times max '
                              f'possible')
                        self.n_cores_to_use = max(1, int(round(cpu_count() * 0.75)))
            else:
                print(f'>> Input given to number of cores is not an integer '
                      f'({str(self.num_cores)}); defaulting to 0.75 times max possible.')
                self.n_cores_to_use = max(1, int(round(cpu_count() * 0.75)))
        else:
            self.n_cores_to_use = 1
            print('>> Measurements running in series')

        self.files_to_analyse = []
        self.parallel_items = {}

        self.pkaoutdir = os.path.join(outdir, "propkaoutput")
        if not os.path.exists(self.pkaoutdir):
            os.makedirs(self.pkaoutdir)

        self.PDB_only = False

        if 'Uniprot_Entry' in self.df_input.columns:
            columns = ['Uniprot_Entry', 'PDB_Code', 'Method', 'Resolution', 'Chain',
                       'Resid', 'Source', 'Min_Dist_Other_Chain', 'Dist_To_Nearest_Terminus',
                       'In_Modelled_Region', 'Dist_To_Modelled']
            self.df = pd.DataFrame(columns=columns)
        else:
            self.PDB_only = True
            columns = ['PDB_Code', 'Chain', 'Resid', 'Source', 'Min_Dist_Other_Chain',
                       'Dist_To_Nearest_Terminus', 'In_Modelled_Region', 'Dist_To_Modelled']
            self.df = pd.DataFrame(columns = columns)

        files_af=[os.path.splitext(os.path.basename(c))[0] for c
                  in glob.glob(os.path.join(self.folder, "*pdb"))]
        files_pdb=[os.path.basename(c).split("-")[0] for c
                   in glob.glob(os.path.join(self.folder, "*pdb"))]

        f_not_found = []
        pdb_code_list = list(df_input['PDB_Code'].drop_duplicates())
        for f in pdb_code_list:
            if f not in files_af and f not in files_pdb:
                if self.PDB_only:
                    try:
                        if f.split('.')[0] not in files_af and f.split('.')[0] not in files_pdb:
                            print(f'WARNING: {f} not found in folder {self.folder}')
                            f_not_found.append(f)
                    except Exception:
                        print(f'WARNING: {f} not found in folder {self.folder}')
                        f_not_found.append(f)
                else:
                    print(f'WARNING: {f} not found in folder {self.folder}')
                    f_not_found.append(f)

        self.big_protein_mode = big_protein_mode
        if not self.parallel or self.PDB_only is True:
            self.big_protein_mode = False
        if self.big_protein_mode:
            self.prot_sizes = self._get_protein_sizes(cur_geom_filename='curation_geometry.csv')
        else:
            self.prot_sizes = {}

        self.run_ready = True
        if len(f_not_found) == len(pdb_code_list):
            print(f'No files given in the input dataframe matches to pdb files in {self.folder}, '
                  f'please check files exist and were written correctly in the input dataframe.')
            self.run_ready = False


    @staticmethod
    def _source_of(path):
        '''
        Record which copy of a structure a measurement was taken from. Relaxation of structure
        is a property of how the structures were curated and needs to be recorded for future
        analysis of any differences in features seen, especially as minimisation doesn't always
        run fully on structures.

        :param path: file the measurement was taken from.
        :type path: str
        :returns: 'relaxed' if the file is the energy-minimised copy, else 'unrelaxed'.
        :rtype: str
        '''
        stem = os.path.splitext(os.path.basename(path))[0]
        return 'relaxed' if stem.endswith('_relaxed') else 'unrelaxed'


    @staticmethod
    def _check_struc_name(pdb_code, path):
        '''
        Method for checking if a desired PDB code matches to one of the files that have been found
        in the directory. Will return True if a match is given.
        '''
        pdb_code = os.path.basename(str(pdb_code)).lower()
        name_part = os.path.basename(path).lower()
        stem = os.path.splitext(name_part)[0].removesuffix('_relaxed')
        code = os.path.splitext(pdb_code)[0].removesuffix('_relaxed')

        return code == stem or (not code.startswith('af-') and code == stem.split('-alt')[0])


    def _get_protein_sizes(self, cur_geom_filename='curation_geometry.csv'):
        '''
        Initial support function for enabling big protein mode where the size of a protein
        structure will determine whether this will join in the parallel queue or will run
        afterwards in a series queue.

        :param cur_geom_filename: Filename of the curation_geometry.csv file which is
            produced after a run through PDB to gather protein has been completed. By default
            this will look in the 'outdir' given to the Measures class. This is matching the
            behaviour of a default run.
        :type cur_geom_filename: str
        '''
        cur_geom_path = os.path.join(self.outdir, cur_geom_filename)

        if os.path.isfile(cur_geom_path):
            try:
                df_cur_geom = pd.read_csv(cur_geom_path)
                sizes = df_cur_geom.dropna(subset=['structure', 'n_atoms'])
                # take back to absolute pdb code to ensure matching later on
                codes = sizes['structure'].str.replace('_relaxed', '').str.split('-alt').str[0]
                struc_to_atoms = sizes.groupby(codes)['n_atoms'].max().to_dict()
            except Exception as e_s:
                print(f'>> Failed to extract protein sizes from the curation geometry csv '
                      f'file given. Please check the file. Error: {str(e_s)}')
                struc_to_atoms = {}
        else:
            struc_to_atoms = {}

        return struc_to_atoms


    def _other_chain_distances(self, M):
        '''
        Distance from each residue of interest to the closest other protein chain, and which
        residues can be featurised at all.

        A residue is featurised at its anchor atom, the ``atom_select_names_nonmod`` (or,
        for a modified code, ``atom_select_names_modified``) entry of ``aa_properties``. A
        residue whose anchor is absent cannot be featurised and is missing from the returned
        dictionary, which is how the callers leave it out of the table. When a residue has
        more than one anchor atom the shortest distance is kept.

        :param M: the structure being measured.
        :type M: biobox.Molecule
        :returns: {(chain, resid): distance in A}, NaN when the structure holds no other
            protein chain.
        :rtype: dict
        '''
        d = M.data
        resname = d['resname'].astype(str).str.strip().to_numpy()
        name = d['name'].astype(str).str.strip().to_numpy()
        anchor = (np.isin(resname, self.aa_properties['non_modified_codes'])
                  & np.isin(name, self.aa_properties['atom_select_names_nonmod']))
        if self.include_mod:
            anchor |= (np.isin(resname, self.aa_properties['modified_codes'])
                       & np.isin(name, self.aa_properties['atom_select_names_modified']))

        protein = (PROTEIN_RESNAMES | set(self.aa_properties['non_modified_codes'])
                   | set(self.aa_properties['modified_codes']))
        dist = distance_to_other_chains(d['chain'].to_numpy(), resname,
                                        d['atomtype'].to_numpy(), M.points, anchor, protein)

        out = {}
        idx = np.flatnonzero(anchor)
        for c, r, v in zip(d['chain'].to_numpy()[idx], d['resid'].to_numpy()[idx], dist):
            key = (c, int(r))
            out[key] = np.fmin(out[key], v) if key in out else v
        return out


    # PUT OTHER METADATAMEASUREMENTS HERE
    def _dist_to_mods(self, M):
        '''
        Get information on the distances of residues of interest to the nearest patched
        section of the protein in different methods. This will gain information on the 3D
        distance to the nearest modelled atom, the sequence length difference between the
        residue of interest and the nearest terminus and a flag for if the residue of
        interest is in the region of modelled atoms (or contains any modelled atoms).

        A residue is featurised at its anchor atom, the ``atom_select_names_nonmod`` (or,
        for a modified code, ``atom_select_names_modified``) entry of ``aa_properties``. A
        residue whose anchor is absent cannot be featurised and is missing from the returned
        dictionary. When a residue has more than one anchor atom the shortest distance is kept.

        :param M: the structure being measured.
        :type M: biobox.Molecule
        :returns: {(chain, resid): distance in A}, NaN when the structure holds no other
            protein chain.
        :rtype: dict
        '''
        d = M.data
        resname = d['resname'].astype(str).str.strip().to_numpy()
        name = d['name'].astype(str).str.strip().to_numpy()

        anchor = (np.isin(resname, self.aa_properties['non_modified_codes'])
                    & np.isin(name, self.aa_properties['atom_select_names_nonmod']))
        if self.include_mod:
            anchor |= (np.isin(resname, self.aa_properties['modified_codes'])
                        & np.isin(name, self.aa_properties['atom_select_names_modified']))

        protein = (PROTEIN_RESNAMES | set(self.aa_properties['non_modified_codes'])
                    | set(self.aa_properties['modified_codes']))

        dist_modified = distance_to_modified(chain=d['chain'].to_numpy(),
                                             resname=resname,
                                             element=d['atomtype'].to_numpy(),
                                             occupancy=d['occupancy'].to_numpy(),
                                             xyz=M.points,
                                             anchor=anchor,
                                             protein_resnames=protein)

        dist_termini = distance_to_nearest_termini(chain=d['chain'].to_numpy(),
                                                   resname=resname,
                                                   element=d['atomtype'].to_numpy(),
                                                   xyz=M.points,
                                                   anchor=anchor,
                                                   resid=d['resid'].to_numpy(),
                                                   protein_resnames=protein)

        idx = np.flatnonzero(anchor)
        out = {}
        for cha, res, near_any, near_term in zip(d['chain'].to_numpy()[idx],
                                                 d['resid'].to_numpy()[idx],
                                                 dist_modified,
                                                 dist_termini):
            in_modelled = any(a == 0 for a in list(d.loc[(d['chain'] == cha) &
                                                         (d['resid'] == res),
                                                         'occupancy']))

            key = (cha, int(res))
            details = {}
            if key in out:
                details = out[key]
                details['Dist_To_Modelled'] = np.fmin(details['Dist_To_Modelled'], near_any)
                details['Dist_To_Nearest_Terminus'] = np.fmin(details['Dist_To_Nearest_Terminus'],
                                                           near_term)
                details['In_Modelled_Region'] = details['In_Modelled_Region'] or in_modelled
            else:
                details['Dist_To_Modelled'] = near_any
                details['Dist_To_Nearest_Terminus'] = near_term
                details['In_Modelled_Region'] = in_modelled
            out[key] = details

        return out


    def _setup_measures(self, features_dict):
        '''
        Convert a dict of features into a measuring protocol. If ['all'] given as input for the
        features, this will convert the features list to a list containing all current possible
        features. Dictionary is used for this such that the user can provide optional parameters
        directly to the measurements classes without any manual editing.

        :param features_dict: The list of features that are required to measure over the set of
            proteins
        :type features_dict: dict
        '''
        if 'all' in features_dict:
            features_dict = {k: {} for k in ALL_FEATURES}
            self.features_dict = features_dict
            self.features = list(features_dict)
        self.measures = []

        self.feature_settings = {}
        melodia_features = []
        melodia_added = False
        frustration_added = False
        meas_dict = {}
        self.features = list(features_dict)
        for m in features_dict:
            if m in ['frustration', 'density']:
                try:
                    if not frustration_added:
                        frustration = FRUSTRATION(include_modified=self.include_mod,
                                                  error_filename=self.error_filename,
                                                  aa_properties=self.aa_properties)
                        self.measures.append(['frustration', frustration.calculate])
                        self.feature_settings['frustration'] = _resolved_settings(FRUSTRATION, {})
                        frustration_added = True
                except Exception as e_frust:
                    self.features.remove(m)
                    print(f'>> Failed to add frustration/density for features calculation '
                          f'list; error: {str(e_frust)}')
            elif m == 'melodia':
                try:
                    structure = STRUCTURE(melodia_features=['all'],
                                          include_modified=self.include_mod,
                                          error_filename=self.error_filename,
                                          aa_properties=self.aa_properties)
                    self.measures.append([m, structure.calculate])
                    self.feature_settings['melodia'] = _resolved_settings(
                        STRUCTURE, {'melodia_features': ['all']})
                    melodia_added = True
                    self.features += ['curvature', 'writhing', 'torsion',
                                      'arc_length', 'phi', 'psi']
                    self.features.remove('melodia')
                except Exception as e_struc:
                    self.features.remove(m)
                    print(f'>> Failed to add melodia for features calculation '
                          f'list; error: {str(e_struc)}')
            elif m in ['curvature', 'writhing', 'torsion', 'arc_length', 'phi', 'psi']:
                melodia_features += [m]
            else:
                if m.upper() in globals().keys():
                    cls_dets = globals()[m.upper()]
                    if not (inspect.isclass(cls_dets) and
                            callable(getattr(cls_dets, 'calculate', None))):
                        self.features.remove(m)
                        print(f'>> Feature class {m} has no callable attribute called calculate()'
                              f', so {m} cannot be measured, please ensure the feature class has a'
                              f'calculate() function. This feature has been removed from the list '
                              f'to calculate.')
                        continue
                    if (inspect.isclass(cls_dets) and
                        hasattr(cls_dets, 'calculate') and
                        callable(getattr(cls_dets, 'calculate'))):
                        try:
                            tmp_name = m.lower()
                            kwargs = features_dict.get(m, {})

                            if tmp_name in ['propka', 'legolas'] or 'outdir' in list(kwargs):
                                kwargs['outdir'] = self.outdir
                            if tmp_name == 'rmsf' and 'df_proteins' not in list(kwargs):
                                kwargs['df_proteins'] = self.df_input
                            if tmp_name in ['propka', 'legolas'] or 'cache_policy' in list(kwargs):
                                kwargs['cache_policy'] = self.cache_policy

                            meas_dict[tmp_name] = globals()[m.upper()](include_modified=self.include_mod,
                                                    error_filename=self.error_filename,
                                                    aa_properties=self.aa_properties,
                                                    **kwargs)

                            if tmp_name == 'evolution':
                                meas_dict[tmp_name].check_esm_model_available()

                            self.measures.append([m, meas_dict[tmp_name].calculate])
                            self.feature_settings[tmp_name] = _resolved_settings(cls_dets, kwargs)
                        except TypeError as e_args:
                            accepted_args = sorted(inspect.signature(cls_dets).parameters)
                            print(f'>> {m} does not accept one of the arguments given in '
                                  f'features_dict with error {str(e_args)}. It accepts: '
                                  f'{accepted_args}. {m} has been removed from features '
                                  f'to calculate.')
                            if self.report_errors:
                                self._report_error_to_file('Setup measures: custom measure failed to be added '
                                                           'due to problem in the arguments passed',
                                                           'setup',
                                                           f'Custom measure {m} failed to be added')
                            self.features.remove(m)
                            continue
                        except Exception as e_report:
                            if self.report_errors:
                                self._report_error_to_file('Setup measures: custom measure failed to be added',
                                                           'setup',
                                                           f'Custom measure {m} failed to be added')
                            self.features.remove(m)
                            print(f'Failed to add measure feature {m}, please check new scripts '
                                  f'follow the template correctly. Error: {str(e_report)}')
                            continue
                else:
                    if self.report_errors:
                        self._report_error_to_file('Setup measures: measure unknown',
                                                   'setup', f'Measure {m} unknown')
                    self.features.remove(m)
                    print(f'>> Measure {m} unknown and could not load in, removed this '
                          f'from features to calculate. Available features: '
                          f'{sorted(a for a in globals() if a.isupper())}')

        if not melodia_added and melodia_features:
            try:
                structure = STRUCTURE(melodia_features=melodia_features,
                                      include_modified=self.include_mod,
                                      error_filename=self.error_filename,
                                      aa_properties=self.aa_properties)
                self.measures.append(['melodia', structure.calculate])
                self.feature_settings['melodia'] = _resolved_settings(
                    STRUCTURE, {'melodia_features': melodia_features})
                melodia_added = True
            except Exception as e_melodia:
                for feat in melodia_features:
                    if feat in self.features:
                        self.features.remove(feat)
                print(f'>> Failed to add melodia for features calculation '
                      f'list; error: {str(e_melodia)}')


    def _setup_aa_properties(self, res_details):
        '''
        Resolve the residue of interest into the properties every feature works from, and drop
        the features that cannot act on that residue.

        .. rubric:: Method

        - :func:`resolve_residue <resdy.residues.resolve_residue>` accepts a three-letter code
          of any of the twenty standard amino acids, matched case-insensitively against
          :data:`AA_PRESETS <resdy.residues.AA_PRESETS>`, or a dictionary whose four keys may
          be given in any order. Presets and dictionaries are validated by the same rule.
        - Each requested feature is then asked, through the optional class attributes described
          in :mod:`resdy.residues`, whether it can act on that residue. A feature declaring a
          ``SUPPORTED_RESIDUES`` set that excludes the residue is dropped, quoting its own
          ``UNSUPPORTED_REASON``; one declaring ``RESIDUE_KWARGS`` is given the arguments of
          that residue. Nothing here names a particular feature, so a feature added by dropping
          a file into ``features/`` participates without an edit to this method.

        :param res_details: Three-letter code of the residue to measure, or a full properties
            dictionary.
        :type res_details: str, dict
        :returns: The validated properties of the residue of interest.
        :rtype: dict
        '''
        aa_properties = resolve_residue(res_details)
        res_code = residue_key(aa_properties)

        for feat_name in list(self.features_dict):
            cls = self._feature_class(feat_name)
            if cls is None:
                # an unknown feature, or one whose module failed to import; _setup_measures
                # reports it and removes it
                continue

            supported = getattr(cls, 'SUPPORTED_RESIDUES', None)
            if supported is not None and res_code not in supported:
                reason = getattr(cls, 'UNSUPPORTED_REASON', None)
                if isinstance(reason, dict):
                    reason = reason.get(res_code)
                print(f'>> {feat_name} cannot be calculated for {res_code}'
                      + (f', because {reason}' if reason else '')
                      + f'; removing {feat_name} from the features to calculate.')
                self.features_dict.pop(feat_name)
                continue

            defaults = getattr(cls, 'RESIDUE_KWARGS', {}).get(res_code)
            if defaults:
                # take user's own settings over the default values for the residue,
                # rebuild dictionary to ensure not writing to caller held one
                self.features_dict[feat_name] = {**copy.deepcopy(defaults),
                                            **self.features_dict[feat_name]}

        return aa_properties


    def _feature_class(self, feat_name):
        '''
        The class implementing a feature, looked up the same way :meth:`_setup_measures` does.

        :param feat_name: Name of the feature as it appears in features_dict.
        :type feat_name: str
        :returns: The class, or None when no class of that name is available, which covers both
            an unknown feature and one whose module failed to import for want of an optional
            dependency.
        :rtype: type
        '''
        cls = globals().get(feat_name.upper())
        if inspect.isclass(cls) and callable(getattr(cls, 'calculate', None)):
            return cls
        return None


    def _setup_report_errors_file(self):
        '''
        Function to set up the file where errors produced through running the Measure class will be
        written to such that they are easier to look over after running, rather than trawling
        through output.
        '''
        new_file_name = os.path.join(self.outdir, f'measures_errors_{date.today()}.txt')
        while os.path.exists(new_file_name):
            if '_no' in new_file_name:
                error_file_num = int(os.path.splitext(new_file_name)[0].split('_no')[-1])
                new_file_name = os.path.join(self.outdir,
                                             f'measures_errors_{date.today()}_no'
                                             f'{(error_file_num + 1)}.txt')
            else:
                new_file_name = os.path.join(self.outdir,
                                             f'measures_errors_{date.today()}_no{1}.txt')
        with open(new_file_name, 'w') as error_f1:
            error_f1.write(f'New measures errors file created at {datetime.datetime.now()}\n')
        return new_file_name


    def measurement_settings(self):
        '''
        Everything that decides what a measurement means: the settings each feature was
        constructed with, the residue measured, and the versions of RESDY and biobox.

        :rtype: dict
        '''
        from . import __version__ as resdy_version
        return json.loads(json.dumps({
            'resdy_version': resdy_version,
            'biobox_version': getattr(bb, '__version__', None),
            'residue_of_interest': self.aa_properties,
            'include_modified': self.include_mod,
            'only_relaxed': self.only_relaxed,
            'require_relaxed': self.require_relaxed,
            'cache_policy': self.cache_policy,
            'features': self.feature_settings
        }, default=str))


    def execution_settings(self):
        '''
        Everything that defines how the measurement is run which do not change values themselves.

        rtpye: dict
        '''
        return {'run_in_parallel': self.parallel,
                'parallel_worker_timeout': self.parallel_timeout,
                'num_cores_requested': self.num_cores,
                'use_big_protein_mode': self.big_protein_mode,}


    def _write_settings(self):
        '''
        Write :meth:`measurement_settings` to MEASURE_SETTINGS_FILE in the output directory.
        '''
        record = {}
        record['measurements'] = self.measurement_settings()
        record['execution'] = self.execution_settings()
        with open(os.path.join(self.outdir, MEASURE_SETTINGS_FILE), 'w') as fh:
            json.dump(record, fh, indent=2)


    def _check_settings(self):
        '''
        Refuse to continue a measurement with settings other than those it was started with,
        which would leave rows measured two different ways in one table.

        :raises ValueError: when MEASURE_SETTINGS_FILE exists and differs from the present
            settings.
        '''
        path = os.path.join(self.outdir, MEASURE_SETTINGS_FILE)
        if not os.path.exists(path):
            print(f'>> Could not find a given settings json file at location: '
                  f'{path}, could not get previously used settings.')
            return
        with open(path) as fh:
            previous = json.load(fh)
        previous = previous['measurements']
        current = self.measurement_settings()
        if previous != current:
            changed = sorted(k for k in set(previous) | set(current)
                             if previous.get(k) != current.get(k))
            raise ValueError(f'>> The measurement being restarted was made with different '
                             f'settings ({", ".join(changed)} differ from {path}). Restart it '
                             f'with the settings recorded there, or start a new measurement.')


    def _add_plddt_column(self):
        '''
        Add a PLDDT column to a measures dataframe. Looks for a default PLDDT output file
        produced through the curation as 'AF_PLDDT_Output.csv' in the outdir folder.
        '''

        plddt_record_path = os.path.join(self.folder, 'AF_PLDDT_Output.csv')
        if os.path.exists(plddt_record_path):
            df_af_plddt = pd.read_csv(plddt_record_path).drop_duplicates(
                subset=['PDB_Code', 'Chain', 'Resid'], keep='last')
            self.df['_plddt_key'] = self.df['PDB_Code'].str.replace('_relaxed', '', regex=False)
            df_af_plddt = df_af_plddt.rename(columns={'PDB_Code': '_plddt_key'})
            self.df = self.df.merge(df_af_plddt, how='left',
                                    on=['_plddt_key', 'Chain', 'Resid'])
            self.df = self.df.drop(columns='_plddt_key')
            n_af = int(self.df['PDB_Code'].str.contains('AF-').sum())
            if n_af and not int(self.df['PLDDT'].notna().sum()):
                print(f'>> {n_af} AlphaFold rows were measured but none matched a PLDDT record '
                    f'in the PLDDT record path given {plddt_record_path}')
        else:
            print(f'>> No PLDDT record file available at {plddt_record_path}, '
                f'no PLDDT column added to measurement dataframe')


    def measure_data(self):
        '''
        Determine the appropriate measures function to call based on the combination of running
        PDB_only and in parallel, reducing the number of individual functions that the user will
        have to call themselves.

        The settings of the measurement are written to MEASURE_SETTINGS_FILE in the output
        directory, see :meth:`measurement_settings`.
        '''
        if not self.run_ready:
            print('No pdb files available for measurements, see earlier error.')
            return

        with mp_hide_main_from_children():

            self._write_settings()
            match (self.PDB_only, self.parallel):
                case (False, True) | (False, False):
                    # not PDB only and parallel or series:
                    self.measure_dataframe()
                case (True, True) | (True, False):
                    # PDB only and parallel or series:
                    self.measure_PDB_only()

            self._add_plddt_column()
            self._cleanup_calculation_files()


    def restart_measure_data(self):
        '''
        Determine the appropriate measures function to call based on the combination of running
        PDB_only and in parallel, reducing the number of individual functions that the user will
        have to call themselves. Different to measure_data() as this will restart the measurements
        from final previous point rather than starting again. Raises a ValueError if the settings
        differ from those the measurement was started with.
        '''
        with mp_hide_main_from_children():
            self._check_settings()
            self._write_settings()
            match (self.PDB_only, self.parallel):
                case (False, False) | (False, True):
                    # not PDB only and parallel or series
                    self.restart_measure()
                case (True, True) | (True, False):
                    # PDB only and parallel or series
                    self.restart_measure_pdb_only()

            self._add_plddt_column()
            self._cleanup_calculation_files()


    def _report_error_to_file(self, measurement_stage, path, error):
        '''
        Helper function to remove redundant code writing errors in the measurements to the
        measurement error log file.

        :param measurement_stage: The stage of measurements that has caused the error with the file,
            eg propka 1
        :type measurement_stage: str
        :param path: The path of the pdb file that the measurement has been attempted on
        :type path: str
        :param error: The error that has been produced at that step of the measurement when it has
            been attempted to extract features from the pdb file
        :type error: str
        '''
        with open(self.error_filename, 'a', encoding='utf-8') as e_f:
            e_f.writelines('-' * 74 + '\n')
            e_f.writelines(f'{measurement_stage} calc error\n')
            e_f.writelines(path + '\n')
            e_f.writelines(error + '\n')


    def save_state(self, outname="measures.csv"):
        '''
        Function saves a csv file of all of the measurements calculated through measure_dataframe()
        File automatically saved in the output directory that has been set previously when setting
        up the measures class. Option to customise the name of the output file through outname
        parameter.

        :param outname: the name of the csv file that the output is written to
        :type outname: str
        '''
        # sort by uniprot code to give order to output after parallel run
        if not self.PDB_only:
            self.df = self.df.sort_values(by='Uniprot_Entry')
        self.df.to_csv(os.path.join(self.outdir, outname), index_label=False, index=False)


    def _ensure_logger(self):
        '''
        Reattach the log file handler if the current process does not have it.

        A ``logging.Logger`` pickles as a lookup of its name, so a worker started by one of
        the non-forking methods (see :meth:`parallel_context`) receives the logger without
        the handler that was added to it in the parent, and anything it logs would go nowhere.
        The handler is therefore recreated on first use inside the worker. Records stay
        serialised by the lock that is held around the logging calls, so the processes do not
        interleave their writes to the file.
        '''
        if not self.activate_log:
            return

        self.logger = logging.getLogger('MeasureLog')
        if not self.logger.handlers:
            self.logger.setLevel(level=logging.DEBUG)
            formatter = logging.Formatter('%(message)s')
            handler = logging.FileHandler(self.log_path, encoding='UTF-8')
            handler.setLevel(logging.INFO)
            handler.setFormatter(formatter)
            self.logger.addHandler(handler)


    def _log_frame(self, df_currentfile):
        '''
        Write a frame of measurements from a specific protein file to the measurement log file
        showcasing all rows and columns.

        :param df_currentfile: Dataframe containing the measurements for a specific protein file.
        :type df_currentfile: Pandas DataFrame
        '''
        self._ensure_logger()
        with pd.option_context('display.max_columns', None,
                               'display.max_rows', None,
                               'display.max_colwidth', None,
                               'display.width', None,
                               'max_seq_items', None):
            self.logger.info(df_currentfile)
            self.logger.info('-' * 74)


    def measure_dataframe(self):
        '''
        Function to measure specified features for all the structure files curated earlier in the
        programme. Will take a list of the required proteins, finds associated curated structures
        and runs the required measurement functions. Results are saved to memory and a log file
        produced at the same time. (M.save_state() can be used to save the data to a csv). This
        either runs in series or in parallel based on the setting of parallel in the measure class
        initialisation.

        .. rubric:: Method

        Create list of files that have been curated into the self.outdir directory. Iterate over the
        list of the files, check if structure file is
        '''
        if self.PDB_only:
            print('measure_dataframe() called when input dataframe matches the format on PDB_only, '
                  'call measure_PDB_only() directly instead.')
            return 'Call PDB_only method instead'

        files = glob.glob(os.path.join(self.folder, "*pdb"))
        files = [file for file in files if 'pkaani' not in file]
        self.files_to_analyse = files

        with get_worker_lock(self.parallel, parallel_context()) as lock:
            items = []
            small_items = []
            big_items = []
            for i, r in self.df_input.iterrows():
                pdb_code = r["PDB_Code"]
                chains = r["Chains"]
                if isinstance(chains, str):
                    chains = [c for c in chains.split('/') if c]
                else:
                    chains = []
                method = r['Method']
                res = r['Resolution']
                uniprot_code = r["Uniprot_Entry"]
                file_details = [uniprot_code, pdb_code, method, res, chains]

                if self.big_protein_mode:
                    pdb_size = self.prot_sizes.get(pdb_code, 10)
                    if pdb_size <= 10000:
                        small_items.append(file_details)
                    else:
                        big_items.append(file_details)
                items.append(file_details)

            tot_struc_to_measure = len(items)
            print(f'Total number of structures to analyse: {tot_struc_to_measure}')

            base_cols = ['Uniprot_Entry', 'PDB_Code', 'Method', 'Resolution', 'Chain', 'Resid']
            df_parallel = pd.DataFrame()

            gpu_feats = ['aev', 'evolution', 'legolas']
            gpu_measurements = [a for a in self.measures if a[0] in gpu_feats]
            cpu_measurements = [a for a in self.measures if a[0] not in gpu_feats]

            if self.parallel:
                self.measures = cpu_measurements
                if cpu_measurements:
                    ctx = parallel_context()
                    results = []
                    if self.big_protein_mode:
                        parallel_items = small_items.copy()
                    else:
                        parallel_items = items.copy()
                    with ctx.Pool(self.n_cores_to_use, maxtasksperchild=20) as pool:
                        iterator = pool.imap(partial(self._measure_file, lock),
                                            [tuple(item) for item in parallel_items], chunksize=1)
                        while True:
                            try:
                                results.append(iterator.next(timeout=self.parallel_timeout))
                            except StopIteration:
                                break
                            except mp.TimeoutError:
                                pool.terminate()
                                print(
                                    f'A parallel measuring worker produced no result for '
                                    f'{self.parallel_timeout} s after {len(results)} of '
                                    f'{len(items)} structures, so it is treated as stalled and '
                                    f'the run was stopped. Either raise parallel_timeout if the '
                                    f'features requested are simply slow on these structures, or '
                                    f'set parallel=False to measure in series.')
                                return

                    df_parallel = pd.concat(results, ignore_index=True)

                    if self.big_protein_mode and big_items:
                        df_parallel_extra = pd.concat(
                            [self._measure_file(lock, file_dets) for file_dets in big_items],
                                                ignore_index=True)
                        df_parallel = pd.concat([df_parallel, df_parallel_extra],
                                                ignore_index=True)

                self.measures = gpu_measurements
                if gpu_measurements:
                    df_gpu = pd.concat([self._measure_file(lock, d) for d in items],
                                    ignore_index=True)

                    if df_parallel.empty:
                        df_parallel = df_gpu
                    else:
                        df_gpu = df_gpu.drop(columns=[a for a in df_gpu.columns if
                                                a in df_parallel.columns and a not in base_cols])
                        df_parallel = df_parallel.merge(df_gpu, how='left',
                                                on=[a for a in base_cols if a in df_gpu.columns])

                if not cpu_measurements and not gpu_measurements:
                    print('>> No measurements are registered, nothing to calculate')
                    return pd.DataFrame(columns=base_cols)

                self.measures = cpu_measurements + gpu_measurements

                frames = [f for f in (self.df, df_parallel) if not f.empty]
                if frames:
                    self.df = pd.concat(frames, ignore_index=True).reset_index(drop=True)

            else:
                new_frames = []
                for file_dets in items:
                    new_frames.append(self._measure_file(lock, file_dets))
                df_measures = pd.concat(new_frames, ignore_index=True)

                if self.df.empty:
                    self.df = df_measures
                else:
                    self.df = pd.concat([self.df, df_measures], ignore_index=True)

        try:
            key_cols = ['PDB_Code', 'Chain', 'Resid']
            for opt_col in ['Modified', 'Anchor']:
                if opt_col in self.df.columns:
                    key_cols.append(opt_col)
            self.df.drop_duplicates(subset=key_cols, keep='first',
                                    inplace=True, ignore_index=True)
            print('\n>> Removed duplicates from measurement dataframe.')
        except Exception as e_dups:
            print(f'\n>> Failed to remove duplicates from measurement dataframe: {str(e_dups)}')
            if self.report_errors:
                self._report_error_to_file('Failed to remove duplicates from measurement dataframe',
                                           'parallel measures', str(e_dups))


    @staticmethod
    def _run_feature(calculate, path, M):
        '''
        Call a feature on a file. The file has already been loaded to list the residues of
        interest and if possible is passed onto the feature calculate function such that
        it does not have to reload it again. Each feature gets a copy of its own, so that
        nothing one feature does to the structure is seen by the next.

        :param calculate: bound ``calculate`` method of the feature.
        :param path: path of the pdb file being measured.
        :type path: str
        :param M: the structure of ``path``, loaded with its heteroatoms.
        :type M: biobox.Molecule
        :returns: the dataframe the feature returns.
        :rtype: pandas.DataFrame
        '''
        if _accepts_molecule(calculate):
            return calculate(path, M=copy.deepcopy(M))
        return calculate(path)


    def _measure_file(self, lock, file_details):
        '''
        Take a file and calculate the required measurements for this. Return the dataframe of the
        calculations to the overall self.df

        .. rubric:: Method

        Take the given information about the file and through the given file_list, find the files to
        analyse. Through the structure, identify all residues of interest and create a temporary
        dataframe for the results. Iterate over the required measurements (self.measures) and insert
        results into the temporary dataframe. Append temporary dataframe to main dataframe.

        :param file_details: list of details for the file that has been selected to be calculated,
            taking the form of [uniprot_code, pdb_code, method, res, chains]
        :type file_details: list
        :param lock: lock used to stop processes writing to output files and dataframes at the same
            time
        :type lock: multiprocessing manager lock
        '''
        uniprot_code, pdb_code, method, res, chains = file_details

        frames_df_list = []
        for f in self.files_to_analyse:
            if pdb_code.lower() != os.path.basename(f).split("-")[0].lower():
                if 'AF-' in f and 'AF-' in pdb_code:
                    if (pdb_code.split("-")[1].lower() !=
                        os.path.splitext(os.path.basename(f))[0].split("-")[1].lower()):
                        continue
                else:
                    continue

            if '_cleaned.pdb' in f:
                continue

            if self.only_relaxed:
                if ('_relaxed' not in f and
                    os.path.exists(os.path.join(self.folder,
                                                f'{os.path.splitext(os.path.basename(f))[0]}_relaxed.pdb'))):
                    continue

            if self.require_relaxed and '_relaxed' not in f:
                continue

            terminal_out_statements = []
            tstart = time.time()
            terminal_out_statements.append(f"\n> File: {f}")

            columns = ['Uniprot_Entry', 'PDB_Code', 'Method', 'Resolution', 'Chain',
                       'Resid', 'Source', 'Min_Dist_Other_Chain', 'Dist_To_Modelled',
                       'Dist_To_Nearest_Terminus', 'In_Modelled_Region']
            if self.include_mod:
                columns.append('Modified')
            records = []

            try:
                M = bb.Molecule()
                M.import_pdb(f, include_hetatm=True)
            except Exception as e_m:
                self.wrong_pdb_file.append(f)
                if self.report_errors:
                    self._report_error_to_file('Failed to produce bb for pdb file',
                                               'measure file parallel', str(e_m))
                terminal_out_statements.append(f'Failed to produce bb for pdb file '
                                               f'with error: {e_m}')
                continue

            resnames_to_explore = list(self.aa_properties['non_modified_codes'])
            if self.include_mod:
                resnames_to_explore += list(self.aa_properties['modified_codes'])
            _, idxs = M.atomselect('*', resnames_to_explore, ['CA'],
                                   get_index=True, use_resname=True)

            anchor_names = self.aa_properties['atom_select_names_nonmod']
            multi_anchors = len(anchor_names) > 1
            if multi_anchors:
                columns.append('Anchor')

            other_chain = self._other_chain_distances(M)
            dist_metadata = self._dist_to_mods(M)
            # copies made by the assembly operators are environment only
            reported = measured_chains(f)
            no_anchor = 0

            for i in idxs:
                #save only resid entries from chain of interest
                if M.data["chain"].values[i] not in chains:
                    continue
                if reported is not None and M.data["chain"].values[i] not in reported:
                    continue

                key = (M.data['chain'].values[i], int(M.data['resid'].values[i]))
                if key not in other_chain:
                    no_anchor += 1
                    continue

                data = {'Uniprot_Entry': uniprot_code,
                        'PDB_Code':os.path.splitext(os.path.basename(f))[0],
                        'Method': method,
                        'Resolution': res,
                        'Chain': M.data['chain'].values[i],
                        'Resid': M.data['resid'].values[i],
                        'Source': self._source_of(f),
                        'Min_Dist_Other_Chain': other_chain[key]}

                data = data | dist_metadata[key]

                if self.include_mod:
                    data['Modified'] = (M.data['resname'].values[i]
                                        in self.aa_properties['modified_codes'])

                if multi_anchors:
                    for anch in anchor_names:
                        record = dict(data)
                        record['Anchor'] = anch
                        records.append(record)
                else:
                    records.append(data)

            df_currentfile = pd.DataFrame.from_records(records, columns=columns)
            terminal_out_statements.append(f">> {len(df_currentfile)} residues of interest found")
            if no_anchor:
                terminal_out_statements.append(f">> {no_anchor} residue(s) of interest left out: "
                                               f"anchor atom missing, cannot be featurised")

            for meas in self.measures:
                terminal_out_statements.append(f">> evaluating {meas[0]}...")
                try:
                    out_print_trap = io.StringIO()
                    with redirect_stdout(out_print_trap):
                        result = self._run_feature(meas[1], f, M)
                    terminal_out_statements.append(out_print_trap.getvalue())
                    df_currentfile = self._combine_dataframes(df_currentfile, result, meas[0])

                except Exception as e_meas:
                    if self.report_errors:
                        self._report_error_to_file('Meas feat error',
                                                   f'measure file parallel; feature {meas[0]}',
                                                   str(e_meas))
                    terminal_out_statements.append(f"ERROR: {e_meas}")
                    continue

            processing_time = round((time.time()-tstart), 2)
            terminal_out_statements.append(f">> file processed in {processing_time} seconds.")

            with lock:
                for statement in terminal_out_statements:
                    print(statement)

                if self.activate_log and not df_currentfile.empty:
                    try:
                        self._log_frame(df_currentfile)
                    except Exception as e_log:
                        if self.report_errors:
                            self._report_error_to_file('logging', 'measure file parallel',
                                                        str(e_log))
                        print(f'Error in logging: {e_log}')

            if not df_currentfile.empty:
                frames_df_list.append(df_currentfile)

        if not frames_df_list:
            return pd.DataFrame(columns=['Uniprot_Entry', 'PDB_Code', 'Method', 'Resolution',
                                         'Chain', 'Resid', 'Source', 'Min_Dist_Other_Chain',
                                         'Dist_To_Modelled','Dist_To_Nearest_Terminus',
                                         'In_Modelled_Region'])

        return pd.concat(frames_df_list, ignore_index=True)


    def recover_from_log(self, log_path='measure_log.txt'):
        '''
        Take the log file produced through running measure_dataframe() and convert this to a csv

        .. rubric:: Method

        - Read in the log file (measure_log.txt)
        - Work out the columns from the header
        - If the headers can't be worked out, ask for input to match up columns
        - Read in data
        - Sets self.df to be the data output recovered from the log file.

        :param log_path: the file name for the log file to convert
        :type log_path: str
        :returns: Dataframe containing all the measurements that were in the given log file
        :rtype: pandas.DataFrame
        '''
        if self.PDB_only:
            return 'Function not callable.'

        base_columns = ['Uniprot_Entry', 'PDB_Code', 'Method',
                        'Resolution', 'Chain', 'Resid', 'Source']
        metadata_cols = [a for a in METADATA_COLUMNS if a not in base_columns]
        log_to_df = pd.DataFrame(columns=base_columns)
        log_path = os.path.join(self.outdir, log_path)
        print(f'Recovering measured data from file: {log_path}')
        print('WARNING: could take up to a few minutes depending on '
              'the number of measurements completed.')

        test_lines = 0
        columns_all_set = False
        potential_col_names = {str(i+1): m for i,m in enumerate(ALL_FEATURES)}
        with open(log_path, "rb") as f:
            num_lines = sum(1 for _ in f)
        curr_line = 0

        with open(log_path) as inf:
            for line in inf:
                curr_line += 1
                # check if it is a header line, check if doesn't start with number or -
                if line[0].isalpha() or line[0] == ' ':
                    parts = line.split()
                    if '...' in parts:
                        raise ValueError(f'>> {log_path} was written with columns left out and '
                                         f'so can\'t be properly recovered. Measure the dataset '
                                         f'again.')

                    # check that columns have been written to the log file correctly
                    if columns_all_set:
                        continue
                    elif len(parts) <= 7 and not columns_all_set:
                        print('Columns were not set correctly in the log file.')
                        print(f'The first 7 columns are assumed to be: {base_columns}')
                        continue
                    elif len(parts) >= 7 and not columns_all_set:
                        # if all seems correct with the writing check that all the columns
                        # can be found in the current columns, if not, add in
                        for part in parts:
                            if part not in base_columns:
                                base_columns.append(part)
                        continue

                line_splitter_bool = all(a == '-' for a in line.strip())
                if line_splitter_bool:
                    line = ''

                # split information into parts keeping the AEV as one unit
                parts = re.split(r'([\w.,\/-]+)|(\[.+?\])', line)
                if len(parts) == 0:
                    continue

                parts = [elmnt.strip() for elmnt in parts if elmnt is not None]
                parts = [elmnt for elmnt in parts if elmnt != '']
                parts = parts[1:]

                if len(parts) == 0:
                    continue
                num_parts = len(parts)
                if num_parts != len(base_columns):
                    while num_parts != len(base_columns):
                        print('Need to set a column header')
                        print(f'Options for columns are: {potential_col_names}')
                        print(f'Please enter the number corresponding to the header required for '
                              f'the column which contains the following value: '
                              f'{parts[len(base_columns)]}')
                        new_header_val = input('Enter the number for the new column header: ')
                        while True:
                            if not new_header_val.isnumeric():
                                new_header_val = input('Enter the number for the new column header: ')
                            elif 1 <= int(new_header_val) <= len(potential_col_names):
                                break
                            else:
                                new_header_val = input('Enter the number for the new column header: ')
                        base_columns.append(potential_col_names[new_header_val])
                    columns_all_set = True
                data = dict(zip(base_columns, parts))
                log_to_df = pd.concat([log_to_df, pd.DataFrame.from_records(data, index=[0])],
                                      ignore_index=True)
                test_lines += 1
                last_reported = 0
                percent_prog = round((curr_line/num_lines)*100, 2)
                if percent_prog != last_reported:
                    last_reported = percent_prog
                    print(f'Progress analysing log file: {percent_prog} %\r', end='', flush=True)

        self.df = log_to_df
        print('Data recovered from log file')
        print(f'Number of measurements read: {len(log_to_df)}')
        return log_to_df


    def restart_measure(self, log_path='measure_log.txt'):
        '''
        A function to restart the measurements calculations Useful if the initial run of the
        measurements crashes or gets stuck Works out how far along the simulation was by running an
        analysis of the measures log file

        .. rubric:: Method

        - Read over the measures log file and collate a list of files that have been analysed
        - Remove the final value from the list as this may not have been done properly
        - Remove completed files from files to do
        - Restart measure_dataframe() with the new list

        :param log_path: The name of the measures log file By default takes the name
            'measures_log.txt'
        :type log_path: str
        '''

        if self.PDB_only:
            return 'restart_measure() function not callable when using PDB_only'

        print('Restarting measurements')
        # 1. Analyse the measures log file to create a list of files that were analysed
        df_prev = self.recover_from_log(log_path=log_path)
        print('Recovered measurement data from log file to workout which protein are left...')

        # remove the last protein from list incase it wasn't completed fully
        measured_proteins = list(self.df['Uniprot_Entry'])
        if measured_proteins:
            final_protein = measured_proteins[-1]
            proteins_completed = list(set(measured_proteins))
            proteins_completed = [c for c in proteins_completed if c != final_protein]

            is_last_entry = self.df['Uniprot_Entry'] == final_protein
            self.df = self.df[~is_last_entry].reset_index(drop=True)

            for col in self.df.columns:
                as_num = pd.to_numeric(self.df[col], errors='coerce')
                if as_num.notna().sum() == self.df[col].notna().sum():
                    self.df[col] = as_num

            # 2. Update df_input to only have the files which haven't been analysed yet
            idx_to_remove = []
            for i, r in self.df_input.iterrows():
                if r['Uniprot_Entry'] in proteins_completed:
                    idx_to_remove.append(i)
            self.df_input = self.df_input.drop(idx_to_remove)

        else:
            print(f'>> No measurements of proteins were identified in the given log file: '
                  f'{log_path}, starting again from scratch')

        # 3. Restart the measure_dataframe() with the new file list
        print(f'Continuing measurements. {len(self.df_input)} proteins to measure.')
        self.measure_dataframe()


    def _combine_dataframes(self, target, to_merge, col_name):
        '''
        Function to combine the dataframe produced by a measurement function into the main dataframe
        containing all the measurements. target is a DataFrame to be filled with data, to_merge
        contains the data. Values to insert are indexed in both array by two columns: Chain and
        Resid.

        :param target: DataFrame to be filled with data.
        :type target: pandas.DataFrame
        :param to_merge: to_merge contains the new data to merge.
        :type to_merge: pandas.DataFrame
        :param col_name: Name of the column which the new data is from.
        :type col_name: str
        '''
        if to_merge.empty:
            return target

        to_merge = to_merge.reset_index(drop=True)

        if self.include_mod and 'Modified' not in to_merge.columns:
            raise KeyError(f'>> Running include modified but Modified column not '
                           f'present for feature: {col_name}')

        merge_key = ['Chain', 'Resid']
        if self.include_mod:
            merge_key.append('Modified')
        if 'Anchor' in target.columns and 'Anchor' in to_merge.columns:
            merge_key.append('Anchor')

        wanted = []
        for col in to_merge.columns:
            is_feat = col == col_name or col in self.features
            if is_feat and col not in merge_key and col not in target.columns:
                wanted.append(col)
        if not wanted:
            raise KeyError(f'>> The table returned for feature {col_name} has no'
                           f'column to add.')

        to_merge = to_merge[merge_key + wanted].copy()
        to_merge['Resid'] = to_merge['Resid'].astype(int)
        if self.include_mod:
            to_merge['Modified'] = to_merge['Modified'].astype(bool)

        repeated = to_merge.duplicated(subset=merge_key, keep=False)
        if repeated.any():
            n_keys = len(to_merge[repeated].drop_duplicates(subset=merge_key))
            out_print = (f'{col_name}: {to_merge.drop_duplicates(subset=merge_key)} rows on the '
                         f'new feature dataframe match  {len(to_merge)} rows on the dataframe to '
                         f'merge into. An insertion code has been not managed properly, no guess '
                         f'employed; continuing')
            if self.report_errors:
                self._report_error_to_file('ambiguous resid insertion key in combining measurse dataframes',
                                            col_name, out_print)
            print('>> ' + out_print)
            to_merge = to_merge[~repeated]

        target = target.merge(to_merge, on=merge_key, how='left', validate='many_to_one')

        return target


    def measure_PDB_only(self):
        '''
        Function to measure specified features for a set of pdb files. Takes a list of pdb files,
        finds associated curated structures and runs the required measurement functions. Results are
        saved to memory and a log file produced at the same time if required. Timing is kept to
        update the predicted time remaining as it goes along. M.save_state() can be used to save
        the data to a csv.
        '''
        if not self.PDB_only:
            print('Called measure_PDB_only() when running not on PDB_only. Call '
                  'measure_dataframe() instead or change to run PDB_only.')
            return 'You have called the wrong method for measuring data, call the general measures function instead'

        files = glob.glob(os.path.join(self.folder, "*pdb"))
        files = [file for file in files if 'pkaani' not in file]
        self.files_to_analyse = files

        self.df_input = self.df_input.drop_duplicates()
        if 'completed' not in self.df_input.columns:
            self.df_input['completed'] = False

        with get_worker_lock(self.parallel, parallel_context()) as lock:
            items = []
            for _, r in self.df_input.iterrows():

                if r['completed']:
                    continue

                pdb_code = str(r['PDB_Code'])
                items.append(pdb_code)

            if not items:
                print('>> Nothing to measure: every structure in the input is already marked as' \
                        'completed.')
                return

            base_cols = ['PDB_Code', 'Chain', 'Resid']
            df_parallel = pd.DataFrame()

            gpu_feats = ['aev', 'evolution', 'legolas']
            gpu_measurements = [a for a in self.measures if a[0] in gpu_feats]
            cpu_measurements = [a for a in self.measures if a[0] not in gpu_feats]

            self.measures = cpu_measurements
            if cpu_measurements:
                if self.parallel:
                    ctx = parallel_context()
                    results = []

                    with ctx.Pool(self.n_cores_to_use, maxtasksperchild=20) as pool:
                        iterator = pool.imap(partial(self._measure_file_pdbonly, lock),
                                                items, chunksize=1)
                        while True:
                            try:
                                results.append(iterator.next(timeout=self.parallel_timeout))
                            except StopIteration:
                                break
                            except mp.TimeoutError:
                                pool.terminate()
                                raise RuntimeError(
                                    f'A parallel measuring worker produced no result for '
                                    f'{self.parallel_timeout} s after {len(results)} of '
                                    f'{len(items)} structures, so it is treated as stalled and '
                                    f'the run was stopped. Either raise parallel_timeout if the '
                                    f'features requested are simply slow on these structures, or '
                                    f'set parallel=False to measure in series.') from None

                    df_parallel = pd.concat(results, ignore_index=True)
                else:
                    df_parallel = pd.concat([self._measure_file_pdbonly(lock, pdb_code)
                                             for pdb_code in items],
                                            ignore_index=True)

            self.measures = gpu_measurements
            if gpu_measurements:
                df_gpu = pd.concat([self._measure_file_pdbonly(lock, d) for d in items],
                                ignore_index=True)

                if df_parallel.empty:
                    df_parallel = df_gpu
                else:
                    df_gpu = df_gpu.drop(columns=[a for a in df_gpu.columns if a in
                                                  df_parallel.columns and a not in base_cols])
                    df_parallel = df_parallel.merge(df_gpu, how='left',
                                                    on=[a for a in base_cols if a in df_gpu.columns])

            if not cpu_measurements and not gpu_measurements:
                print('>> No measurements are registered, nothing to calculate')
                return pd.DataFrame(columns=base_cols)

            self.measures = cpu_measurements + gpu_measurements

            frames = [f for f in (self.df, df_parallel) if not f.empty]
            if frames:
                self.df = pd.concat(frames, ignore_index=True).reset_index(drop=True)

        try:
            key_cols = ['PDB_Code', 'Chain', 'Resid']
            for opt_col in ['Modified', 'Anchor']:
                if opt_col in self.df.columns:
                    key_cols.append(opt_col)
            self.df.drop_duplicates(subset=key_cols, keep='first',
                                    inplace=True, ignore_index=True)
            print('\n>> Removed duplicates from measurement dataframe.')
        except Exception as e_du:
            print(f'\n>> Failed to remove duplicates from measurement dataframe: {str(e_du)}')
            if self.report_errors:
                self._report_error_to_file('Failed to remove duplicates from measurement dataframe',
                                           'parallel measures', str(e_du))


    def _measure_file_pdbonly(self, lock, pdb_code):
        '''
        Take a file and calculate the required measurements for this. Return the dataframe of the
        calculations to the overall self.df. This is the worked for measure_PDB_only.

        :param file_details: list of details for the file that has been selected to be calculated,
            taking the form of [pdb_code]
        :type file_details: list
        :param lock: lock used to stop processes writing to output files and dataframes at the same
            time
        :type lock: multiprocessing manager lock
        '''
        pdb_code = str(pdb_code)
        file_df_list = []
        for f in self.files_to_analyse:
            if not self._check_struc_name(pdb_code, f):
                continue

            if self.only_relaxed:
                f_stem = os.path.splitext(os.path.basename(f))[0]
                if ('_relaxed' not in f and
                    os.path.exists(os.path.join(self.folder, f'{f_stem}_relaxed.pdb'))):
                    continue

            if self.require_relaxed and '_relaxed' not in f:
                continue

            if f in self.pdb_only_files_to_ignore:
                continue

            terminal_out_statements = []
            tstart = time.time()
            terminal_out_statements.append(f"\n> File: {f}")

            columns = ['PDB_Code', 'Chain', 'Resid', 'Source', 'Min_Dist_Other_Chain',
                       'Dist_To_Modelled', 'Dist_To_Nearest_Terminus', 'In_Modelled_Region']

            if self.include_mod:
                columns.append('Modified')
            records = []

            try:
                M = bb.Molecule()
                M.import_pdb(f, include_hetatm=True)
            except Exception as e_bb:
                terminal_out_statements.append(f'Failed to create biobox molecule for file '
                                               f'{f} with error: {str(e_bb)}')
                if self.report_errors:
                    self._report_error_to_file(f'Failed to create bb molecule for file: {f}',
                                               'measure pdb only', str(e_bb))
                self.wrong_pdb_file.append(f)
                continue

            resnames_to_explore = list(self.aa_properties['non_modified_codes'])
            if self.include_mod:
                resnames_to_explore += list(self.aa_properties['modified_codes'])
            _, idxs = M.atomselect("*",  resnames_to_explore,
                                   ['CA'], get_index=True, use_resname=True)

            anchor_names = self.aa_properties['atom_select_names_nonmod']
            multi_anchors = len(anchor_names) > 1
            if multi_anchors:
                columns.append('Anchor')

            other_chain = self._other_chain_distances(M)
            dist_metadata = self._dist_to_mods(M)
            # copies made by the assembly operators are environment only
            reported = measured_chains(f)
            no_anchor = 0
            for i in idxs:
                if reported is not None and M.data["chain"].values[i] not in reported:
                    continue
                key = (M.data['chain'].values[i], int(M.data['resid'].values[i]))
                if key not in other_chain:
                    no_anchor += 1
                    continue

                data = ({'PDB_Code': os.path.splitext(os.path.basename(f))[0],
                    'Chain': M.data['chain'].values[i],
                    'Resid': M.data['resid'].values[i],
                    'Source': self._source_of(f),
                    'Min_Dist_Other_Chain': other_chain[key]})

                data = data | dist_metadata[key]

                if self.include_mod:
                    data['Modified'] = (M.data['resname'].values[i]
                                        in self.aa_properties['modified_codes'])

                if multi_anchors:
                    for anch in anchor_names:
                        record = dict(data)
                        record['Anchor'] = anch
                        records.append(record)
                else:
                    records.append(data)

            df_currentfile = pd.DataFrame.from_records(records, columns=columns)
            terminal_out_statements.append(f">> {len(df_currentfile)} residues of interest found")
            if no_anchor:
                terminal_out_statements.append(f">> {no_anchor} residue(s) of interest left out: "
                                               f"anchor atom missing, cannot be featurised")

            for meas in self.measures:
                terminal_out_statements.append(f">> evaluating {meas[0]}...")
                try:
                    out_print_trap = io.StringIO()
                    with redirect_stdout(out_print_trap):
                        result = self._run_feature(meas[1], f, M)
                    terminal_out_statements.append(out_print_trap.getvalue())
                    df_currentfile = self._combine_dataframes(df_currentfile, result, meas[0])

                except Exception as e_m:
                    if self.report_errors:
                        self._report_error_to_file('Meas feat error',
                                                   f'measure file parallel; feature {meas[0]}',
                                                   str(e_m))
                    terminal_out_statements.append(f"ERROR: {str(e_m)}")
                    continue

            processing_time = round((time.time()-tstart), 2)
            terminal_out_statements.append(f">> file processed in {processing_time} sec.")

            with lock:
                for statement in terminal_out_statements:
                    print(statement)

                if self.activate_log and not df_currentfile.empty:
                    try:
                        self._log_frame(df_currentfile)
                    except Exception as e_log:
                        if self.report_errors:
                            self._report_error_to_file('logging error',
                                                        'measure pdb only',
                                                        str(e_log))
                        print(f'Error in logging measurement: {str(e_log)}')

            if not df_currentfile.empty:
                file_df_list.append(df_currentfile)

        if not file_df_list:
            return pd.DataFrame(columns=['PDB_Code', 'Chain', 'Resid', 'Source',
                                         'Min_Dist_Other_Chain', 'Dist_To_Modelled',
                                         'Dist_To_Nearest_Terminus', 'In_Modelled_Region'])

        return pd.concat(file_df_list, ignore_index=True)


    def restart_measure_pdb_only(self, log_path='measure_log.txt'):
        '''
        A function to restart the measurements calculations for the PDB only function. Useful if the
        initial run of the measurements crashes or gets stuck. Works out how far along the
        simulation was by running an analysis of the measures log file.

        .. rubric:: Method

        - Read over the measures log file and collate a list of files that have been analysed.
        - Remove the final value from the list as this may not have been done properly.
        - Remove completed files from files to do.
        - Restart measure_dataframe() with the new list.

        :param log_path: The name of the measures log file By default takes the name
            'measures_log.txt'
        :type log_path: str
        '''

        if not self.PDB_only:
            print('>> restart_measure_pdb_only() function not callable when not running PDB only')
            return 'restart_measure_pdb_only() function not callable when not running PDB only'

        print('>> Preparing to restart measurements on PDB only')
        # 1. Analyse the measures log file to create a list of files that were analysed
        tmp_log_path = os.path.join(self.outdir, f'{os.path.splitext(log_path)[0]}_tmp.txt')
        log_path = os.path.join(self.outdir, log_path)
        print(f'>> Finding measured proteins from log file: {log_path}')
        proteins_completed = []
        with open(log_path, "rb") as f:
            num_lines = sum(1 for _ in f)

        if num_lines == 0:
            print('>> No previous measures data is found in the specified log file. Make sure '
                  'the log file stated is correct or run measure_pdb_only() from start.')
            return

        curr_line = 0
        final_prot_start_line = None
        last_reported = 0
        with open(file=log_path, mode='r') as lpf:
            for line in lpf:
                curr_line += 1
                if line[0].isalpha() or line[0] in [' ', '-']:
                    continue
                parts = line.split()
                protein_code = parts[1].split('/')[-1]
                proteins_completed.append(protein_code)
                final_prot_start_line = curr_line
                percent_prog = round((curr_line/num_lines)*100, 2)
                if percent_prog != last_reported:
                    last_reported = percent_prog
                    print(f'Progress analysing log file: {percent_prog} %\r', end='', flush=True)
        print('>> Measured proteins recovered from log file')

        if final_prot_start_line is None:
            print('>> No complete measurement sets found in the log')
        else:
            curr_line = 0
            with open(file=log_path, mode='r') as lpf, open(file=tmp_log_path, mode='w') as npf:
                for line in lpf:
                    curr_line += 1
                    if curr_line < final_prot_start_line:
                        npf.write(line)
            os.replace(src=tmp_log_path, dst=log_path)

        # 2. remove the last protein from list incase it wasn't completed fully
        final_protein = proteins_completed[-1]
        proteins_completed = [c for c in proteins_completed if c != final_protein]
        proteins_completed = list(set(proteins_completed))

        # 3. Update df_input to only have the files which haven't been analysed yet
        if 'completed' not in self.df_input.columns:
            self.df_input['completed'] = False
        old_len_df_input = len(self.df_input)
        idx_to_remove = []
        files_pdbs = [os.path.basename(a) for a in glob.glob(os.path.join(self.folder, "*pdb"))]
        for i, r in self.df_input.iterrows():
            matched_pdb_files = [a.replace('.pdb', '') for a in files_pdbs if r['PDB_Code'] in a]
            for recover_file in proteins_completed:
                # case 1: exact match code and file - for measuring data from simulations mainly
                if r['PDB_Code'] == recover_file:
                    idx_to_remove.append(i)
                    self.df_input.at[i, 'completed'] = True
                    break
                # case 2: PDB files renamed by curation that are not the PDB code alone
                if recover_file in matched_pdb_files:
                    if recover_file not in self.pdb_only_files_to_ignore:
                        full_recover_file = self.folder + os.sep + recover_file + '.pdb'
                        self.pdb_only_files_to_ignore.append(full_recover_file)

            perc_prog_remove = round((i/len(self.df_input))*100, 2)
            print(f'Progress removing measured files: {perc_prog_remove} %\r', end='', flush=True)

        self.df_input = self.df_input.drop(idx_to_remove)
        new_len_df_input = len(self.df_input)
        lines_df_input_removed = old_len_df_input - new_len_df_input
        files_left_to_calc = len(self.df_input) - len(self.pdb_only_files_to_ignore)
        print(f'>> {lines_df_input_removed} exact matches in PDB codes removed from the input '
              f'list that have already been calculated.')
        print(f'>> {len(self.pdb_only_files_to_ignore)} files to ignore in measurements that '
              f'have already been calculated.')
        print(f'>> Continuing measurements. {files_left_to_calc} proteins to measure.')
        self.measure_PDB_only()


    def recover_from_log_PDB_only(self, log_path):
        '''
        Take the log file produced through running measure_PDB_only() and convert this to a csv

        .. rubric:: Method

        - Read in the log file (measure_log.txt) or other given name.
        - Work out the columns from the header.
        - If the headers can't be worked out, ask for input to match up columns.
        - Read in data.
        - Sets self.df to be the data output recovered from the log file.

        :param log_path: the file name for the log file to convert
        :type log_path: str
        :returns: Dataframe containing all the measurements that were in the given log file
        :rtype: pandas.DataFrame
        '''
        if not self.PDB_only:
            return 'Function not callable.'

        base_columns = ['PDB_Code', 'Chain', 'Resid']
        log_to_df = pd.DataFrame(columns=base_columns)
        log_path = os.path.join(self.outdir, log_path)
        print(f'Recovering measured data from file: {log_path}')
        print('WARNING: could take up to a few minutes depending on the number '
              'of measurements completed.')

        test_lines = 0
        columns_all_set = False
        potential_col_names = {str(i+1): m for i,m in enumerate(ALL_FEATURES)}
        with open(log_path, "rb") as f:
            num_lines = sum(1 for _ in f)
        curr_line = 0

        with open(log_path) as inf:
            set_header_line = ''
            dataframe_columns = []
            for line in inf:
                curr_line += 1
                # check if it is a header line, check if doesn't start with number or -
                if line[0].isalpha() or line[0] == ' ':
                    if line != set_header_line:
                        parts = line.split()
                        # check that columns have been written to the log file correctly
                        if len(parts) <= 3 and not columns_all_set:
                            print('Columns were not set correctly in the log file.')
                            print(f'The first 6 columns are assumed to be: {base_columns}')
                            continue
                        elif len(parts) >= 3 and not columns_all_set:
                            # if all seems correct with the writing check that all the columns can be found in the current columns, if not, add in
                            for part in parts:
                                if part not in base_columns:
                                    base_columns.append(part)
                                if part not in dataframe_columns:
                                    dataframe_columns.append(part)
                                    if len(log_to_df) != 0:
                                        log_to_df[part] = None
                            continue

                line_splitter_bool = all(a == '-' for a in line.strip())
                if line_splitter_bool:
                    line = ''

                # split information into parts keeping the AEV as one unit
                parts = re.split(r'([\w.,\/-]+)|(\[.+?\])', line)
                if len(parts) == 0:
                    continue
                parts = [elmnt.strip() for elmnt in parts if elmnt is not None]
                parts = [elmnt for elmnt in parts if elmnt != '']
                parts = parts[1:]

                if len(parts) == 0:
                    continue
                num_parts = len(parts)

                # Case 1: Setting the columns when the columns have been messed up and aren't the same as the data in the log file
                if num_parts > len(base_columns):
                    while num_parts != len(base_columns):
                        print('Need to set a column header')
                        if len(potential_col_names) != 0:
                            print(f'Options for columns are: {potential_col_names}')
                            print(f'Please enter the number corresponding to the header required '
                                  f'for the column which contains the following value: '
                                  f'{parts[len(base_columns)]}')
                            new_header_val = input('Enter the number for the new column header: ')
                            while True:
                                if not new_header_val.isnumeric():
                                    new_header_val = input('Enter the number for the new column header: ')
                                elif 1 <= int(new_header_val) <= len(potential_col_names):
                                    break
                                else:
                                    new_header_val = input('Enter the number for the new column header: ')
                            if new_header_val == '7':
                                new_header_name = input('Other selected, please enter a unique name for the column: ')
                                base_columns.append(new_header_name)
                            else:
                                base_columns.append(potential_col_names[new_header_val])
                                del potential_col_names[new_header_val]
                        else:
                            new_header = input(f'No more suggested columns available, please enter '
                                               f'your column name for the column containing this '
                                               f'value:  {parts[len(base_columns)]}')
                            base_columns.append(new_header)
                    columns_all_set = True
                data = dict(zip(base_columns, parts))
                for col in dataframe_columns:
                    if col not in data:
                        data[col] = None

                log_to_df = pd.concat([log_to_df, pd.DataFrame.from_records(data, index=[0])],
                                      ignore_index=True)
                test_lines += 1
                last_reported = 0
                percent_prog = round((curr_line/num_lines)*100, 2)
                if percent_prog != last_reported:
                    last_reported = percent_prog
                    print(f'Progress analysing log file: {percent_prog} %\r', end='', flush=True)

        self.df = log_to_df
        print('Data recovered from log file')
        print(f'Number of measurements read: {len(log_to_df)}')
        return log_to_df


    def _cleanup_calculation_files(self):
        '''
        Function to remove any temporary or result files created through the calculation of the
        measurements within this class. While all are meant to have been moved at the time of
        calculation, occasionally this fails and leaves some behind. This applies particularly
        with Modeller, Legolas and propka.
        '''
        def _mv_files(files, dest):
            '''
            Generic function for moving list of files over to the destination
            '''
            if not files:
                return
            dest_path = os.path.join(self.outdir, dest)
            os.makedirs(dest_path, exist_ok=True)
            for f in files:
                try:
                    os.rename(f, os.path.join(dest_path, f))
                except Exception as e_mv:
                    print(f'> Failed to move {f} to destination {dest_path} with error: {str(e_mv)}')

        print('\n>> Cleaning up leftover files from measures calculations...')
        dir_files = [f for f in os.listdir() if os.path.isfile(os.path.join(os.getcwd(),f))]
        nmr_cs_file, nmr_parquet_file, propka_pka_file, propka_error_file = [], [], [], []
        for f in dir_files:
            if f.endswith('_cs.csv'):
                nmr_cs_file.append(f)
            elif f.endswith('_cs.parquet'):
                nmr_parquet_file.append(f)
            elif f.endswith('.pka'):
                propka_pka_file.append(f)
            elif f.endswith('_propka_errors.txt'):
                propka_error_file.append(f)
        if nmr_cs_file:
            _mv_files(nmr_cs_file, 'legolas')
        if nmr_parquet_file:
            _mv_files(nmr_parquet_file, 'legolas')
        if propka_pka_file:
            _mv_files(propka_pka_file, 'propkaoutput')
        if propka_error_file:
            _mv_files(propka_error_file, 'propkaoutput')
        if self.report_errors:
            try:
                num_lines = 10
                with open(self.error_filename, 'r') as f:
                    num_lines = sum(1 for _ in f)
                if num_lines <= 2:
                    os.remove(self.error_filename)
            except Exception as e_c:
                print(f'>> Failed to cleanup the error file ({self.error_filename}) '
                      f'for the measurements run with error: {str(e_c)}')
        print('>> Unused file cleanup complete.')


if __name__ == "__main__":
    mp.freeze_support()

    file_one = "Demo{os.sep}curated{os.sep}1M2E-alt-1.pdb"

    from .uniprot import Uniprot
    from .protein import PDB

    UP = Uniprot()
    UP.get_protein_data("P0CG47")

    df = UP.df.iloc[7:9]

    PDB = PDB()
    PDB.gather_proteins(df)

    M = Measure(PDB.df)
    M.measure_dataframe()
