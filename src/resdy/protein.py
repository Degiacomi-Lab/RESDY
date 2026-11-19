import os
import csv
import re
import io
import glob
import json
import shutil
import time
import datetime
from functools import partial
from contextlib import redirect_stdout
import multiprocessing as mp
from multiprocessing import cpu_count
from multiprocessing.pool import Pool
from collections import OrderedDict
import requests
import pandas as pd
import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
import biobox as bb
from .helper import require_biobox, STANDARD_RESIDS, get_worker_lock, mp_hide_main_from_children, parallel_context
from . import alphafold as af
from . import patcher
from . import assembly
from .residues import AA_PRESETS
from .geometry import check_geometry, GEOMETRY_COLUMNS
from .patcher import Patcher
require_biobox(bb)

try:
    import openmm
    from openmm.app.modeller import Modeller
    from openmm.app.forcefield import ForceField
    from openmm.app.pdbfile import PDBFile
    from openmm.app import NoCutoff
    from openmm.openmm import LangevinMiddleIntegrator, CustomExternalForce, Platform
    from openmm.app.simulation import Simulation
    from openmm.unit import (nanometer, picosecond, picoseconds, kilojoule_per_mole, kelvin,
                             angstrom)
    OPENMM_AVAILABLE = True
except Exception as e:
    print('>> Could not import openmm modules for running minimisations, please ensure '
          'that openmm has been installed')
    OPENMM_AVAILABLE = False

try:
    from pdbfixer import PDBFixer
    PDBFIXER_AVAILABLE = True
except Exception as e:
    print('>> Could not import PDBFixer, therefore will default to capping with charged atoms '
          '(OXT) with Modeller to allow minimisation to occur.')
    PDBFIXER_AVAILABLE = False


#: The twenty standard residue names.
STANDARD_RESIDUES = list(STANDARD_RESIDS.keys())

#: Residue names treated as solvent.
WATER_RESNAMES = ('HOH', 'WAT', 'DOD', 'H2O')

#: Monoatomic ions retained when ``include_hetatm=True``
DEFAULT_KEPT_IONS = ('ZN', 'NI', 'CU', 'FE', 'MG', 'MN', 'NA', 'K', 'CA', 'CO', 'CL', 'MO')

#: Force field files used for minimisation. Change if you want to use others.
DEFAULT_FORCEFIELD = ('amber14-all.xml', 'implicit/gbn2.xml')

#: 1 kcal/mol/A^2 expressed in kJ/mol/nm^2, the unit OpenMM works in.
KCAL_A2_TO_KJ_NM2 = 418.4

#: Suffix of the per-structure record written beside every minimised (or not) structure.
MINIMISATION_RECORD_SUFFIX = '.minimisation.json'


def selenium_to_sulfur(line, resname, sulfur_name):
    '''
    Rewrite one atom record of a selenium-containing residue as its sulfur parent.

    The residue name is replaced, and the selenium atom (named SE) is renamed to the sulfur
    of the parent residue, SD in methionine and SG in cysteine, with its element set to S.
    Only the fixed columns are touched: the residue name (18-20), the atom name (13-16) and
    the element (77-78).

    :param line: ATOM or HETATM record of an MSE or SEC residue.
    :type line: str
    :param resname: three-letter code of the parent residue, 'MET' or 'CYS'.
    :type resname: str
    :param sulfur_name: name the selenium atom takes in the parent residue, 'SD' or 'SG'.
    :type sulfur_name: str
    :returns: the rewritten record.
    :rtype: str
    '''
    line = line[:17] + resname + line[20:]
    if line[12:16].strip() == 'SE':
        line = line[:12] + f' {sulfur_name:<3}' + line[16:]
        if len(line) > 77 and line[76:78].strip().upper() == 'SE':
            line = line[:76] + ' S' + line[78:]
    return line


class PDB(object):
    '''
    Class for taking an input dataframe of the proteins required to investigate, downloading the
    proteins required from both the PDB and alphafold and cleaning the structures up to ensure that
    these are all ready to be used within measurements for the prediction model input. Cleaning is
    currently done using Modeller.
    '''

    def __init__(self, outdir="result", gap=10, parallel = False,
                 PDB_only=False, include_hetatm=False,
                 keep_waters=False, keep_ions=(), keep_ligands=(),
                 resnames_of_interest = ['LYS'], minimise_strucs='AF',
                 forcefield=DEFAULT_FORCEFIELD, minimise_tolerance=10.0,
                 minimise_max_iterations=1000, restrain_heavy_atoms=False,
                 restraint_k=10.0, minimisation_platform=None,
                 keep_modifications=(),
                 num_cores=0, max_nmr_conformers='',
                 biological_assembly=True, max_assembly_atoms=None,
                 keep_all_curated=True, parallel_timeout = 12000,
                 nmr_conformer_selection='all', rotamer_selection='all',
                 minimise_termini='capped'):
        '''
        Initialise the PDB class.

        :param outdir: The directory in which files should be downloaded and curated within
        :type outdir: str
        :param gap: The maximum gap that is allowed in the sequence for a structure that has been
            downloaded that patching will be done on. For structures with a gap in the sequence
            greater than this, the structure will be removed.
        :type gap: int
        :param parallel: Toggle to run the curation of pdb files in parallel rather than series
            (default False)
        :type parallel: bool
        :param PDB_only: Toggle for if you want to download a system from a list of PDB files (True)
            or from a Uniprot dataframe (False) created from the Uniprot class.
        :type PDB_only: bool
        :param include_hetatm: Deprecated, kept so that existing callers behave as before.
            True is equivalent to ``keep_ions=DEFAULT_KEPT_IONS``.
        :type include_hetatm: bool
        :param keep_waters: Retain crystallographic waters. They change pKa and solvent
            accessibility and are only meaningful at high resolution, so this is off by
            default. Keeping them also skips energy minimisation, because the implicit
            solvent model would double-count their contribution.
        :type keep_waters: bool
        :param keep_ions: Residue names of monoatomic ions to retain, for example
            ``('ZN', 'MG')``. Pass ``DEFAULT_KEPT_IONS`` for the common set.
        :type keep_ions: tuple
        :param keep_ligands: Residue names of other heteroatom groups to retain, for
            example ``('HEM', 'NAD')``, or the string 'all' to keep every heteroatom
            group present. A structure retaining a group the forcefield has no template
            for is not minimised; see apply_minimisation.
        :type keep_ligands: tuple, str
        :param resnames_of_interest: List of residues to investigate, only used for curating list of
            PLDDT values for the residues of interest here. The three-letter code of one of the
            twenty standard amino acids can also be given as a string, and is expanded into the
            unmodified codes of the matching preset in :data:`resdy.residues.AA_PRESETS`, so that
            the same code can be passed here and to
            :class:`Measure <resdy.measure.Measure>`.
        :type resnames_of_interest: list, str
        :param minimise_strucs: Option to run a energy minimisastion on the structures curated
            through openmm, option is to minimise nothing, just alphafold, just RCSB PDB or all.
            Options:

                - '' or None: Don't run minimisation
                - 'AF': Just run on alphafold structures
                - 'PDB': Just run on PDB
                - 'ALL': Run on all structures

            Each minimisation writes ``<structure>.minimisation.json`` beside the structure,
            recording the settings, the outcome and how far the heavy atoms moved. A
            structure found already curated is minimised again when its record is missing or
            was made with different settings. gather_proteins collects the records into
            ``minimisation_log.csv``.
        :type minimise_strucs: str
        :param forcefield: OpenMM force field files used for minimisation. Extra files can
            be added to give templates for retained cofactors. If one of them is an
            implicit solvent model (a file under ``implicit/``), minimisation is skipped for
            structures that keep explicit waters; with no implicit solvent it runs in vacuum.
        :type forcefield: str, tuple
        :param minimise_tolerance: Force tolerance at which minimisation stops, in kJ/mol/nm.
        :type minimise_tolerance: float
        :param minimise_max_iterations: Maximum number of minimisation iterations; 0 runs
            until the tolerance is reached.
        :type minimise_max_iterations: int
        :param restrain_heavy_atoms: Restrain every heavy atom to its input position with a
            harmonic potential, as AlphaFold's relaxation does, so that minimisation removes
            clashes without drifting from the experimental coordinates.
        :type restrain_heavy_atoms: bool
        :param restraint_k: Spring constant of the restraint, in kcal/mol/A^2 (AlphaFold uses
            10). Only used when ``restrain_heavy_atoms`` is True.
        :type restraint_k: float
        :param minimisation_platform: OpenMM platform to minimise on ('Reference', 'CPU',
            'CUDA', 'OpenCL'). None lets OpenMM pick the fastest, which on a GPU platform does
            not give identical coordinates from one run to the next.
        :type minimisation_platform: str
        :param keep_modifications: Residue names of other heteroatom groups to keep as their
            modified versions, for example ``('KCX', 'MSE')``, or the string 'all' to keep
            every modified residue as it is. Reverting the amino acids back to their non-modified
            form increases the likelihood that the structure can be minimised and features can
            be calculated on the structure. The default setting is () which will remove all
            modifications within the structure.
        :type keep_modifications: tuple, str
        :param num_cores: Number of cores to use when running parallel, if this is not set (or
            equal to 0) and parallel set to true, then 0.75 times the maximum number of cores
            available will be used. Otherwise it will try and use the number of cores given
            if this is possible.
        :type num_cores: int
        :param max_nmr_conformers: The maximum number of conformers you would like splitting out
            from the original pdb file. This will take the first n conformers through to curated
            structures. Default is no cap and will curate all. '' or None will also take all
            while an integer will limit. This is only used when ``nmr_conformer_selection``
            is set to 'first', or a list passsed to this. If ``nmr_conformer_selection`` is set
            to 'all', all nmr conformers will be curated regardless of what this is set to.
        :type max_nmr_conformers: int
        :param biological_assembly: Build the biological assembly of each curated PDB
            structure from the BIOMT operators of REMARK 350, choosing the first
            author-determined BIOMOLECULE, else the first listed. The assembly is built
            after the asymmetric unit has been curated and before minimisation. Its copies
            take part in every measurement, but only the residues of the original chains
            are reported. Each structure gets ``<structure>.assembly.json`` beside it, and
            gather_proteins collects the records into ``assembly_log.csv``. See
            :mod:`resdy.assembly`.
        :type biological_assembly: bool
        :param max_assembly_atoms: Largest assembly to build, in atoms; a larger one keeps
            the asymmetric unit. None for no limit.
        :type max_assembly_atoms: int
        :param keep_all_curated: Toggleable option to allow the code to delete a curated structure
            if a minimised version of the structure is produced. Default is to not delete curated
            structures and to keep both the curated and relaxed structure whether one is produced
            or not.
        :type keep_all_curated: bool
        :param parallel_timeout: Number of seconds to allow processes of curation to run for
            without given progress before the child is killed. This keeps the process moving
            and stops curation getting stuck. Default is 12000 (2 hours) to allow for large
            protein assemblies to pass curation.
        :type parallel_timeout: int
        :param nmr_conformer_selection: Option for the method for how to select the n models
            of the nmr conformers which are available from the structure. Available options are
            'all' (take all possible structures up to max_nmr_conformers if this is set, this
            the default), 'representative' (takes the representative if denoted in the pdb
            file REMARKS, otherwise defaults to conformer 1) or list of ints (pass directly a
            list of integers for which all possible integers up to the max_nmr_conformers will
            be taken).
        :type nmr_conformer_selection: str, list
        :param rotamer_selection: Option to allow the user to select which of the rotamers
            (alternate locations) to keep during the curation process. Options are: 'all' (one
            structure per alternate location letter of the file, e.g. '-alt1A' and '-alt1B'),
            'highest_occupancy' (one structure, '-alt1HiOcc', in which every residue keeps the
            alternate location whose atoms have the highest mean occupancy) and 'first' (one
            structure, in which every residue keeps its first alternate location). The choice
            is made residue by residue, so that a residue whose alternates are only B and C
            still keeps one of them.
        :type rotamer_selection: str
        :param minimise_termini: Option for which method to use for patching the termini of the
            protein structure, this is done to ensure minimisation is able to occur on structures
            that are not the full protein. Options are 'charged' which will add any missing
            C-terminal OXT atoms such that all chains start with carboxylate and end with an amine.
            'capped' (default) uses PDBFixer if this is available to patch the ends of the chains,
            no extra capping residues are added at either ends.
        '''

        self.outdir = outdir
        self.PDB_only = PDB_only
        self.parallel = parallel
        self.num_cores = num_cores
        self.parallel_timeout = parallel_timeout

        if include_hetatm and not (keep_waters or keep_ions or keep_ligands):
            keep_ions = DEFAULT_KEPT_IONS

        # {failed minimisation structure name: reason why failed} - given at end of run.
        self.minimisation_skipped = {}

        self.keep_waters = keep_waters
        self.keep_ions = tuple(a.upper() for a in keep_ions)
        self.keep_ligands = (keep_ligands if keep_ligands == 'all'
                             else tuple(a.upper() for a in keep_ligands))
        self.include_hetatm = bool(self.keep_waters or self.keep_ions or self.keep_ligands)

        # preset name -> unmodified code -> PDB and Measures uses the same
        if isinstance(resnames_of_interest, str):
            preset = AA_PRESETS.get(resnames_of_interest.strip().upper())
            resnames_of_interest = (list(preset['non_modified_codes']) if preset is not None
                                    else [resnames_of_interest])
        self.resnames_of_interest = list(resnames_of_interest)

        if keep_modifications is None:
            keep_modifications = ()
        if isinstance(keep_modifications, str):
            keep_modifications = ('all' if keep_modifications.strip().lower() == 'all'
                                  else (keep_modifications,))
        self.keep_modifications = (keep_modifications if keep_modifications == 'all'
                                   else tuple(str(a).strip().upper() for a in keep_modifications))

        if isinstance(minimise_strucs, str):
            match minimise_strucs:
                case 'AF':
                    self.minimise_af = True
                    self.minimise_pdb = False
                case 'PDB':
                    self.minimise_af = False
                    self.minimise_pdb = True
                case 'ALL':
                    self.minimise_af = True
                    self.minimise_pdb = True
                case '' | 'NONE':
                    self.minimise_af = False
                    self.minimise_pdb = False
                case _:
                    print(f'>> Minimisation method given as input (input: {minimise_strucs}) '
                            f'not recognised: options are \'\', None, AF, PDB, ALL; Using default '
                            f'method of only minimising AF structures.')
                    self.minimise_af = True
                    self.minimise_pdb = False
        else:
            self.minimise_af = False
            self.minimise_pdb = False

        if (self.minimise_af or self.minimise_pdb) and not OPENMM_AVAILABLE:
            raise ImportError(f'Minimisation of structures requested (minimise_strucs='
                              f'{minimise_strucs!r}) but openmm not available, either install '
                              f'openmm or change minimise_strucs parameter to None to skip '
                              f'the minimisation.')

        self.minimisation_settings = self._setup_minimisation_settings(
            forcefield, minimise_tolerance, minimise_max_iterations,
            restrain_heavy_atoms, restraint_k, minimisation_platform)
        self.keep_all_curated = keep_all_curated

        self.curated_dir = os.path.join(outdir, "curated")
        if not os.path.exists(self.curated_dir):
            os.makedirs(self.curated_dir)

        self.raw_dir = os.path.join(outdir, "conformations")
        if not os.path.exists(self.raw_dir):
            os.makedirs(self.raw_dir)

        if self.PDB_only:
            columns = ['PDB_Code']
            self.df = pd.DataFrame(columns=columns)
        else:
            columns = ['Uniprot_Entry', 'PDB_Code', 'Method', 'Resolution', 'Chains', 'Largest_Gap']
            self.df = pd.DataFrame(columns=columns)

        self.gap = gap
        self.biological_assembly = biological_assembly
        self.max_assembly_atoms = max_assembly_atoms

        if isinstance(max_nmr_conformers, int):
            self.max_nmr_conformers = max_nmr_conformers
        elif isinstance(max_nmr_conformers, str):
            if max_nmr_conformers == '':
                self.max_nmr_conformers = None
            else:
                try:
                    self.max_nmr_conformers = int(max_nmr_conformers)
                except Exception as e:
                    print(f'>> Could not infer the max number of nmr conformers desired with '
                          f'input value {max_nmr_conformers}, taking all conformers as '
                          f'default; Error: {e}')
                    self.max_nmr_conformers = None
        else:
            if max_nmr_conformers is not None:
                print(f'>> Unknown option given as input for max_nmr_conformers '
                      f'({max_nmr_conformers}), taking all conformers as default.')
            self.max_nmr_conformers = None

        if isinstance(nmr_conformer_selection, (list, tuple)):
            self.nmr_conformer_selection = [int(a) for a in nmr_conformer_selection if
                                            self.max_nmr_conformers is None or
                                            int(a) <= self.max_nmr_conformers]
        elif isinstance(nmr_conformer_selection, str):
            if nmr_conformer_selection not in ['all', 'representative']:
                print('>> Input given to nmr_conformer_selection is not an available option. '
                      'Available options are all, first, representative or pass a list of '
                      'integers. Setting to the default of \'all\'')
                self.nmr_conformer_selection = 'all'
            else:
                self.nmr_conformer_selection = nmr_conformer_selection
        else:
            print('>> Input given to nmr_conformer_selection could not be inferred, setting '
                  'it to the default of \'all\'')
            self.nmr_conformer_selection = 'all'

        if isinstance(rotamer_selection, str):
            if rotamer_selection in ['all', 'first', 'highest_occupancy']:
                self.rotamer_selection = rotamer_selection
            else:
                print('>> Value given to parameter rotamer_selection was not recognised, '
                      'using the default parameter of \'all\'')
                self.rotamer_selection = 'all'
        else:
            print('>> Value given to parameter rotamer_selection was not recognised, '
                    'using the default parameter of \'all\'')
            self.rotamer_selection = 'all'

        if minimise_termini in ['capped', 'charged']:
            self.minimise_termini = minimise_termini
        else:
            print(f'>> Option given for minimise termini is not recognised '
                    f'({minimise_termini}), defaulting to \'capped\' if available')
            self.minimise_termini = 'capped'

        if not PDBFIXER_AVAILABLE and self.minimise_termini == 'capped':
            print('>> PDBFixer is not available and therefore not able to implement '
                    'non-charged capping, reverting to \'charged\'')
            self.minimise_termini = 'charged'


    def _setup_minimisation_settings(self, forcefield, tolerance, max_iterations,
                                     restrain_heavy_atoms, restraint_k, platform):
        '''
        Validate the minimisation settings and return them as a plain dict. The reported
        dictionary is reported after every minimisation of a structure and when already
        relaxed structures are found, they are compared to this to work out if settings
        matched. JSON-serialisable values are used to make this process easy. If minimisation
        is planned to run, checks are done here on given inputs to correct before minimisation
        attempts to run.

        :returns: forcefield (list), tolerance_kj_mol_nm, max_iterations,
            restrain_heavy_atoms, restraint_k_kcal_mol_a2, platform.
        :rtype: dict
        '''
        if isinstance(forcefield, str):
            forcefield = [forcefield]
        forcefield = list(forcefield)
        if not forcefield or not all(isinstance(f, str) and f for f in forcefield):
            raise ValueError(f'forcefield must be a file name or a sequence of file names, '
                             f'got {forcefield!r}')
        if (isinstance(tolerance, bool) or not isinstance(tolerance, (int, float))
                or tolerance <= 0):
            raise ValueError(f'minimise_tolerance must be a positive number (kJ/mol/nm), '
                             f'got {tolerance!r}')
        if (isinstance(max_iterations, bool) or not isinstance(max_iterations, (int, np.integer))
                or max_iterations < 0):
            raise ValueError(f'minimise_max_iterations must be an integer >= 0 (0 means until '
                             f'the tolerance is reached), got {max_iterations!r}')
        if (isinstance(restraint_k, bool) or not isinstance(restraint_k, (int, float))
                or restraint_k < 0):
            raise ValueError(f'restraint_k must be a number >= 0 (kcal/mol/A^2), '
                             f'got {restraint_k!r}')
        if platform is not None and not isinstance(platform, str):
            raise ValueError(f'minimisation_platform must be None or a platform name, '
                             f'got {platform!r}')

        settings = {'forcefield': forcefield,
                    'tolerance_kj_mol_nm': float(tolerance),
                    'max_iterations': int(max_iterations),
                    'restrain_heavy_atoms': bool(restrain_heavy_atoms),
                    'restraint_k_kcal_mol_a2': float(restraint_k) if restrain_heavy_atoms else None,
                    'platform': platform}

        if (self.minimise_af or self.minimise_pdb) and OPENMM_AVAILABLE:
            try:
                ForceField(*forcefield)
            except Exception as e:
                raise ValueError(f'The minimisation force field {forcefield} could not be '
                                 f'loaded: {e}') from e
            if platform is not None:
                available = [Platform.getPlatform(i).getName()
                             for i in range(Platform.getNumPlatforms())]
                if platform not in available:
                    raise ValueError(f'minimisation_platform {platform!r} is not available; '
                                     f'this OpenMM installation has {", ".join(available)}')
        return settings


    @staticmethod
    def _uses_implicit_solvent(forcefield):
        '''
        Determines if one of the force field files is an OpenMM implicit solvent model. Returns
        True if so, otherwise returns False.
        
        :param forcefield: Name of the forcefield requested
        :type forcefield: str
        '''
        return any(f.replace('\\', '/').startswith('implicit/') for f in forcefield)


    def _minimisation_record_path(self, pdb):
        '''
        Path of the record kept beside curated structure ``pdb`` (a file stem).

        :param pdb: Name of the pdb file to create path to write minimisation to
        :type pdb: str
        '''
        return os.path.join(self.curated_dir, f'{pdb}{MINIMISATION_RECORD_SUFFIX}')


    def _write_minimisation_record(self, pdb, status, reason='', settings=None, **details):
        '''
        Complete a record of the minimisation procedure of each individual structure rather
        than collating to a central csv at write time. This allows for easy parallel running
        and also quick access when searching file directory to get information on what may have
        gone wrong. Information from this is collated by collect_minimisation_log() after and 
        skips and failures are recorded in self.minimisation_skipped as well.

        :param pdb: file stem of the curated structure.
        :type pdb: str
        :param status: 'relaxed', 'skipped' or 'failed'.
        :type status: str
        :param reason: why the structure was not minimised, for 'skipped' and 'failed'.
        :type reason: str
        :param settings: the settings this minimisation actually used, when a call
            overrides the constructor's; None records self.minimisation_settings.
        :type settings: dict
        '''
        if status != 'relaxed':
            self.minimisation_skipped[pdb] = reason
        record = {'structure': pdb, 'status': status, 'reason': reason,
                  'settings': settings if settings is not None else self.minimisation_settings,
                  'openmm_version': openmm.__version__ if OPENMM_AVAILABLE else None,
                  'date': datetime.datetime.now().isoformat(timespec='seconds')}
        record.update(details)
        try:
            with open(self._minimisation_record_path(pdb), 'w') as fh:
                json.dump(record, fh, indent=1)
        except Exception as e:
            print(f'>> Could not write the minimisation record for {pdb}: {e}')


    def _read_minimisation_record(self, pdb):
        '''The record written for ``pdb`` by a previous minimisation, or None.'''
        try:
            with open(self._minimisation_record_path(pdb)) as fh:
                return json.load(fh)
        except Exception:
            return None


    def _ensure_minimised(self, pdb):
        '''
        Minimise an already curated structure unless it was minimised with the current
        settings. This ensures that relaxed structures that are found are not assumed
        to be of the correct format. If the settings matched, it will be skipped.

        :param pdb: file stem of the curated structure.
        :type pdb: str
        '''
        record = self._read_minimisation_record(pdb)
        relaxed_present = os.path.exists(os.path.join(self.curated_dir, f'{pdb}_relaxed.pdb'))
        if record is not None and record.get('settings') == self.minimisation_settings:
            if record.get('status') != 'relaxed':
                self.minimisation_skipped[pdb] = record.get('reason', '')
                return
            if relaxed_present:
                return
        if record is None:
            why = 'it has no minimisation record'
        elif record.get('settings') != self.minimisation_settings:
            why = 'its minimisation settings differ from the current ones'
        else:
            why = 'its relaxed file is missing'
        print(f'>> Minimising {pdb} again: {why}')
        self.apply_minimisation(pdb)


    def collect_minimisation_log(self, outname='minimisation_log.csv'):
        '''
        Gather the per-structure minimisation records into one table. Allows for filtering
        by specific conditions and completed minimisation states. Called at the end of
        gather_proteins. Also refills self.minimisation_skipped, which
        worker processes cannot update when curation runs in parallel.

        :param outname: file written in the output directory; None to write nothing.
        :type outname: str
        :returns: one row per curated structure that has a record.
        :rtype: pandas.DataFrame
        '''
        rows = []
        for path in sorted(glob.glob(os.path.join(self.curated_dir,
                                                  f'*{MINIMISATION_RECORD_SUFFIX}'))):
            try:
                with open(path) as fh:
                    record = json.load(fh)
            except Exception as e:
                print(f'>> Could not read minimisation record {path}: {e}')
                continue
            settings = record.pop('settings', None) or {}
            for k, v in settings.items():
                record[f'setting_{k}'] = '+'.join(v) if isinstance(v, list) else v
            rows.append(record)
            if record.get('status') != 'relaxed':
                self.minimisation_skipped[record['structure']] = record.get('reason', '')
        df = pd.DataFrame(rows)
        if outname and not df.empty:
            df.to_csv(os.path.join(self.outdir, outname), index=False)
        return df


    def save_state(self, outname='proteins.csv'):
        '''
        Take the current dataframe of proteins that have been gathered (pdb.df) and write this to a
        csv file in the output directory for later use.

        :param outname: the desired name for the pdb.df csv file to be written as; default:
            'proteins.csv'
        :type outname: str
        '''
        self.df.to_csv(os.path.join(self.outdir, outname), index_label=False, index=False)


    def load_state(self, fname, outdir='', gap=10, PDB_only=False):
        '''
        Allows part resuming of a partially run curation. Loads in the proteins.csv file curated in
        a previous run into the self.df dataframe. While it doesn't stop the programme trying to
        curate everything again, this isn't a problem as it won't re-curate data anyway if
        skip_if_true is set to True. Sets other necessary parameters for matching the previous run.
        If no output directory is given, the folder containing the csv file is used.

        :param fname: filename for the previous run protein.csv file
        :type fname: str
        :param outdir: path to the output directory to work in, if not output directory set, it
            tries to take the one where the proteins.csv file was saved
        :type outdir: str
        :param gap: max gap allowed in sequences to be able to be patched. Default 10
        :type gap: int
        :param PDB_only: run the curation based on pdb files alone without curating for full uniprot
            codes
        :type PDB_only: str
        '''
        if outdir == '':
            outdir = os.path.dirname(fname) if self.outdir == '' else self.outdir

        self.outdir = outdir
        self.curated_dir = os.path.join(outdir, 'curated')
        self.raw_dir = os.path.join(outdir, 'conformations')
        os.makedirs(self.curated_dir, exist_ok=True)
        os.makedirs(self.raw_dir, exist_ok=True)
        self.gap = gap

        if isinstance(fname, str):
            try:
                self.df = pd.read_csv(fname)

            except Exception as e:
                raise Exception(f"Could not read csv file, error: {str(e)}") from e

        else:
            self.df = fname

        self.df = self.df.drop_duplicates()

        if isinstance(PDB_only, bool):
            self.PDB_only = PDB_only
        else:
            print(f'>> Value given for PDB_only run was not recognised as bool: {PDB_only}; '
                    f'Will try and infer state from the dataframe given.')
            if self.df.columns == ['Uniprot_Entry', 'PDB_Code', 'Method', 'Resolution', 'Chains']:
                self.PDB_only = False
            elif self.df.columns == ['PDB_Code']:
                self.PDB_only = True
            else:
                raise ValueError('>> Could not setup PDB_only settings from the given dataframe. '
                                 'Please run again and enter either True/False on PDB_only to '
                                 'determine method for continuing.')


    def gather_proteins(self, uniprot_df, skip_if_found=True):
        '''
        Parallel method for gathering protein structures from the given dataframe containing list of
        uniprot codes. This turns the input data into a list for input into the parallel pool,
        format of the list depends on if running as PDB_only or not. Output from the parallel run is
        concat into the overall output dataframe self.df.

        :param uniprot_df: Dataframe containing all the uniprot codes of interest, can also include
            the residues of interest along with this. Columns: 'Uniprot_Entry', 'PDB_Code' etc This
            comes from the output of uniprot.py
        :type uniprot_df: pandas.DataFrame
        :param skip_if_found: Set to true to not curate another structure for the given pdb if a
            curated file is found, if set to false it will ignore previously curated files and start
            again
        :type skip_if_found: bool
        '''
        if self.PDB_only:
            try:
                # when the inputs are PDB codes only, convert them to a dataframe
                dic = {'PDB_Code':uniprot_df}
                uniprot_df = pd.DataFrame(dic)
            except Exception as e:
                return e

        if self.parallel:
            print('>> Protein curation running in parallel')
            if isinstance(self.num_cores, int):
                if self.num_cores == 0:
                    n_cores_to_use = max(1, int(round(cpu_count() * 0.75)))
                else:
                    if self.num_cores <= os.cpu_count():
                        n_cores_to_use = self.num_cores
                    else:
                        print(f'>> Given number of cores for parallel running '
                              f'({self.num_cores}) is not possible on current setup; '
                              f'defaulting to 0.75 times max possible')
                        n_cores_to_use = max(1, int(round(cpu_count() * 0.75)))
            else:
                print(f'>> Input given to number of cores is not an integer '
                      f'({str(self.num_cores)}); defaulting to 0.75 times max possible.')
                n_cores_to_use = max(1, int(round(cpu_count() * 0.75)))
        else:
            print('>> Protein curation running in series')
            n_cores_to_use = 1

        with mp_hide_main_from_children():
            with get_worker_lock(self.parallel) as lock:
                items = []
                for i, r in uniprot_df.iterrows():
                    try:
                        if not self.PDB_only:
                            method_obtained = r.get('Method', '')
                            resolution = r.get('Resolution', '')
                            chains = r.get('Chains', '')
                            items.append([r['Uniprot_Entry'], r['PDB_Code'], method_obtained,
                                        resolution, chains])
                        else:
                            items.append([r['PDB_Code']])
                    except Exception as e:
                        print(f'>> In adding rows to the parallel pool, failed to add row {i} '
                            f'and therefore will not be created; error: {e}')
                        broken_prot = pd.DataFrame([{'Uniprot': r.get('Uniprot_Entry', ''),
                                                    'PDB': r.get('PDB_Code', ''),
                                                    'Error': f'unreadable file row setting parallel list; error: {str(e)}'}])
                        broken_path = os.path.join(self.outdir, 'uncuratable_pdb_files.csv')
                        broken_prot.to_csv(broken_path, mode='a', index=False,
                                        header=not os.path.exists(broken_path))

                if self.parallel:
                    results = []
                    ctx = parallel_context()
                    with ctx.Pool(n_cores_to_use, maxtasksperchild=20) as pool:
                        iterator = pool.imap(partial(self._curate_row, lock, skip_if_found),
                                                [tuple(item) for item in items], chunksize=1)
                        while True:
                            try:
                                result = iterator.next(timeout=self.parallel_timeout)
                                if result is not None:
                                    results.append(result)
                            except StopIteration:
                                break
                            except mp.TimeoutError:
                                pool.terminate()
                                raise RuntimeError(
                                    f'A parallel protein curation worker produced no result for '
                                    f'{self.parallel_timeout} s working on structures, so it is '
                                    f'treated as stalled and the run was stopped. Either raise '
                                    f'parallel_timeout if the features requested are simply '
                                    f'slow on these structures, or set parallel=False to measure '
                                    f'in series.') from None
                else:
                    results = [t for t in (self._curate_row(lock, skip_if_found, i) for i in items)
                            if t is not None]

                if self.biological_assembly:
                    self.collect_assembly_log()

                if self.minimise_af or self.minimise_pdb:
                    self.collect_minimisation_log()
                    if self.minimisation_skipped:
                        print(f'>> {len(self.minimisation_skipped)} structure(s) were not minimised'
                            f' and will be measured unrelaxed; see minimisation_log.csv')

                if not results:
                    print(f'>> No structures of the {len(uniprot_df)} uniprot codes could be '
                          f'curated, for more details, see uncuratable_pdb_files.csv')
                    return
                df_tmp = pd.concat(results, ignore_index=True)

                self.df = pd.concat([self.df, df_tmp], ignore_index=True).reset_index(drop=True)

                af.report_af_plddt(outfolder=self.outdir)


    def _curate_row(self, lock, skip_if_found, row_details):
        '''
        Function for use within the parallel gather proteins function for gathering pdb information
        for the given uniprot code within the row details. Checks if the pdb code contains 'AF-', if
        it does, follow the alphafold curation path, download the file and record the plddt scores
        for it. If 'AF-' is not in it, follow route for pdb file code. If skip_if_true set to True,
        it will check if any curated structures exist for that pdb and if there are, check alignment
        of sequence and return. If not it will call the functions to clean and split the pdb into
        curated structures.

        :param row_details:
        :type row_details: list
        :param skip_if_found: Set to true to not curate another structure for the given pdb if a
            curated file is found, if set to false it will ignore previously curated files and start
            again
        :type skip_if_found: bool
        :param lock: Lock provided from the multiprocessing manager to use to stop child processes
            writing to files at the same time.
        :type lock: lock
        '''
        print_statements = []
        start_time = time.time()
        if not self.PDB_only:
            uniprot_code, pdb_code, method_obtained, resolution, chains = row_details
        else:
            pdb_code, = row_details
            uniprot_code = 'Running PDB only'
            method_obtained, resolution, chains = '', '', ''

        print_statements.append(f'>> Start file curation for uniprot: '
                                f'{uniprot_code}, pdb code: {pdb_code}')

        if not self.PDB_only:
            print_statements.append(f"UNIPROT: {uniprot_code}, PDB: {pdb_code}")
        else:
            print_statements.append(f"PDB: {pdb_code}")

        def finish_curate_jobs(failed=False):
            '''
            Generalised function for finishing off the _curate_row() function output to terminal,
            placed into function as this will be used at several points in the _curate_row()
            function.

            :param failed: Determines the final statement to print on if the process failed (True)
                or not (False); default is False
            :type failed: bool
            '''

            time_taken = round((time.time() - start_time), 2)
            if not failed:
                print_statements.append(f'>> Finished; Uniprot: {uniprot_code}, PDB: {pdb_code}; '
                                        f'file curated in {time_taken}s\n\n')
            else:
                print_statements.append(f'>> Finished; Uniprot: {uniprot_code}, PDB: {pdb_code}; '
                                        f'file attempted curation in {time_taken}s\n\n')

            with lock:
                for statement in print_statements:
                    print(statement)

        if pdb_code[:2] == "AF":

            if skip_if_found:
                files=[os.path.basename(c).split(".")[0] for c in
                       glob.glob(os.path.join(self.curated_dir, "*pdb"))]
                if pdb_code in files:
                    print_statements.append(f">> curated {pdb_code} PDB found, continuing...")
                    if not self.PDB_only:
                        data = {'Uniprot_Entry': uniprot_code, 'PDB_Code': pdb_code,
                                'Method': 'Predicted', 'Resolution': np.nan, 'Chains': "A"}
                    else:
                        data = {'PDB_Code': pdb_code}

                    if self.minimise_af:
                        reuse_print_trap = io.StringIO()
                        with redirect_stdout(reuse_print_trap):
                            self._ensure_minimised(pdb_code)
                        print_statements.append(reuse_print_trap.getvalue())

                    finish_curate_jobs(failed=False)
                    return pd.DataFrame.from_records(data, index=[0])

            try:
                out_print_trap_af_download = io.StringIO()
                with redirect_stdout(out_print_trap_af_download):
                    try:
                        af.download_AF_struc(pdb_code,outfolder=self.outdir)
                    except Exception as e:
                        print_statements.append(f'>> Failed to download AF structure calling '
                                                f'af.download_AF_struc() with error: {str(e)}')
                print_statements.append(out_print_trap_af_download.getvalue())

            except Exception as e:
                print_statements.append(f">> FAILED on calling download_AF_struc: {str(e)}")
                finish_curate_jobs(failed=True)
                return None

            # check if the AlphaFold file contains ATOM statements
            af_filename = os.path.join(self.curated_dir, f"{pdb_code}.pdb")
            if not os.path.exists(af_filename):
                print_statements.append(f'Failed: no AF structure was written for {af_filename}')
                finish_curate_jobs(failed=True)
                return None

            fin = open(af_filename, "r")
            pdb_data_present = False
            for line in fin:
                if line.startswith("ATOM"):
                    pdb_data_present = True
                    break
            fin.close()

            if pdb_data_present:
                if not self.PDB_only:
                    data = {'Uniprot_Entry': uniprot_code, 'PDB_Code': pdb_code,
                            'Method': 'Predicted', 'Resolution': np.nan, 'Chains': 'A'}
                else:
                    data = {'PDB_Code': pdb_code}

                try:
                    # find the PLDDT codes for AF structures
                    out_print_trap_af_plddt = io.StringIO()
                    with redirect_stdout(out_print_trap_af_plddt):
                        af.find_af_plddt(pdb_code, outfolder=self.outdir,
                                        resnames=self.resnames_of_interest)
                    print_statements.append(out_print_trap_af_plddt.getvalue())
                except Exception as e:
                    print(f'> Failed to calculate PLDDT values for Af structure: '
                          f'{pdb_code}; Error: {str(e)}')

                try:
                    if self.minimise_af:
                        out_print_trap_af_minimisation = io.StringIO()
                        with redirect_stdout(out_print_trap_af_minimisation):
                            self.apply_minimisation(pdb_code)
                        print_statements.append(out_print_trap_af_minimisation.getvalue())
                except Exception as e:
                    print(f'>> Failed on af.apply_minimisation() for AF {pdb_code} '
                          f'with error: {str(e)}')
                    finish_curate_jobs(failed=True)
                    return None

                finish_curate_jobs(failed=False)
                return pd.DataFrame.from_records(data, index=[0])

            else:
                print_statements.append(">> FAILED: structure not found in AlphaFold database")
                try:
                    os.remove(af_filename)
                except Exception as e:
                    pass
                finish_curate_jobs(failed=True)

        else:
            if isinstance(chains, str):
                chains = [c for c in chains.split('/') if c]
            if skip_if_found:
                files=[os.path.basename(c).split("-")[0] for c in
                       glob.glob(os.path.join(self.curated_dir, "*pdb"))]
                if pdb_code in files:
                    print_statements.append(f">> curated {pdb_code} PDB found, continuing...")
                    if not self.PDB_only:
                        matched_curated_files = [os.path.basename(a) for a in glob.glob(os.path.join(self.curated_dir, "*pdb"))
                                                 if pdb_code.upper() == os.path.splitext(os.path.basename(a))[0].split('-')[0]]
                        for file in matched_curated_files:
                            out_print_trap_check = io.StringIO()
                            with redirect_stdout(out_print_trap_check):
                                try:
                                    self._check_curated_structure(os.path.join(self.curated_dir, file),
                                                                  uniprot_code, chains)
                                except Exception as e:
                                    print_statements.append(f'>> Failed checking structure on '
                                                            f'previously curated structure with '
                                                            f'error {str(e)}')
                            print_statements.append(out_print_trap_check.getvalue())
                        data = {'Uniprot_Entry': uniprot_code, 'PDB_Code': pdb_code,
                                'Method': method_obtained, 'Resolution': resolution,
                                'Chains': '/'.join(chains), 'Largest_Gap': np.nan}
                    else:
                        data = {'PDB_Code': pdb_code}

                    if self.minimise_pdb:
                        stems = sorted(
                            os.path.splitext(os.path.basename(a))[0]
                            for a in glob.glob(os.path.join(self.curated_dir, "*pdb"))
                            if pdb_code.upper() == os.path.splitext(os.path.basename(a))[0].split('-')[0]
                            and not os.path.splitext(a)[0].endswith('_relaxed'))

                        reuse_print_trap = io.StringIO()
                        with redirect_stdout(reuse_print_trap):
                            for stem in stems:
                                self._ensure_minimised(stem)
                        print_statements.append(reuse_print_trap.getvalue())

                    finish_curate_jobs(failed=False)
                    return pd.DataFrame.from_records(data, index=[0])

            # load, clean, and split it in alternate conformations
            clean_split_print_trap = io.StringIO()
            data = None
            try:
                with redirect_stdout(clean_split_print_trap):
                    if not self.PDB_only:
                        largest_gap, align_dets = self.clean_and_split_pdb(pdb_code,
                                                                           uniprot_code,
                                                                           chains)
                        data = {'Uniprot_Entry': uniprot_code, 'PDB_Code': pdb_code,
                                'Method': method_obtained, 'Resolution': resolution,
                                'Chains': '/'.join(chains), 'Largest_Gap': largest_gap}
                        data = data | align_dets
                    else:
                        largest_gap, align_dets = self.clean_and_split_pdb(pdb_code)
                        data = {'PDB_Code': pdb_code, 'Largest_Gap': largest_gap}
                        data = data | align_dets
            except Exception as e:
                print_statements.append(clean_split_print_trap.getvalue())
                broken_prot = pd.DataFrame([{'Uniprot': uniprot_code, 'PDB': pdb_code,
                                             'Error': f'{type(e).__name__}: {str(e)}'}])
                broken_path = os.path.join(self.outdir, 'uncuratable_pdb_files.csv')
                with lock:
                    broken_prot.to_csv(broken_path, mode='a', index=False,
                                       header=not os.path.exists(broken_path))
                print_statements.append(f'>> Failed clean_and_split_pdb() with error: {str(e)}')
                finish_curate_jobs(failed=True)
                return None

            print_statements.append(clean_split_print_trap.getvalue())
            finish_curate_jobs(failed=False)
            return pd.DataFrame.from_records(data, index=[0])


    def _get_prot_org(self, fname_path):
        '''
        For any downloaded pdb file, search over the source remarks to extract both the scientific
        name of the organism and the taxid. These are available in both initial downloads of PDB
        files from RCSB and AF structures. The function will return a dictionary with this
        information to be included in the proteins.csv file in the overall process.

        :param fname_path: Path of the pdb file to extract the information on the organism on
        :type fname_path: str

        :returns 
        :rtype: dict
        '''
        org_dets = {'organism_name': '',
                    'organism_taxid': ''}

        try:
            with open(file=fname_path, mode='r') as f1:
                for line in f1:
                    if line[:6] == 'SOURCE' and 'ORGANISM_SCIENTIFIC' in line:
                        org_dets['organism_name'] = line.split(':')[-1].strip().replace(';', '')
                    if line[:6] == 'SOURCE' and 'ORGANISM_TAXID' in line:
                        org_dets['organism_taxid'] = line.split(':')[-1].strip()
                    if line[:4] == 'ATOM':
                        break

        except Exception as e:
            print(f'>> Failed to extract organism information from the given PDB file, left blank '
                  f' for file: {fname_path} with error: {str(e)}')

        return org_dets


    def _keeps_modification(self, resname):
        '''
        Return True or False based on if the resname fits the criteria setup in the class
        within ``keep_modifications``.

        :param resname: Resname of interest to check against keep criteria
        :type resname: str
        '''
        return (self.keep_modifications == 'all'
                or resname.strip().upper() in self.keep_modifications)


    def _record_geometry(self, geometry, stage, align_details={}):
        '''
        Write a geometry report given from a specific structure to the ``curation_geometry.csv``
        file. This appends on to any other geometry data already in this file. This is written
        alongside the proteins.csv. If provides information on which structures hold rebuilt
        residues, how close their closest non-bonded contact is, and whether anything rebuilt
        ended up inside a neighbouring chain.

        :param geometry: report as returned by resdy.geometry.check_geometry, with
            n_modelled_residues added by patcher.curate.
        :type geometry: dict
        :param stage: Option to record whether the structure is 'patched', 'relaxed' or 'assembly'
        :type stage: str
        :param align_details: report given from the attempted alignment of the chains to the
            canonical uniprot sequence done through _align_resnum_uniprot() in protein.py
        :type align_details: dict
        '''
        if not geometry:
            return
        record = {k: geometry.get(k, '') for k in GEOMETRY_COLUMNS}
        record['structure'] = os.path.splitext(os.path.basename(str(geometry.get('file', ''))))[0]
        record['stage'] = stage
        if align_details:
            record = record | align_details
        path = os.path.join(self.outdir, 'curation_geometry.csv')
        try:
            with open(path, 'a', newline='') as fh:
                writer = csv.DictWriter(fh, fieldnames=GEOMETRY_COLUMNS)
                if fh.tell() == 0:
                    writer.writeheader()
                writer.writerow(record)
        except Exception as e:
            print(f'>> Could not record the geometry report for '
                  f'{record.get("file")}: {e}')


    def _keep_hetatm(self, line, element=''):
        '''
        Decide whether a HETATM record survives cleaning based on series of conditions:
            - If it is either hydrogen of deuterium, returns False
            - If it is part of the denoted residue names for water (given at the top of
                the script), it will return whatever self.keep_waters is set to.
            - If it is part of the denoted ion names to keep (given at the top of the
                script), it will return whatever self.keep_ions is set to.
            - If keep_ligands is set to True, it will always return True.
        If none of these conditiosn match, it will return a boolean based on if the residue
        is in self.keep_ligands.

        :param line: the HETATM record.
        :type line: str
        :param element: element symbol, used to drop hydrogens as the ATOM branch does.
        :type element: str
        :returns: True if the record should be written to the cleaned structure.
        :rtype: bool
        '''
        if element[:1] in ('H', 'D'):
            return False
        resname = line[17:20].strip().upper()
        if resname in WATER_RESNAMES:
            return self.keep_waters
        if resname in self.keep_ions:
            return True
        if self.keep_ligands == 'all':
            return True
        return resname in self.keep_ligands


    def clean_and_split_pdb(self, pdb, uniprot_code = '', chains=[],
                            block_bulk_modeller_output=True):
        '''
        Download the pdb file from rcsb, clean the structure, split it based on alternative
        conformations, find if there are gaps in the sequences, if more than the max gap set in
        class definition, remove files, if smaller, patch the curated files. The results are saved
        into files: ``[outfolder]/conformations/[PDB code]-clean.pdb``. When
        ``biological_assembly`` is set, each curated structure is then replaced with its
        biological assembly, read from the REMARK 350 records of the downloaded file.

        :param pdb: code of the pdb file to curate
        :type pdb: str
        :param uniprot_code: corresponding uniprot code for the pdb file, not required but used for
            realignment. Default ''
        :type uniprot_code: str
        :param chains: list of chains for the pdb interested in, not required but used if pdb file
            goes over more than 1 uniprot code. Default: []
        :type chains: list
        :param block_bulk_modeller_output: Switch to allow printing of the full modeller patching
            output, allows printing of progress of the patching without bloating the terminal by
            default setting of True. If set to False will give the entire output from Modeller
            patching of missing residues and missing side chains.
        :type block_bulk_modeller_output: bool
        '''
        try:
            self.download_pdb(pdb)
            biomatrix, determined = {}, {}
            if self.biological_assembly:
                try:
                    biomatrix, determined = assembly.read_biomolecules(
                        os.path.join(self.raw_dir, f'{pdb}.pdb'))
                except Exception as e:
                    print(f'>> Could not read the REMARK 350 records of {pdb}, the asymmetric '
                          f'unit will be measured; error: {e}')
            replacement_dict, rep_struc = self.clean(pdb, uniprot_code=uniprot_code)

            self.split_struc_nmr(pdb, rep_struc)
            self.split_struc_alt_aa(pdb)

        except Exception as e:
            raise Exception(f'Error cleaning {pdb}: {str(e)}') from e


        files = glob.glob(os.path.join(self.raw_dir, f"*{pdb}*pdb"))
        test_patch = False
        for cnt, f in enumerate(files):
            largest_gap = np.nan
            align_details = {}
            mypath = os.path.split(f)[0]
            fasta_loc = os.path.join(mypath, f"{pdb}.fasta")

            try:
                if self.minimise_termini == 'capped' and PDBFIXER_AVAILABLE:
                    self.add_missing_capping_atoms(pdb_path=f)

                P = Patcher(block_bulk_modeller_output=block_bulk_modeller_output)
                fname, largest_gap, geometry = P.curate(
                    f, fasta_loc, outdir=self.curated_dir,
                    gap=self.gap, include_hetatm=self.include_hetatm)

                if len(replacement_dict) > 0:
                    reverse_replacement_dict = dict((v,k) for k,v in replacement_dict.items())
                    self.replace_chains(fname, reverse_replacement_dict)

                if not self.PDB_only:
                    try:
                        align_details = self._align_resnum_uniprot(uniprot_code, fname, chains)
                    except Exception as e:
                        align_details = {'numbering': 'author',
                                        'chains_author_numbering': 'all'}
                        print(f'>> Renumbering skipped for conformer {cnt} with error: {str(e)}')
                else:
                    align_details = {}

                if geometry and geometry.get('worst'):
                    # the report was made before the chains were renamed back and the residues
                    # renumbered: name the closest contact as the file now names it
                    try:
                        geometry = dict(geometry, worst=check_geometry(fname)[0]['worst'])
                    except Exception as e:
                        print(f'>> Could not rename the closest contact of the geometry report '
                              f'for {fname}: {str(e)}')

                self._record_geometry(geometry, 'patched', align_details)

                if self.biological_assembly:
                    try:
                        self._build_assembly(fname, biomatrix, determined)
                        self._record_geometry(check_geometry(fname)[0], 'assembly', align_details)
                    except Exception as e:
                        print(f'>> Failed to build assembly for file {fname} with error: {str(e)}')
                        continue

                test_patch = True

            except Exception as e:
                tmp_name = f'tmp_{os.path.splitext(os.path.basename(f))[0]}'
                shutil.rmtree(os.path.join(self.curated_dir, tmp_name), ignore_errors=True)
                print(f">> Patching failed for conformer {cnt}. Error: {str(e)}")
                continue

            try:
                if self.minimise_pdb:
                    self.apply_minimisation(os.path.splitext(os.path.basename(f))[0],
                                            align_details=align_details)
            except Exception as e:
                print(f'Failed to apply minimisation to file {f}')

        if not test_patch:
            raise Exception("Patching failed for all conformers")

        return largest_gap, align_details


    def _build_assembly(self, path, biomatrix, determined):
        '''
        Replace a curated structure with its biological assembly and report the outcome. If
        the assembly cannot be built the asymmetric unit is kept, and every chain is reported.

        :param path: curated pdb file.
        :type path: str
        :param biomatrix: BIOMT operators, as returned by
            :func:`resdy.assembly.read_biomolecules`.
        :type biomatrix: dict
        :param determined: how each biomolecule was determined, as returned by
            :func:`resdy.assembly.read_biomolecules`.
        :type determined: dict
        '''
        name = os.path.basename(path)
        try:
            record = assembly.build_assembly(path, biomatrix, determined,
                                             max_atoms=self.max_assembly_atoms)
        except Exception as e:
            print(f'>> {name}: asymmetric unit kept, building the assembly failed with error: {e}')
            return
        if record['status'] == 'built':
            print(f">> {name}: biological assembly {record['biomolecule']} "
                  f"({record['determined']}) built with {record['n_operators']} operator(s), "
                  f"chains {'/'.join(record['chains'])}; reporting "
                  f"{'/'.join(record['measured_chains'])}")
            if record['n_clashes']:
                print(f">> {record['n_clashes']} non-bonded clash(es) in the assembly of {name}")
        elif record['status'] == 'kept':
            print(f">> {name}: asymmetric unit kept, {record['reason']}")


    def collect_assembly_log(self, outname='assembly_log.csv'):
        '''
        Gather the per-structure assembly records into one table. Called at the end of
        gather_proteins. Allows for a collation of the assembly records for individual
        structures to allow for easier filtering.

        :param outname: file written in the output directory; None to write nothing.
        :type outname: str
        :returns: one row per curated structure that has a record.
        :rtype: pandas.DataFrame
        '''
        rows = []
        for path in sorted(glob.glob(os.path.join(self.curated_dir,
                                                  f'*{assembly.RECORD_SUFFIX}'))):
            try:
                with open(path) as fh:
                    record = json.load(fh)
            except Exception as e:
                print(f'>> Could not read assembly record {path}: {e}')
                continue
            record = {'structure': os.path.basename(path)[:-len(assembly.RECORD_SUFFIX)],
                      **{k: '/'.join(v) if isinstance(v, list) else v
                         for k, v in record.items()}}
            rows.append(record)
        df = pd.DataFrame(rows)
        if outname and not df.empty:
            df.to_csv(os.path.join(self.outdir, outname), index=False)
        return df


    def download_pdb(self, pdb):
        '''
        Download the required PDB file for the PDB code specified. This is used for the coordinates
        of the protein to extract the featurised data for each protein from. If a pdb is found that
        has already been downloaded for this case, it will keep the downloaded copy.

        :param pdb: the PDB code for the PDB file to be downloaded
        :type pdb: str
        '''
        files=glob.glob(os.path.join(self.raw_dir, "*pdb"))
        test_file = os.path.join(self.raw_dir, f'{pdb}.pdb')
        if test_file not in files:
            print(f">> Downloading PDB {pdb}")
            try:
                response = requests.get(url=f'https://files.rcsb.org/download/{pdb}.pdb',
                                        timeout=20)
                response.raise_for_status()
                open(os.path.join(self.raw_dir, f'{pdb}.pdb'), 'wb').write(response.content)

            except Exception as e:
                print(f'Error downloading file. {str(e)}')
        else:
            print(f'PDB file ({pdb}) has previously been downloaded, using previous copy.')


    def download_fasta(self, pdb):
        '''
        Download the required fasta file for the PDB code specified. This is used to align the
        structures and check for missing residues and extract sequences for comparison. If a
        fasta is found that has already been downloaded for this case and has data in it, it
        will keep the downloaded copy.

        :param pdb: the PDB code for the fasta file to be downloaded
        :type pdb: str
        '''
        def get_data():
            try:
                print(f">> downloading FASTA for {pdb}")

                response = requests.get(url=f'https://www.rcsb.org/fasta/entry/{pdb}/download',
                                        timeout=20)
                response.raise_for_status()
                open(os.path.join(self.raw_dir, f'{pdb}.fasta'), 'wb').write(response.content)

            except Exception as e:
                print(f'>> Failed downloading FASTA sequence for chain name comparison for {pdb}'
                      f', error: {str(e)}')
                raise Exception(f'Failed downloading FASTA sequence for chain name '
                                f'comparison.{str(e)}') from e
        files=[c.split(os.sep)[-1][:4] for c in glob.glob(os.path.join(self.raw_dir, "*.fasta"))]
        if pdb not in files:
            get_data()
        elif os.path.getsize(os.path.join(self.raw_dir, f'{pdb}.fasta')) == 0:
            get_data()
        else:
            print(f'Fasta file for {pdb} previously downloaded and has data, using previous copy.')


    def clean(self, pdb, uniprot_code = ''):
        '''
        Rename the protein's chains during the cleaning process so that they match the chain names
        given in the FASTA file. This is required as pdb files name their chains using the 'auth'
        name and fasta with the normal chain name. Therefore to avoid confusion we rename them all
        to what is used in the fasta file.

        Iterates over the lines of the file performing checks:

        - insertion codes -> make note and not patch structure if present
        - modified lysines (KCX) -> remove CO2 and rename to LYS if remove_all_modifications_set
            set to True
        - modified cysteines (SEC) -> rename the selenium SE to SG (element S) and the residue
            to CYS if remove_all_modifications_set set to True
        - modified methionine (MSE) -> rename the selenium SE to SD (element S) and the residue
            to MET if remove_all_modifications_set set to True
        - element codes -> if not present in pdb file, add these in based on guess from atomtype col
        - neglect HETATMs unless metal ions and hydrogens
        - check for modified residues in structure, convert back to backbone for patching if
            remove_all_modifications_set set to True

        WARNING: if you choose to not remove modifications on the structure, it is likely that many
        feature calculations will fail due to inability of other packages to handle modified
        residues.

        :param pdb: pdb code for the structure of interest
        :type pdb: str
        :param uniprot_code: Uniprot code corresponding to structure of interest - default is '' to
            allow for pdb only cases
        :type uniprot_code: str
        :returns: Dictionary containing the mapping between original chains and renamed chains
            produced by get_chain_replacement(pdb)
        :rtype: dict
        '''
        try:
            replacement_dict = self.get_chain_replacement(pdb)
            path = os.path.join(self.raw_dir, f"{pdb}.pdb")
            if len(replacement_dict) > 0:
                self.replace_chains(path, replacement_dict)

        except Exception as e:
            raise Exception(f'Error renaming chains. {str(e)}')

        # Next it opens and starts reading the .pdb file and starts writing
        # a new file with the ending '-clean.pdb'.
        standard_resids_inv = {v: k for k, v in STANDARD_RESIDS.items()}
        uniprot_fasta = ''
        list_prev_mod_resids = {}

        read_file_path = os.path.join(self.raw_dir, f"{pdb}.pdb")
        read_file = open(read_file_path)

        write_file_path = os.path.join(self.raw_dir, f"{pdb}-clean.pdb")
        write_file = open(write_file_path, 'w')

        # Write the clean file, including HETATMs (if they are metal ions),
        # all atoms and lines starting with TER and END.
        test_mse = False
        test_sec = False
        test_kcx = False
        representative_struc = 1

        res_insertion_codes = []
        modres_sites = {}
        modres_names = set()
        mod_remove_printed = []

        for line in read_file:

            # check for a representative struc REMARK
            if line[:6] == 'REMARK' and 'BEST REPRESENTATIVE CONFORMER' in line:
                try:
                    representative_struc = int(line.split(':')[-1].strip())
                except Exception as e:
                    if self.nmr_conformer_selection == 'representative':
                        print(f'>> Failed to get representative structure from the pdb file, '
                              f'keeping the representative structure as 1. Error: {str(e)}')
                    representative_struc = 1

            # check for modified residues
            if line[:6] == 'MODRES':
                chain = line[16]
                res_num = line[18:22].strip()
                mod_code = line[12:15].strip().upper()
                norm_code = line[24:27]
                modres_names.add(mod_code)
                if self.keep_modifications == ():
                    modres_sites[chain + res_num] = norm_code
                elif not self._keeps_modification(mod_code):
                    modres_sites[chain + res_num] = norm_code

            # check for resid insertion code in position 26 on ATOM records
            if line[:4] == 'ATOM' and len(line) > 26 and line[26].isalpha():
                res_insertion_codes.append(line[26])

            if not self._keeps_modification('MSE'):
                # replace selenomethionine with methionine
                if line[:6] in ('ATOM  ', 'HETATM') and line[17:20] == 'MSE':
                    if (line[21], line[22:26].strip()) not in mod_remove_printed:
                        print(f'>> MSE found in structure at chain: {line[21]}; '
                            f'resid {line[22:26].strip()}, removing...')
                    else:
                        mod_remove_printed.append((line[21], line[22:26].strip()))
                    line = 'ATOM  ' + selenium_to_sulfur(line, 'MET', 'SD')[6:]
                    test_mse = True

            if not self._keeps_modification('SEC'):
                # replace selenocysteine with cysteine
                if line[:6] in ('ATOM  ', 'HETATM') and line[17:20] == 'SEC':
                    if (line[21], line[22:26].strip()) not in mod_remove_printed:
                        print(f'>> SEC found in structure at chain: {line[21]}; '
                            f'resid {line[22:26].strip()}, removing...')
                    else:
                        mod_remove_printed.append((line[21], line[22:26].strip()))
                    line = selenium_to_sulfur(line, 'CYS', 'SG')
                    test_sec = True

            if not self._keeps_modification('KCX'):
                #transform carboxylated lysine into a normal lysine
                if line[17:20] == 'KCX':
                    if (line[21], line[22:26].strip()) not in mod_remove_printed:
                        print(f'>> KCX found in structure at chain: {line[21]}; '
                            f'resid {line[22:26].strip()}, removing...')
                    else:
                        mod_remove_printed.append((line[21], line[22:26].strip()))

                    if line[12:16].strip() in ['CX', 'OQ1', 'OQ2']:
                        continue

                    else:
                        line = line.replace('HETATM', 'ATOM  ')
                        line = line.replace('KCX', 'LYS')

                    test_kcx = True

            element_col = line[76:78].strip().upper()
            if not element_col:
                # guess element based on atom type name
                element_col = line[12:16].strip().lstrip('0123456789')[:2].upper()

            if line[:4] == 'ATOM' and line[17:20].strip().upper() not in STANDARD_RESIDS:
                het_key = line[21] + line[22:26].strip()
                if het_key not in modres_sites and het_key not in list_prev_mod_resids:
                    if self._keeps_modification(line[17:20].strip().upper()):
                        write_file.write(line)
                    continue

            # Identify HETATM records and go to _keep_hetatm() to work out whether to keep or not.
            if (line[:6] == 'HETATM' and len(line) > 26
                    and line[17:20].strip().upper() not in STANDARD_RESIDS):
                het_key = line[21] + line[22:26].strip()

                if het_key not in modres_sites and het_key not in list_prev_mod_resids:
                    res_name = line[17:20].strip().upper()
                    if self._keep_hetatm(line, element_col):
                        write_file.write(line)
                    elif res_name in modres_names and self._keeps_modification(res_name):
                        line = line.replace('HETATM', 'ATOM  ')
                        write_file.write(line)
                    continue

            #check that amino acid is one of the 20 standard amino acids
            if ((line[:4] == 'ATOM' or line[:6] == 'HETATM') and
                (line[21] + line[22:26].strip()) in list(list_prev_mod_resids)):
                if line[12:16].strip() not in ['C', 'N', 'O', 'CA']:
                    continue
                line = line.replace('HETATM', 'ATOM  ')
                line = line.replace(line[17:20],
                                    list_prev_mod_resids[line[21] + line[22:26].strip()])

            elif ((line[:4] == 'ATOM' or line[:6] == 'HETATM') and
                  line[17:20].upper() not in STANDARD_RESIDS):

                if (line[21] + line[22:26].strip()) not in modres_sites:
                    continue
                if line[12:16].strip() not in ['C', 'N', 'O', 'CA']:
                    continue

                aa_num = int(line[22:26].strip())
                old_mod_aa_code = line[17:20]

                if not self._keeps_modification(old_mod_aa_code):
                    if (line[21], line[22:26].strip()) not in mod_remove_printed:
                        print(f'>> {old_mod_aa_code} found in structure at chain: {line[21]}; '
                            f'resid {line[22:26].strip()}, removing...')
                    else:
                        mod_remove_printed.append((line[21], line[22:26].strip()))
                    parent_aa_code = modres_sites[(line[21] + line[22:26].strip())].strip().upper()
                    if parent_aa_code in STANDARD_RESIDUES:
                        line = line.replace('HETATM', 'ATOM  ').replace(old_mod_aa_code,
                                                                        parent_aa_code)
                        list_prev_mod_resids[line[21] + str(aa_num)] = parent_aa_code
                        print(f'replaced modification {old_mod_aa_code} with {parent_aa_code}')

                        # add mod into the fasta file for modeller to work with - as modeller
                        # reads this in to patch with
                        fasta_name = os.path.join(self.raw_dir, f'{pdb.split("-")[0]}.fasta')
                        if os.path.getsize(fasta_name) == 0:
                            self.download_fasta(pdb=pdb)
                        try:
                            f = open(fasta_name, 'r')
                            fasta_headers = []
                            fasta_chain_letters = []
                            fasta_seqs = []
                            for fasta_line in f:
                                if ">" in fasta_line:
                                    fasta_headers.append(fasta_line)
                                    chain_raw_info = fasta_line.split("|")[1][6:].split(",")
                                    if len(chain_raw_info[0]) == 1:
                                        chain_info = chain_raw_info
                                    else:
                                        chain_info = [a.strip()[0] for a in chain_raw_info]
                                    fasta_chain_letters.append(chain_info)
                                    if "fasta_seq" in locals():
                                        fasta_seqs.append(fasta_seq)

                                    fasta_seq = []

                                else:
                                    fasta_seq.append(fasta_line)

                            fasta_seqs.append(fasta_seq)
                            f.close()

                            new_fasta = open(fasta_name, 'w')
                            for header, chain, seq in zip(fasta_headers,
                                                        fasta_chain_letters,
                                                        fasta_seqs):
                                new_fasta.write(header)
                                seq = seq[0].strip()

                                if chain[0] == line[21]:
                                    F = bb.Molecule()
                                    F.import_pdb(filename=read_file_path, include_hetatm=True)
                                    F = F.get_subset(F.atomselect('*', '*', 'CA',
                                                                use_resname=True,
                                                                get_index=True)[1])
                                    subset_data = F.data.iloc[F.atomselect('*', '*', 'CA',
                                                                        use_resname=True,
                                                                        get_index=True)[1]]
                                    pdb_seqs = {}
                                    for chain in list(OrderedDict.fromkeys(subset_data['chain'])):
                                        tmp_data = subset_data[subset_data['chain'] == chain]
                                        pdb_seqs[chain] = ''.join([STANDARD_RESIDS[a] if a in
                                                                   list(STANDARD_RESIDS.keys())
                                                                else 'X' for a in
                                                                list(tmp_data['resname'])])
                                    chain_res_list = sorted(list(subset_data.loc[subset_data['chain'] == line[21],
                                                                                 'resid']))
                                    aligner = PairwiseAligner()
                                    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
                                    aligner.open_gap_score = -11
                                    aligner.extend_gap_score = -11
                                    aligner.end_gap_score = 0.0
                                    alignment = aligner.align(seq, pdb_seqs[line[21]])[0]

                                    for (seq_start, seq_end), (pdb_start, pdb_end) in zip(alignment.aligned[0],
                                                                                          alignment.aligned[1]):
                                        fasta_mapper = dict(zip(range(pdb_start, pdb_end),
                                                                range(seq_start, seq_end)))

                                    seq = (seq[:(fasta_mapper[aa_num] - 1)] +
                                           STANDARD_RESIDS[parent_aa_code] +
                                           seq[fasta_mapper[aa_num]:])

                                seq = seq + '\n'
                                new_fasta.write(seq)
                            new_fasta.close()

                        except Exception as e:
                            print(f'FASTA file parsing failed. Error: {str(e)}')
                            if 'f' in locals():
                                f.close()
                            fasta_chains = {}

                    # if the parent aa code from modres isnt a standard resid, go to alternate
                    # methods below which will only work for rows which have a uniprot code attached
                    else:
                        if uniprot_code != '':
                            if uniprot_fasta == '':
                                tmp_url = f'https://rest.uniprot.org/uniprotkb/{uniprot_code}.fasta'
                                fasta_text = requests.get(tmp_url, timeout=20).text
                                uniprot_fasta = ''.join(fasta_text.split('\n')[1:])

                            M = bb.Molecule()
                            M.import_pdb(filename=read_file_path, include_hetatm=True)
                            M = M.get_subset(M.atomselect('*', '*', 'CA',
                                                        use_resname=True,
                                                        get_index=True)[1])
                            subset_data = M.data.iloc[M.atomselect('*', '*', 'CA',
                                                                use_resname=True,
                                                                get_index=True)[1]]
                            pdb_seqs = {}
                            for chain in list(OrderedDict.fromkeys(subset_data['chain'])):
                                tmp_data = subset_data[subset_data['chain'] == chain]
                                pdb_seqs[chain] = ''.join([STANDARD_RESIDS[a] if a in
                                                        list(STANDARD_RESIDS.keys())
                                                        else 'X' for a in list(tmp_data['resname'])])
                            chain_res_list = sorted(list(subset_data.loc[subset_data['chain'] == line[21],
                                                                        'resid']))
                            aligner = PairwiseAligner()
                            aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
                            aligner.open_gap_score = -11
                            aligner.extend_gap_score = -11
                            aligner.end_gap_score = 0.0
                            alignment = aligner.align(uniprot_fasta, pdb_seqs[line[21]])[0]

                            res_mapper = {}

                            for (uni_start, uni_end), (pdb_start, pdb_end) in zip(alignment.aligned[0],
                                                                                  alignment.aligned[1]):
                                for uni_pos, pdb_pos in zip(range(uni_start+1, uni_end+1),
                                                            range(pdb_start, pdb_end)):
                                    res_mapper[chain_res_list[pdb_pos]] = uni_pos

                            aa_interest = uniprot_fasta[res_mapper[aa_num] - 1]
                            if aa_interest in list(STANDARD_RESIDS.values()):
                                line = line.replace('HETATM', 'ATOM  ')
                                line = line.replace(old_mod_aa_code,
                                                    standard_resids_inv[aa_interest])
                                list_prev_mod_resids[line[21] + str(aa_num)] = standard_resids_inv[aa_interest]

                                # edit the fasta file to change the code at desired position
                                fasta_name = os.path.join(self.raw_dir,
                                                          f'{pdb.split("-")[0]}.fasta')
                                if os.path.getsize(fasta_name) == 0:
                                    self.download_fasta(pdb=pdb)
                                try:
                                    f = open(fasta_name, 'r')
                                    fasta_headers = []
                                    fasta_chain_letters = []
                                    fasta_seqs = []
                                    for fasta_line in f:
                                        if ">" in fasta_line:
                                            fasta_headers.append(fasta_line)
                                            chain_raw_info = fasta_line.split("|")[1][6:].split(",")
                                            if len(chain_raw_info[0]) == 1:
                                                chain_info = chain_raw_info
                                            else:
                                                chain_info = [a.strip()[0] for a in chain_raw_info]
                                            fasta_chain_letters.append(chain_info)
                                            if "fasta_seq" in locals():
                                                fasta_seqs.append(fasta_seq)

                                            fasta_seq = []

                                        else:
                                            fasta_seq.append(fasta_line)

                                    fasta_seqs.append(fasta_seq)
                                    f.close()

                                    new_fasta = open(fasta_name, 'w')
                                    for header, chain, seq in zip(fasta_headers,
                                                                fasta_chain_letters,
                                                                fasta_seqs):
                                        new_fasta.write(header)
                                        seq = seq[0].strip()
                                        if chain[0] == line[21]:

                                            F = bb.Molecule()
                                            F.import_pdb(filename=read_file_path,
                                                         include_hetatm=True)
                                            F = F.get_subset(F.atomselect('*', '*', 'CA',
                                                                        use_resname=True,
                                                                        get_index=True)[1])
                                            subset_data = F.data.iloc[F.atomselect('*', '*', 'CA',
                                                                                use_resname=True,
                                                                                get_index=True)[1]]
                                            pdb_seqs = {}
                                            for chain in list(OrderedDict.fromkeys(subset_data['chain'])):
                                                tmp_data = subset_data[subset_data['chain'] == chain]
                                                pdb_seqs[chain] = ''.join([STANDARD_RESIDS[a] if a in
                                                                           list(STANDARD_RESIDS.keys())
                                                                        else 'X' for a in
                                                                        list(tmp_data['resname'])])
                                            chain_res_list = sorted(list(subset_data.loc[subset_data['chain'] == line[21],
                                                                                         'resid']))
                                            aligner = PairwiseAligner()
                                            aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
                                            aligner.open_gap_score = -11
                                            aligner.extend_gap_score = -11
                                            aligner.end_gap_score = 0.0
                                            alignment = aligner.align(seq, pdb_seqs[line[21]])[0]

                                            for (seq_start, seq_end), (pdb_start, pdb_end) in zip(alignment.aligned[0],
                                                                                                  alignment.aligned[1]):
                                                fasta_mapper = dict(zip(range(pdb_start, pdb_end),
                                                                        range(seq_start, seq_end)))

                                            seq = (seq[:(fasta_mapper[aa_num] - 1)] +
                                                   aa_interest +
                                                   seq[fasta_mapper[aa_num]:])

                                        seq = seq + '\n'
                                        new_fasta.write(seq)
                                    new_fasta.close()

                                except Exception as e:
                                    print(f'FASTA file parsing failed. Error: {str(e)}')
                                    if 'f' in locals():
                                        f.close()
                                    fasta_chains = {}

                        else:
                            # this could be left as continue if you wanted to leave a gap and try
                            # and get modeller to patch as unknown, though most features would fail
                            # with this, hence why it is left to block these structures
                            raise Exception(f'Error in patching file: could not get residue type for '
                                            f'modified residue to convert to standard; file: {pdb}')

            # write lines and ignore hydrogen atoms
            if line[:4] == 'ATOM':
                if element_col[:1] not in ['H', 'D']:
                    write_file.write(line)
                    continue

            #same terminal statements
            if line[:3] in ['END', 'TER'] or line[0:6] == 'ENDMDL':
                write_file.write(line)
                continue

        if test_mse:
            print(">> mutated MSE to MET")
        if test_sec:
            print('>> mutated SEC to CYS')
            self._adapt_fasta(pdb=pdb)
        if test_kcx:
            print(">> mutation added to remove a lysine carboxylation")

        write_file.close()
        read_file.close()

        if res_insertion_codes:
            os.remove(write_file_path)
            os.remove(read_file_path)
            raise Exception(f'>> Residue insertion codes found for pdb {pdb}, '
                            f'insertion codes found: {res_insertion_codes}, '
                            f'residue numbering therefore not unique')

        os.remove(read_file_path)

        return replacement_dict, representative_struc


    def split_struc_nmr(self, pdb, rep_struc=1):
        '''
        Write a new file for each alternate NMR structure. Takes the clean pdb file produced
        previously and identifies statements in the pdb file indicating different conformations, for
        each conformation writes a new file of the format f'{pdb}-alt-{i}.pdb'.

        :param pdb: pdb name for the protein to split
        :type pdb: str
        :param rep_struc: the number of the representative structure to be used if this method of
            selecting nmr structures is chosen. Set by default to 1.
        :type rep_struc: int
        '''

        if isinstance(self.nmr_conformer_selection, list):
            nmr_conf_list_written = {k: False for k in self.nmr_conformer_selection}
        number = 1
        name = f'{pdb}-alt-{str(number)}.pdb'

        path = os.path.join(self.raw_dir, f"{pdb}-clean.pdb")

        # Open the cleaned file, search over the data to find 'ENDMDL' statements to work
        # out the number of structures available
        f = open(path)
        endmdl_instances = []

        for line in f:
            if re.search('ENDMDL', line):
                endmdl_instances.append(line)
        f.close()

        #If there are no 'ENDMDL' statements the clean file is renamed to suit the new format.
        if not endmdl_instances:
            path_rename = os.path.join(self.raw_dir, name)
            if os.path.exists(path_rename):
                os.remove(path_rename)
            os.rename(path, path_rename)

        #If there are 'ENDMDL' statements a new file is written for each model.
        elif endmdl_instances:

            print(">> Alternate model(s) found. Splitting...")
            f = open(path)

            path_rename = os.path.join(self.raw_dir, name)
            f_write = open(path_rename, 'w')

            for line in f:

                try:
                    line = str(line)

                    if re.search(r'^END\s*$', line):
                        f.close()
                        f_write.write(line)
                        f_write.close()
                        os.remove(path)
                        os.remove(path_rename)
                        break

                    elif re.search('ENDMDL', line):
                        selec_nmr_conf = self.nmr_conformer_selection
                        max_confs = self.max_nmr_conformers

                        if isinstance(selec_nmr_conf, list):
                            keep_conf = number in selec_nmr_conf
                        elif selec_nmr_conf == 'representative':
                            keep_conf = number == rep_struc
                        else:
                            keep_conf = max_confs is None or number <= max_confs

                        f_write.write(line)
                        f_write.close()
                        if not keep_conf:
                            os.remove(path_rename)

                        if isinstance(selec_nmr_conf, list):
                            if keep_conf:
                                nmr_conf_list_written[number] = True
                            finished = all(nmr_conf_list_written.values())
                        elif selec_nmr_conf == 'representative':
                            finished = number == rep_struc
                        else:
                            finished = max_confs is not None and number >= max_confs

                        if finished:
                            f.close()
                            os.remove(path)
                            break

                        number += 1

                        name = pdb + '-alt-' + str(number) + '.pdb'
                        path_rename = os.path.join(self.raw_dir, name)
                        f_write = open(path_rename, 'w')

                    else:
                        f_write.write(line)
                except Exception:
                    continue

            f_write.close()
            f.close()

        return


    def split_struc_alt_aa(self, pdb):
        '''
        Resolve the alternate locations (rotamers) of the conformation files of a pdb entry,
        following ``rotamer_selection``.

        .. rubric:: Method

        Finds all pdb files created previously for the given pdb entry, and searches column 17
        of each for alternate location letters. A file without any is left as it is. Otherwise
        the file is replaced by:

        - 'all': one file per letter, f'{pdb}-alt{i}{y}.pdb' where i is the nmr structure and
          y is the letter. Each holds the atoms without a letter and those of its own letter.
        - 'first': a single file, named after the first letter of the file, in which every
          residue keeps the first of its own letters.
        - 'highest_occupancy': a single file, f'{pdb}-alt{i}HiOcc.pdb', in which every residue
          keeps the letter whose atoms have the highest mean occupancy (the first of them when
          several are equal).

        Atoms are written in the order of the file, with the letter removed, so chains, TER
        records and atom order are those of the entry.

        :param pdb: pdb code of the protein to curate
        :type pdb: str
        '''
        #Get a list of all the .pdb files present in [outdir]/conformations
        #and select those that belong to the pdb we are interested in.
        list_of_files = glob.glob(os.path.join(self.raw_dir, f"*{pdb}*.pdb"))

        for f in list_of_files:

            with open(f, 'r') as read_file:
                lines = read_file.readlines()

            # Next it checks if there are any alternate amino acid
            # conformations present (i.e. if line[16 == A, B or C]).
            alt_loc_vals = sorted({line[16] for line in lines if
                                   line[:4] == 'ATOM' and line[16] != ' '})

            # If there are none for this file it moves on to the next.
            if not alt_loc_vals:
                continue
            else:
                print(">> Alternate amino acid conformations found. Splitting...")

            try:
                prev_name, ext = os.path.splitext(f)
                pdb_name, _, ver = prev_name.rpartition('-')

                if self.rotamer_selection == 'all':
                    # one file per letter; the letter each file keeps is the same for every
                    # residue, and the letters given up are those of the other files
                    outputs = [(f'{pdb_name}{ver}{letter}{ext}', letter,
                                [a for a in alt_loc_vals if a != letter])
                               for letter in alt_loc_vals]
                else:
                    # one file; the letter kept is chosen residue by residue
                    occupancies = {}
                    for line in lines:
                        if line[:4] == 'ATOM' or line[:6] == 'HETATM':
                            if line[16] != ' ':
                                try:
                                    occupancy = float(line[54:60])
                                except ValueError:
                                    occupancy = 0.0
                                (occupancies.setdefault((line[21], line[22:27]), {})
                                 .setdefault(line[16], []).append(occupancy))

                    if self.rotamer_selection == 'highest_occupancy':
                        # sorted first, so that equal occupancies go to the first letter
                        keep = {res: max(sorted(by_letter), key=lambda a, d=by_letter:
                                         sum(d[a]) / len(d[a]))
                                for res, by_letter in occupancies.items()}
                        name = 'HiOcc'
                    else:
                        keep = {res: min(by_letter) for res, by_letter in occupancies.items()}
                        name = alt_loc_vals[0]
                    outputs = [(f'{pdb_name}{ver}{name}{ext}', keep, None)]

                for write_path, keep, dropped in outputs:
                    with open(write_path, 'w') as f_write:
                        for line in lines:
                            if line[:4] == 'ATOM' or line[:6] == 'HETATM':
                                letter = line[16]
                                if letter == ' ':
                                    f_write.write(line)
                                elif dropped is not None:
                                    # 'all': the letter of this file, without its letter; a
                                    # letter of no file (heteroatoms only) is written as it is
                                    if letter == keep:
                                        f_write.write(line[:16] + ' ' + line[17:])
                                    elif letter not in dropped:
                                        f_write.write(line)
                                elif keep.get((line[21], line[22:27])) == letter:
                                    f_write.write(line[:16] + ' ' + line[17:])
                            elif line[:3] == 'TER':
                                f_write.write(line)

            except Exception as e:
                raise Exception(f'>> Could not split out rotamers from the pdb file '
                                f'with error: {str(e)}') from e

            #The original is then removed if it has been replaced.
            os.remove(f)

        return


    def _align_resnum_uniprot(self, uniprot_code, pdb_code, chains):
        '''
        Function to align the residue numbers within the pdb file with the canonical sequence
        available from the Uniprot website. This will perform an alignment using the biopython
        pairwise aligner with BLOSUM62 matrix, biased towards matching at the start of the uniprot
        sequence. Sequence is derived for the pdb using biobox. After alignment performs a mapping
        on the biobox instance and rewrites the pdb with updated chain numbering.

        :param uniprot_code: Uniprot code for pdb file of interest
        :type uniprot_code: str
        :param pdb_code: Code for the pdb structure of interest
        :type pdb_code: str
        :param chains: List of the chains within the pdb structure that match the uniprot code
            within the pdb file
        :type chains: list
        '''
        tmp_url = f'https://rest.uniprot.org/uniprotkb/{uniprot_code}.fasta'
        fasta_text = requests.get(tmp_url, timeout=20).text
        uniprot_fasta = ''.join(fasta_text.split('\n')[1:])
        M = bb.Molecule()
        M.import_pdb(pdb_code, include_hetatm=self.include_hetatm)
        c_alpha_idxs = M.atomselect('*', '*', 'CA', use_resname=True, get_index=True)[1]
        subset_data = M.data.iloc[c_alpha_idxs]

        protein_letters_dict = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D',
                                'CYS': 'C', 'GLU': 'E', 'GLN': 'Q', 'GLY': 'G',
                                'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K',
                                'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S',
                                'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
                                'HIE': 'H', 'HID': 'H', 'HIP': 'H', 'LYN': 'K',
                                'ASX': 'B', 'GLX': 'Z', 'SEC': 'U', 'PYL': 'O',
                                'XAA': 'X', 'XLE': 'J', 'PSER': 'p', 'PTHR': 't',
                                'PTYR': 'y', 'MELYS': 'k', 'MEARG': 'r', 'ACLYS': 'k',
                                'KCX': 'K', 'LYE': 'K', 'LYSN': 'K'}

        pdb_seqs = {}
        for chain in list(OrderedDict.fromkeys(subset_data['chain'])):
            tmp_data = subset_data[subset_data['chain'] == chain]
            pdb_seqs[chain] = ''.join([protein_letters_dict[a] if a in
                                       list(protein_letters_dict.keys()) else
                                       'X' for a in list(tmp_data['resname'])])

        if isinstance(chains, str):
            chains = [c for c in chains.split('/') if c]

        if not chains:
            # no chain was declared for this Uniprot entry, so there is nothing to place
            # in the canonical sequence and nothing to report
            return {'numbering': 'author',
                    'chains_author_numbering': ''}

        failed = []
        for chain in chains:
            try:
                aligner = PairwiseAligner()
                aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
                aligner.open_gap_score = -11
                aligner.extend_gap_score = -11
                aligner.end_gap_score = 0.0
                alignment = aligner.align(uniprot_fasta, pdb_seqs[chain])[0]

                res_mapper = {}
                chain_res_list = sorted(list(subset_data.loc[subset_data['chain'] == chain,
                                                             'resid']))

                for (uni_start, uni_end), (pdb_start, pdb_end) in zip(alignment.aligned[0],
                                                                      alignment.aligned[1]):
                    for uni_pos, pdb_pos in zip(range(uni_start+1, uni_end+1),
                                                range(pdb_start, pdb_end)):
                        res_mapper[chain_res_list[pdb_pos]] = uni_pos

                mapped_res = M.data['resid'].map(res_mapper)
                sel_chain = M.data['chain'] == chain

                # Only the polymer is renumbered. Retained waters, ions and
                # ligands are numbered in their own range
                is_polymer = M.data['resname'].astype(str).str.upper().isin(STANDARD_RESIDUES)
                sel_poly = sel_chain & is_polymer

                unmapped = int(mapped_res[sel_poly].isna().sum())
                if unmapped:
                    print(f'>> Chain {chain} of {pdb_code}: {unmapped} of '
                          f'{int(sel_poly.sum())} polymer atoms could not be placed in the '
                          f'canonical sequence, so this chain keeps its original numbering')
                    failed.append(chain)
                    continue

                M.data.loc[sel_poly, 'resid'] = mapped_res[sel_poly].astype(M.data['resid'].dtype)

            except Exception as e:
                print(f'Failed alignment of pdb {pdb_code}, chain {chain}, with error: {str(e)}')
                failed.append(chain)

        correct_chains = [c for c in chains if c not in failed]

        if correct_chains:
            M.write_pdb(pdb_code)
            print(f'>> Chains aligned to canonical uniprot sequence for pdb code: '
                  f'{pdb_code} ({", ".join(map(str, correct_chains))})')
            if failed:
                print(f'>> Chains left with their original numbering: '
                      f'{", ".join(map(str, failed))}')
        else:
            print(f'>> Alignment failed for pdb: {pdb_code}, no chain could be placed in '
                  f'the canonical sequence; the file keeps its original numbering')

        if not correct_chains:
            numbering = 'author'
        elif failed:
            numbering = 'mixed'
        else:
            numbering = 'uniprot'

        return {'numbering': numbering,
                'chains_author_numbering': ','.join(map(str, failed))}


    def get_chain_replacement(self, pdb_code):
        '''
        Identify the names of the chains given from the FASTA file that has been downloaded for the
        specific PDB code.

        .. rubric:: Method

        Download and open the corresponding FASTA file for the PDB code and parse the data to
        identify the chain names for the protein. If a chain has two different names (i.e. an auth
        name and the name given by the RCSB) the chain name will have the following format in the
        fasta file: Chains K[auth M], L[auth N]. Therefore the code here puts the auth name and name
        given by RCSB into a dictionary which is later used to replace the auth names. e.g. the two
        examples here would be appended into the dictionary as {M:K, N:L}. If the auth name and RCSB
        name are the same nothing is appended to the dictionary.

        :param pdb_code: PDB code of the file to get the chain information for
        :type pdb_code: str
        :returns: Dictionary of the mapping from auth name to rcsb chain name for all chains in
            structure
        :rtype: dict
        '''
        try:
            self.download_fasta(pdb_code)
        except Exception as e:
            raise Exception(f"Could not download FASTA file. Error: {str(e)}")

        name = os.path.join(self.raw_dir, pdb_code + '.fasta')

        try:
            #append chain information into the chains_raw list
            f = open(name, 'r')
            list_of_chains = []
            chains_raw =[]
            replacement = []
            need_replacing = []
            replacement_dict = dict()
            for line in f:
                m = re.findall(r'Chain[ a-z , 0-9, A-Z \[\]]*|', line)
                for entry in m:
                    if len(entry) > 0:
                        chains_raw.append(entry)

            f.close()

        except Exception as e:
            print(f'FASTA file parsing failed. Error: {str(e)}')
            f.close()
            return {}

        for entry in chains_raw:
            try:
                chains_raw_2 = entry.split(',')
                for entry in chains_raw_2:
                    if re.search('auth', entry):
                        chains_wrong = entry.split('auth')
                        for entry in chains_wrong:
                            select = entry.split(' ')
                            for entry in select:
                                if entry[-1:] == '[':
                                    replacement = entry[:-1]

                                if entry[-1:] == ']':
                                    need_replacing = entry[:-1]
                        replacement_dict[need_replacing] = replacement

                    else:
                        chain = entry.split(' ')
                        for entry in chain:
                            if 'Chain' not in entry and (len(entry) > 0):
                                list_of_chains.append(entry)

            except Exception as e:
                print(f'Failed renaming chains. Error: {str(e)}')
                continue

        #dictionary used to replace the auth chain names with the RCSB chain names
        return replacement_dict


    def _check_curated_structure(self, pdb, uniprot='', chains=[]):
        '''
        Call the required functions that may be needed if a curated pdb file is already found.
        Potential for this to be needed if a pdb is curated for a uniprot code but pdb file also
        contains chains from another uniprot code which may not have been corrected fully. This is
        non-exhaustive and as other checks are added, may need to be included here.

        :param pdb: file name for the pdb file to check
        :type pdb: str
        :param uniprot: uniprot code for the file to check. Used to perform the alignment of the
            structure to the uniprot sequence
        :type uniprot: str
        :param chains: list of chains within the structure to check over
        :type chains: list
        '''
        self._align_resnum_uniprot(uniprot, pdb, chains)


    def replace_chains(self, path, replacement_dict):
        '''
        Replace chain names in a structure. Using the replacement dict given as a parameter, it
        loads in a biobox instance of the pdb file and replaces the chain names in the 'chain'
        column. It then writes a temporary pdb file before inserting the new data into the old file
        to keep the additional lines present.

        :param path: The path of the pdb file that the work is being done on
        :type path: str
        :param replacement_dict: The dictionary which contains the information about which chains
            need replacing
        :type replacement_dict: dict
        '''

        #The relevant file in conformations is then opened and rewritten.
        try:
            M = bb.Molecule()
            M.import_pdb(path, include_hetatm=self.include_hetatm)
            # find the indices of the atoms in the pdb file
            indices = M.atomselect('*', '*', '*', True, False)[1]

            M.data['chain'] = M.data['chain'].replace(replacement_dict)

            pdb = os.path.splitext(os.path.basename(path))[0]
            path_temp = os.path.join(self.raw_dir, f"{pdb}_temp.pdb")
            M.write_pdb(path_temp, indices=indices, split_struc=False)

            # take the new written file and insert in place where it would sit in the overall pdb file
            lines = open(path, 'r').readlines()
            first_lines = []
            for line in lines:
                if (line[:4]  == "ATOM" or line[:6] == 'HETATM' or
                    line[:3] == 'TER' or line[:5] == 'MODEL'):
                    break
                first_lines.append(line)

            # biobox ends the file it writes with an END record
            new_atom_lines = open(path_temp, 'r').readlines()
            new_file_output = first_lines + new_atom_lines

            cleaned_file = open(path, 'w')
            cleaned_file.writelines(new_file_output)
            cleaned_file.close()

            os.remove(path_temp)


        #If the protein fails the replacement process it is removed from the conformations folder.
        except Exception as e:
            os.remove(path)
            raise Exception(f'Failed replacing chains. Error: {str(e)}')

        return

    def _adapt_fasta(self, pdb):
        '''
        Short function called if selenocysteine found in the structure to adapt the fasta file in
        order for modeller to be able to be called to fix the structure. This writes over the fasta
        file with the correct sequence.

        :param pdb: pdb code of the fasta file to change the data
        :type pdb: str
        '''
        try:
            fasta = os.path.join(self.raw_dir, f"{pdb}.fasta")
            fin = open(fasta, "r")
            fasta_headers = []
            fasta_seqs = []
            for line in fin:
                if ">" in line:
                    fasta_headers.append(line)
                else:
                    temp_sequence = line
                    for i, res in enumerate(temp_sequence):
                        if res == 'U':
                            temp_sequence = temp_sequence[:i] + 'C' + temp_sequence[(i+1):]
                    fasta_seqs.append(temp_sequence)

            new_fasta = open(fasta, 'w')
            for header, sequence in zip(fasta_headers, fasta_seqs):
                new_fasta.write(header)
                new_fasta.write(sequence)
            new_fasta.close()

        except Exception as e:
            print(f'Failed to replace selenocysteine in fasta file, error: {str(e)}')
            raise Exception(f'Failed to replace selenocysteine in fasta file, error: {str(e)}')


    def rewrite_pdb(self, path):
        '''
        Short function to take a pdb file, load it into biobox as a molecule and rewrite a pdb file
        from the molecule class. If it fails it remove the path of the file to rewrite.

        :param path: the path to the pdb file to rewrite
        :type path: str
        '''
        try:
            M = bb.Molecule()
            M.import_pdb(path, include_hetatm=self.include_hetatm)
            indices = M.atomselect('*', '*', '*', True, False)[1]
            M.write_pdb(path, indices=indices, split_struc=False)

        except Exception as e:
            os.remove(path)
            print(f'Failed rewriting pdb file with error: {str(e)}')


    def add_missing_capping_atoms(self, pdb_path):
        '''
        Some structures may miss capping heavy atoms at termini regions of proteins. Utilise openmm
        pdbfixer to add these in. This will automatically take note of any heteroatoms present
        within the structure and add these back in after PDBFixer has completed patching on the
        termini atoms.

        :param pdb_path: Path of pdb file to check
        :type pdb_path: str
        '''
        pdb_path_new = f'{os.path.splitext(pdb_path)[0]}_relaxed.pdb'

        def _residues(path):
            '''list of atom lines, and {residue index in file order: {atom name: columns 55-66}}'''
            lines, by_res, ordinals = [], {}, {}
            for line in open(path):
                if line.startswith(('ATOM', 'HETATM')):
                    res = (line[21], line[22:27])
                    if res not in ordinals:
                        ordinals[res] = len(ordinals)
                    by_res.setdefault(ordinals[res], {})[line[12:16].strip()] = line[54:66]
                    lines.append((line, ordinals[res]))
                else:
                    lines.append((line, None))
            return lines, by_res

        try:
            het = [l for l in open(pdb_path) if l.startswith('HETATM')]
            M = bb.Molecule()
            M.import_pdb(pdb_path, include_hetatm=self.include_hetatm)
            df_keys = M.data.drop_duplicates(subset=['chain', 'resid'])[['chain', 'resid', 'resname']]
            mod_res = {}
            for i, r in df_keys.iterrows():
                if r['resname'] not in STANDARD_RESIDUES:
                    key = (r['chain'], r['resid'])
                    mod_res[key] = r['resname']

            fixer = PDBFixer(filename=pdb_path)
            fixer.missingResidues = {}
            fixer.findMissingAtoms()
            ter_res = set()

            for c in fixer.topology.chains():
                res = list(c.residues())
                if res:
                    ter_res.add(res[0])
                    ter_res.add(res[-1])

            fixer.missingAtoms = {r: a for r, a in fixer.missingAtoms.items()
                                    if r in ter_res}
            fixer.missingTerminals = {r: a for r, a in fixer.missingTerminals.items()
                                    if r in ter_res}
            fixer.addMissingAtoms()

            if fixer.missingTerminals or fixer.missingAtoms:
                atoms_to_patch = len(fixer.missingAtoms | fixer.missingTerminals)
                print(f'>> Patching terminal regions with PDBFixer, {atoms_to_patch} atom(s) added.')
            else:
                return

            PDBFile.writeFile(fixer.topology, fixer.positions,
                            open(pdb_path_new, 'w'), keepIds=True)

            M = bb.Molecule()
            # include_hetatm set to True as PDBFixer renames non-standard residues to HETATM
            M.import_pdb(pdb_path_new, include_hetatm=True)
            new_resnames = [mod_res.get(k, v) for k, v in zip(zip(M.data['chain'],
                                                                M.data['resid']),
                                                            M.data['resname'])]
            new_atoms = ['ATOM' if k in mod_res else v for k, v in zip(zip(M.data['chain'],
                                                                        M.data['resid']),
                                                                    M.data['atom'])]
            M.data['resname'] = new_resnames
            M.data['atom'] = new_atoms
            M.write_pdb(pdb_path_new)

            model_lines, model_by = _residues(pdb_path_new)
            _, template_by = _residues(pdb_path)
            pairs = [(i, i) for i in sorted(set(model_by) & set(template_by))]
            template_of = dict(pairs)

            n_template, n_built = 0, 0
            with open(pdb_path_new, 'w') as fh:
                for line, res_idx in model_lines:
                    if res_idx is None:
                        fh.write(line)
                        continue
                    columns = template_by.get(template_of.get(res_idx), {}).get(line[12:16].strip())
                    if columns is None:
                        columns = patcher.BUILT_ATOM_COLUMNS
                        n_built += 1
                    else:
                        n_template += 1
                    fh.write(f'{line[:54]}{columns}{line[66:]}')

            kept = [l for l in open(pdb_path_new) if not l.startswith('HETATM')]
            out, inserted = [], False
            for line in kept:
                if not inserted and line.startswith('END') and not line.startswith('ENDMDL'):
                    out.extend(het)
                    inserted = True
                out.append(line)
            if not inserted:
                out.extend(het)

            with open(pdb_path_new, 'w') as fh:
                fh.writelines(out)

            if os.path.isfile(pdb_path):
                os.remove(pdb_path)

            os.rename(pdb_path_new, pdb_path)

        except Exception as e:
            print(f'>> Failed to add capping atoms for given protein '
                  f'{pdb_path}, not adding. Error: {str(e)}')
            if os.path.isfile(pdb_path_new):
                os.remove(pdb_path_new)


    def apply_minimisation(self, pdb, max_iterations=None, align_details={}):
        '''
        Utilise openmm to apply an energy minimisation to relax the structure, by default
        in implicit solvent. The force field, tolerance, iteration cap, heavy-atom restraints
        and platform are those given to the constructor (self.minimisation_settings).

        The outcome is recorded in ``<pdb>.minimisation.json`` beside the structure: the
        settings used, 'relaxed', 'skipped' or 'failed' with the reason, and for a relaxed
        structure the initial and final potential energy and the RMSD of the heavy atoms
        from their input positions. If another relaxed file for the given pdb is found, checks
        are made incase parameters matched. A relaxed file left by an earlier minimisation
        is removed first, so that a structure which is now skipped or fails is not measured
        from stale coordinates.

        :param pdb: file stem of the curated structure to minimise.
        :type pdb: str
        :param max_iterations: Maximum number of minimisation iterations, overriding the
            constructor's minimise_max_iterations for this call only (0 runs until the
            tolerance is reached). None uses the constructor's value.
        :type max_iterations: int
        :param align_details: report given from the attempted alignment of the chains to the
            canonical uniprot sequence done through _align_resnum_uniprot() in protein.py. This
            is carried through in the protein curation and has no affect on the actual minimisation
            being done, it is solely for reporting the curated geometry to curation_geometry.csv
            afterwards.
        :type align_details: dict
        '''
        settings = dict(self.minimisation_settings)
        if max_iterations is not None:
            settings['max_iterations'] = int(max_iterations)

        pdb_path = os.path.join(self.curated_dir, f'{pdb}.pdb')
        relaxed_path = os.path.join(self.curated_dir, f'{pdb}_relaxed.pdb')
        if os.path.exists(relaxed_path):
            os.remove(relaxed_path)

        if self.keep_waters and self._uses_implicit_solvent(settings['forcefield']):
            # the implicit solvent model already accounts for solvation, so
            # minimising explicit waters would count it twice
            reason = 'explicit waters are being kept'
            print(f'>> Not minimising {pdb}: explicit waters are being kept, which the '
                  f'implicit solvent model would double-count. The unminimised structure '
                  f'will be measured instead.')
            self._write_minimisation_record(pdb, 'skipped', reason, settings)
            return

        try:
            print(f'>> Minimising structure: {pdb}')
            pdb_inst = PDBFile(pdb_path)

            M = bb.Molecule()
            M.import_pdb(pdb_path, include_hetatm=True)
            # OpenMM writes an occupancy of 1 and a B-factor of 0 for every atom. Modeller
            # writes occupancy of 0 for any atom it created to mark it. Occupancy and Beta
            # columns are restored to pre-minimisation values
            df_columns = M.data[['chain', 'resid', 'name', 'occupancy', 'beta']]

            forcefield = ForceField(*settings['forcefield'])
            modeller = Modeller(pdb_inst.topology, pdb_inst.positions)

            try:
                modeller.addHydrogens(forcefield)
                system = forcefield.createSystem(modeller.topology,
                                                nonbondedMethod=NoCutoff)
            except Exception as e:
                # If a structure has retained atoms the FF has no template for, the structure
                # is left without minimisation as ignoring and replacing would induce clashes.
                try:
                    unmatched = sorted({r.name for r
                                        in forcefield.getUnmatchedResidues(modeller.topology)})
                except Exception:
                    unmatched = []
                # find residues that are unusual in the structure that will have been
                # likely to cause the problem in adding hydrogens
                culprits = [r for r in unmatched if r.upper() not in STANDARD_RESIDUES]
                reason = (f'no forcefield template for {", ".join(culprits)}' if culprits
                          else str(e))
                print(f'>> Not minimising {pdb}: {reason}. The unminimised structure will '
                      f'be measured instead.')
                self._write_minimisation_record(pdb, 'skipped', reason, settings)
                return

            heavy = [a.index for a in modeller.topology.atoms()
                     if a.element is None or a.element.symbol != 'H']
            if settings['restrain_heavy_atoms']:
                # Restraints added to heavy atoms to give relaxation of amino acid side chains
                # rather than allowing the full structure to move
                restraint = CustomExternalForce('0.5 * k * ((x-x0)^2 + (y-y0)^2 + (z-z0)^2)')
                restraint.addGlobalParameter(
                    'k', settings['restraint_k_kcal_mol_a2'] * KCAL_A2_TO_KJ_NM2)
                for p in ('x0', 'y0', 'z0'):
                    restraint.addPerParticleParameter(p)
                for i in heavy:
                    restraint.addParticle(i, modeller.positions[i].value_in_unit(nanometer))
                system.addForce(restraint)

            # integrator is never used, setup of the Simulation in openmm requires one
            integrator = LangevinMiddleIntegrator(300*kelvin,
                                                1/picosecond,
                                                0.002*picoseconds)
            if settings['platform'] is not None:
                simulation = Simulation(modeller.topology, system, integrator,
                                        Platform.getPlatformByName(settings['platform']))
            else:
                simulation = Simulation(modeller.topology, system, integrator)

            simulation.context.setPositions(modeller.positions)
            energy_initial = simulation.context.getState(getEnergy=True).getPotentialEnergy()
            simulation.minimizeEnergy(
                tolerance=settings['tolerance_kj_mol_nm']*kilojoule_per_mole/nanometer,
                maxIterations=settings['max_iterations'])

            sim_out = simulation.context.getState(getPositions=True, getEnergy=True)
            sim_out_positions = sim_out.getPositions()

            before = np.array(modeller.positions.value_in_unit(angstrom))[heavy]
            after = np.array(sim_out_positions.value_in_unit(angstrom))[heavy]
            heavy_rmsd = float(np.sqrt(((after - before) ** 2).sum(axis=1).mean()))

            modeller = Modeller(simulation.topology, sim_out_positions)
            all_hydrogens = [a for a in modeller.topology.atoms()
                             if a.element is not None and a.element.symbol == 'H']
            modeller.delete(all_hydrogens)

            with open(relaxed_path, 'w') as fh:
                PDBFile.writeFile(modeller.topology, modeller.getPositions(), fh, keepIds=True)

            N = bb.Molecule()
            N.import_pdb(relaxed_path, include_hetatm=True)
            merged = (N.data.drop(columns=['occupancy', 'beta'])
                           .merge(df_columns, how='left',
                                  on=['chain', 'resid', 'name'],
                                  validate='one_to_one'))

            if len(merged) != len(N.data):
                raise Exception(f'Occupancy and B-factor restoration after minimisation failed '
                                f'for pdb: {pdb}, Lengths before ({len(N.data)}) and length '
                                f'merged ({len(merged)}) are different.')

            N.data = merged
            N.write_pdb(relaxed_path)

            relaxed_geometry, _ = check_geometry(relaxed_path)
            if not align_details and 'AF-' in pdb:
                align_details = {'numbering': 'AF',
                                 'chains_author_numbering': ''}
            self._record_geometry(relaxed_geometry, 'relaxed', align_details)

            details = {'platform_used': simulation.context.getPlatform().getName(),
                       'energy_initial_kj_mol': energy_initial.value_in_unit(kilojoule_per_mole),
                       'energy_final_kj_mol':
                           sim_out.getPotentialEnergy().value_in_unit(kilojoule_per_mole),
                       'heavy_atom_rmsd_a': heavy_rmsd}
            self._write_minimisation_record(pdb, 'relaxed', settings=settings, **details)
            print(f'>> Finished minimising structure: {pdb}_relaxed.pdb '
                  f'(heavy atoms moved {heavy_rmsd:.2f} A rmsd)')

            if not self.keep_all_curated:
                print('>> Keep all curated set to False, removing curated structure as '
                      'minimised version has been produced.')
                try:
                    os.remove(pdb_path)
                except Exception as e:
                    print(f'>> Failed to remove original curated structure, '
                          f'structure remains. Error: {str(e)}')

        except Exception as e:
            print(f'Failed to minimise the structure for {pdb}; Error: {e}')
            if os.path.exists(relaxed_path):
                os.remove(relaxed_path)
            self._write_minimisation_record(pdb, 'failed',
                                            f'{type(e).__name__}: {e}',
                                            settings)


if __name__ == "__main__":

    PDB = PDB(outdir='result')
    #PDB.clean_and_split_pdb('13LD', 'P10724') # test KCX to LYS mutation
    #PDB.clean_and_split_pdb('1PAE', 'P22887') # test SEC to CYS mutation
    #PDB.clean_and_split_pdb('6XZ7', 'P60422') # test MSE to MET mutation
    #PDB.clean_and_split_pdb('2MBH', 'Q13351') # test splitting of models
    #PDB.clean_and_split_pdb('1A6M', 'P02185') # test splitting rotamers
    #PDB.clean_and_split_pdb('4WNC', 'P04406') # test splitting rotamers
    #PDB.clean_and_split_pdb('3DBJ', 'P50030', chains=['A', 'C', 'E', 'G']) # test renumbering residues with canonical uniprot sequence
    PDB.clean_and_split_pdb('2MWS', 'P0CG48') #  test removal of modified residue
