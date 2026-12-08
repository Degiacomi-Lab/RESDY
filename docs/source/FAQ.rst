##########################
Frequently Asked Questions
##########################


How do I add a new feature?
---------------------------

Write a class with a ``calculate`` method and drop the file into ``resdy/features/``. The
folder is scanned when the package is imported, so nothing else needs editing: no registry,
no list of names, no change to :class:`Measure <resdy.measure.Measure>`.

Two naming rules apply. The class name must be the name you will ask for in
``features_dict``, upper-cased, because that is how the feature is looked up. The file name
is free, so ``my_neighbour_count.py`` holding ``class NEIGHBOURS`` is picked up by
``features_dict={'neighbours': {}}``. Naming the file after the class is a sensible habit,
but not required.

``calculate`` receives the path of one curated PDB file and, as ``M``, the structure of that
file already loaded as a :class:`biobox.Molecule` with its heteroatoms. It returns a
:class:`pandas.DataFrame` with a ``Chain`` column, a ``Resid`` column, and one column named
exactly as the feature was requested. Those three columns are everything that is needed and
only these three will be read when combining into the wider dataframe through the key of chain
and resid pairs.

``Measure`` has already read the file to list the residues of interest, so it hands each
feature a copy of that structure, and the file is read once however many features are
requested. The copy belongs to the feature, which allows you to modify it as you please.
Give ``M`` a default of ``None`` and read the file when it is absent, as below, so that the
feature can also be called on its own. Therefore, a ``calculate`` that takes ``path`` alone
still works: the structure is called with the path and reads the file itself.

The constructor is given ``include_modified``, ``aa_properties`` and ``error_filename`` by
``Measure``, so the class for the new function should accept all of these. ``aa_properties``
is what tells the feature which residue to look at and at which atom in particular (this is
usually the site of modification if you are interesting in PTMs)

.. code-block:: python

    import numpy as np
    import pandas as pd
    import biobox as bb
    from .error_reporting import report_error_to_file


    class NEIGHBOURS():
        '''
        Number of heavy atoms within a cutoff of the residue of interest.
        '''

        def __init__(self, include_modified=False,
                     aa_properties=None,
                     error_filename='measure_errors.txt',
                     cutoff=8.0):
            self.include_modified = include_modified
            self.aa_properties = aa_properties
            self.error_filename = error_filename
            self.record_errors = error_filename != 'no_record'
            self.cutoff = cutoff

        def calculate(self, path, M=None):
            try:
                if M is None:
                    M = bb.Molecule()
                    M.import_pdb(path, include_hetatm=True)

                # the anchor atom of every residue of interest, one index per residue
                idx = M.atomselect('*',
                                   self.aa_properties['non_modified_codes'],
                                   self.aa_properties['atom_select_names_nonmod'],
                                   use_resname=True, get_index=True)[1]
                all_coords = M.atomselect('*', '*', '*', get_index=True)[0]

                counts = [int(np.sum(np.linalg.norm(all_coords - all_coords[i], axis=1)
                                     < self.cutoff)) - 1 for i in idx]

                return pd.DataFrame({'Chain': list(M.data['chain'][idx]),
                                     'Resid': list(M.data['resid'][idx]),
                                     'neighbours': counts})

            except Exception as e:
                if self.record_errors:
                    report_error_to_file('NEIGHBOURS', path, str(e), self.error_filename)
                print(f'NEIGHBOURS calculation failed: {e}')
                return pd.DataFrame(columns=['Chain', 'Resid', 'neighbours'])

Saved as ``resdy/features/NEIGHBOURS.py``, it is then used like any shipped feature::

    import resdy as RD

    M = RD.Measure(df_input=df, features_dict={'neighbours': {}, 'sasa': {}})
    M.measure_data()

``resdy/features/FEATURE.py`` is a fuller template, including the block that handles
``include_modified``.


How do I add a feature that runs an external program?
-----------------------------------------------------

When the value comes from a program outside Python, launch the program with ``run_program``
from ``resdy/features/external.py``, and not with ``subprocess`` directly. ``run_program``
waits for the program and ends it if it runs longer than its time limit, so a program that
hangs costs will only affect one measurement value and not break the entire run of measurements.
Give the constructor a ``program_timeout`` argument, so that the user can change the limit.
The feature stays in its own file, as any other.

.. code-block:: python

    import os
    import pandas as pd
    from .external import DEFAULT_PROGRAM_LIMIT, run_program


    class MYSCORE():
        '''
        A score per residue, computed by the external program ``myscore``.
        '''

        def __init__(self, include_modified=False,
                     aa_properties=None,
                     error_filename='measure_errors.txt',
                     program_timeout=DEFAULT_PROGRAM_LIMIT):
            self.include_modified = include_modified
            self.aa_properties = aa_properties
            self.error_filename = error_filename
            self.program_timeout = program_timeout

        def calculate(self, path, M=None):
            out_path = os.path.splitext(path)[0] + '_myscore.csv'

            # raises an error if the program is not installed, ends with an error code,
            # or reaches the time limit
            run_program(['myscore', '--in', path, '--out', out_path],
                        timeout=self.program_timeout)

            scores = pd.read_csv(out_path)      # columns: chain, resid, score
            os.remove(out_path)
            return pd.DataFrame({'Chain': scores['chain'],
                                 'Resid': scores['resid'],
                                 'myscore': scores['score']})

The limit is 100 seconds unless the user gives another one::

    M = RD.Measure(df_input=df, features_dict={'myscore': {'program_timeout': 300}})

The shipped features ``propka``, ``pkaani`` and ``legolas`` take ``program_timeout`` in the
same way.

Three points to keep in mind:

* Let the error of ``run_program`` leave ``calculate``, as above. ``Measure`` then leaves the
  value of that structure missing, writes a row with the reason to
  ``unmeasured_pdb_files.csv``, and goes on to the next feature.
* Keep ``program_timeout`` below the ``parallel_timeout`` of the measurement. Otherwise the
  worker is stopped first, the whole structure is lost, and the program is left running.
* Any option of ``subprocess.run`` can be given to ``run_program``, for example ``cwd=`` or
  ``stdout=``. A test of the repository fails if a feature file uses ``subprocess`` itself.

``run_program`` ends the program it launched. If that program starts programs of its own,
those are not ended with it.


How do I pass parameters to a feature?
--------------------------------------

The value of each entry of ``features_dict`` is passed to the feature's constructor as
keyword arguments, so any parameter with a default becomes user-settable::

    features_dict={'neighbours': {'cutoff': 12.0},
                   'depth': {'calculation_type': 'AtomDepth'},
                   'sasa': {}}

An empty dictionary means "use the defaults".

``include_modified``, ``aa_properties`` and ``error_filename`` are supplied by
``Measure`` and must not be listed: passing one of them raises a duplicate-argument error.
``outdir`` is supplied to ``propka`` and ``legolas``, and ``df_proteins`` to ``rmsf``, unless
you give them yourself.

.. note::
   A parameter name that does not match the constructor removes the feature from the run
   rather than stopping it. The message ``Failed to add measure feature ...`` is printed and
   the output simply has no such column, which is easy to miss in a long log. Check the names
   against the class if a column you asked for is absent.


How do I say which residues my feature can handle?
--------------------------------------------------

Three optional class attributes let a feature declare this itself, so that no central table
has to be edited when a feature is added:

``SUPPORTED_RESIDUES``
    Set of three-letter codes the feature can act on. When absent, the feature is assumed to
    work on any residue. ``Measure`` drops the feature, with a message, when the residue of
    interest is not in the set.

``RESIDUE_KWARGS``
    Constructor arguments that depend on the residue, keyed on three-letter code. They are
    applied underneath ``features_dict``, so a value the user asks for always wins.

``UNSUPPORTED_REASON``
    A string, or a dictionary keyed on three-letter code, quoted back to the user when the
    feature is dropped.

.. code-block:: python

    class NEIGHBOURS():
        SUPPORTED_RESIDUES = {'LYS', 'ARG', 'HIS'}
        RESIDUE_KWARGS = {'HIS': {'cutoff': 6.0}}
        UNSUPPORTED_REASON = 'the shell was calibrated on basic side chains'

:class:`DAS <resdy.features.DAS.DAS>` is the worked example among the shipped features: it
carries its half-sphere radii per residue and explains, residue by residue, why it cannot act
on the six it excludes.


What are the current limitations on a new feature?
--------------------------------------------------

*One column per feature.* Only the column named after the feature is merged into the output
table, and any other column of the returned dataframe is discarded without a message.
Features producing several numbers, such as melodia and frustration, are handled by special
cases inside ``Measure`` and cannot yet be reproduced by a dropped-in file.

*The folder, not an arbitrary path.* Features are discovered in ``resdy/features/`` only, so
with RESDY installed rather than run from a clone this means writing into the installed
package.

*Modified residues.* When ``include_modified=True``, the returned dataframe must also carry a
``Modified`` boolean column, or merging the result raises a :class:`KeyError`.


Why was my structure not energy minimised?
------------------------------------------

:class:`PDB <resdy.protein.PDB>` minimises a structure with OpenMM only when all of the
following hold:

* ``minimise_strucs`` selects its source: ``'AF'`` (the default) for AlphaFold models,
  ``'PDB'`` for RCSB structures, ``'ALL'`` for both. OpenMM must be installed, otherwise
  asking for minimisation raises an :class:`ImportError`.
* For an RCSB structure, curation by the patcher succeeded. A conformer whose gaps could not
  be patched is not minimised.
* Explicit waters are not kept together with an implicit solvent model. With the default
  force field (``amber14-all.xml`` and ``implicit/gbn2.xml``), ``keep_waters=True`` skips
  minimisation, since the solvent would be counted twice.
* Every residue matches a force field template. This fails for a retained ligand or ion that
  the force field does not describe (add its XML file to ``forcefield``).

A structure that is not minimised is still measured, from its unrelaxed coordinates. The
outcome for each structure (``relaxed``, ``skipped`` or ``failed``, with the reason) is
written to ``<structure>.minimisation.json`` in the curated folder, and
:meth:`gather_proteins <resdy.protein.PDB.gather_proteins>` collects these records into
``minimisation_log.csv``. Checking that table is the quickest way to see which structures
were relaxed.


How does RESDY handle biological assemblies?
--------------------------------------------

A crystal structure deposits the asymmetric unit, which may hold only part of the biological
assembly, or several copies of it. By default, :class:`PDB <resdy.protein.PDB>` replaces each
curated RCSB structure with its biological assembly, built from the BIOMT operators listed in
REMARK 350 of the downloaded file. Crystal packing operators (REMARK 290) are never used.

* *When.* The REMARK 350 records are read right after download. The assembly is built once the
  asymmetric unit has been patched, its chains renamed and its residues renumbered, and before
  energy minimisation. Every copy of a chain therefore carries the same rebuilt residues.
* *Which assembly.* A file can list several BIOMOLECULE entries, which are alternative
  assemblies or each cover part of the asymmetric unit. Only one is built: the first one
  marked as author-determined or, when there is none, the first one listed. Chains the chosen
  biomolecule does not list are left out, as in the assembly files distributed by the PDB.
* *Copies.* The copies take part in every feature calculation, so that solvent accessibility,
  pKa and Min_Dist_Other_Chain see the neighbouring chains. Rows are written only for the
  original chains, so that a residue is measured once however many copies of it the assembly
  holds. The first copy of a chain keeps its name, and later copies take names not used in the
  structure.
* *When the asymmetric unit is kept.* The structure is left as it is when the operators are
  all identities covering every chain, when none of the listed chains is in the curated file,
  when the assembly would need two-character chain names (i.e. more than about 62 chains,
  since PROPKA and Biopython read a single character), or when it would hold more atoms than
  ``max_assembly_atoms`` (no limit by default). Every chain is then reported.

The outcome for each structure is written to ``<structure>.assembly.json`` in the curated
folder. It records the biomolecule built, whether it was author-determined, the status
(``built``, ``identity``, ``none`` or ``kept``, with the reason), the chains before and after,
the chains reported, the number of atoms and the number of clashes found in the assembly.
:meth:`gather_proteins <resdy.protein.PDB.gather_proteins>` collects these records into
``assembly_log.csv``. Pass ``biological_assembly=False`` to measure the asymmetric unit
instead. AlphaFold models do not go through this step.


How are ions, ligands and other entities in the structure managed?
------------------------------------------------------------------

Structural biology techniques do more than reveal a protein’s three-dimensional structure.
At sufficiently high resolution, they can also identify the molecules associated with that
structure, including ordered water molecules, bound ions, cofactors, substrates, inhibitors
and other ligands. These components are often essential for understanding protein function,
revealing hydration networks, metal-binding sites, catalytic centres, and protein-ligand
interactions that the structure alone cannot infer.

Through the RESDY structure we have tried to keep as many customisation options open to the
user as possible for these molecules. On the default track, without any differing parameters passed, all ions,
crystallographic waters, modifications on amino acids, ligands etc are removed from the
structure. This strips it right back to the simplest possible version of the structure
which is done to allow as many features as possible to be able to calculate data on a protein
that is now the same in all areas other than coordinate space.
We recognise that this may not be desired for all users, and as such have given you the option
to keep as much or as little of the structures in while the curation of the structures is being
completed. The following flags can be utilised within the :class:`PDB <resdy.protein.PDB>` class
to customise the level of curation applied to the structures:

- 'keep_waters': This boolean parameter allows you to hold onto crystallographic waters present in
    the structure if set to True.
- 'keep_ions': This boolean parameter allows you to keep monoatomic ions in the structure. The ions
    in the list to watch out for are defined by DEFAULT_KEPT_IONS at the header of the protein.py
- 'keep_ligands': This parameter allows selection of which heteroatom groups to retain in
    the structure through a list of the 3 letter codes eg ('HEM', 'NAD'). If you would like to keep
    everything, pass 'all' to this parameter.
- 'remove_all_modifications': This boolean parameter allows you to control whether amino acids
    in the structure remain as in the full crystallographic form or modifications on the side
    chains are removed (default), this is done to allow downstream calculation of features to work
    on as many structures as possible as many programmes can't handle modified amino acids.


How are protein structures containing DNA/RNA handled?
------------------------------------------------------

Currently structures that contain DNA or RNA molecules are not possible to curate through
the RESDY software and will fail if tried to curate. This is a design choice to ensure that
protein conformers that have been gathered are realistic structures. Removing DNA/RNA from
the molecule and treating this as a conformation may not leave the structure in a realistic
conformation. Therefore, to ensure that data produced through the software is accurate,
this software will not attempt to curate these structures.

Through the removal of DNA/RNA in the structure, this may leave some protein structures floating
around that are no longer in contact. While the parts of the structure that remain are
structurally correct and will be patched accordingly, this may present errors downstream when
features are calculated on the structures. This may present as extremely large depth values
(> 100A) for example. The user should ensure to look over the data in the viewer to see the
extent of this before using for any model runs such that correct filters can be applied.


What happens to a structure that cannot be curated or measured?
---------------------------------------------------------------

RESDY does not stop for one structure. It lists the structure in a table in the output
directory, with the reason, and goes on with the others. There is one table per step.
This ensures measurements tables are produced and time spent calculating data is not
wasted.

``uncuratable_pdb_files.csv`` is written by
:meth:`PDB.gather_proteins <resdy.protein.PDB.gather_proteins>`. It has one row per reason
for which an input row could not be curated, with the columns ``Uniprot``, ``PDB`` and
``Error``. The error is the message of the step that failed, ``time limit of N s reached``,
or ``worker process ended``. In the last two cases the files that the worker wrote for that
entry during the run are removed from the ``curated`` folder, so that a file cut short is
not measured afterwards. Rows are added to this table and a new curation does not empty it.

``unmeasured_pdb_files.csv`` is written by :class:`Measure <resdy.measure.Measure>`. Its
columns are ``Uniprot_Entry``, ``PDB_Code`` (the name of the structure file, without its
extension), ``Feature`` and ``Reason``. The ``Feature`` column says what is missing:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Feature
     - Meaning
   * - ``(all)``
     - The structure has no measurements at all: its file could not be read, it reached the
       time limit (``time limit of N s reached``), or its worker ended
       (``worker process ended``). The structure has no rows in the results.
   * - ``(no residue)``
     - The structure has no residue of interest in the chains measured, so there was
       nothing to measure.
   * - the name of a feature
     - That feature raised an error on the structure, or returned an empty table. The
       structure is in the results, with a missing value in the columns of the feature.

A run started with :meth:`measure_data <resdy.measure.Measure.measure_data>` empties this
table first. At the end of the run, the number of structures and of feature values that could
not be measured is printed.


How do I limit the time one structure may take?
-----------------------------------------------

Both :class:`PDB <resdy.protein.PDB>` and :class:`Measure <resdy.measure.Measure>` take
``parallel_timeout``, in seconds. In a parallel run, a worker that spends longer than this on
one input row (curation) or on one structure file (measurement) is stopped, the structure is
listed in the table of the step (see the question above), and the run goes on.

.. code-block:: python

    pdb = RD.PDB(outdir=outdir, parallel=True, parallel_timeout=12000)   # the default
    M = RD.Measure(pdb.df, outdir=outdir, parallel=True, parallel_timeout=1800)   # the default

``parallel_timeout=None`` means no limit. The limit applies to parallel runs only: a run in
series has no limit in all cases.

A feature that launches an external program has a limit of its own, ``program_timeout``,
this ensures that if the external programme gets stuck, only the single measurement is lost
rather than measurements for the whole structure. See
`How do I add a feature that runs an external program?`_


How do I continue a measurement that was interrupted?
-----------------------------------------------------

Build the :class:`Measure <resdy.measure.Measure>` object with the same arguments as before,
and call :meth:`restart_measure_data <resdy.measure.Measure.restart_measure_data>` in place
of :meth:`measure_data <resdy.measure.Measure.measure_data>`:

.. code-block:: python

    M = RD.Measure(pdb.df, outdir=outdir, activate_log=True, parallel=True)
    M.restart_measure_data()

A ``ValueError`` is raised if the settings differ from those the measurement was started
with. The restart works by structure file. It needs the log of the measurement, which is
written only when the measurement was started with ``activate_log=True`` (the default is
False), and it reads ``unmeasured_pdb_files.csv``. Both are in the output directory:

* a structure file whose measurements are whole in the log is kept as it is;
* a structure listed in ``unmeasured_pdb_files.csv`` as ``(all)`` or ``(no residue)`` is not
  measured again;
* every other structure file is measured, and added to the log and to the table. This
  includes the files that were being measured when the run stopped.

To also measure again the structures listed as ``(all)``, for example after raising
``parallel_timeout``:

.. code-block:: python

    M = RD.Measure(pdb.df, outdir=outdir, activate_log=True, parallel=True,
                   parallel_timeout=7200)
    M.restart_measure_data(retry_failed=True)

Their rows are removed from the table, and written again if they fail again. Note that
``parallel_timeout`` is not one of the settings compared, so it can be changed between the
run and its restart.

A single feature that failed on a structure is never measured again by a restart, with or
without ``retry_failed``: the structure is whole in the log, with a missing value. To measure
it again, start a new run with ``measure_data``.

``restart_measure_data`` reads the log named ``measure_log.txt``. If the measurement was
started with another ``log_path``, call
:meth:`restart_measure <resdy.measure.Measure.restart_measure>` (or
:meth:`restart_measure_pdb_only <resdy.measure.Measure.restart_measure_pdb_only>` in PDB_only
mode) with ``log_path`` and ``retry_failed``.


Why is running RESDY in parallel mode taking more cores than set?
-----------------------------------------------------------------

Setting the number of cores to use will set the initial number or cores to use for the task
and the number of workers to use at that given time. However, due to the nature of calling
other programmes in processes in this codebase in the classes :class:`PDB <resdy.protein.PDB>`
and :class:`Measure <resdy.measure.Measure>`, these may spawn other processes at the same time
causing more cores than allocated to be used. Please be mindful when setting the number of
cores to use as this may use more computational power than you are anticipating using.
The default number of cores to use is currently set at 75% of the available cores. If
running on a large number of cores in parallel creates memory problems, please look into
using big_protein mode for featuristaion in :class:`Measure <resdy.measure.Measure>` where
large proteins are sectioned off and measurements for these are done in series after the
remaining proteins are done in parallel first.

If the memory is becoming an issue while running measurements in parallel, think about enabling
big_protein_mode. This is a specific flag to separate off large proteins (currently set to
more than 10,000 atoms) and run these proteins in series after the parallel running has finished
on all feasible proteins within this. This feature is potentially very useful if you are planning
to add in memory intensive features to the codebase. To use, simply pass 
``big_protein_mode=True`` to the initialisation of :class:`Measure <resdy.measure.Measure>`.


How much data is collected when running the RESDY codebase?
-----------------------------------------------------------

The amount of data produced varies vastly depending on the number of proteins or size of the
proteome that you are studying with this code. This will also vary at each stage within the
code. Uniprot produces minimal data. Protein will produce significant amounts of data, in the
order of tens of GBs of data. Measures will depend on the features given. Scalar quantities
such as pKa, depth or sasa will leave a relatively small output file. When including vector
features such as AEVs or ESM-2 embeddings, this will increase the file size to be around a GB.


How much memory is required to run the RESDY codebase?
------------------------------------------------------

RESDY should be able to run with whatever setup you have got up to the analysis stage. At this
point, all measurements will be read into memory and so this may constrain the proportion of
data you are able to analyse at one time. This is unlikely to become an issue unless you are
working on enormous datasets.
