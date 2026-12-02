import os
import copy
from collections import defaultdict
import pandas as pd
import biobox as bb
import numpy as np
from .error_reporting import report_error_to_file


class DEPTH():
    '''
    Depth values for structures.
    '''

    def __init__(self, calculation_type = 'ResidDepth',
                 include_modified=False,
                 aa_properties = {'non_modified_codes': ['LYS', 'LYSN'],
                                'modified_codes': ['LYE', 'KCX'],
                                'atom_select_names_nonmod': ['NZ'],
                                'atom_select_names_modified': ['NZ', 'N07']},
                 error_filename = 'measure_errors.txt'):
        '''
        Initialise the Depth class, include any global variables that are required from measures in
        here.

        :param calculation_type: Determines the calculation type for depth used. Options are:

            - AtomDepth - Depth of the NZ atom of the lysine in the structure
            - ResidDepth - Depth of the overall lysine in the structure (Default)
        :type calculation_type: str
        :param include_modified: Toggle to include residues which have been modified within the
            featurisation
        :type include_modified: bool
        :param aa_properties: Properties of the amino acid of interest to investigate modification
            sites for. Defaults to lysine for carbamylation. Properties are the 3 letter codes for
            non modified ('non_modified_codes') and modified ('modified_codes') and the atom names
            for non modified ('atom_select_names_nonmod') and modified
            ('atom_select_names_modified')
        :type aa_properties: dict
        :param error_filename: Name of the text file passed through from overall measures to write
            any errors from calculating features out to.
        :type error_filename: str
        '''

        try:
            from Bio.PDB import PDBParser, NeighborSearch
            from Bio.PDB.ResidueDepth import min_dist, get_surface, residue_depth

            self.PDBParser = PDBParser
            self.NeighborSearch = NeighborSearch
            self.min_dist = min_dist
            self.get_surface = get_surface
            self.residue_depth = residue_depth

        except ImportError as e:
            raise ImportError(f'>> Packages required for depth calculations (biopython/msms) are '
                            f'not available, depth will be removed from features to calculate. '
                            f'Error: {str(e)}') from e

        self.calculation_type = calculation_type
        self.include_modified = include_modified
        self.aa_properties = aa_properties
        self.error_filename = error_filename
        if self.error_filename != 'no_record':
            self.record_errors = True
        else: 
            self.record_errors = False


    def chains_in_contact(self, struc, cutoff=6.8):
        '''
        Return lists of chains which are in contact, as series of lists which are the chains
        that form one singular body.

        :param struc:
        :type struc:
        :param cutoff: max distance in angstroms between any 2 atoms of 2 chains to consider
            the two chains part of the same body.
        :type cutoff: float
        '''

        atoms = [a for a in struc.get_atoms()]
        ns = self.NeighborSearch(atoms)

        group_reps = {chain.id: chain.id for chain in struc}

        def find_group_representative(chain_id):
            '''
            Follow links between chains until it reaches itself, includes
            path compression from quicker finding.
            '''
            while group_reps[chain_id] != chain_id:
                group_reps[chain_id] = group_reps[group_reps[chain_id]]
                chain_id = group_reps[chain_id]
            return chain_id

        def merge_groups(chain_id_a, chain_id_b):
            '''
            Check if reps differ, if so attach one under the other.
            '''
            rep_a = find_group_representative(chain_id_a)
            rep_b = find_group_representative(chain_id_b)
            if rep_a != rep_b:
                group_reps[rep_b] = rep_a

        for atom_one, atom_two in ns.search_all(cutoff, level='A'):
            chain_one = atom_one.get_parent().get_parent().id
            chain_two = atom_two.get_parent().get_parent().id
            # if statement below ignores the contacts within a chain
            if chain_one != chain_two:
                merge_groups(chain_one, chain_two)

        bodies = defaultdict(list)
        for chain_id in group_reps:
            bodies[find_group_representative(chain_id)].append(chain_id)

        return list(bodies.values())


    def calculate(self, path, M=None):
        '''
        Calculate the depth of the lysine from the surface of the protein within the overall protein
        structure.

        .. rubric:: Method

        Identify all NZ atoms within the protein structure through biobox. Use the PDBparser from
        biopython to calculate the surface of the protein. Loop over the identified positions of all
        of the NZ atoms and use the residue_depth function contained in biopython to extract the
        minimum distances from the surface for each of the lysines.

        :param path: The path of the pdb file that the depth of the lysines are being calculated
            for.
        :type path: str
        :param M: The structure of ``path`` already loaded with its heteroatoms, which saves
            reading the file again. It is read from ``path`` when None.
        :type M: biobox.Molecule, None
        :returns:
            Dataframe with information on chain, residue number and depth output. Outline::

                Chain   Resid   depth
                x       x       x
        :rtype: pandas.DataFrame
        '''
        try:
            if M is None:
                M = bb.Molecule()
                M.import_pdb(path, include_hetatm=True)

            if self.include_modified:
                idx_anchor = M.atomselect('*',
                                      (self.aa_properties['non_modified_codes'] +
                                       self.aa_properties['modified_codes']),
                                      self.aa_properties['atom_select_names_modified'],
                                      use_resname=True, get_index=True)[1]
                # due to wider selection criteria, possible to get more than 1 hit per
                # residue of interest, remove duplicates
                key_res_chain = zip(list(M.data['resid'].values[idx_anchor]),
                                    list(M.data['chain'].values[idx_anchor]))
                pairs_seen, keep_pos = set(), []
                for pair, pos in zip(key_res_chain, range(len(idx_anchor))):
                    if pair not in pairs_seen:
                        pairs_seen.add(pair)
                        keep_pos.append(pos)
                idx_anchor = idx_anchor[keep_pos]

            else:
                idx_anchor = M.atomselect('*',
                                      self.aa_properties['non_modified_codes'],
                                      self.aa_properties['atom_select_names_nonmod'],
                                      use_resname=True, get_index=True)[1]

            res_intrst_nums = list(M.data['resid'][idx_anchor])
            list_chains = list(M.data['chain'][idx_anchor])
            list_anchors = list(M.data['name'].values[idx_anchor])
            list_modified = list(a in self.aa_properties['modified_codes'] for
                                 a in list(M.data['resname'][idx_anchor]))

        except Exception as e:
            if self.record_errors:
                report_error_to_file('Depth 1', path, str(e), self.error_filename)
            raise Exception(f'>> DEPTH error: could not find NZ atoms '
                            f'within atomic structure - {e}')

        try:
            parser = self.PDBParser()
            structure = parser.get_structure('structure', path)

            bodies = self.chains_in_contact(structure[0], cutoff=6.8)
            surface_of_chain = {}
            for body in bodies:
                tmp_model = copy.deepcopy(structure[0])
                for chain in list(tmp_model):
                    if chain.id not in body:
                        tmp_model.detach_child(chain.id)
                tmp_surface = self.get_surface(tmp_model)
                for chain in body:
                    surface_of_chain[chain] = tmp_surface

        except Exception as e:
            if self.record_errors:
                report_error_to_file('Depth 2', path, str(e), self.error_filename)
            raise Exception(f'>> DEPTH error: could not get biopython structure - {e}')

        depth_results = []
        for i, idx in enumerate(idx_anchor):
            mychain = ''
            myres = ''
            try:
                mychain = structure[0][list_chains[i]]
                myres = mychain[int(res_intrst_nums[i])]
                surface = surface_of_chain[list_chains[i]]
                match self.calculation_type:
                    case 'ResidDepth':
                        # average atom depth for all heavy atoms in residue of interest
                        rd = self.residue_depth(myres, surface)
                    case 'AtomDepth' | _:
                        # NZ atom depth
                        rd = self.min_dist(M.coordinates[0][idx], surface)
                depth_results.append(rd)

            except Exception as e:
                depth_results.append(np.nan)
                if self.record_errors:
                    report_error_to_file('Depth 3', path, str(e), self.error_filename)
                print(f'>> Failed to obtain depth for resid at position: Chain: {mychain}, '
                      f'Resid Num: {myres}; Setting to NaN; error: {str(e)}')


        df_depth = pd.DataFrame(columns=['Chain', 'Resid', 'Anchor', 'depth'])

        try:
            df_depth['Chain'] = list_chains
            df_depth['Resid'] = res_intrst_nums
            df_depth['Anchor'] = list_anchors
            df_depth['depth'] = depth_results
            if self.include_modified:
                df_depth['Modified'] = list_modified

        except Exception as e:
            if self.record_errors:
                report_error_to_file('Depth 4', path, str(e), self.error_filename)
            print(f'Depth Calculation: 4 - Failed to create datafame to '
                  f'append to the overall dataframe: {e}')

        return df_depth

if __name__ == '__main__':
    depth = DEPTH(calculation_type='ResidDepth', include_modified=True)
    print(depth.calculate(path=f'demo{os.sep}curated{os.sep}1A6M-alt1A.pdb'))
