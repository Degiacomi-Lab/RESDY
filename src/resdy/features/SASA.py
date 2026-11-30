import os
import pandas as pd
import numpy as np
import biobox as bb
from .error_reporting import report_error_to_file


class SASA():
    '''
    Solvent accessible surface area (SASA) values for structures.
    '''

    def __init__(self,
                 include_modified = False,
                 aa_properties = {'non_modified_codes': ['LYS', 'LYSN'],
                                  'modified_codes': ['LYE', 'KCX'],
                                  'atom_select_names_nonmod': ['NZ'],
                                  'atom_select_names_modified': ['NZ', 'N07']},
                  error_filename = 'measure_errors.txt',
                  probe=1.4, n_sphere_point=960, threshold=0):
        '''
        Initialise the SASA class, include any global variables that are required from measures in
        here.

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
        :param probe: Radius of the solvent probe, in Angstrom. 1.4 A is the usual value for
            water.
        :type probe: float
        :param n_sphere_point: Number of points placed on the sphere around each atom. The area
            is resolved in steps of 1/n_sphere_point of each atom's sphere.
        :type n_sphere_point: int
        :param threshold: Fraction of an atom's points that have to be exposed for its area to
            be counted, between 0 and 1. 0 counts every exposed point.
        :type threshold: float
        '''
        if not probe > 0:
            raise ValueError(f'SASA probe must be positive, got {probe}')
        if int(n_sphere_point) < 1:
            raise ValueError(f'SASA n_sphere_point must be at least 1, got {n_sphere_point}')
        if not 0 <= threshold <= 1:
            raise ValueError(f'SASA threshold must be between 0 and 1, got {threshold}')
        self.probe = float(probe)
        self.n_sphere_point = int(n_sphere_point)
        self.threshold = float(threshold)
        self.include_modified = include_modified
        self.aa_properties = aa_properties
        self.error_filename = error_filename
        if self.error_filename != 'no_record':
            self.record_errors = True
        else:
            self.record_errors = False


    def calculate(self, path, M=None):
        '''
        Calculate the solvent accessible surface area of the side chain of each residue of
        interest, i.e. of all its atoms except N, CA, C and O.

        .. rubric:: Method

        - Cut out the atoms around the anchor atom of the residue (NZ for lysine), within a
          radius of 15 A or, if larger, of the side chain's extent from the anchor plus twice
          the largest atomic radius and twice the probe radius. Every atom that can occlude a
          point of the side chain lies inside that radius.
        - Compute the area of the side chain atoms with the Shrake-Rupley algorithm of
          ``bb.sasa()``, with the probe radius, number of sphere points and threshold given at
          construction.

        :param path: The path of the pdb file that SASA is being calculated for.
        :type path: str
        :param M: The structure of ``path`` already loaded with its heteroatoms, which saves
            reading the file again. It is read from ``path`` when None.
        :type M: biobox.Molecule, None
        :returns:
            Dataframe with information on chain, residue number and sasa output. Outline::

                Chain   Resid   sasa
                x       x       x
        :rtype: pandas.DataFrame
        '''

        try:
            if M is None:
                M = bb.Molecule()
                M.import_pdb(path, include_hetatm=True)

            if self.include_modified:
                res_intrst_coords, res_intrst_idx = M.atomselect('*',
                                                   (self.aa_properties['non_modified_codes'] + self.aa_properties['modified_codes']),
                                                   self.aa_properties['atom_select_names_modified'],
                                                   use_resname=True, get_index=True)

                # due to wider selection criteria, possible to get more than
                # 1 hit per residue of interest, remove duplicates
                key_res_chain = zip(list(M.data['resid'].values[res_intrst_idx]),
                                    list(M.data['chain'].values[res_intrst_idx]))
                pairs_seen, keep_pos = set(), []
                for pair, pos in zip(key_res_chain, range(len(res_intrst_idx))):
                    if pair not in pairs_seen:
                        pairs_seen.add(pair)
                        keep_pos.append(pos)
                res_intrst_idx = res_intrst_idx[keep_pos]
                res_intrst_coords = res_intrst_coords[keep_pos]

            else:
                res_intrst_coords, res_intrst_idx = M.atomselect('*',
                                                   self.aa_properties['non_modified_codes'],
                                                   self.aa_properties['atom_select_names_nonmod'],
                                                   use_resname=True, get_index=True)

            list_of_resid = list(M.data['resid'].values[res_intrst_idx])
            list_of_chains = list(M.data['chain'].values[res_intrst_idx])
            list_of_anchors = list(M.data['name'].values[res_intrst_idx])
            list_of_sasa = []
            list_modified = list(a in self.aa_properties['modified_codes'] for
                                 a in list(M.data['resname'].values[res_intrst_idx]))

            all_coords, all_idx = M.atomselect('*','*','*', get_index=True)
            max_radius = float(M.data['radius'].max())

        except Exception as e:
            if self.record_errors:
                report_error_to_file('SASA 1', path, str(e), self.error_filename)
            print(f'SASA Calculation: 1 - Failed to extract lysine information '
                  f'from pdb file, error: {e}')
            return pd.DataFrame(columns=["Chain", "Resid", "sasa"])

        for j, res_intrst_coord in enumerate(res_intrst_coords):

            coords_euc_dists = np.linalg.norm(all_coords - res_intrst_coord, axis=1)

            try:
                # the cut-out has to hold every atom that can occlude a point of the side
                # chain: such an atom lies within r_i + r_j + 2*probe of a side chain atom
                in_residue = ((M.data['chain'].values == list_of_chains[j]) &
                              (M.data['resid'].values == list_of_resid[j]) &
                              ~np.isin(M.data['name'].values, ['CA', 'C', 'N', 'O']))
                extent = float(coords_euc_dists[in_residue].max()) if in_residue.any() else 0.0
                radius = max(15.0, extent + 2 * max_radius + 2 * self.probe)
                list_close_points = np.where(coords_euc_dists < radius)[0]

                S = M.get_subset(indices=list_close_points)
                S.atomignore('*', '*', ['CX', 'OQ1', 'OQ2'])
                chain = list_of_chains[j]
                resid = list_of_resid[j]

                non_backbone_res_atoms = [an for an in list(S.data.loc[(S.data['chain'] == chain) &
                                                                (S.data['resid'] == resid), 'name'])
                                            if an not in ['CA', 'C', 'N', 'O']]
                pts_2, indx_2 = S.atomselect(chain, [resid], non_backbone_res_atoms,
                                                            use_resname=False, get_index=True)

                x = bb.sasa(S, indices=indx_2, probe=self.probe,
                            n_sphere_point=self.n_sphere_point,
                            threshold=self.threshold)
                list_of_sasa.append(x[0])

            except Exception as e:
                print(f'SASA Calculation: 2 - Error obtaining SASA at index value '
                      f'{str(j)} with error: {e}')
                list_of_sasa.append(None)
                if self.record_errors:
                    report_error_to_file('SASA 2', path,
                                         f'Error obtaining SASA at index value {str(j)} with error: {e}',
                                         self.error_filename)
                continue

        try:
            df_sasa = pd.DataFrame({'Chain': list_of_chains,
                                'Resid': list_of_resid,
                                'Anchor': list_of_anchors,
                                'sasa': list_of_sasa})
            if self.include_modified:
                df_sasa['Modified'] = list_modified

        except Exception as e:
            if self.record_errors:
                report_error_to_file('SASA 3', path, str(e), self.error_filename)
            print(f'SASA Calculation: 3 - Failed to write extracted sasa information '
                  f'to dataframe, error: {e}')
            return pd.DataFrame(columns=['Chain', 'Resid', 'Anchor', 'sasa'])

        return df_sasa


if __name__ == '__main__':
    sasa = SASA(include_modified=True)
    print(sasa.calculate(path=f'demo{os.sep}curated{os.sep}1A6M-alt1A.pdb'))
