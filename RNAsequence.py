from collections import defaultdict

import RNA
import math
import numpy as np

class RNASequence:
    def __init__(self, sequence=None, length=None, pstar=0.05):
        if sequence:
            self.sequence = sequence
            self.length = len(sequence)
        elif length:
            self.sequence = RNA.random_string(length, "ACGU")
            self.length = length
        else:
            raise ValueError("Either sequence or length must be provided")
        self._base_pair_list = None
        self._base_pair_set = None
        self._base_pairs_by_i = None
        self.pstar = pstar
        self.STRUCTURE_WEIGHT = 200
    
    def get_sequence_element(self, i):
        return self.sequence[i - 1]
        
    def get_nth_rotated_sequence(self, rotation_index):
        """
        Gibt die n-te rotierte Sequenz zurück.

        :param rotation_index: Index der Rotation (0 bis Länge der Originalsequenz - 1)
        :return: Rotierte Sequenz
        """
        if rotation_index < 0 or rotation_index >= len(self.sequence):
            raise ValueError("Rotation index must be between 0 and the length of the sequence - 1")
        
        double_seq = self.sequence * 2
        
        rotated_seq = double_seq[rotation_index:rotation_index + self.length]
        return RNASequence(rotated_seq)
    
    
    def pair_base_score_old(self, i, j):

        N = len(self.sequence)
        # Erstelle ein fold_compound Objekt und berechne die MFE-Struktur
        md = RNA.md(circ=1)
        fc = RNA.fold_compound(self.sequence, md)
        ss, mfe = fc.mfe()
        
        # Reskaliere die Parameter basierend auf der MFE
        fc.exp_params_rescale(mfe)
        
        # Führe die Partitionierungsfunktion-Berechnung durch
        pp, dG = fc.pf()
        
        # Überprüfen, ob die Indizes innerhalb des Bereichs liegen
   
        
        # Setze den Schwellenwert für das Paaring (z.B. 0.01)
        #p_star = 0.000001
        
        bpp = fc.bpp()
        
        # Berechne die Wahrscheinlichkeit für ein zufälliges Paaring
        N = len(self.sequence)
        p_0 = 1 / (2 * N)
        
        # Extrahiere die Basenpaar-Wahrscheinlichkeiten
        p = bpp[i][j]
        if p >= self.pstar:
            raw_psi_ij = math.log(p / p_0) / math.log(1 / p_0)
            psi_ij = self.STRUCTURE_WEIGHT * raw_psi_ij
        else:
            psi_ij = float("-inf")
        return psi_ij
        
    
    @property
    def base_pair_set(self):
        if not hasattr(self, "_bp_set"):
            self._bp_set = set(self.get_base_pairs())
        return self._bp_set
    
    # Return base pairs grouped by the 5'-end index i
    @property
    def base_pairs_by_i(self):
        if not hasattr(self, "_bp_by_i"):
            self._bp_by_i = self.get_base_pairs(group_by_i=True)
        return self._bp_by_i
    
    # Return max j for each i
    @property
    def max_j_by_i(self):
        return {i: max(js) for i, js in self.base_pairs_by_i.items()}
    
    def get_base_pairs(self, group_by_i=False):
        scores = self.pair_base_score_matrix  # uses precomputed values
        base_pairs = [] if not group_by_i else defaultdict(list)
        for (i, j), score in scores.items():
            if score != float('-inf'):
                if group_by_i:
                    base_pairs[i].append(j)
                else:
                    base_pairs.append((i, j))
        return base_pairs
    
    @property
    def pair_base_score_matrix(self):
        if not hasattr(self, "_pair_base_score_matrix"):
            self._pair_base_score_matrix = self._compute_all_pair_base_scores()
        return self._pair_base_score_matrix
    
    def _compute_all_pair_base_scores(self):
        md = RNA.md(circ=1)
        fc = RNA.fold_compound(self.sequence, md)
        ss, mfe = fc.mfe()
        fc.exp_params_rescale(mfe)
        pp, dG = fc.pf()
        bpp = fc.bpp()
        
        N = self.length
        p_0 = 1 / (2 * N)
        scores = {}
        
        for i in range(1, N + 1):
            for j in range(i + 1, N + 1):
                p = bpp[i][j]
                if p >= self.pstar:
                    raw_psi_ij = math.log(p / p_0) / math.log(1 / p_0)
                    psi_ij = self.STRUCTURE_WEIGHT * raw_psi_ij
                    scores[(i, j)] = round(psi_ij, 3)
                else:
                    scores[(i, j)] = float("-inf")
        return scores
    
    def pair_base_score(self, i, j):
        # Prefer using the precomputed version if available
        if hasattr(self, "_pair_base_score_matrix"):
            return self._pair_base_score_matrix.get((i, j), float("-inf"))
        else:
            return self._compute_all_pair_base_scores().get((i, j), float("-inf"))
    
    def get_rotated_pair_score(self, i_rot, j_rot, rotation):
        """
        Get the pair score at (i_rot, j_rot) in a rotated version of the sequence.
        """
        m = self.length
        i_orig = (i_rot + rotation) % m
        j_orig = (j_rot + rotation) % m
        
        # Add 1 because pair_base_score_matrix is 1-based
        i_orig = i_orig + 1
        j_orig = j_orig + 1
        
        # Ensure i < j for lookup
        if i_orig > j_orig:
            i_orig, j_orig = j_orig, i_orig
        
        return self.pair_base_score_matrix.get((i_orig, j_orig), float("-inf"))
