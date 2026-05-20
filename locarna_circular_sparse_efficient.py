from Locarna_Matrix_2D import Locarna_Matrix_2D
from Locarna_Matrix_4D import Locarna_Matrix_4D
from RNAsequence import RNASequence
from SequenceVisualizer import SequenceVisualizer
from D_matrix import D_Matrix
import copy
import time
from tqdm import tqdm
from collections import defaultdict


class locarna_circular_sparse_efficient:
	def __init__(self, seq1: RNASequence, seq2: RNASequence, min_loop_length=3, gap_score=-50):
		
		self.RNAsequence_1 = seq1
		self.RNAsequence_2 = seq2
		
		self.n = self.RNAsequence_1.length
		self.m = self.RNAsequence_2.length
		
		self.sequence_visualiser = SequenceVisualizer
		
		self.min_loop_length = min_loop_length
		self.gap_score = gap_score
		self.M_matrix_2d = Locarna_Matrix_2D(self.n + 1, self.m + 1)
		self.M_matrix_4d = Locarna_Matrix_4D(self.n + 1, self.m + 1)
		
		# self.D_matrix_4D = Locarna_Matrix_4D(self.n + 1, self.m + 1)
		
		self.D_matrix = D_Matrix()
		
		self.align_time_per_rotation = []
		
		self.best_M_2D_score = float("-inf")
		self.best_M_4D_score = float("-inf")
		
		self.aligned_sequence_1 = ""
		self.aligned_sequence_2 = ""
		
		self.alignment = []
		self.structure = []
		self.extra_gaps = []
	
	def alignment_score(self, x, y):
		if x == y:
			return 50
		else:
			return 0
	
	def align(self):
		for r in tqdm(range(0, self.m - 1), desc="Rotation steps"):
			start = time.perf_counter()
			if r >= 1:
				self.D_matrix.update_D_with_rotation(r, self.m)
				self.M_matrix_4d.zero_first_or_third_dim()
			
			rna_rotation = self.RNAsequence_2.get_nth_rotated_sequence(r)
			P2 = rna_rotation.base_pair_set
			
			js_by_i = self.RNAsequence_1.base_pairs_by_i
			ls_by_k = rna_rotation.base_pairs_by_i
			
			valid_ks = sorted({x for k, l in P2 for x in (k, l)}, reverse=True)
		
			
			
			for i in sorted(js_by_i.keys(), reverse=True):
				if i <= 1:
					continue
				j_list = js_by_i[i]
				if not j_list:
					continue
				j_max = max(j_list)
				"""
				for k in valid_ks:
					if k < 1:
						continue
				"""
				for k in sorted(ls_by_k.keys(), reverse=True):
					if k <= 1:
						continue
					l_list = ls_by_k[k]
					if not l_list:
						continue
					l_max = max(l_list)
					if r == 18:
						print()
						
					for j in range (i + 1, j_max + 1):
						if i == j:
							continue

						# nach erster rotation nur noch neue base
						if r == 0:
							l_start = k + 1
							l_end = l_max + 1
						else:
							if (k, self.m) in P2 and r > 0: # and k == min(ls_by_k.keys()):
								l_start = k + 1
								l_end = self.m + 1
							else:
								continue
							
						for l in range(l_start, l_end):
							if k == l:
								continue

							"""
							if i==15 and j == 19 and k == 12 and l == 17 and r == 0:
								print()
							self.sequence_visualiser.display_sequences(self.RNAsequence_1.sequence,
							                                           rna_rotation.sequence, i, j, k, l)
							"""
							

							candidates = [self.M_matrix_4d.get_element(i, j - 1, k, l - 1) + self.alignment_score(
								self.RNAsequence_1.get_sequence_element(j), rna_rotation.get_sequence_element(l)),
							              self.M_matrix_4d.get_element(i, j, k, l - 1) + self.gap_score,
							              self.M_matrix_4d.get_element(i, j - 1, k, l) + self.gap_score]
							o = self.M_matrix_4d.get_element(i, j, k, l - 1)

							
							struct_score = float('-inf')
							for j_prime in range(i+1, j-1):
								for l_prime in range(k+1, l-1):
									if self.D_matrix.check_if_in_d(j_prime, j, l_prime, l, r):
										M = self.M_matrix_4d.get_element(i, j_prime - 1, k, l_prime - 1)
										D = self.D_matrix.get_element(j_prime, j, l_prime, l, r)
										score = M + D
										struct_score = max(struct_score, score)
							
							if struct_score != float('-inf'):
								candidates.append(struct_score)
						
							folding_RNA1 = self.RNAsequence_1.pair_base_score(i, j)
							folding_RNA2 = rna_rotation.pair_base_score(k, l)
							if folding_RNA1 != float('-inf') and folding_RNA2 != float('-inf'):
								M_before = self.M_matrix_4d.get_element(i, j - 1, k, l - 1)
								d_value = M_before + folding_RNA1 + folding_RNA2
								self.D_matrix.set_element(i, j, k, l, r, d_value)
							
							max_score = max(candidates)
							self.M_matrix_4d.set_element(i, j, k, l, max_score)
			
			for l in range(1, self.m + 1):
				for j in range(1, self.n + 1):
				
					candidates_2D = [0, self.M_matrix_2d.get_element(j - 1, l - 1) + self.alignment_score(
						self.RNAsequence_1.get_sequence_element(j), rna_rotation.get_sequence_element(l)),
					                 self.M_matrix_2d.get_element(j, l - 1) + self.gap_score,
					                 self.M_matrix_2d.get_element(j - 1, l) + self.gap_score]
					
					struct_score_2D = float("-inf")
					for j_prime in range(j):
						for l_prime in range(l):
							if self.D_matrix.check_if_in_d(j_prime, j, l_prime, l, r):
								score_M = self.M_matrix_2d.get_element(j_prime - 1, l_prime - 1)
								score_D = self.D_matrix.get_element(j_prime, j, l_prime, l, r)
								score = score_M + score_D
								struct_score_2D = max(struct_score_2D, score)

					if struct_score_2D != float('-inf'):
						candidates_2D.append(struct_score_2D)
					
					max_score = max(candidates_2D)
					
					self.M_matrix_2d.set_element(j, l, max_score)
			end = time.perf_counter()
			
			self.align_time_per_rotation.append(end - start)
			
			if self.M_matrix_2d.find_highest_score()[0] > self.best_M_2D_score:
				self.best_M_2D_score, (self.row, self.column) = self.M_matrix_2d.find_highest_score()
				self.best_M_2D = copy.deepcopy(self.M_matrix_2d)
				self.best_M_4D = copy.deepcopy(self.M_matrix_4d)
				self.best_a_2D = r
			
			if self.M_matrix_4d.find_highest_score_4d() > self.best_M_4D_score:
				self.best_M_4D_score = self.M_matrix_4d.find_highest_score_4d()

			self.M_matrix_4d.manipulate_matrix(2)
			self.M_matrix_4d.manipulate_matrix(3)
			
			self.best_rotated_sequence = self.RNAsequence_2.get_nth_rotated_sequence(self.best_a_2D)
	
	def backtrack_new(self):
		
		RNA_seq_max = self.RNAsequence_2.get_nth_rotated_sequence(self.best_a_2D)
		
		j, l = self.column, self.row
		self.start_j, self.start_l = self.column, self.row
		
		while self.best_M_2D.get_element(j, l) != 0 and j > 0 and l > 0:
			current_score = self.best_M_2D.get_element(j, l)
			
			if current_score == self.best_M_2D.get_element(j - 1, l - 1) + self.alignment_score(
					self.RNAsequence_1.get_sequence_element(j), self.best_rotated_sequence.get_sequence_element(l)):
				self.aligned_sequence_1 = self.RNAsequence_1.get_sequence_element(j) + self.aligned_sequence_1
				self.aligned_sequence_2 = self.best_rotated_sequence.get_sequence_element(l) + self.aligned_sequence_2
				j, l = j - 1, l - 1
			
			elif current_score == self.best_M_2D.get_element(j, l - 1) + self.gap_score:
				self.aligned_sequence_1 = "-" + self.aligned_sequence_1
				self.aligned_sequence_2 = self.best_rotated_sequence.get_sequence_element(l) + self.aligned_sequence_2
				l -= 1
			
			elif current_score == self.best_M_2D.get_element(j - 1, l) + self.gap_score:
				self.aligned_sequence_1 = self.RNAsequence_1.get_sequence_element(j) + self.aligned_sequence_1
				self.aligned_sequence_2 = "-" + self.aligned_sequence_2
				j -= 1
			
			else:
				struct_found = False
				for j_prime in range(j):
					for l_prime in range(l):
						if self.D_matrix.check_if_in_d(j_prime, j, l_prime, l, self.best_a_2D):
							d_score = self.D_matrix.get_element(j_prime, j, l_prime, l, self.best_a_2D)
							if current_score == self.best_M_2D.get_element(j_prime - 1, l_prime - 1) + d_score:
								self.structure.append((j_prime, j, l_prime, l))
								# Speichere die Struktur
								
								# 1. Process the CLOSING pair (j, l)
								self.aligned_sequence_1 = self.RNAsequence_1.get_sequence_element(
									j) + self.aligned_sequence_1
								self.aligned_sequence_2 = self.best_rotated_sequence.get_sequence_element(
									l) + self.aligned_sequence_2
								
								# 2. Recursively backtrack the INSIDE of the loop (from j-1, l-1 down to j_prime, l_prime)
								self.backtrack_4D_old(j_prime, j - 1, l_prime, l - 1)
								
								# 3. Process the OPENING pair (j_prime, l_prime)
								self.aligned_sequence_1 = self.RNAsequence_1.get_sequence_element(
									j_prime) + self.aligned_sequence_1
								self.aligned_sequence_2 = self.best_rotated_sequence.get_sequence_element(
									l_prime) + self.aligned_sequence_2
								
								j, l = j_prime - 1, l_prime - 1
								struct_found = True
								break
					if struct_found:
						break
		self.start_j = j + 1
		self.start_l = l + 1
		print()
	
	def backtrack_4D_old(self, i, j, k, l):
		
		while j > i and l > k:
			current_score = self.best_M_4D.get_element(i, j, k, l)
			if current_score == self.best_M_4D.get_element(i, j - 1, k, l - 1) + self.alignment_score(
					self.RNAsequence_1.get_sequence_element(j), self.best_rotated_sequence.get_sequence_element(l)):
				self.aligned_sequence_1 = self.RNAsequence_1.get_sequence_element(j) + self.aligned_sequence_1
				self.aligned_sequence_2 = self.best_rotated_sequence.get_sequence_element(l) + self.aligned_sequence_2
				j, l = j - 1, l - 1
			
			elif current_score == self.best_M_4D.get_element(i, j, k, l - 1) + self.gap_score:
				self.aligned_sequence_1 = "-" + self.aligned_sequence_1
				self.aligned_sequence_2 = self.best_rotated_sequence.get_sequence_element(l) + self.aligned_sequence_2
				l -= 1
			
			elif current_score == self.best_M_4D.get_element(i, j - 1, k, l) + self.gap_score:
				self.aligned_sequence_1 = self.RNAsequence_1.get_sequence_element(j) + self.aligned_sequence_1
				self.aligned_sequence_2 = "-" + self.aligned_sequence_2
				j -= 1
			
			else:
				struct_found = False
				for j_prime in range(i, j):
					for l_prime in range(k, l):
						if self.D_matrix.check_if_in_d(j_prime, j, l_prime, l, self.best_a_2D):
							d_score = self.D_matrix.get_element(j_prime, j, l_prime, l, self.best_a_2D)
							if current_score == self.best_M_4D.get_element(i, j_prime - 1, k, l_prime - 1) + d_score:
								self.structure.append((j_prime, j, l_prime, l))  # Speichere die Struktur
								
								# 1. Process the CLOSING pair (j, l)
								self.aligned_sequence_1 = self.RNAsequence_1.get_sequence_element(
									j) + self.aligned_sequence_1
								self.aligned_sequence_2 = self.best_rotated_sequence.get_sequence_element(
									l) + self.aligned_sequence_2
								
								# 2. Recursively backtrack the INSIDE of the loop (from j-1, l-1 down to j_prime, l_prime)
								self.backtrack_4D_old(j_prime, j - 1, l_prime, l - 1)
								
								# 3. Process the OPENING pair (j_prime, l_prime)
								self.aligned_sequence_1 = self.RNAsequence_1.get_sequence_element(
									j_prime) + self.aligned_sequence_1
								self.aligned_sequence_2 = self.best_rotated_sequence.get_sequence_element(
									l_prime) + self.aligned_sequence_2
								
								j, l = j_prime - 1, l_prime - 1
								struct_found = True
								break
					if struct_found:
						break
		while j > i:
			self.aligned_sequence_1 = self.RNAsequence_1.get_sequence_element(j) + self.aligned_sequence_1
			self.aligned_sequence_2 = "-" + self.aligned_sequence_2
			j -= 1
		while l > k:
			self.aligned_sequence_1 = "-" + self.aligned_sequence_1
			self.aligned_sequence_2 = self.best_rotated_sequence.get_sequence_element(l) + self.aligned_sequence_2
			l -= 1
	
	def generate_consensus_structure(self):
		"""
		Generates the consensus structure string using the results from backtracking.
		"""
		map_seq1 = {}
		map_seq2 = {}
		
		# CORRECTED LOGIC:
		# Initialize the original index counter with the START of the local alignment.
		original_idx1 = self.start_j
		original_idx2 = self.start_l
		
		# The column index ALWAYS starts at 0 for the final alignment string.
		for col_index in range(len(self.aligned_sequence_1)):
			# Map for sequence 1
			if self.aligned_sequence_1[col_index] != '-':
				# Create the map: Original Base Position -> Alignment Column
				map_seq1[original_idx1] = col_index
				original_idx1 += 1  # Move to the next base in the original sequence
			
			# Map for sequence 2
			if self.aligned_sequence_2[col_index] != '-':
				map_seq2[original_idx2] = col_index
				original_idx2 += 1
		
		# The rest of the logic for placing parentheses is the same and now works correctly.
		ss_cons = ['.'] * len(self.aligned_sequence_1)
		for (j_prime, j, l_prime, l) in self.structure:
			if j_prime in map_seq1 and j in map_seq1:
				col_open = map_seq1[j_prime]
				col_close = map_seq1[j]
				ss_cons[col_open] = '('
				ss_cons[col_close] = ')'
		
		return "".join(ss_cons)
	
	def print_alignment(self, seq1_name="Seq1", seq2_name="Seq2", line_width=80):
		"""
		Returns the final alignment in a formatted, wrapped block as a string.

		Args:
			seq1_name (str): Name for the first sequence.
			seq2_name (str): Name for the second sequence.
			line_width (int): The number of characters per alignment line.

		Returns:
			str: The formatted alignment.
		"""
		aln1 = self.aligned_sequence_1
		aln2 = self.aligned_sequence_2
		ss_cons = self.generate_consensus_structure()
		start_pos1 = self.start_j
		start_pos2 = self.start_l
		
		lines = []
		# Header
		lines.append("\n--- LocARNA-style Alignment ---")
		lines.append(f"Alignment Length: {len(aln1)}")
		lines.append("-" * (line_width + 15))
		
		pos1 = start_pos1
		pos2 = start_pos2
		
		# Walk through in blocks
		for i in range(0, len(aln1), line_width):
			chunk_end = i + line_width
			chunk1 = aln1[i:chunk_end]
			chunk2 = aln2[i:chunk_end]
			chunk_ss = ss_cons[i:chunk_end]
			
			label1 = f"{seq1_name}: {pos1:<5}"
			label2 = f"{seq2_name}: {pos2:<5}"
			label_ss = "Structure:"
			max_label_len = max(len(label1), len(label2), len(label_ss))
			
			lines.append(f"{label1:<{max_label_len}} {chunk1}")
			lines.append(f"{label2:<{max_label_len}} {chunk2}")
			lines.append(f"{label_ss:<{max_label_len}} {chunk_ss}")
			lines.append("")  # blank line
			
			pos1 += len(chunk1) - chunk1.count('-')
			pos2 += len(chunk2) - chunk2.count('-')
		
		lines.append("-" * (line_width + 15))
		
		return "\n".join(lines)
	
	