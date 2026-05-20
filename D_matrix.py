class D_Matrix:
	def __init__(self):
		# Dictionary speichert Tupel: (i, j, k, l, rotation_state) -> value
		self.data = {}
		
	def print_dictionatry(self):
		print(self.data)
	
	def check_if_in_d(self, i, j, k, l, rotation_state):
		if (i, j, k, l, rotation_state) in self.data:
			return True
		else:
			return False
	
	def set_element(self, i, j, k, l, rotation_state, value):
		"""Speichert einen Wert mit Rotationszustand"""
		if self.check_if_in_d(i, j, k, l, rotation_state):
			return
		else:
			roundet_value = round(value, 6)
			self.data[(i, j, k, l, rotation_state)] = roundet_value
		
	def update_D_with_rotation(self, a, m):
		"""
		Überführt alle Paarungsparameter in die nächste Rotation
		:param a: rotationsparameter
		:param m: länge der sequenz RNA_2
		"""
		new_entries = {}
		for (i, j, k, l, r_state), value in self.data.items():
			if r_state == a - 1 and (k - 1) > 1:
				new_key = (i, j, k - 1, l - 1, a)
				new_entries[new_key] = value
		self.data.update(new_entries)
			
	def get_element(self, i, j, k, l, rotation_state):
		"""Holt einen Wert mit Rotationszustand"""
		return self.data.get((i, j, k, l, rotation_state), float('-inf'))
	
	def get_best_rotation(self, i, j, k, l):
		"""Findet den besten Wert über alle Rotationszustände"""
		best_value = float('-inf')
		best_rotation = None
		
		for key, value in self.data.items():
			if key[:4] == (i, j, k, l) and value > best_value:
				best_value = value
				best_rotation = key[4]  # Der Rotationszustand
		
		return best_value, best_rotation