import numpy as np

class Locarna_Matrix_2D:
    def __init__(self, n, m):
        self.n = n
        self.m = m
        self.matrix = self.create_zero_matrix(n, m)
    
    def create_zero_matrix(self, m, n):
        return [[0 for _ in range(m)] for _ in range(n)]
    
    
    """
    Highest Score muss von unten gefunden werden, damit die gesamte Lokale Gemeinsamkeit abgedeckt wird, deshalb >=
    """
    def find_highest_score(self):
    
        max_score = float("-inf")
        max_position = (-1, -1)  # Initialisiere Position mit ungültigen Werten
        
        for l, row in enumerate(self.matrix):
            for j, score in enumerate(row):
                if score >= max_score:
                    max_score = score
                    max_position = (l, j)  # Speichere Position des höchsten Scores
        
        return max_score, max_position
    
    def set_edges_to_zero(self):
        # Setze alle Elemente in der ersten Zeile (x=0) auf 0
        for col in range(self.n):  # Spalten durchlaufen
            self.matrix[0][col] = 0
        
        # Setze alle Elemente in der ersten Spalte (y=0) auf 0
        for row in range(self.m):  # Zeilen durchlaufen
            self.matrix[row][0] = 0
    
    
    def manipulate_matrix(self):
        # Entfernt die erste Zeile der Matrix, fügt 0-Zeile unten dran
        row = self.matrix.pop(0)
        new_row = [0] * len(self.matrix[0])
        self.matrix.append(new_row)
        return row
    
    def get_element(self, l, j):
        return self.matrix[j][l]
    
    def print_matrix(self):
        np.set_printoptions(linewidth=200)
        print(np.array(self.matrix))
        
    def set_element(self, l, j, value):
        self.matrix[j][l] = value
    
    
