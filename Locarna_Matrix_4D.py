import numpy as np

class Locarna_Matrix_4D:
    def __init__(self, n, m):
        self.n = n
        self.m = m
        self.matrix = self.create_zero_matrix(n, m)
    
    def get_element(self, i, j, k, l):
        return self.matrix[i][j][k][l]
    
    def set_element(self, i, j, k, l, value):
        self.matrix[i][j][k][l] = value
        
    def print_matrix(self):
        print(np.array(self.matrix))
    
    def create_zero_matrix(self, n, m):
        return [[[[0 for _ in range(self.m)] for _ in range(self.m)] for _ in range(self.n)] for _ in range(self.n)]
    
    def find_highest_score_4d(self):
        return max(
            max(
                max(
                    max(row4) for row4 in row3
                ) for row3 in row2
            ) for row2 in self.matrix
        )
    
    def reset_matrix(self):
        self.matrix = self.create_zero_matrix(self.n, self.m)
    
    def manipulate_matrix(self, dimension):
        # 1) convert to NumPy array for easy axis manipulation
        arr = np.array(self.matrix)

        # 2) drop the 0-th slice along `dimension` → shifts everything
        arr = np.delete(arr, 0, axis=dimension)

        # 3) reset the new first slice (index 0) to all zeros
        indexer = [slice(None)] * arr.ndim
        indexer[dimension] = 0
        arr[tuple(indexer)] = 0

        # 4) build a zero-slice to append at the end
        new_shape = list(arr.shape)
        new_shape[dimension] = 1
        zeros_layer = np.zeros(new_shape, dtype=arr.dtype)

        #    and append it so the overall shape stays (n,n,m,m)
        arr = np.concatenate([arr, zeros_layer], axis=dimension)

        # 5) write back to your Python nested-list representation
        self.matrix = arr.tolist()

    
    def manipulate_matrix_old(self, dimension):
        # Konvertieren der Liste in ein NumPy-Array
        arr = np.array(self.matrix)
        
        # Entfernen der 0-ten Ebene der angegebenen Dimension
        arr = np.delete(arr, 0, axis=dimension)
        
        # Erstellen einer neuen Ebene mit Nullen
        new_shape = list(arr.shape)
        new_shape[dimension] = 1
        zeros_layer = np.zeros(new_shape, dtype=arr.dtype)
        
        # Anhängen der neuen Ebene
        arr = np.concatenate([arr, zeros_layer], axis=dimension)
        
        self.matrix = arr.tolist()
        
    def reset_matrix(self):
        """Set every single entry in the existing 4D structure to zero."""
        for i in range(self.n):
            for j in range(self.n):
                for k in range(self.m):
                    for l in range(self.m):
                        self.matrix[i][j][k][l] = 0
    
    def zero_first_or_third_dim(self):
        arr = np.array(self.matrix)
        
        # Dimension 0 (erste Dimension, i=0) auf 0 setzen
        arr[1, :, :, :] = 0
        
        # Dimension 2 (dritte Dimension, k=0) auf 0 setzen
        arr[:, :, 1, :] = 0
        
        # zurück in deine Python-Liste
        self.matrix = arr.tolist()
