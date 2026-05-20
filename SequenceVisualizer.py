class SequenceVisualizer:
    @staticmethod
    def display_sequences(A, B, i, j, k, l):
        """
            Zeigt die Sequenzen A und B mit markierten Positionen i, j, k und l an.

            Parameter:
            A (list of str): Sequenz A
            B (list of str): Sequenz B
            i (int): Erster Index in Sequenz A
            j (int): Zweiter Index in Sequenz A
            k (int): Erster Index in Sequenz B
            l (int): Zweiter Index in Sequenz B
            """
        # Bestimmen der maximalen Länge für die Formatierung
        max_length = max(A.length, B.length)
        
        # Erstellen einer Liste der Indizes für die Ausgabe
        indices = list(range(1, max_length + 1))
        
        # Formatierte Ausgabe der Indizes
        index_line = 'Pos:    ' + ' '.join(f"{idx:2}" for idx in indices)
        
        # Formatierte Ausgabe der Sequenz A
        seq_A_line = 'Seq A:  ' + ' '.join(f" {base}" if idx != i and idx != j else f"[{base}]"
                                           for idx, base in enumerate(A, start=1))
        # Ergänzen mit Leerzeichen, falls A kürzer ist
        seq_A_line += '   ' * (max_length - len(A))
        
        # Formatierte Ausgabe der Sequenz B
        seq_B_line = 'Seq B:  ' + ' '.join(f" {base}" if idx != k and idx != l else f"[{base}]"
                                           for idx, base in enumerate(B, start=1))
        # Ergänzen mit Leerzeichen, falls B kürzer ist
        seq_B_line += '   ' * (max_length - len(B))
        
        # Ausgabe
        print(index_line)
        print(seq_A_line)
        print(seq_B_line)
        print("/n")