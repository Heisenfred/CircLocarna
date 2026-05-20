# CircLocARNA

Python implementation for comparing circular RNA sequences using structure-aware alignment approaches inspired by LocARNA.

The project compares a standard sparse circular alignment implementation with a more efficient sparse implementation and writes alignment reports and matrix differences to the `results/` folder.

## Requirements

- Python 3.10+
- ViennaRNA Python bindings
- NumPy
- tqdm

Install dependencies:

```bash
pip install -r requirements.txt

Usage
Run the main script:
python circular_alignment.py

The script starts from circular_alignment.py and executes predefined example comparisons.
The results are written to:
results/

For each comparison, the program creates files such as:
alignment.txt
alignment_efficient.txt
difference.txt

Project Structure:
circular_alignment.py                    Main entry point
RNAsequence.py                           RNA sequence and base-pair scoring
locarna_circular.py                      Basic circular alignment implementation
locarna_circular_sparse.py               Sparse circular alignment implementation
locarna_circular_sparse_efficient.py     Efficient sparse implementation
Locarna_Matrix_2D.py                     2D matrix helper
Locarna_Matrix_4D.py                     4D matrix helper
D_matrix.py                              Dictionary-based D matrix
SequenceVisualizer.py                    Sequence display helper


Notes
The script currently contains predefined test sequences inside circular_alignment.py.

To run other examples, edit the sequence strings in that file.
