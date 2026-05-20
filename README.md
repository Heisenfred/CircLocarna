# CircLocARNA

Python implementation for comparing circular RNA sequences using structure-aware alignment approaches inspired by LocARNA.

The project compares a standard sparse circular alignment with a more efficient sparse implementation and writes alignment reports and matrix differences to the `results/` folder.

![Python](https://img.shields.io/badge/python-3.10+-blue) ![ViennaRNA](https://img.shields.io/badge/requires-ViennaRNA-green)

---

## Requirements

- Python 3.10+
- ViennaRNA Python bindings
- NumPy
- tqdm

## Installation

```bash
pip install -r requirements.txt
```

## Usage

```bash
python circular_alignment.py
```

The script executes predefined example comparisons and writes results to `results/`. For each comparison, the following files are created:

- `alignment.txt`
- `alignment_efficient.txt`
- `difference.txt`

## Project Structure

| File | Description |
|------|-------------|
| `circular_alignment.py` | Main entry point |
| `RNAsequence.py` | RNA sequence and base-pair scoring |
| `locarna_circular.py` | Basic circular alignment implementation |
| `locarna_circular_sparse.py` | Sparse circular alignment implementation |
| `locarna_circular_sparse_efficient.py` | Efficient sparse implementation |
| `Locarna_Matrix_2D.py` | 2D matrix helper |
| `Locarna_Matrix_4D.py` | 4D matrix helper |
| `D_matrix.py` | Dictionary-based D matrix |
| `SequenceVisualizer.py` | Sequence display helper |

## Notes

> The script currently uses predefined test sequences inside `circular_alignment.py`.  
> To run other examples, edit the sequence strings in that file.
