from RNAsequence import RNASequence
from locarna_circular_sparse import locarna_circular_sparse
from locarna_circular_sparse_efficient import locarna_circular_sparse_efficient


def main():

    # Your sequence definitions
    seq1_name = "gal-C3_0013"
    seq_1 = RNASequence('GTGTGGGCGTTGCGTTCCGCCCAGTGGGTGCCAT')
    
    seq2_name = "gal-C6_0003"
    seq_2 = RNASequence('CTGTTCAAAAACCTGCAATTATGGCACACAGACAAGGCACAG')
        
        ####################################################################################################
    seq1_name = "hsa-ZZZ3_0127"
    seq_1 = RNASequence('TGTATCATGATAAGAGGACGCTTGTGTGATGATACCAAACCTGAAACATTTAACCAGTTGTGGACTGTTGAAGAACAG')

    seq2_name = "hsa-ZZZ3_0130"
    seq_2 = RNASequence('ATGAGATCGTCTAGTTGCAGGAAAACAAGCTTAGGGCTCCCACTGATTCTACATTATG')
    
    seq1_name = "VAL hsa-miR-17-5p"
    seq_1 = RNASequence('CAAAGUGCUUACAGUGCAGGUAG')

    seq2_name = "VAL hsa-miR-17-3p"
    seq_2 = RNASequence('ACUGCAGUGAAGGCACUUGUAG')
    
    seq1_name = "VAL hsa-miR-17-5p"
    seq_1 = RNASequence('CAAAGUGCUUACAGUGCAGGUAG')
    
    seq2_name = "Abwandlung"
    seq_2 = RNASequence('ACUGCAGUGAAGGCACUUGUAG')
    
    
    run_both_alignments_and_compare(
        "seq1_len20",
        "GAAUCUACCACUCUUGCUGG",
        "Abwandlung",
        "CUCAUGCUGGGGGUCUACCA",
    )
    
    run_both_alignments_and_compare(
        "seq2_len30",
        "AAUUUCCAUAGAUACUAAGGCUUUCACUAG",
        "Abwandlung",
        "CUUUCACUGGAACUACCAUAGAUGCUAAGG",
    )
    
    
    run_both_alignments_and_compare(
        "seq3_len40",
        "UGCGUGAAUAGGUGAGGCUUCGAUGCGGCCUAAAGCUUUU",
        "Abwandlung",
        "UAAAGCCUUUUGGGUGCAUAGGUGACGCUUCGAUGCGACC",
    )
    
    run_both_alignments_and_compare(
        "seq4_len50",
        "GGGCAUUCCCACGACCAAAUCGCCGCAACGCUAUCGGUAUCCCUCAGUGC",
        "Abwandlung",
        "CCCUCAGUGCGGGCAGACCCGCGACCAGAUCGCCGCACCACUAUGGGUAU",
    )
    
    run_both_alignments_and_compare(
        "seq5_len60",
        "UCUCGCAAGGCCGUUCGACUUGAUAUCUAUGUUCUAUACUAGGAUACGUUCAAUACGGUG",
        "Abwandlung",
        "GAAUACGUUAUCCCGCAAAGGCGUUCGACUUGAUAUCUAUGUCCUAUACUUGGAUACGCU",
    )
    
    run_both_alignments_and_compare(
        "seq6_len70",
        "AUACGGGAAUUAGAGCUCAAGAUACCACAAAGUCUUGGGUUUAAGCAUAUCAAAAAGGCGGAUUACUGAU",
        "Abwandlung",
        "GAUUACUUAAAUCGGGCAAUUAGAGCUCAAGAUACGACAAAGUCUUGGGUUUAAGCAUGUCAAAGUGGCC",
    )
    
    run_both_alignments_and_compare(
    "seq7_len80",
    "AGGUCAAUGGUUUCUGUACAGCAGGCUUGCGGUGGUUGCUUUUAGUGUUUUCGAUGAGGAUGCUAGUGAUUAGUCGGGCG",
    "Abwandlung",
    "UAGUCGGGCGAGACUAAUAGUUUCUGUAGCGCAGGCUUGCGGUGGUUGCUCUCAAUGUUCUCGAUGAGGAUGUUAGUGAU",
    )
    
    run_both_alignments_and_compare(
    "seq8_len90",
    "UUCGAAAAUACCGGCGUACACGAACGCGGUAGUCGUCCAAAGGCCCGGCUCGCCGAUCGCCCCAGCACCCACCAGCAGAUCAGCGUCCAA",
    "Abwandlung",
    "CAGCGUCCAAUUCGAAACUACCAGCGUAGCCGAACGUGGUAGUCGCCCGAAGGCCCGGGUCGCCGACCGCCACUUCACCGACCAGCAGGU",
    )
    
    run_both_alignments_and_compare(
    "seq9_len100",
    "CGUAGAAUACACCCCUAUGCGGAUACCUCCUGUCUCGUACAGCGUGUCUAGGUCUCUCAUUCGGUUCGCUGGACGCUUUUUUUCUGUCAUCAUCCCGCAG",
    "Abwandlung",
    "UAUCCCGCAGCGUACAACGCACCCCUCUGCGGAUACCUCCUGUCUCGAGCAGCGUGUCUAGGCCUCUCAGUCGGUUCGCUAGACGCUUUUUAUCAGUGAU",
    )
    
import numpy as np

from pathlib import Path
import re
import timeit

RESULTS_ROOT = Path("results")
RESULTS_ROOT.mkdir(exist_ok=True)

def _safe_filename(s: str) -> str:
    s = s.strip()
    s = re.sub(r"\s+", "_", s)
    s = re.sub(r"[^A-Za-z0-9._-]", "", s)
    return s

def _write_alignment_report(filename, header, aligner, exec_time, average_rotation_time):
    with open(filename, "w", encoding="utf-8") as f:
        f.write(f"## {header}\n\n")

        f.write("Sequence 1:\n")
        f.write(str(aligner.RNAsequence_1.sequence) + "\n\n")
        
        f.write("Sequence 2:\n")
        f.write(str(aligner.RNAsequence_2.sequence) + "\n\n")
        
        f.write("Best a_2D:\n")
        f.write(str(aligner.best_a_2D) + "\n\n")

        f.write("Best score 2D:\n")
        f.write(str(aligner.best_M_2D_score) + "\n\n")

        f.write("Best score 4D:\n")
        f.write(str(aligner.best_M_4D_score) + "\n\n")

        f.write("RNA Sequence 1:\n")
        f.write(aligner.RNAsequence_1.sequence + "\n\n")

        f.write("Rotated RNA Sequence 2:\n")
        rotated_seq = aligner.RNAsequence_2.get_nth_rotated_sequence(
            aligner.best_a_2D
        ).sequence
        f.write(rotated_seq + "\n\n")

        f.write("Alignment:\n")
        f.write(str(aligner.print_alignment()) + "\n\n")

        f.write("Execution Time:\n")
        f.write(str(exec_time) + "\n")
        
        f.write("Time per rotation:\n")
        f.write(", ".join(map(str, aligner.align_time_per_rotation)) + "\n")
        
        f.write("Average Time: \n")
        f.write(str(average_rotation_time))


def run_both_alignments_and_compare(
    seq1_name: str,
    seq1_str: str,
    seq2_name: str,
    seq2_str: str,
    results_root: Path = RESULTS_ROOT,
    verbose: bool = True,
):
    """
    Runs:
      1) locarna_circular_sparse
      2) locarna_circular_sparse_efficient
    writes 3 files into:
      results_root/<seq1>_vs_<seq2>/
        - alignment.txt
        - alignment_efficient.txt
        - difference.txt
    """

    # --- make sure root exists ---
    results_root.mkdir(parents=True, exist_ok=True)

    # --- build sequences ---
    seq_1 = RNASequence(seq1_str)
    seq_2 = RNASequence(seq2_str)

    # --- folder for this comparison ---
    base1 = _safe_filename(seq1_name)
    base2 = _safe_filename(seq2_name)
    comparison_dir = results_root / f"{base1}_vs_{base2}"
    comparison_dir.mkdir(parents=True, exist_ok=True)

    normal_file = comparison_dir / "alignment.txt"
    efficient_file = comparison_dir / "alignment_efficient.txt"
    diff_file = comparison_dir / "difference.txt"

    # ---------- normal ----------
    aligner = locarna_circular_sparse(seq_1, seq_2)
    exec_time = timeit.timeit(lambda: aligner.align(), number=1)
    aligner.backtrack_new()
    
    average_rotation_time = average_except_first(aligner.align_time_per_rotation)
    
    if verbose:
        print(aligner.print_alignment())

    _write_alignment_report(
        normal_file,
        f"Alignment for {seq1_name} vs {seq2_name}",
        aligner,
        exec_time,
        average_rotation_time
    )

    # ---------- efficient ----------
    aligner_eff = locarna_circular_sparse_efficient(seq_1, seq_2)
    exec_time_eff = timeit.timeit(lambda: aligner_eff.align(), number=1)
    aligner_eff.backtrack_new()

    average_rotation_time = average_except_first(aligner_eff.align_time_per_rotation)

    if verbose:
        print(aligner_eff.print_alignment())

    _write_alignment_report(
        efficient_file,
        f"Efficient alignment for {seq1_name} vs {seq2_name}",
        aligner_eff,
        exec_time_eff,
        average_rotation_time
    )

    # ---------- differences ----------
    diffs4D = compare_4d(aligner.best_M_4D, aligner_eff.best_M_4D)
    diffs2D = compare_matrices(aligner.best_M_2D, aligner_eff.best_M_2D)

    with open(diff_file, "w", encoding="utf-8") as f:
        f.write("Difference 4D Matrix:\n")
        for i, j, k, l, v1, v2 in diffs4D:
            f.write(f"Unterschied bei ({i},{j},{k},{l}): obj1={v1}, obj2={v2}\n")

        f.write("\nDifference 2D Matrix:\n")
        for diff in diffs2D:
            f.write(str(diff) + "\n")

    return {
        "comparison_dir": comparison_dir,
        "normal_file": normal_file,
        "efficient_file": efficient_file,
        "diff_file": diff_file,
        "exec_time": exec_time,
        "exec_time_eff": exec_time_eff,
        "diffs4D_count": len(diffs4D),
        "diffs2D_count": len(diffs2D),
        "aligner": aligner,
        "aligner_efficient": aligner_eff,
    }



def compare_4d(mat_obj1, mat_obj2, atol=0):
    """
    Vergleicht zwei Locarna_Matrix_4D–Objekte und gibt
    eine Liste von (i,j,k,l, wert1, wert2) zurück,
    wo sich wert1 und wert2 unterscheiden.
    """
    # In NumPy–Arrays umwandeln
    a = np.array(mat_obj1.matrix)
    b = np.array(mat_obj2.matrix)
    
    # Falls es Fließkommazahlen sind, isclose verwenden:
    if atol > 0:
        diff_mask = ~np.isclose(a, b, atol=atol)
    else:
        diff_mask = (a != b)
    
    # Alle Indizes finden, an denen diff_mask True ist
    diffs = np.argwhere(diff_mask)
    
    # Ergebnis aufbereiten: (i,j,k,l, a[i,j,k,l], b[i,j,k,l])
    result = []
    for idx in diffs:
        i, j, k, l = idx
        result.append((i, j, k, l, a[i, j, k, l], b[i, j, k, l]))
    return result


def compare_matrices(matrix1, matrix2):
    differences = []
    
    # Check dimensions
    if matrix1.n != matrix2.n or matrix1.m != matrix2.m:
        differences.append(
            f"Different dimensions: matrix1 is {matrix1.n}x{matrix1.m}, matrix2 is {matrix2.n}x{matrix2.m}")
        return differences  # Optional: skip element comparison if sizes differ
    
    # Compare element by element
    for j in range(matrix1.m):
        for l in range(matrix1.n):
            val1 = matrix1.get_element(l, j)
            val2 = matrix2.get_element(l, j)
            if val1 != val2:
                differences.append(f"Difference at position (l={l}, j={j}): {val1} != {val2}")
    
    return differences

def average_except_first(values):
    return sum(values[1:]) / len(values[1:])


def compare_dicts(dict1, dict2):
    differences = {
        "only_in_dict1": {},
        "only_in_dict2": {},
        "different_values": {}
    }
    
    # Keys nur in dict1
    for key in dict1.keys() - dict2.keys():
        differences["only_in_dict1"][key] = dict1[key]
    
    # Keys nur in dict2
    for key in dict2.keys() - dict1.keys():
        differences["only_in_dict2"][key] = dict2[key]
    
    # Keys in beiden, aber unterschiedliche Werte
    for key in dict1.keys() & dict2.keys():
        if dict1[key] != dict2[key]:
            differences["different_values"][key] = {
                "dict1": dict1[key],
                "dict2": dict2[key]
            }
    
    return differences


if __name__ == "__main__":
    main()



