"""
Codon translation, NCBI genetic code tables, BLOSUM62 scoring, and exact triplet back-translation engine.
"""
from __future__ import annotations

from typing import Dict, FrozenSet, List, Optional, Tuple

# NCBI Genetic Code Table 1 (Standard / Viral)
STANDARD_GENETIC_CODE: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

_TABLE_OVERRIDES: Dict[int, Dict[str, str]] = {
    1: {},
    2: {"ATA": "M", "AGA": "*", "AGG": "*", "TGA": "W"},
    3: {"CTT": "T", "CTC": "T", "CTA": "T", "CTG": "T", "ATA": "M", "TGA": "W"},
    4: {"TGA": "W"},
    5: {"ATA": "M", "AGA": "S", "AGG": "S", "TGA": "W"},
    6: {"TAA": "Q", "TAG": "Q"},
    9: {"AAA": "N", "AGA": "S", "AGG": "S", "TGA": "W"},
    10: {"TGA": "C"},
    11: {},
    12: {"CTG": "S"},
    13: {"ATA": "M", "AGA": "G", "AGG": "G", "TGA": "W"},
    14: {"AAA": "N", "AGA": "S", "AGG": "S", "TAA": "Y", "TGA": "W"},
    15: {"TAG": "Q"},
    16: {"TAG": "L"},
    21: {"ATA": "M", "AAA": "N", "AGA": "S", "AGG": "S", "TGA": "W"},
    22: {"TCA": "*", "TAG": "L"},
    23: {"TTA": "*"},
    24: {"AGA": "S", "AGG": "K", "TGA": "W"},
    25: {"TGA": "G"},
    26: {"CTG": "A"},
    27: {"TAA": "Q", "TAG": "Q", "TGA": "W"},
    28: {"TAA": "Q", "TAG": "Q", "TGA": "W"},
    29: {"TAA": "Y", "TAG": "Y"},
    30: {"TAA": "E", "TAG": "E"},
    31: {"TAA": "E", "TAG": "E", "TGA": "W"},
    32: {"TAG": "W"},
    33: {"AGA": "S", "AGG": "K", "TAA": "Y", "TGA": "W"},
}

STOP_CODONS_BY_TABLE: Dict[int, FrozenSet[str]] = {
    1: frozenset({"TAA", "TAG", "TGA"}),
    2: frozenset({"AGA", "AGG", "TAA", "TAG"}),
    3: frozenset({"TAA", "TAG"}),
    4: frozenset({"TAA", "TAG"}),
    5: frozenset({"TAA", "TAG"}),
    6: frozenset({"TGA"}),
    9: frozenset({"TAA", "TAG"}),
    10: frozenset({"TAA", "TAG"}),
    11: frozenset({"TAA", "TAG", "TGA"}),
    12: frozenset({"TAA", "TAG", "TGA"}),
    13: frozenset({"TAA", "TAG"}),
    14: frozenset({"TAG"}),
    15: frozenset({"TAA", "TGA"}),
    16: frozenset({"TAA", "TGA"}),
    21: frozenset({"TAA", "TAG"}),
    22: frozenset({"TAA", "TCA", "TGA"}),
    23: frozenset({"TAA", "TAG", "TGA", "TTA"}),
    24: frozenset({"TAA", "TAG"}),
    25: frozenset({"TAA", "TAG"}),
    26: frozenset({"TAA", "TAG", "TGA"}),
    27: frozenset({"TGA"}),
    28: frozenset({"TAA", "TAG", "TGA"}),
    29: frozenset({"TGA"}),
    30: frozenset({"TGA"}),
    31: frozenset({"TAA", "TAG"}),
    32: frozenset({"TAA", "TGA"}),
    33: frozenset({"TAG"}),
}


def _build_genetic_code_tables() -> Tuple[Dict[int, Dict[str, str]], Dict[int, Dict[str, str]]]:
    tables: Dict[int, Dict[str, str]] = {}
    four_folds: Dict[int, Dict[str, str]] = {}
    bases = ("A", "C", "G", "T")
    prefixes = [b0 + b1 for b0 in bases for b1 in bases]
    for tid, overrides in _TABLE_OVERRIDES.items():
        tbl = dict(STANDARD_GENETIC_CODE)
        tbl.update(overrides)
        tables[tid] = tbl
        ff: Dict[str, str] = {}
        for p in prefixes:
            aas = {tbl[p + b2] for b2 in bases}
            if len(aas) == 1:
                aa = next(iter(aas))
                if aa != "*":
                    ff[p] = aa
        four_folds[tid] = ff
    return tables, four_folds


GENETIC_CODE_TABLES, FOUR_FOLD_BY_TABLE = _build_genetic_code_tables()
# Backwards-compatible alias for Table 1 4-fold degenerate prefixes
FOUR_FOLD_DEGENERATE: Dict[str, str] = FOUR_FOLD_BY_TABLE[1]

# IUPAC nucleotide expansions
IUPAC_EXPANSIONS: Dict[str, set[str]] = {
    "A": {"A"}, "C": {"C"}, "G": {"G"}, "T": {"T"}, "U": {"T"},
    "R": {"A", "G"}, "Y": {"C", "T"}, "S": {"G", "C"}, "W": {"A", "T"},
    "K": {"G", "T"}, "M": {"A", "C"}, "B": {"C", "G", "T"}, "D": {"A", "G", "T"},
    "H": {"A", "C", "T"}, "V": {"A", "C", "G"}, "N": {"A", "C", "G", "T"},
}

_COMPLEMENT_TRANS = str.maketrans(
    "ACGTURYSWKMBDHVNacgturyswkmbdhvn-",
    "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn-",
)


def reverse_complement(seq: str, preserve_u: bool = False) -> str:
    """Returns the IUPAC-preserving reverse complement of a nucleotide sequence (preserving '-' gaps)."""
    res = seq.translate(_COMPLEMENT_TRANS)[::-1]
    if preserve_u and ("U" in seq or "u" in seq):
        res = res.replace("T", "U").replace("t", "u")
    return res

# Standard BLOSUM62 scoring matrix for 20 canonical amino acids
_BLOSUM62_ORDER = "ARNDCQEGHILKMFPSTWYV"
_BLOSUM62_ROWS: Dict[str, Tuple[int, ...]] = {
    "A": ( 4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0),
    "R": (-1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3),
    "N": (-2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3),
    "D": (-2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3),
    "C": ( 0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1),
    "Q": (-1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2),
    "E": (-1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2),
    "G": ( 0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3),
    "H": (-2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3),
    "I": (-1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3),
    "L": (-1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1),
    "K": (-1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2),
    "M": (-1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1),
    "F": (-2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1),
    "P": (-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2),
    "S": ( 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2),
    "T": ( 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0),
    "W": (-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3),
    "Y": (-2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1),
    "V": ( 0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4),
}

BLOSUM62: Dict[str, Dict[str, int]] = {
    aa1: {aa2: row[j] for j, aa2 in enumerate(_BLOSUM62_ORDER)}
    for aa1, row in _BLOSUM62_ROWS.items()
}


def blosum62_score(aa1: str, aa2: str) -> int:
    """Returns BLOSUM62 substitution score between two amino acids (handles X/*)."""
    if aa1 == "*" and aa2 == "*":
        return 6
    if aa1 == "*" or aa2 == "*":
        return -8
    row = BLOSUM62.get(aa1)
    if row is not None and aa2 in row:
        return row[aa2]
    return -1


def get_genetic_code_table(table: int = 1) -> Dict[str, str]:
    """Returns the 64-codon translation dictionary for the requested NCBI table ID."""
    if table not in GENETIC_CODE_TABLES:
        supported = ", ".join(str(k) for k in sorted(GENETIC_CODE_TABLES))
        raise ValueError(f"Unsupported NCBI genetic code table: {table}. Supported IDs: {supported}")
    return GENETIC_CODE_TABLES[table]


def get_stop_codons(table: int = 1) -> FrozenSet[str]:
    """Returns the stop codon set for the requested NCBI genetic code table ID."""
    if table not in STOP_CODONS_BY_TABLE:
        supported = ", ".join(str(k) for k in sorted(STOP_CODONS_BY_TABLE))
        raise ValueError(f"Unsupported NCBI genetic code table: {table}. Supported IDs: {supported}")
    return STOP_CODONS_BY_TABLE[table]


def is_stop_codon(codon: str, table: int = 1, allow_ambiguous: bool = True) -> bool:
    """
    Returns True if `codon` unambiguously encodes a stop codon in NCBI genetic code `table`.
    When allow_ambiguous=True, IUPAC codons whose expansions are all stop codons (e.g., TAR in table 1)
    return True, while NNN/TAN return False.
    """
    stops = get_stop_codons(table)
    c = codon.upper().replace("U", "T")
    if len(c) != 3:
        return False
    if c in stops:
        return True
    if not allow_ambiguous:
        return False

    b0 = IUPAC_EXPANSIONS.get(c[0])
    b1 = IUPAC_EXPANSIONS.get(c[1])
    b2 = IUPAC_EXPANSIONS.get(c[2])
    if b0 is None or b1 is None or b2 is None:
        return False
    if len(b0) * len(b1) * len(b2) > 4:
        return False
    for x in b0:
        for y in b1:
            for z in b2:
                if (x + y + z) not in stops:
                    return False
    return True


def translate_codon(codon: str, table: int = 1, stop_symbol: str = "*") -> str:
    """Translates a single 3-nt codon into an amino acid with NCBI table and IUPAC support."""
    code_map = get_genetic_code_table(table)
    four_fold = FOUR_FOLD_BY_TABLE[table]

    codon = codon.upper().replace("U", "T")
    if len(codon) != 3:
        return "X"

    # Fast path: exact table match
    if codon in code_map:
        res = code_map[codon]
        return stop_symbol if res == "*" else res

    # 4-fold degenerate prefix check (e.g. CTN -> L in table 1, T in table 3)
    prefix = codon[:2]
    if prefix in four_fold and codon[2] in IUPAC_EXPANSIONS:
        return four_fold[prefix]

    # Expand ambiguous bases
    bases0 = IUPAC_EXPANSIONS.get(codon[0])
    bases1 = IUPAC_EXPANSIONS.get(codon[1])
    bases2 = IUPAC_EXPANSIONS.get(codon[2])
    if bases0 is None or bases1 is None or bases2 is None:
        return "X"

    possible_aas = set()
    for b0 in bases0:
        for b1 in bases1:
            for b2 in bases2:
                c = b0 + b1 + b2
                aa = code_map.get(c, "X")
                possible_aas.add(stop_symbol if aa == "*" else aa)

    if len(possible_aas) == 1:
        return next(iter(possible_aas))
    return "X"


def translate_dna(
    dna: str,
    table: int = 1,
    stop_symbol: str = "*",
    allow_partial: bool = True
) -> str:
    """
    Translates a nucleotide sequence in reading frame 0.
    Returns amino acid sequence string.
    """
    get_genetic_code_table(table)
    dna = dna.upper().replace("U", "T").replace(" ", "").replace("\n", "")
    n_triplets = len(dna) // 3
    aa_list = []
    for i in range(n_triplets):
        codon = dna[i * 3:(i + 1) * 3]
        aa_list.append(translate_codon(codon, table=table, stop_symbol=stop_symbol))

    if allow_partial and len(dna) % 3 != 0:
        # Trailing 1 or 2 bases
        aa_list.append("X")

    return "".join(aa_list)


def back_translate_codons(
    aligned_protein: str,
    original_dna: str,
    prefix_nt: str = "",
    suffix_nt: str = ""
) -> str:
    """
    Back-translates an aligned protein sequence into an aligned nucleotide sequence
    using the exact original nucleotide sequence.

    Guarantees that replacing '-' with '' yields original_dna.
    """
    aligned_protein = aligned_protein.strip()
    original_dna = original_dna.strip()

    dna_idx = 0
    dna_len = len(original_dna)
    aligned_nt_parts: List[str] = []

    for aa in aligned_protein:
        if aa == "-":
            aligned_nt_parts.append("---")
        else:
            # Consume 3 nucleotides from original_dna
            if dna_idx + 3 <= dna_len:
                codon = original_dna[dna_idx:dna_idx + 3]
                aligned_nt_parts.append(codon)
                dna_idx += 3
            elif dna_idx < dna_len:
                # Partial codon at the end
                rem = original_dna[dna_idx:]
                aligned_nt_parts.append(rem + "-" * (3 - len(rem)))
                dna_idx = dna_len
            else:
                # Protein had more residues than original DNA (should not happen in valid mapping)
                aligned_nt_parts.append("---")

    result = "".join(aligned_nt_parts)

    # If there are any remaining unconsumed nucleotides (e.g. from an out-of-frame partial suffix)
    if dna_idx < dna_len:
        result += original_dna[dna_idx:]

    return result


def align_codons_with_gaps(
    protein_msa: Dict[str, str],
    dna_sequences: Dict[str, str],
    frameshift_indels: Optional[Dict[str, List[Tuple[int, str]]]] = None
) -> Tuple[Dict[str, str], int]:
    """
    Converts a protein multiple sequence alignment into a codon-aligned nucleotide MSA.

    Ensures all aligned nucleotide sequences have identical length and that
    ungapped sequences perfectly match the input DNA.
    """
    aligned_dna: Dict[str, str] = {}
    max_len = 0

    for seq_id, prot_aln in protein_msa.items():
        raw_dna = dna_sequences.get(seq_id, "")
        if not raw_dna:
            # Sequence has no nucleotides for this block (e.g., gene missing/truncated)
            aln_dna = "---" * len(prot_aln)
        else:
            aln_dna = back_translate_codons(prot_aln, raw_dna)

        aligned_dna[seq_id] = aln_dna
        if len(aln_dna) > max_len:
            max_len = len(aln_dna)

    # Pad any sequences if trailing gaps differed due to partial codons
    for seq_id in aligned_dna:
        if len(aligned_dna[seq_id]) < max_len:
            aligned_dna[seq_id] += "-" * (max_len - len(aligned_dna[seq_id]))

    return aligned_dna, max_len
