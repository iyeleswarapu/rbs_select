"""
Standalone RBS Selection Algorithm

Reimplementation of RBSChooser2 in Python.
Requires:
- rbs_options.txt
- coli_genes.txt

Author: Isha Yeleswarapu
"""

from typing import Dict, Tuple, Set


# Genetic Code
CODON_TABLE = {
    'ATA':'I','ATC':'I','ATT':'I','ATG':'M',
    'ACA':'T','ACC':'T','ACG':'T','ACT':'T',
    'AAC':'N','AAT':'N','AAA':'K','AAG':'K',
    'AGC':'S','AGT':'S','AGA':'R','AGG':'R',
    'CTA':'L','CTC':'L','CTG':'L','CTT':'L',
    'CCA':'P','CCC':'P','CCG':'P','CCT':'P',
    'CAC':'H','CAT':'H','CAA':'Q','CAG':'Q',
    'CGA':'R','CGC':'R','CGG':'R','CGT':'R',
    'GTA':'V','GTC':'V','GTG':'V','GTT':'V',
    'GCA':'A','GCC':'A','GCG':'A','GCT':'A',
    'GAC':'D','GAT':'D','GAA':'E','GAG':'E',
    'GGA':'G','GGC':'G','GGG':'G','GGT':'G',
    'TCA':'S','TCC':'S','TCG':'S','TCT':'S',
    'TTC':'F','TTT':'F','TTA':'L','TTG':'L',
    'TAC':'Y','TAT':'Y','TAA':'*','TAG':'*',
    'TGC':'C','TGT':'C','TGA':'*','TGG':'W'
}


def translate_dna(seq: str) -> str:
    protein = ""
    for i in range(0, len(seq) - 2, 3):
        protein += CODON_TABLE.get(seq[i:i+3], 'X')
    return protein


# Edit Distance (Levenshtein)
def edit_distance(s1: str, s2: str) -> int:
    m, n = len(s1), len(s2)
    dp = [[0]*(n+1) for _ in range(m+1)]

    for i in range(m+1):
        dp[i][0] = i
    for j in range(n+1):
        dp[0][j] = j

    for i in range(1, m+1):
        for j in range(1, n+1):
            cost = 0 if s1[i-1] == s2[j-1] else 1
            dp[i][j] = min(
                dp[i-1][j] + 1,
                dp[i][j-1] + 1,
                dp[i-1][j-1] + cost
            )

    return dp[m][n]


# Reverse Complement
def reverse_complement(seq: str) -> str:
    complement = {'A':'T','T':'A','C':'G','G':'C'}
    return ''.join(complement.get(b, 'N') for b in reversed(seq))


# Hairpin Score (Simple Proxy)
def hairpin_score(seq: str, window: int = 6) -> int:
    count = 0
    for i in range(len(seq) - window):
        fragment = seq[i:i+window]
        rc = reverse_complement(fragment)
        if rc in seq[i+window:]:
            count += 1
    return count

# Load RBS Options
def load_rbs_options(filepath: str) -> Dict[str, str]:
    rbs_dict = {}
    with open(filepath) as f:
        for line in f:
            if line.strip():
                name, seq = line.strip().split("\t")
                rbs_dict[name] = seq
    return rbs_dict


# Load Gene CDS Sequences
def load_gene_cds(filepath: str) -> Dict[str, str]:
    gene_dict = {}
    with open(filepath) as f:
        for line in f:
            if line.strip():
                tabs = line.strip().split("\t")
                gene_name = tabs[1]
                cds = tabs[6]
                gene_dict[gene_name] = cds
    return gene_dict


# Build RBS Reference Table
def build_rbs_reference(rbs_dict, gene_dict):
    reference = {}
    for gene, rbs_seq in rbs_dict.items():
        if gene in gene_dict:
            cds = gene_dict[gene]
            first6 = translate_dna(cds[:18])
            reference[gene] = {
                "rbs": rbs_seq,
                "first6aa": first6
            }
    return reference



# RBS Selection
def choose_rbs(cds_input: str,
               reference,
               ignores: Set[str] = None,
               distance_threshold: int = 4) -> Tuple[str, str]:

    if ignores is None:
        ignores = set()

    input_first6 = translate_dna(cds_input[:18])

    best_gene = None
    lowest_hairpin = None

    for gene, data in reference.items():
        if gene in ignores:
            continue

        dist = edit_distance(input_first6, data["first6aa"])
        if dist > distance_threshold:
            continue

        junction = data["rbs"] + cds_input[:37]
        hp = hairpin_score(junction)

        if lowest_hairpin is None or hp < lowest_hairpin:
            lowest_hairpin = hp
            best_gene = gene

    if best_gene is None:
        return None, None

    return best_gene, reference[best_gene]["rbs"]



if __name__ == "__main__":

    cds_example = "ATGGTAAGAAAACAGTTGCAGAGAGTTGAATTATCACCATCGTTATATGACACAGCTTGGGTGGCTATGGTGCCGGAGCGTAGTTCTTCTCAA"

    rbs_dict = load_rbs_options("rbs_options.txt")
    gene_dict = load_gene_cds("coli_genes.txt")

    reference = build_rbs_reference(rbs_dict, gene_dict)

    selected_gene, selected_rbs = choose_rbs(cds_example, reference)

    print("Selected RBS from gene:", selected_gene)
    print("Sequence:", selected_rbs)
