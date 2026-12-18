# -*- coding: utf-8 -*-
"""
DNA Translation and Six Frame ORF Explorer
Project 3 - Introduction to Bioinformatics

The code is written in the same simple style as the lab sections:
- reading a FASTA file line by line          (section 2)
- find_orfs: ATG start codon + stop codons   (lab 2)
- Complement / Reverse / Translation_Table   (section 4)
"""

# The standard genetic code: every codon (3 bases) -> one amino acid.
# "*" means a stop codon. Same table as section 4.
CODON_TABLE = {
    "TTT": "F", "CTT": "L", "ATT": "I", "GTT": "V",
    "TTC": "F", "CTC": "L", "ATC": "I", "GTC": "V",
    "TTA": "L", "CTA": "L", "ATA": "I", "GTA": "V",
    "TTG": "L", "CTG": "L", "ATG": "M", "GTG": "V",
    "TCT": "S", "CCT": "P", "ACT": "T", "GCT": "A",
    "TCC": "S", "CCC": "P", "ACC": "T", "GCC": "A",
    "TCA": "S", "CCA": "P", "ACA": "T", "GCA": "A",
    "TCG": "S", "CCG": "P", "ACG": "T", "GCG": "A",
    "TAT": "Y", "CAT": "H", "AAT": "N", "GAT": "D",
    "TAC": "Y", "CAC": "H", "AAC": "N", "GAC": "D",
    "TAA": "*", "CAA": "Q", "AAA": "K", "GAA": "E",
    "TAG": "*", "CAG": "Q", "AAG": "K", "GAG": "E",
    "TGT": "C", "CGT": "R", "AGT": "S", "GGT": "G",
    "TGC": "C", "CGC": "R", "AGC": "S", "GGC": "G",
    "TGA": "*", "CGA": "R", "AGA": "R", "GGA": "G",
    "TGG": "W", "CGG": "R", "AGG": "R", "GGG": "G",
}

START_CODON = "ATG"
STOP_CODONS = ["TAA", "TAG", "TGA"]


def read_fasta(filename):
    """Read a FASTA file and return a list of [id, sequence] pairs.

    Same idea as section 2: a line that starts with ">" is the header,
    the lines after it are the sequence.
    """
    records = []
    name = ""
    seq = ""
    infile = open(filename)
    for line in infile:
        line = line.strip()
        if line == "":
            continue
        if line[0] == ">":
            if name != "":
                records.append([name, seq])
            name = line[1:].split()[0]   # first word after ">" is the id
            seq = ""
        else:
            seq = seq + line.upper().replace(" ", "")
    infile.close()
    if name != "":
        records.append([name, seq])
    return records


def complement(seq):
    """A<->T and C<->G, using a dictionary like section 4."""
    dic = {"G": "C", "C": "G", "A": "T", "T": "A", "N": "N"}
    result = ""
    for base in seq:
        result = result + dic.get(base, base)
    return result


def reverse(seq):
    result = ""
    for base in seq:
        result = base + result
    return result


def reverse_complement(seq):
    """Reverse the sequence, then complement it (section 4)."""
    return complement(reverse(seq))


def translate(seq):
    """Translate DNA to protein, codon by codon (3 bases at a time).

    A codon that is not in the table (for example it contains N)
    becomes "X" = unknown amino acid.
    """
    protein = ""
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        protein = protein + CODON_TABLE.get(codon, "X")
    return protein


def find_orfs_one_strand(dna, strand, min_length):
    """Find every ORF on ONE strand, in its 3 reading frames.

    An ORF starts with ATG and ends at the first stop codon
    (TAA, TAG or TGA) in the same frame. This is the lab 2 idea,
    extended to report the frame and the positions.

    Returns a list of dictionaries, one per ORF. Positions here are
    on the strand that was searched (0-based start, end exclusive).
    """
    orfs = []
    for frame in range(3):                       # frames 0, 1, 2
        for i in range(frame, len(dna) - 2, 3):  # step 3 = codon by codon
            if dna[i:i + 3] == START_CODON:
                # look for the first stop codon in the same frame
                for j in range(i + 3, len(dna) - 2, 3):
                    if dna[j:j + 3] in STOP_CODONS:
                        orf_dna = dna[i:j + 3]
                        if len(orf_dna) >= min_length:
                            orfs.append({
                                "strand": strand,
                                "frame": frame + 1,      # show 1, 2, 3
                                "start": i,              # 0-based
                                "end": j + 3,            # exclusive
                                "dna": orf_dna,
                                "protein": translate(orf_dna)[:-1],  # drop "*"
                            })
                        break   # first stop ends this ORF, move to next ATG
    return orfs


def find_all_orfs(dna, min_length=30):
    """Search all SIX reading frames: 3 forward + 3 on the reverse strand.

    The reverse strand is searched by taking the reverse complement,
    then the positions are converted back to the original sequence,
    so every position we report is on the original (forward) sequence.
    Positions in the result are 1-based, like biologists write them.
    """
    dna = dna.upper()
    all_orfs = []

    # forward strand (+)
    for orf in find_orfs_one_strand(dna, "+", min_length):
        orf["start"] = orf["start"] + 1   # 0-based -> 1-based
        # end is already the 1-based position of the last base
        all_orfs.append(orf)

    # reverse strand (-): search the reverse complement
    rc = reverse_complement(dna)
    for orf in find_orfs_one_strand(rc, "-", min_length):
        # convert positions back to the original sequence
        start = len(dna) - orf["end"] + 1
        end = len(dna) - orf["start"]
        orf["start"] = start
        orf["end"] = end
        all_orfs.append(orf)

    # longest ORF first
    all_orfs.sort(key=lambda orf: len(orf["dna"]), reverse=True)
    return all_orfs
