# DNA Translation and Six Frame ORF Explorer

**Course:** Introduction to Bioinformatics
**Project:** 3 - DNA Translation and Six Frame ORF Explorer (Lab 2: DNA to Protein and Open Reading Frames)
**Team:** Tarek Mohamed - Abdelfatah Alazaly - Abdelrahman Sabahi - Magdy Nowar - Mohammed Saber - Mostafa El Gedawy

## Team roles

| Member | Part |
|---|---|
| Tarek Mohamed | `find_all_orfs` (the six frames) + `main.py` menu, integration and demo |
| Abdelfatah Alazaly | `read_fasta` + the sample data in `data/sample.fasta` |
| Abdelrahman Sabahi | The codon table + `translate` |
| Magdy Nowar | `complement`, `reverse`, `reverse_complement` (the reverse strand) |
| Mohammed Saber | `find_orfs_one_strand` (start codon, stop codons, reading frames) |
| Mostafa El Gedawy | Tests in `tests/test_orf.py` + checking the CSV / protein FASTA output |

## The idea in one line

The program reads DNA sequences from a FASTA file, searches all **six
reading frames** (3 on the forward strand + 3 on the reverse strand)
for **open reading frames (ORFs)** - a start codon `ATG` followed by
codons until a stop codon `TAA`, `TAG` or `TGA` - translates each ORF
to its protein, and saves the results as a CSV table and a protein
FASTA file.

## How to run

```bash
python main.py
```

Then choose from the menu:

1. **Translate a DNA sequence** - type a sequence and a frame (1, 2 or 3),
   see the codons and the protein.
2. **Find ORFs in a FASTA file** - press Enter twice to use the sample
   file `data/sample.fasta` and the default minimum ORF length (12 bases).
3. **Reverse complement** of a sequence.
- Choose **0** to exit.

Results are saved in `results/orfs.csv` and `results/proteins.fasta`.

## Files

| File | What it does |
|---|---|
| `main.py` | The menu the user sees; prints results and saves the CSV + protein FASTA |
| `orf_tools.py` | All the biology functions: `read_fasta`, `complement`, `reverse_complement`, `translate`, `find_all_orfs` |
| `data/sample.fasta` | 5 small synthetic records with known answers |
| `tests/test_orf.py` | 9 tests, expected values worked out by hand |
| `results/` | Output of the last run (`orfs.csv`, `proteins.fasta`) |

The code uses only the Python standard library and is written in the
same simple style as the lab sections: reading FASTA line by line
(section 2), `find_orfs` with start/stop codons (lab 2), and the
complement dictionary + codon table (section 4).

## Sample data and expected results

| Record | What is inside | ORFs found |
|---|---|---|
| `lab_example` | The lab 2 example `CCCATGGAATTTTAAAGG` | 1 ORF, `+` strand, 4-15, protein `MEF` |
| `forward_gene` | `ATG` + `GCT` x8 + `TAA` | 1 ORF, `+` strand, 4-33, protein `MAAAAAAAA` |
| `reverse_gene` | The gene is on the reverse strand | 1 ORF, `-` strand, 4-33, protein `MFFFFFFFF` |
| `overlap_gene` | Two `ATG` starts, one stop | 2 ORFs, starting at 1 and 4 |
| `no_orf` | No start codon | 0 ORFs |

## Tests

```bash
python -m pytest -q
```

9 tests, all passing.

## Limits (say these honestly)

- An ORF is only a *candidate* gene: short ORFs also appear by chance,
  which is why the program has a minimum-length filter.
- Only the standard genetic code is used, and a codon containing `N`
  is translated as `X` (unknown).
- Real genes in eukaryotes contain introns, so a real gene is not
  always one clean ORF. This is an educational tool.
