# -*- coding: utf-8 -*-
"""
DNA Translation and Six Frame ORF Explorer - main program

Run it with:   python main.py
Then choose from the menu. Results are saved in the results folder:
- orfs.csv       one row per ORF found
- proteins.fasta the protein of every ORF, in FASTA format
"""

import csv
import os

from orf_tools import read_fasta, translate, reverse_complement, find_all_orfs


def show_codons(seq):
    """Print the sequence split into codons: ATG | GAA | TTT | TAA"""
    codons = []
    for i in range(0, len(seq) - 2, 3):
        codons.append(seq[i:i + 3])
    return " | ".join(codons)


def translate_menu():
    seq = input("Enter a DNA sequence: ").upper().replace(" ", "")
    frame = int(input("Reading frame (1, 2 or 3): ")) - 1
    part = seq[frame:]
    print("Codons :", show_codons(part))
    print("Protein:", translate(part))


def orf_menu():
    filename = input("FASTA file name [data/sample.fasta]: ")
    if filename == "":
        filename = "data/sample.fasta"
    text = input("Minimum ORF length in bases [12]: ")
    min_length = int(text) if text != "" else 12

    records = read_fasta(filename)
    print("Records in file:", len(records))

    rows = []        # for the CSV file
    proteins = []    # for the protein FASTA file

    for name, seq in records:
        orfs = find_all_orfs(seq, min_length)
        print("\n==", name, " length:", len(seq), " ORFs found:", len(orfs))
        for number, orf in enumerate(orfs, start=1):
            print(" ORF", number,
                  "| strand", orf["strand"],
                  "| frame", orf["frame"],
                  "| start", orf["start"],
                  "| end", orf["end"],
                  "| length", len(orf["dna"]), "bp",
                  "| protein", len(orf["protein"]), "aa")
            print("   DNA    :", orf["dna"])
            print("   Protein:", orf["protein"])
            rows.append([name, number, orf["strand"], orf["frame"],
                         orf["start"], orf["end"], len(orf["dna"]),
                         len(orf["protein"]), orf["protein"]])
            proteins.append(">" + name + "_orf" + str(number) +
                            " strand=" + orf["strand"] +
                            " frame=" + str(orf["frame"]) +
                            " " + str(orf["start"]) + "-" + str(orf["end"]) +
                            "\n" + orf["protein"])

    # save the results
    os.makedirs("results", exist_ok=True)
    with open("results/orfs.csv", "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["record", "orf", "strand", "frame", "start", "end",
                         "length_bp", "protein_aa", "protein"])
        writer.writerows(rows)
    with open("results/proteins.fasta", "w") as f:
        f.write("\n".join(proteins) + "\n")
    print("\nSaved: results/orfs.csv and results/proteins.fasta")


def main():
    while True:
        print("\n=== DNA Translation and Six Frame ORF Explorer ===")
        print("1) Translate a DNA sequence")
        print("2) Find ORFs in a FASTA file (all 6 frames)")
        print("3) Reverse complement of a sequence")
        print("0) Exit")
        choice = input("Your choice: ")
        if choice == "1":
            translate_menu()
        elif choice == "2":
            orf_menu()
        elif choice == "3":
            seq = input("Enter a DNA sequence: ").upper().replace(" ", "")
            print("Reverse complement:", reverse_complement(seq))
        elif choice == "0":
            break
        else:
            print("Please choose 0, 1, 2 or 3")


if __name__ == "__main__":
    main()
