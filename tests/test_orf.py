# -*- coding: utf-8 -*-
"""Simple tests. Every expected value was worked out by hand first.

Run with:  python -m pytest -q
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from orf_tools import (read_fasta, translate, reverse_complement,
                       find_all_orfs)


def test_translate_lab_example():
    # ATG=M  GAA=E  TTT=F  TAA=stop(*)
    assert translate("ATGGAATTTTAA") == "MEF*"


def test_translate_unknown_codon():
    # a codon with N is unknown -> X
    assert translate("ATGNNNTAA") == "MX*"


def test_reverse_complement():
    # AAAC -> complement TTTG -> reversed GTTT
    assert reverse_complement("AAAC") == "GTTT"


def test_lab_example_orf():
    # CCC ATG GAA TTT TAA GG  (the example from lab 2)
    orfs = find_all_orfs("CCCATGGAATTTTAAAGG", min_length=12)
    assert len(orfs) == 1
    assert orfs[0]["strand"] == "+"
    assert orfs[0]["start"] == 4
    assert orfs[0]["end"] == 15
    assert orfs[0]["protein"] == "MEF"


def test_reverse_strand_orf():
    # this record hides ATG + TTT x8 + TAA on the reverse strand
    seq = "AAATTAAAAAAAAAAAAAAAAAAAAAAAAACATCCC"
    orfs = find_all_orfs(seq, min_length=12)
    assert len(orfs) == 1
    assert orfs[0]["strand"] == "-"
    assert orfs[0]["start"] == 4
    assert orfs[0]["end"] == 33
    assert orfs[0]["protein"] == "MFFFFFFFF"


def test_overlapping_starts():
    # ATG ATG GCT... TAA : two start codons share one stop codon
    orfs = find_all_orfs("ATGATGGCTGCTGCTGCTGCTGCTGCTTAA", min_length=12)
    assert len(orfs) == 2
    assert orfs[0]["start"] == 1      # longest first
    assert orfs[1]["start"] == 4


def test_no_orf():
    assert find_all_orfs("GCTGCTGCTGCTGCT", min_length=12) == []


def test_min_length_filter():
    # the lab ORF is 12 bp, so a minimum of 30 must hide it
    assert find_all_orfs("CCCATGGAATTTTAAAGG", min_length=30) == []


def test_read_sample_fasta():
    path = os.path.join(os.path.dirname(__file__), "..", "data", "sample.fasta")
    records = read_fasta(path)
    assert len(records) == 5
    assert records[0][0] == "lab_example"
    assert records[0][1] == "CCCATGGAATTTTAAAGG"
