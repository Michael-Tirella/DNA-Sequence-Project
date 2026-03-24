# DNA Sequencing and Analysis Project

This project is a Python-based DNA sequence analysis tool designed to perform biologically meaningful operations on DNA sequences. It validates DNA input, calculates nucleotide statistics, determines GC content, transcribes DNA into RNA, generates reverse complements, translates coding regions into proteins, searches for motifs, and detects open reading frames (ORFs).

## Project Overview

The purpose of this project is to demonstrate core bioinformatics concepts through a simple and readable Python application. The program is structured to be beginner-friendly while still reflecting biologically accurate rules for DNA analysis and translation.

This version also allows the user to analyze either pasted DNA sequences or sequences stored in FASTA files. Multiple sequences or files can be entered in the same run.

## Features

- Validates DNA sequences using the standard bases A, T, C, and G
- Counts nucleotides
- Calculates GC content
- Transcribes DNA into RNA
- Generates the reverse complement
- Splits DNA into codons
- Translates DNA into a protein sequence using the standard genetic code
- Searches for multiple motifs in one run
- Detects complete open reading frames (ORFs)
- Accepts either pasted DNA sequences or FASTA file input
- Allows multiple sequences or multiple FASTA inputs in a single session

## Biological Accuracy and Scope

This project follows standard molecular biology principles:

- DNA is assumed to contain the bases A, T, C, and G
- RNA transcription replaces thymine (T) with uracil (U)
- Reverse complements are based on A-T and C-G pairing
- Translation uses the standard genetic code
- Translation begins at the first start codon (ATG)
- Translation ends at the first in-frame stop codon (TAA, TAG, or TGA)
- ORFs are detected using start and stop codon boundaries in-frame

One important biology note is that this is still a simplified version meant to build a strong foundation while learning biology and bioinformatics. It does not yet include more advanced features such as scanning all reading frames, reverse-strand ORF analysis, or handling ambiguous nucleotide symbols.

## Future Development (Version 2)

A more advanced Version 2 is planned for the future. Since I am still relatively new to biology, this project is meant to be a solid starting point before moving into more advanced sequence analysis.

Planned improvements include:

- Reading frame analysis beyond the first start codon
- Reverse strand ORF detection
- Better FASTA handling and support for more realistic datasets
- Improved output formatting
- More advanced biological sequence analysis features

## Technologies Used

- Python
- Python Standard Library

## File Structure

```text
dna_sequencing_project/
├── main.py
├── dna_utils.py
├── sample_sequences.txt
├── requirements.txt
├── .gitignore
└── README.md
```

## How to Run

1. Open the project in PyCharm
2. Open `main.py`
3. Run the program
4. Enter how many inputs you want to analyze
5. For each input, choose:
   - `1` to paste a DNA sequence
   - `2` to load a FASTA file
6. Enter motif searches when prompted

## Example FASTA Format

```text
>Sequence_1
ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG
>Sequence_2
ATGAAATTTCCCGGGTAA
```

## Example Output

```text
Sequence: Sequence_1

--- Basic Info ---
Length: 39 nucleotides
Counts: {'A': 9, 'T': 8, 'C': 8, 'G': 14}
GC Content: 56.41%
RNA: AUGGCCAUUGUAAUGGGCCGCUGAAAGGGUGCCCGAUAG
Reverse Complement: CTATCGGGCACCCTTTCAGCGGCCCATTACAATGGCCAT
Protein: MAIVMGR
```

## Limitations

- This version uses a simplified translation model starting at the first ATG
- It does not yet scan all possible reading frames
- It does not yet analyze reverse-strand ORFs
- It only accepts sequences made of A, T, C, and G
- It is intended as a beginner-friendly bioinformatics project

## Author

Michael Tirella