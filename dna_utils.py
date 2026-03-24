VALID_BASES = {"A", "T", "C", "G"}

# Standard genetic code using DNA codons
# Stop codons are marked with *
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",

    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",

    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",

    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

START_CODON = "ATG"
STOP_CODONS = {"TAA", "TAG", "TGA"}


def clean_sequence(seq):
    # Remove spaces/newlines and normalize input
    return "".join(seq.split()).upper()


def validate_dna(seq):
    # DNA here is limited to A, T, C, G
    if not seq:
        return False
    return all(base in VALID_BASES for base in seq)


def nucleotide_counts(seq):
    return {
        "A": seq.count("A"),
        "T": seq.count("T"),
        "C": seq.count("C"),
        "G": seq.count("G"),
    }


def gc_content(seq):
    # GC content is the percentage of G and C bases
    if not seq:
        return 0.0
    return ((seq.count("G") + seq.count("C")) / len(seq)) * 100


def transcribe_dna_to_rna(seq):
    # RNA uses U instead of T
    return seq.replace("T", "U")


def reverse_complement(seq):
    # Complementary pairing: A-T and C-G
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    return "".join(comp[base] for base in seq)[::-1]


def split_into_codons(seq):
    # Group sequence into sets of 3
    usable_length = len(seq) - (len(seq) % 3)
    return [seq[i:i + 3] for i in range(0, usable_length, 3)]


def translate_dna(seq):
    # This simplified version starts at the first ATG
    start = seq.find(START_CODON)
    if start == -1:
        return ""

    protein = []

    for i in range(start, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        aa = CODON_TABLE.get(codon)

        if aa is None:
            return ""

        if aa == "*":
            break

        protein.append(aa)

    return "".join(protein)


def find_motif(seq, motif):
    # Return 1-based positions, which is common in biology
    positions = []

    for i in range(len(seq) - len(motif) + 1):
        if seq[i:i + len(motif)] == motif:
            positions.append(i + 1)

    return positions


def find_open_reading_frames(seq):
    # ORFs start with ATG and end with an in-frame stop codon
    orfs = []

    for i in range(len(seq) - 2):
        if seq[i:i + 3] == START_CODON:
            for j in range(i + 3, len(seq) - 2, 3):
                if seq[j:j + 3] in STOP_CODONS:
                    orf_seq = seq[i:j + 3]
                    protein = translate_dna(orf_seq)

                    orfs.append({
                        "start": i + 1,
                        "end": j + 3,
                        "sequence": orf_seq,
                        "protein": protein
                    })
                    break

    return orfs


def parse_fasta_file(file_path):
    # Reads FASTA entries and returns a list of (header, sequence)
    entries = []
    current_header = None
    current_sequence = []

    with open(file_path, "r") as file:
        for line in file:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if current_header is not None:
                    entries.append((current_header, clean_sequence("".join(current_sequence))))
                current_header = line[1:].strip()
                current_sequence = []
            else:
                current_sequence.append(line)

    if current_header is not None:
        entries.append((current_header, clean_sequence("".join(current_sequence))))

    return entries