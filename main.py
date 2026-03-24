from dna_utils import (
    clean_sequence,
    validate_dna,
    nucleotide_counts,
    gc_content,
    transcribe_dna_to_rna,
    reverse_complement,
    split_into_codons,
    translate_dna,
    find_motif,
    find_open_reading_frames,
    parse_fasta_file,
)


def print_sequence_report(name, sequence):
    print("\n" + "=" * 60)
    print(f"Sequence: {name}")
    print("=" * 60)

    print("\n--- Basic Info ---")
    print(f"Length: {len(sequence)} nucleotides")

    counts = nucleotide_counts(sequence)
    print("Counts:", counts)

    # GC content is commonly used in sequence analysis
    print(f"GC Content: {gc_content(sequence):.2f}%")

    # Transcription replaces T with U
    print("RNA:", transcribe_dna_to_rna(sequence))

    # Reverse complement is useful in DNA analysis
    print("Reverse Complement:", reverse_complement(sequence))

    print("\n--- Codons / Protein ---")
    codons = split_into_codons(sequence)
    print("Codons:", codons)

    # Translation starts at first ATG in this simplified version
    protein = translate_dna(sequence)
    print("Protein:", protein if protein else "None")

    print("\n--- ORFs ---")
    orfs = find_open_reading_frames(sequence)

    if not orfs:
      print("No ORFs found")
    else:
      for i, orf in enumerate(orfs, 1):
          print(f"ORF {i}:")
          print(f"  Start: {orf['start']}")
          print(f"  End: {orf['end']}")
          print(f"  Sequence: {orf['sequence']}")
          print(f"  Protein: {orf['protein']}")


def run_motif_searches(sequence):
    print("\n--- Motif Search ---")
    num = input("How many motifs would you like to search? ").strip()

    if not num.isdigit():
        print("Skipping motif search.")
        return

    num = int(num)

    for i in range(num):
        motif = input(f"Enter motif {i + 1}: ").strip()
        motif = clean_sequence(motif)

        if not validate_dna(motif):
            print(f"Motif {i + 1} is invalid. Skipping.")
            continue

        positions = find_motif(sequence, motif)

        if positions:
            print(f"{motif} found at positions: {positions}")
        else:
            print(f"{motif} not found")


def get_pasted_sequence():
    sequence = input("Paste DNA sequence: ")
    sequence = clean_sequence(sequence)

    if not validate_dna(sequence):
        print("Invalid DNA sequence. Only A, T, C, G allowed.")
        return []

    return [("Pasted_Sequence", sequence)]


def get_fasta_sequences():
    file_path = input("Enter FASTA file path: ").strip()

    try:
        fasta_sequences = parse_fasta_file(file_path)
    except FileNotFoundError:
        print("File not found.")
        return []
    except Exception as e:
        print(f"Error reading FASTA file: {e}")
        return []

    valid_sequences = []

    for header, sequence in fasta_sequences:
        if validate_dna(sequence):
            valid_sequences.append((header, sequence))
        else:
            print(f"Skipping invalid sequence in FASTA entry: {header}")

    return valid_sequences


def get_user_inputs():
    all_sequences = []

    count = input("How many sequences or FASTA inputs would you like to analyze? ").strip()

    if not count.isdigit():
        print("Invalid number.")
        return all_sequences

    count = int(count)

    for i in range(count):
        print(f"\nInput {i + 1}")
        choice = input("Type '1' to paste a sequence or '2' to load a FASTA file: ").strip()

        if choice == "1":
            sequences = get_pasted_sequence()
            all_sequences.extend(sequences)
        elif choice == "2":
            sequences = get_fasta_sequences()
            all_sequences.extend(sequences)
        else:
            print("Invalid choice. Skipping this input.")

    return all_sequences


def main():
    print("=" * 60)
    print("DNA Sequencing and Analysis Project")
    print("=" * 60)

    all_sequences = get_user_inputs()

    if not all_sequences:
        print("\nNo valid sequences to analyze.")
        return

    for name, sequence in all_sequences:
        print_sequence_report(name, sequence)
        run_motif_searches(sequence)

    print("\nAnalysis complete.")


if __name__ == "__main__":
    main()