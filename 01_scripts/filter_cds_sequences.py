import sys
from collections import defaultdict


def read_fasta(file_path):
    """Read a FASTA file and return a dictionary of gene names and sequences."""
    genes = defaultdict(list)
    with open(file_path, 'r') as file:
        current_name = None
        current_seq = []
        for line in file:
            line = line.strip()
            if line.startswith('>'):
                if current_name:
                    genes[current_name].append(''.join(current_seq).upper())
                current_name = line[1:].split()[0]  # Extract the gene name before the first whitespace
                current_seq = []
            else:
                current_seq.append(line)
        if current_name:
            genes[current_name].append(''.join(current_seq).upper())
    return genes


def main():
    if len(sys.argv) != 2:
        print("Usage: python filter_genes.py <input.fasta>")
        sys.exit(1)

    input_file = sys.argv[1]
    genes = read_fasta(input_file)

    # Initialize sets for each screening criterion
    duplicates = set()
    non_atg = set()
    short_length = set()
    invalid_termination = set()
    not_divisible_by_3 = set()

    # Examine each gene name and its associated sequences
    for name, seq_list in genes.items():

        # Criterion 1: Duplicate gene names
        if len(seq_list) > 1:
            duplicates.add(name)

        # Evaluate each sequence against the screening criteria
        for seq in seq_list:
            seq = seq.replace(" ", "")  # Remove any spaces

            # Criterion 2: Non-ATG start codon
            if len(seq) < 3 or seq[:3] != "ATG":
                non_atg.add(name)

            # Criterion 3: Sequence length less than 300 bp
            if len(seq) < 300:
                short_length.add(name)

            # Criterion 4: Absence of a TAA, TAG, or TGA terminal codon
            termination = seq[-3:] if len(seq) >= 3 else ""
            if termination not in {"TAA", "TAG", "TGA"}:
                invalid_termination.add(name)

            # Criterion 5: Sequence length not divisible by three
            if len(seq) % 3 != 0:
                not_divisible_by_3.add(name)

    # Report screening results
    print("\n============= Screening Results =============\n")

    print(f"[1] Duplicate gene names ({len(duplicates)}):")
    print("\n".join(duplicates) if duplicates else "None")

    print(f"\n[2] Gene names with non-ATG start codons ({len(non_atg)}):")
    print("\n".join(non_atg) if non_atg else "None")

    print(f"\n[3] Gene names with sequences shorter than 300 bp ({len(short_length)}):")
    print("\n".join(short_length) if short_length else "None")

    print(f"\n[4] Gene names with terminal codons other than TAA, TAG, or TGA ({len(invalid_termination)}):")
    print("\n".join(invalid_termination) if invalid_termination else "None")

    print(f"\n[5] Gene names with sequence lengths not divisible by three ({len(not_divisible_by_3)}):")
    print("\n".join(not_divisible_by_3) if not_divisible_by_3 else "None")


if __name__ == "__main__":
    main()
