import os
import re
import argparse
from collections import defaultdict
from Bio import SeqIO


def get_gene_name(record):
    """Extract the gene name from a FASTA header."""

    header = record.description

    # Recognize annotations such as gene=atpA or [gene=atpA]
    match = re.search(
        r'\bgene\s*=\s*["\']?([^\s\]"\';]+)',
        header,
        re.IGNORECASE
    )

    if match:
        gene_name = match.group(1)
    else:
        # Use the first header token if no gene= annotation is present
        gene_name = record.id

    # Normalize gene names to lowercase for consistent matching
    return gene_name.strip().lower()


def extract_common_genes(folder):

    folder = os.path.abspath(folder)

    print("=" * 60)
    print("Shared CDS Identification and Extraction")
    print("=" * 60)
    print(f"Input directory: {folder}")

    # Check the input directory
    if not os.path.isdir(folder):
        print("Error: Input directory does not exist!")
        return

    # Read FASTA files directly from the input directory
    extensions = (".fasta", ".fa", ".fna", ".fas", ".ffn")

    fasta_files = sorted([
        os.path.join(folder, f)
        for f in os.listdir(folder)
        if os.path.isfile(os.path.join(folder, f))
        and f.lower().endswith(extensions)
        and not f.lower().endswith("_common_genes.fasta")
    ])

    if not fasta_files:
        print("Error: No FASTA files found!")
        return

    if len(fasta_files) < 2:
        print("Error: FASTA files from at least two species are required!")
        return

    print(f"Detected {len(fasta_files)} FASTA files\n")

    gene_sets = {}
    gene_to_records = {}
    total_records = {}

    # Read CDS sequences from each species
    for fasta in fasta_files:

        species = os.path.splitext(
            os.path.basename(fasta)
        )[0]

        if species in gene_sets:
            print(f"Error: Duplicate species filename: {species}")
            return

        records = list(SeqIO.parse(fasta, "fasta"))

        if not records:
            print(f"Error: The FASTA file for {species} is empty or invalid!")
            return

        species_genes = defaultdict(list)

        for record in records:
            gene_name = get_gene_name(record)
            species_genes[gene_name].append(record)

        gene_sets[species] = set(species_genes.keys())
        gene_to_records[species] = species_genes
        total_records[species] = len(records)

        print(
            f"{species}: "
            f"{len(records)} CDS sequences, "
            f"{len(species_genes)} distinct gene names"
        )

    # Identify genes shared by all species
    common_genes = sorted(
        set.intersection(*gene_sets.values())
    )

    print("\n" + "=" * 60)
    print(f"Number of species analyzed: {len(gene_sets)}")
    print(f"Number of shared genes: {len(common_genes)}")
    print("=" * 60)

    if not common_genes:
        print("No shared genes found. Please check the FASTA header format!")
        return

    print("Shared gene list:")
    print(", ".join(common_genes))

    # Identify multiple copies of shared genes
    duplicate_genes = set()
    duplicate_details = []

    for species in gene_sets:

        for gene in common_genes:

            count = len(gene_to_records[species][gene])

            if count > 1:
                duplicate_genes.add(gene)
                duplicate_details.append(
                    (species, gene, count)
                )

                print(
                    f"Warning: {gene} in {species} "
                    f"has {count} copies"
                )

    # Identify shared single-copy genes
    single_copy_genes = [
        gene for gene in common_genes
        if gene not in duplicate_genes
    ]

    print(f"\nNumber of shared single-copy genes: {len(single_copy_genes)}")

    # Create a separate output directory
    output_dir = os.path.join(
        folder, "Common_CDS_results"
    )
    os.makedirs(output_dir, exist_ok=True)

    # Export the shared gene list
    with open(
        os.path.join(output_dir, "common_gene_list.txt"),
        "w", encoding="utf-8"
    ) as f:
        for gene in common_genes:
            f.write(gene + "\n")

    # Export the shared single-copy gene list
    with open(
        os.path.join(output_dir, "single_copy_gene_list.txt"),
        "w", encoding="utf-8"
    ) as f:
        for gene in single_copy_genes:
            f.write(gene + "\n")

    # Export the duplicate gene report
    with open(
        os.path.join(output_dir, "duplicate_genes.tsv"),
        "w", encoding="utf-8"
    ) as f:
        f.write("Species\tGene\tCopy_number\n")

        for species, gene, count in duplicate_details:
            f.write(f"{species}\t{gene}\t{count}\n")

    merged_records = []

    # Export shared CDS sequences and summary statistics for each species
    report_file = os.path.join(
        output_dir, "summary_report.tsv"
    )

    with open(report_file, "w", encoding="utf-8") as report:

        report.write(
            "Species\tTotal_CDS\tUnique_genes\t"
            "Common_genes\tExtracted_CDS\t"
            "Single_copy_genes\n"
        )

        for species in gene_sets:

            extracted_records = []

            for gene in common_genes:
                extracted_records.extend(
                    gene_to_records[species][gene]
                )

            output_file = os.path.join(
                output_dir,
                f"{species}_common_genes.fasta"
            )

            SeqIO.write(
                extracted_records,
                output_file,
                "fasta"
            )

            # Export shared single-copy CDS sequences
            single_copy_records = [
                gene_to_records[species][gene][0]
                for gene in single_copy_genes
            ]

            single_copy_file = os.path.join(
                output_dir,
                f"{species}_single_copy_CDS.fasta"
            )

            SeqIO.write(
                single_copy_records,
                single_copy_file,
                "fasta"
            )

            merged_records.extend(extracted_records)

            report.write(
                f"{species}\t"
                f"{total_records[species]}\t"
                f"{len(gene_sets[species])}\t"
                f"{len(common_genes)}\t"
                f"{len(extracted_records)}\t"
                f"{len(single_copy_records)}\n"
            )

            print(
                f"{species}: Successfully extracted "
                f"{len(extracted_records)} shared CDS sequences "
                f"and {len(single_copy_records)} single-copy CDS sequences"
            )

    # Merge shared CDS records from all species
    merged_file = os.path.join(
        output_dir, "merged_common_genes.fasta"
    )

    SeqIO.write(
        merged_records,
        merged_file,
        "fasta"
    )

    print("\n" + "=" * 60)
    print("Shared CDS extraction completed!")
    print(f"Number of species: {len(gene_sets)}")
    print(f"Number of shared genes: {len(common_genes)}")
    print(f"Number of shared single-copy genes: {len(single_copy_genes)}")
    print(f"Total merged CDS sequences: {len(merged_records)}")
    print(f"Output directory: {output_dir}")
    print("=" * 60)


if __name__ == "__main__":

    parser = argparse.ArgumentParser(
        description="Identify and extract shared CDS sequences from all species in a specified directory"
    )

    parser.add_argument(
        "folder",
        help="Directory containing species-specific FASTA files"
    )

    args = parser.parse_args()

    extract_common_genes(args.folder)
