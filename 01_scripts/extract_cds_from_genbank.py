from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


def extract_gene_sequences(gb_file, output_fasta):

    non_atg_genes = []
    gene_records = []

    with open(gb_file, "r") as gb_handle:
        for record in SeqIO.parse(gb_handle, "genbank"):
            for feature in record.features:
                if feature.type == "CDS":
                    gene_name = feature.qualifiers.get("gene", [""])[0]

                    gene_seq = feature.extract(record.seq)

                    if not str(gene_seq).upper().startswith("ATG"):
                        non_atg_genes.append(gene_name)

                    gene_record = SeqRecord(
                        gene_seq, id=gene_name, description=""
                    )
                    gene_records.append(gene_record)

    SeqIO.write(gene_records, output_fasta, "fasta")

    total_genes = len(gene_records)
    print(f"A total of {total_genes} CDS sequences were extracted.")

    if non_atg_genes:
        print("CDSs with non-ATG start codons: " + ", ".join(non_atg_genes))
    else:
        print("All CDS sequences start with ATG.")

    print(f"Results saved to {output_fasta}")


if __name__ == "__main__":
    gb_file = r"input.gb"
    output_fasta = r"output.fasta"

    extract_gene_sequences(gb_file, output_fasta)
