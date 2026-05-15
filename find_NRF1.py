import re

motif_regex = re.compile(r"GCGC[ACGT]{2}GCGC", re.IGNORECASE)

fasta_file = "promoter_sequences.fa"
result_file = "NRF1_genes.txt"

matched_genes = set()
active_gene = None
total_matches = 0

with open(fasta_file, "r") as fasta:
    for entry in fasta:
        entry = entry.strip()

        if entry.startswith(">"):
            try:
                header_parts = entry.split("|")
                active_gene = header_parts[1].split("::")[0]
            except IndexError:
                active_gene = None

        else:
            if active_gene is not None and motif_regex.search(entry):
                matched_genes.add(active_gene)
                total_matches += 1

with open(result_file, "w") as output:
    for gene_name in sorted(matched_genes):
        output.write(f"{gene_name}\n")

print(f"Found {len(matched_genes)} genes having NRF1 as motif")
print(f"Total hits: {total_matches}")