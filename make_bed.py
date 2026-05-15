import gzip

annotation_path = "human_gene_annotation.tsv.gz"
bed_output_path = "tss.bed"

saved_records = 0
ignored_records = 0

with gzip.open(annotation_path, mode="rt") as annotation_file, \
     open(bed_output_path, mode="w") as bed_file:

    # Read and discard header line
    column_names = annotation_file.readline().strip().split("\t")

    for record in annotation_file:
        fields = record.strip().split("\t")

        if len(fields) < 8:
            ignored_records += 1
            continue

        chromosome_id = "chr" + fields[4]
        strand_info   = fields[5]
        gene_symbol   = fields[6]
        tss_position  = fields[7]

        # Ignore incomplete entries
        if gene_symbol.strip() == "" or chromosome_id.strip() == "":
            ignored_records += 1
            continue

        try:
            start_pos = int(tss_position)
        except ValueError:
            ignored_records += 1
            continue

        end_pos = start_pos + 1

        region_label = f"{chromosome_id}@{start_pos}-{end_pos}|{gene_symbol}"

        bed_line = (
            f"{chromosome_id}\t"
            f"{start_pos}\t"
            f"{end_pos}\t"
            f"{region_label}\t"
            f".\t"
            f"{strand_info}\n"
        )

        bed_file.write(bed_line)
        saved_records += 1

print(f"Written: {saved_records} entries, Skipped: {ignored_records}")
print(f"Bed file saved to: {bed_output_path}")