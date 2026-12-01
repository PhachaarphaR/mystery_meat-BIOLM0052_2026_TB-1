from collections import defaultdict
from Bio.SeqRecord import SeqRecord
from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio import SeqIO

# Input FASTA file
input_file = r"C:\Users\ASUS\Desktop\meat outlet\representatives.fasta"

# Read FASTA sequences
sequences = list(SeqIO.parse(input_file, "fasta"))

# Check number of sequences
print("Number of sequences:", len(sequences))

# Display sequence information
for record in sequences:
    print("ID:", record.id)
    print("Length:", len(record.seq))
    print("Sequence:", record.seq[:60])
    print()
# check the sequence and its reverse complement

input_file = r"C:\Users\ASUS\Desktop\meat outlet\representatives.fasta"

sequences = list(SeqIO.parse(input_file, "fasta"))

for record in sequences:
    dna = record.seq
    reverse_dna = dna.reverse_complement()

    print("Sequence:", record.id)
    print("Forward strand:", dna[:60])
    print("Reverse complement:", reverse_dna[:60])
    print()

# predicting ORFs in the sequences

input_file = r"C:\Users\ASUS\Desktop\meat outlet\representatives.fasta"

sequences = list(SeqIO.parse(input_file, "fasta"))

# Bacterial genetic code (table 11)
table = CodonTable.unambiguous_dna_by_id[11]

start_codons = table.start_codons
stop_codons = table.stop_codons

orf_candidates = []

for record in sequences:

    dna = record.seq.upper()

    # Check both strands
    strands = {
        "+": dna,
        "-": dna.reverse_complement()
    }

    for strand_name, strand_seq in strands.items():

        # Check three reading frames
        for frame in range(3):

            for start in range(frame, len(strand_seq) - 2, 3):

                codon = str(strand_seq[start:start+3])

                if codon not in start_codons:
                    continue

                # Find the first in-frame stop codon
                for end in range(start + 3, len(strand_seq) - 2, 3):

                    stop = str(strand_seq[end:end+3])

                    if stop in stop_codons:

                        dna_orf = strand_seq[start:end+3]

                        protein = dna_orf.translate(
                            table=11,
                            cds=True
                        )

                        orf_candidates.append({
                            "sequence_id": record.id,
                            "strand": strand_name,
                            "frame": frame + 1,
                            "start": start,
                            "end": end + 3,
                            "length": len(dna_orf),
                            "protein": str(protein),
                            "dna": str(dna_orf)
                        })

                        break

# Display ORF candidates
for i, orf in enumerate(orf_candidates):

    print("\nORF:", i + 1)
    print("Sequence:", orf["sequence_id"])
    print("Strand:", orf["strand"])
    print("Frame:", orf["frame"])
    print("DNA length:", orf["length"])
    print("Protein:", orf["protein"])

print("\nTotal ORFs found:", len(orf_candidates))

# Save ORF candidates to a FASTA file

output_records = []

for i, orf in enumerate(orf_candidates):

    record = SeqRecord(
        Seq(orf["protein"]),
        id=f"{orf['sequence_id']}_ORF{i+1}",
        description=(
            f"strand={orf['strand']} "
            f"frame={orf['frame']} "
            f"length={orf['length']}"
        )
    )

    output_records.append(record)

output_file = r"C:\Users\ASUS\Desktop\meat outlet\orf_candidates.fasta"

SeqIO.write(
    output_records,
    output_file,
    "fasta"
)

print("Saved to:", output_file)
# select ORF from the candidates


# Group ORF candidates by representative
grouped_orfs = defaultdict(list)

for orf in orf_candidates:
    grouped_orfs[orf["sequence_id"]].append(orf)

# Select the longest ORF for each representative
selected_orfs = []

for sequence_id, orfs in grouped_orfs.items():

    best_orf = max(orfs, key=lambda x: x["length"])

    selected_orfs.append(best_orf)

    print("\nRepresentative:", sequence_id)
    print("Selected ORF length:", best_orf["length"])
    print("Strand:", best_orf["strand"])
    print("Frame:", best_orf["frame"])
    print("Protein:", best_orf["protein"])

print("\nTotal selected ORFs:", len(selected_orfs))

# Save selected ORFs to a FASTA file


selected_records = []

for orf in selected_orfs:

    record = SeqRecord(
        Seq(orf["protein"]),
        id=orf["sequence_id"],
        description=(
            f"strand={orf['strand']} "
            f"frame={orf['frame']} "
            f"length={orf['length']}"
        )
    )

    selected_records.append(record)

output_file = r"C:\Users\ASUS\Desktop\meat outlet\selected_orfs.fasta"

SeqIO.write(selected_records, output_file, "fasta")

print("Number of selected ORFs:", len(selected_records))
print("Saved to:", output_file)
