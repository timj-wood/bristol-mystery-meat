from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# Load sequences from a FASTA file
sequences = list(SeqIO.parse("results/03_representatives.fasta", "fasta"))

# bacterial start codons (all read as Met when initiating)
START_CODONS = ("ATG", "GTG", "TTG")

# List to store output amino-acid SeqRecord objects
aa_sequences = []

for record in sequences:
    dna_seq = record.seq   # Nucleotide sequence from the FASTA record

    best_orf = ""          # Longest ORF found across all frames
    best_frame = None      # Which frame (0,1,2) it came from
    best_strand = ""       # Which strand (+/-)
    best_start = None      # Nucleotide position where it begins on that strand
    best_seq = None        # The strand sequence it was found on
    frame_longest = []     # Longest stop-free stretch in each of the six frames

    # Search all six reading frames
    for strand, seq in (("+", dna_seq), ("-", dna_seq.reverse_complement())):
        for frame in range(3):

            # Before translating, trim to a multiple of 3
            sub = seq[frame:]
            sub = sub[: len(sub) - len(sub) % 3]

            # Translate with the bacterial code; keep stop codons (to_stop=False)
            protein = str(sub.translate(table=11))

            # Split on stop codons: each fragment is a potential ORF (no internal stops)
            fragments = protein.split("*")
            longest_in_frame = max(fragments, key=len)
            frame_longest.append(len(longest_in_frame))

            # Keep it if it is the longest seen so far
            if len(longest_in_frame) > len(best_orf):
                best_orf = longest_in_frame
                best_frame = frame
                best_strand = strand
                best_start = frame + protein.find(longest_in_frame) * 3
                best_seq = seq

    # Only read the first codon as Met if it really is a start codon
    first_codon = str(best_seq[best_start:best_start + 3])
    if first_codon in START_CODONS:
        best_orf = "M" + best_orf[1:]
    else:
        print(
            f"warning: {record.id} longest ORF does not begin at a start codon ({first_codon})")

    aa_record = SeqRecord(
        Seq(best_orf),
        id=record.id,          # Keep the same FASTA ID
        description="",        # No second copy of the ID in the header
        annotations={
            "type": "longest ORF",
            "strand": best_strand,
            "frame": best_frame,
            "start_codon": first_codon,
            # longest stretch in any other frame
            "runner_up": sorted(frame_longest)[-2]
        }
    )
    aa_sequences.append(aa_record)

# Write all translated longest-ORF sequences to a FASTA file
SeqIO.write(aa_sequences, "results/04_translated.fasta", "fasta")

# Summary: one line per sequence
for dna, rec in zip(sequences, aa_sequences):
    a = rec.annotations
    coverage = 3 * len(rec.seq) / len(dna.seq)
    print(f"{rec.id:20s} strand {a['strand']} frame {a['frame']}  start {a['start_codon']}  "
          f"{len(rec.seq)} aa  coverage {coverage:.2f}  "
          f"next-longest in any other frame {a['runner_up']} aa")
