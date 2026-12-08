from Bio import SeqIO

# list of five representative sequences
rep_files = [
    "outlet_01_seq013",
    "outlet_01_seq069",
    "outlet_03_seq004",
    "outlet_08_seq003",
    "outlet_08_seq092"
]


def find_longest_orf(dna):
    best_protein = ""
    best_frame = None

    # check both forward and reverse complement strands
    for strand, seq in [('(+)', dna), ('(-)', dna.reverse_complement())]:
        # check all 3 codon reading frames (0, 1, 2)
        for frame in range(3):
            translated = seq[frame:].translate(to_stop=False)
            proteins = str(translated).split('*')

            for p in proteins:
                start_idx = p.find('M')
                if start_idx != -1:
                    orf_candidate = p[start_idx:]
                    if len(orf_candidate) > len(best_protein):
                        best_protein = orf_candidate
                        best_frame = strand + f" frame {frame+1}"

    return best_protein, best_frame


# create a new FASTA file (clears any previous results)
open("predicted_proteins.fasta", "w").close()


# loop through each representative file and perform ORF translation
for filename in rep_files:
    record = SeqIO.read(f"{filename}.fasta", "fasta")
    dna_seq = record.seq

    # run ORF prediction and translation
    protein_seq, frame = find_longest_orf(dna_seq)

    print(f"--- Results for: {filename} ---")
    print(f"Sequence ID: {record.id}")
    print(f"DNA Length: {len(dna_seq)} bp")
    print(f"Selected ORF: {frame}")
    print(f"Protein Length: {len(protein_seq)} amino acids")
    print(f"Complete Protein Sequence: {protein_seq}...\n")

    # save the complete protein sequence to FASTA file
    with open("predicted_proteins.fasta", "a") as output:
        output.write(f">{filename} Predicted protein; {frame}\n")
        output.write(f"{protein_seq}\n")
