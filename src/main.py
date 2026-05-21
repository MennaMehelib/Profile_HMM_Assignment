from Bio import AlignIO
import pandas as pd

alignment = AlignIO.read("aligned.fasta", "fasta")

alignment_length = alignment.get_alignment_length()
num_sequences = len(alignment)

results = []

with open("report.txt", "w") as f:

    # Aligned Sequences

    f.write("Aligned Sequences:\n\n")

    for record in alignment:
        line = f"{record.id} {record.seq}\n"
        f.write(line)

    # Alignment Matrix

    f.write("\nAlignment Matrix:\n\n")

    pos_line = "Pos:  "
    for i in range(alignment_length):
        pos_line += f"{i+1:2} "

    f.write(pos_line + "\n")

    for record in alignment:

        row = f"{record.id}: "

        for char in record.seq:
            row += f"{char:2} "

        f.write(row + "\n")

    # Gap Analysis
   

    for col in range(alignment_length):

        column_chars = alignment[:, col]

        gap_count = column_chars.count('-')

        gap_fraction = gap_count / num_sequences

        if gap_fraction <= 0.35:
            classification = "M"
        else:
            classification = "I"

        results.append([
            col + 1,
            ",".join(column_chars),
            gap_count,
            round(gap_fraction, 2),
            classification
        ])

    df = pd.DataFrame(results, columns=[
        "Column",
        "Residues",
        "Gap Count",
        "Gap Fraction",
        "Classification"
    ])

    f.write("\nGap Analysis:\n\n")
    f.write(df.to_string(index=False))

print("Report saved to report.txt")