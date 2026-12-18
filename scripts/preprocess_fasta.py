import argparse
import gzip
from collections import Counter

def parse_fasta(filepath):
    """Parses a FASTA file and returns the sequence as a single string."""
    sequence = []
    if filepath.endswith(".gz"):
        open_func = gzip.open
    else:
        open_func = open

    with open_func(filepath, "rt") as f:
        for line in f:
            if not line.startswith(">"):
                sequence.append(line.strip().upper())

    return "".join(sequence)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input", help="Input FASTA file")
    parser.add_argument("output", help="Output text file")
    args = parser.parse_args()

    sequence = parse_fasta(args.input)

    with open(args.output, 'w') as f:
        f.write(sequence)

    print(f"Sequence length: {len(sequence)}")
    nucleotide_counts = Counter(sequence)
    print("Nucleotide composition:")
    for nucleotide, count in sorted(nucleotide_counts.items()):
        print(f"{nucleotide}: {count}")


if __name__ == "__main__":
    main()