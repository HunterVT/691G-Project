import random
from pathlib import Path

# This file generates synthetic sequences based on our HMM parameters
OUTPUT_DIR = (
        Path(__file__).resolve().parent.parent
        / "experiments"
        / "inputs"
)

SEED = 691

SEQUENCE_LENGTHS = [
    1_000,
    10_000,
    100_000,
    1_000_000,
    10_000_000
]

BACKGROUND_LENGTH = 900
ISLAND_LENGTH = 100

NUCLEOTIDES = b"ACGT"

ISLAND_TRANSITIONS = [
    [0.15, 0.35, 0.35, 0.15],
    [0.15, 0.20, 0.50, 0.15],
    [0.15, 0.35, 0.35, 0.15],
    [0.15, 0.35, 0.35, 0.15]
]

BACKGROUND_TRANSITIONS = [
    [0.30, 0.20, 0.20, 0.30],
    [0.40, 0.12, 0.08, 0.40],
    [0.30, 0.20, 0.20, 0.30],
    [0.30, 0.20, 0.20, 0.30]
]

def generate_sequence(length, seed):
    rng = random.Random(seed)

    sequence = bytearray(length)

    cycle_length = BACKGROUND_LENGTH + ISLAND_LENGTH

    # Generate the initial nucleotide
    previous = rng.randrange(4)
    sequence[0] = NUCLEOTIDES[previous]

    for i in range(1, length):

        # Determine the current region
        if i % cycle_length < BACKGROUND_LENGTH:
            transitions = BACKGROUND_TRANSITIONS
        else:
            transitions = ISLAND_TRANSITIONS

        # Sample the next nucleotide given the previous nucleotide
        current = rng.choices(
            range(4),
            weights=transitions[previous],
            k=1
        )[0]

        sequence[i] = NUCLEOTIDES[current]

        previous = current

    return sequence

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    sequence = generate_sequence(
        max(SEQUENCE_LENGTHS),
        SEED
    )

    for length in SEQUENCE_LENGTHS:
        filepath = OUTPUT_DIR / f"synthetic_{length}.txt"

        with open(filepath, "wb") as file:
            file.write(sequence[:length])

        print(f"Generated: {filepath.name}")
        print(f"Sequence length: {length}")
        print()


if __name__ == "__main__":
    main()