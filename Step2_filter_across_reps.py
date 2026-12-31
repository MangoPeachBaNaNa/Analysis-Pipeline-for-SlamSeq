"""
Filter reads across replicates.

1. transcipts need to be present in min_rep replicates (default: 2) to be kept.

inputs: 
    {prefix}_r{rep}.tsv for each replicate X
outputs: 
    {prefix}_r{rep}_filtered.tsv for each replicate X
    {prefix}_shared_ids.txt

note: not all {prefix}_r{rep}_filtered.tsv files will have the same number of transcripts, since some transcripts may be present in more than min_rep replicates but not all replicates.
"""
import argparse
import csv
from pathlib import Path
from collections import Counter


def filter_across_replicates(input_files, output_dir, prefix, min_rep=2):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    input_files = [Path(path) for path in input_files]

    counts = Counter()

    # Pass 1: Count unique transcript IDs across replicates
    for path in input_files:
        ids = set()
        with open(path, newline="") as f:
            reader = csv.reader(f, delimiter="\t")
            header = next(reader)
            idx = header.index("Combined_ID")
            for row in reader:
                if row[idx]:
                    ids.add(row[idx])
        counts.update(ids)
        print(f"{path.name}: {len(ids):,} transcripts before filtering")

    keep_ids = {tx for tx, n in counts.items() if n >= min_rep}
    del counts, ids
    print(f"\nTranscripts in >={min_rep} replicates: {len(keep_ids):,}")

    # Save retained transcript IDs
    with open(output_dir / f"{prefix}_shared_ids.txt", "w") as f:
        for tx in sorted(keep_ids):
            f.write(f"{tx}\n")

    # Pass 2: Filter and write one read at a time
    for path in input_files:
        output_path = output_dir / f"{path.stem}_filtered.tsv"
        retained_ids = set()
        n_reads = 0
        with open(path, newline="") as fin, \
             open(output_path, "w", newline="") as fout:
            reader = csv.reader(fin, delimiter="\t")
            writer = csv.writer(fout, delimiter="\t", lineterminator="\n")

            header = next(reader)
            idx = header.index("Combined_ID")
            writer.writerow(header)

            for row in reader:
                tx = row[idx]

                if tx in keep_ids:
                    writer.writerow(row)
                    retained_ids.add(tx)
                    n_reads += 1

        print(f"{path.name}: "
              f"{len(retained_ids):,} transcripts, "
              f"{n_reads:,} reads after filtering")


def main():
    parser = argparse.ArgumentParser(description="Filter transcripts across replicates.")
    parser.add_argument("--inputs", nargs="+", required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--output-dir", default=".")
    parser.add_argument("--min-rep", "--min_rep", type=int, default=2)

    args = parser.parse_args()

    filter_across_replicates(
        input_files=args.inputs,
        output_dir=args.output_dir,
        prefix=args.prefix,
        min_rep=args.min_rep
    )

if __name__ == "__main__":
    main()