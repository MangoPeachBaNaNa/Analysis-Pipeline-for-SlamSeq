"""
Filter transcripts across replicates, retaining those present in at least min_rep replicates. Accept input files directly or automatically detect them using a prefix. Output filtered TSV files and a list of retained transcript IDs.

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
import re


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

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--prefix")
    group.add_argument("--inputs", nargs="+", type=Path)

    parser.add_argument("--output-dir", default=".")
    parser.add_argument("--min-rep", "--min_rep", type=int, default=2)
    args = parser.parse_args()

    if args.prefix:
        prefix_path = Path(args.prefix)
        prefix = prefix_path.name

        # Find replicate files matching {prefix}_r{rep}.tsv
        pattern = re.compile(rf"{re.escape(prefix)}_r(\d+)\.tsv")
        input_files = sorted(
            (p for p in prefix_path.parent.glob(f"{prefix}_r*.tsv")
             if p.is_file() and pattern.fullmatch(p.name)),
            key=lambda p: int(pattern.fullmatch(p.name).group(1))
        )
    else:
        input_files = args.inputs

        # Infer prefix from input filenames
        prefixes = {
            re.sub(r"_r\d+$", "", path.stem)
            for path in input_files
        }

        if len(prefixes) != 1:
            parser.error("Input files must have the same prefix.")

        prefix = prefixes.pop()

    if not input_files:
        parser.error("No replicate files found.")

    for path in input_files:
        if not path.is_file():
            parser.error(f"Input file not found: {path}")

    if len(set(p.resolve() for p in input_files)) != len(input_files):
        parser.error("Duplicate input files.")

    if not 1 <= args.min_rep <= len(input_files):
        parser.error("--min-rep must be between 1 and the number of replicates.")

    print(f"\nProcessing {len(input_files)} replicate(s):")
    for path in input_files:
        print(f"  {path}")

    filter_across_replicates(
        input_files=input_files,
        output_dir=args.output_dir,
        prefix=prefix,
        min_rep=args.min_rep
    )

if __name__ == "__main__":
    main()