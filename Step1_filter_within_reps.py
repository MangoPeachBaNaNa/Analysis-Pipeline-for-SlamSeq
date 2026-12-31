"""
Filter reads within each replicate and combine all timepoints into one TSV file per replicate. Supports automatic processing of single or multiple replicates.

1. Keep only IDs that have both Spl and Ret reads.
2. Keep only IDs that passed filter1 at every supplied timepoint.
3. Keep only IDs that have at least one positive t0 read in each form.
4. Keep only IDs that have at least min_reads reads in each form at each timepoint (default: 30).

input: 
    {prefix}_t{time}_r{rep}.tsv
output: 
    {prefix}_r{rep}.tsv
"""
import argparse
import csv
from pathlib import Path
from collections import Counter


def filter1(path):
    """Find IDs with both Spl and Ret in one timepoint."""
    spl_ids = set()
    ret_ids = set()
    with path.open(newline="") as source:
        rows = csv.DictReader(source, delimiter="\t")
        for row in rows:
            if row["Assignment"] == "Spl":
                spl_ids.add(row["Combined_ID"])
            elif row["Assignment"] == "Ret":
                ret_ids.add(row["Combined_ID"])
    return spl_ids & ret_ids

def filter2(ids_by_time):
    """Keep IDs that passed filter1 at every supplied timepoint."""
    shared_ids = ids_by_time[0]
    for ids in ids_by_time[1:]:
        shared_ids = shared_ids.intersection(ids)
    return shared_ids

def filter3(baseline_file, shared_ids):
    """Require at least one positive t0 read"""
    positive_spl = set()
    positive_ret = set()
    with baseline_file.open(newline="") as source:
        for row in csv.DictReader(source, delimiter="\t"):
            tx = row["Combined_ID"]
            if tx in shared_ids and float(row["Conversions"] or "nan") > 0:
                if row["Assignment"] == "Spl":
                    positive_spl.add(tx)
                elif row["Assignment"] == "Ret":
                    positive_ret.add(tx)
    return positive_spl & positive_ret

def filter4(files_by_time, keep_ids, min_reads=30):
    """Keep IDs with at least min_reads."""
    for path in files_by_time.values():
        read_counts = Counter()
        with path.open(newline="") as source:
            for row in csv.DictReader(source, delimiter="\t"):
                tx = row["Combined_ID"]
                if tx in keep_ids:
                    read_counts[(tx, row["Assignment"])] += 1.
        low_depth_ids = {tx for (tx, form), count in read_counts.items() if count < min_reads}
        keep_ids = keep_ids - low_depth_ids
    return keep_ids

def process_replicate(prefix, replicate, times, min_reads):
    files_by_time = {
        time: Path(f"{prefix}_t{time}_r{replicate}.tsv")
        for time in times
    }
    output = Path(f"{prefix}_r{replicate}.tsv")

    print(f"Processing replicate {replicate}...")

    # Run filtering steps
    ids_by_time = [filter1(path) for path in files_by_time.values()]
    shared_ids = filter2(ids_by_time)
    keep_ids = filter3(files_by_time[0], shared_ids)
    keep_ids = filter4(files_by_time, keep_ids, min_reads)

    # Write filtered reads
    with output.open("w", newline="") as destination:
        for time in sorted(files_by_time):
            with files_by_time[time].open(newline="") as source:
                rows = csv.DictReader(source, delimiter="\t")
                if time == 0:
                    columns = list(rows.fieldnames)
                    if "time" not in columns:
                        columns.append("time")
                    writer = csv.DictWriter(destination, fieldnames=columns, delimiter="\t")
                    writer.writeheader()
                for row in rows:
                    if row["Combined_ID"] in keep_ids:
                        row["time"] = time
                        writer.writerow(row)
    print(f"Replicate {replicate}: {len(keep_ids):,} IDs retained.")
    print(f"Output: {output}")
    
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--reps", type=int, required=True)
    parser.add_argument("--times", nargs="+", type=int, default=[0, 3, 12])
    parser.add_argument("--min-reads", type=int, default=30)
    args = parser.parse_args()

    if args.reps < 1:
        parser.error("--reps must be at least 1.")
        
    # Check that all input files exist before processing
    for r in range(1, args.reps + 1):
        for t in args.times:
            path = Path(f"{args.prefix}_t{t}_r{r}.tsv")
            if not path.is_file():
                parser.error(f"Input file not found: {path}")

    # Process each replicate
    for r in range(1, args.reps + 1):
        process_replicate(args.prefix, r, args.times, args.min_reads)

if __name__ == "__main__":
    main()