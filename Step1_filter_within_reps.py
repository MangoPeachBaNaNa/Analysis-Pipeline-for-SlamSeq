"""
Process each replicate and combine its filtered reads into one file:

1. Keep only IDs that have both Spl and Ret reads at each timepoint.
2. Keep only IDs that passed filter1 at every supplied timepoint.
3. Keep only IDs that have at least one positive t0 read in each form.
4. Keep only IDs that have at least min_reads reads in each form at each timepoint (default: 30).

input: 
    {prefix}_t{time}_rX.tsv for each timepoint for replicate X
output: 
    {prefix}_rX.tsv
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

# function to run the filtering steps and write the output file:
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", nargs="+", type=Path, required=True, help="Input files for each timepoint (e.g., {prefix}_t{time}_rX.tsv).")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--min-reads", type=int, default=30, help="Minimum reads required per isoform (default: 30)")
    args = parser.parse_args()

    # organize the input files by timepoint:
    files_by_time = {} 
    sample_names = set()
    
    for path in args.inputs:
        prefix, time_label, replicate = path.stem.rsplit("_", 2)
        time = int(time_label.removeprefix("t"))
        if time in files_by_time:
            parser.error(f"Duplicate timepoint: {time}")
        files_by_time[time] = path
        sample_names.add(f"{prefix}_{replicate}")

    if len(sample_names) != 1 or 0 not in files_by_time:
        parser.error("Input files must be from one replicate and include a t0 file.")
    output = args.output or Path(sample_names.pop() + ".tsv")

    ids_by_time = [filter1(path) for path in files_by_time.values()]
    shared_ids = filter2(ids_by_time)
    keep_ids = filter3(files_by_time[0], shared_ids)
    keep_ids = filter4(files_by_time, keep_ids, args.min_reads)
    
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
if __name__ == "__main__":
    main()

