#!/usr/bin/env python3
from __future__ import annotations
import argparse
import logging
from pathlib import Path
import datetime as dt
import pandas as pd
$$ error for gpt to chatch 
from cril_analyzer_functions import (
    read_sample_sheet, trim_amp, fastq_to_list, classify_read,
    seq_window_align, call_type_for_intact, call_mut_name
)

def setup_logger(out_dir: Path, lib_name: str) -> logging.Logger:
    out_dir.mkdir(parents=True, exist_ok=True)
    log_path = out_dir / f"{lib_name}_log.txt"
    logger = logging.getLogger("cril")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fh = logging.FileHandler(log_path)
    fh.setFormatter(logging.Formatter("%(asctime)s %(levelname)s: %(message)s"))
    logger.addHandler(fh)
    sh = logging.StreamHandler()
    sh.setFormatter(logging.Formatter("%(levelname)s: %(message)s"))
    logger.addHandler(sh)
    logger.info("started")
    return logger

def parse_args():
    p = argparse.ArgumentParser(
        description="CRISPRIL: call CRISPR indels and DSBs from amplicon reads."
    )
    p.add_argument("lib_name", help="Library name (must match sample sheet index).")
    p.add_argument("sample_sheet", type=Path, help="Tab-separated sample sheet file.")
    p.add_argument("fastq", type=Path,
                   help="Path to FASTQ (can be .fastq or .fastq.gz).")
    p.add_argument("--out", type=Path, default=Path("."),
                   help="Output directory (default: current dir).")
    p.add_argument("--win", type=int, default=30,
                   help="Half-window size around cut (default: 30 → 60 bp total).")
    p.add_argument("--gz", action="store_true",
                   help="Force gzip reading (if extension is not .gz).")
    return p.parse_args()

def main():
    args = parse_args()
    out_dir = args.out / args.lib_name
    logger = setup_logger(out_dir, args.lib_name)

    # Load & validate sample sheet
    main_df = read_sample_sheet(str(args.sample_sheet))
    assert args.lib_name in main_df.index, f"lib_name({args.lib_name}) not in sample sheet index"

    # Normalize amplicon orientation to include guide
    apm_rev = False
    guide = main_df.loc[args.lib_name, 'Guide sequence']
    amplicon = main_df.loc[args.lib_name, 'Amplicon sequence']

    if guide not in amplicon:
        # try reverse complement of amplicon
        from Bio.Seq import Seq
        amplicon_rc = str(Seq(amplicon).reverse_complement())
        if guide not in amplicon_rc:
            logger.error("Guide sequence not found in amplicon nor its reverse complement.")
            raise SystemExit(2)
        main_df.at[args.lib_name, 'Amplicon sequence'] = amplicon = amplicon_rc
        apm_rev = True  # reads will be RC’ed during classification

    # Trim to reference window
    wt_ref = trim_amp(amplicon, guide, args.win)
    main_df.loc[args.lib_name, 'wt_ref'] = wt_ref
    side1 = wt_ref[:12]
    side2 = wt_ref[-12:]

    # Read FASTQ
    logger.info(f"Reading FASTQ: {args.fastq}")
    all_records = fastq_to_list(
        lib_name=str(args.fastq.with_suffix("").name),  # not used in portable path mode
        gz=(args.fastq.suffix == ".gz" or args.gz),
        test_mode=False,
        explicit_path=args.fastq  # new: bypasses naming assumptions
    )

    # Classify reads (vectorized construction)
    rows = [classify_read(rec.seq, side1, side2, apm_rev) for rec in all_records]
    table_grouped = pd.DataFrame(rows, columns=["state", "seq_window"])
    table_grouped = table_grouped.value_counts(["state", "seq_window"]).reset_index(name="count")

    # Call types for intact and DSB windows
    for idx, row in table_grouped.iterrows():
        if row["state"] == "intact":
            wt_seq, rgen_seq, state, typ = call_type_for_intact(row["seq_window"], wt_ref, args.lib_name)
            table_grouped.loc[idx, ["wt_seq", "rgen_seq", "state", "type"]] = [wt_seq, rgen_seq, state, typ]
            table_grouped.loc[idx, "mut_name"] = call_mut_name(wt_seq, rgen_seq, typ)
        elif row["state"] == "putative DSB":
            align_result = seq_window_align(row["seq_window"], wt_ref, args.lib_name)
            table_grouped.loc[idx, ["wt_seq", "rgen_seq"]] = [align_result["wt_seq"], align_result["rgen_seq"]]

    # Fix: state case is consistent ('putative DSB'); use per-row lengths
    is_dsb = table_grouped["state"] == "putative DSB"
    lens = table_grouped.loc[is_dsb, "seq_window"].astype(str).str.len()
    table_grouped.loc[is_dsb & (lens == 2 * args.win), "type"] = "Perfect DSB"
    table_grouped.loc[is_dsb & (lens >  2 * args.win), "type"] = "Extended DSB"
    table_grouped.loc[is_dsb & (lens <  2 * args.win), "type"] = "Resected DSB"

    # Write outputs
    (out_dir / f"types_{args.lib_name}.txt").write_text(
        table_grouped.groupby("type", dropna=False)["count"].sum().to_csv(sep="\t")
    )
    (out_dir / f"state_{args.lib_name}.txt").write_text(
        table_grouped.groupby("state", dropna=False)["count"].sum().to_csv(sep="\t")
    )
    (out_dir / f"mut_name_{args.lib_name}.txt").write_text(
        table_grouped.groupby("mut_name", dropna=False)["count"].sum().to_csv(sep="\t")
    )
    table_grouped.to_csv(out_dir / f"table_grouped_{args.lib_name}.txt", sep="\t", index=False)

    logger.info("finished")

if __name__ == "__main__":
    main()
