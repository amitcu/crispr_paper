from __future__ import annotations
import pandas as pd
import gzip
from Bio import SeqIO, pairwise2
from Bio.Seq import Seq
import re

REQUIRED_COLS = {"library name", "guide sequence", "amplicon sequence"}

def read_sample_sheet(fname: str) -> pd.DataFrame:
    """Read a tab-separated sample sheet and normalize column names.

    This function is case-insensitive for header names and will rename the
    key columns to the canonical names used elsewhere in the code:
      - 'library name' (index)
      - 'Guide sequence'
      - 'Amplicon sequence'
    It returns a DataFrame indexed by the library name.
    """
    df = pd.read_table(fname, header=0)
    # Build a mapping from existing names (case-insensitive) to canonical names
    rename_map = {}
    for c in df.columns:
        lc = str(c).strip().lower()
        if lc == "library name":
            rename_map[c] = "library name"
        elif lc == "guide sequence":
            rename_map[c] = "Guide sequence"
        elif lc == "amplicon sequence":
            rename_map[c] = "Amplicon sequence"
        else:
            # strip whitespace for other columns
            rename_map[c] = str(c).strip()
    df = df.rename(columns=rename_map)

    missing = REQUIRED_COLS - set([c.lower() for c in df.columns])
    assert not missing, f"Missing required columns: {missing}"

    # Set index using the canonical name (case-insensitive handling above)
    if "library name" in df.columns:
        df = df.set_index("library name")
    else:
        # Shouldn't happen due to the missing check, but keep defensive error
        raise AssertionError("Sample sheet must include 'library name' as a column.")

    # Uppercase sequences and strip whitespace for canonical columns
    for col in ("Guide sequence", "Amplicon sequence"):
        if col in df.columns:
            df[col] = df[col].astype(str).str.upper().str.strip()
    for col in df.select_dtypes(include="object").columns:
        df[col] = df[col].str.strip()
    return df

def trim_amp(amp: str, guide: str, win_size: int) -> str:
    """Return a 2*win_size window ending 3 bp upstream of PAM (cut at guide end-3)."""
    L_end = amp.find(guide) + len(guide) - 3 - win_size
    if L_end < 0:
        L_end = 0
    R_end = amp.find(guide) + len(guide) - 3 + win_size
    if R_end > len(amp):
        R_end = len(amp)
    return amp[L_end:R_end]

def fastq_to_list(lib_name: str, gz: bool = False, test_mode: bool = False,
                  explicit_path=None):
    """
    Return list of SeqRecord objects. Prefer explicit_path when provided.
    """
    if test_mode:
        path = f"{lib_name}_test_file.fastq"
        return list(SeqIO.parse(path, "fastq"))
    if explicit_path is not None:
        path = str(explicit_path)
        handle = gzip.open(path, "rt") if path.endswith(".gz") or gz else open(path, "rt")
        with handle:
            return list(SeqIO.parse(handle, "fastq"))
    # Backward-compatibility (not recommended)
    fname = f"{lib_name}_R2.fastq.gz" if gz else f"{lib_name}.join.fastq"
    handle = gzip.open(fname, "rt") if gz else open(fname, "rt")
    with handle:
        return list(SeqIO.parse(handle, "fastq"))

def intact_caller(score1: int, score2: int) -> str:
    return "intact" if (score1 >= 10) and (score2 >= 10) else "NA"

def classify_read(read_seq, side1: str, side2: str, amp_rev: bool):
    """
    Returns (state, seq_window). State ∈ {'intact','putative DSB','NA'}.
    """
    if amp_rev:
        read_seq = read_seq.reverse_complement()
    ali_side1 = pairwise2.align.localxs(read_seq, side1, -5, -4, one_alignment_only=True)
    ali_side2 = pairwise2.align.localxs(read_seq, side2, -5, -4, one_alignment_only=True)
    ali1_score = ali_side1[0][2]
    ali2_score = ali_side2[0][2]
    state = intact_caller(ali1_score, ali2_score)
    if state == "intact":
        seq_window = read_seq[ali_side1[0][3]:ali_side2[0][4]]
    else:
        seq_window = read_seq[ali_side1[0][3]:]
        # Putative DSB: left index present, right absent, and short tail
        if (ali1_score >= 10) and (ali2_score < 10) and (len(seq_window) < 3 * len(side1) * 2):
            state = "putative DSB"
    # mask low-quality
    if (state != "NA") and (str(seq_window).count("N") > 4):
        state = "NA"
    return (state, str(seq_window))

def seq_window_align(seq_window: str, wt_ref: str, lib_name: str):
    try:
        align_result = pairwise2.align.localxs(wt_ref, seq_window, -1, 0, one_alignment_only=True)
        assert len(align_result) > 0, "empty alignment"
    except AssertionError:
        return {"wt_seq": wt_ref, "rgen_seq": seq_window, "win_size_erorr": True}
    wt_seq = align_result[0][0].strip("-")
    rgen_seq = align_result[0][1].strip("-")
    try:
        assert abs(len(wt_seq) - len(rgen_seq)) < 3, "seq length mismatch"
        return {"wt_seq": wt_seq, "rgen_seq": rgen_seq, "win_size_erorr": False}
    except AssertionError:
        return {"wt_seq": wt_seq, "rgen_seq": rgen_seq, "win_size_erorr": True}

def call_type_for_intact(seq_window: str, wt_ref: str, lib_name: str):
    seq_align = seq_window_align(seq_window, wt_ref, lib_name)
    try:
        assert (seq_align["wt_seq"].find("-") == -1) or (seq_align["rgen_seq"].find("-") == -1), \
               "alignment contains gaps in both sequences"
        assert not seq_align["win_size_erorr"], "sequence length mismatch"
        if (seq_align["rgen_seq"].find("-") == -1) and (seq_align["wt_seq"].find("-") != -1):
            typ, state = "Ins", "NHEJ"
        elif (seq_align["rgen_seq"].find("-") != -1) and (seq_align["wt_seq"].find("-") == -1):
            typ, state = "Del", "NHEJ"
        else:
            typ, state = "WT/Sub", "intact"
        return (seq_align["wt_seq"], seq_align["rgen_seq"], state, typ)
    except AssertionError:
        return (seq_align["wt_seq"], seq_align["rgen_seq"], "NA", "NA")

def get_gap(missing_seq: str, full_seq: str) -> str:
    assert abs(len(missing_seq) - len(full_seq)) < 3, "sequences are not similar length"
    gaps = list(re.finditer(r"-+", missing_seq))
    assert len(gaps) >= 1, "no gaps found"
    return full_seq[gaps[0].start():gaps[0].end()]

def call_mut_name(wt_seq: str, rgen_seq: str, mut_type: str):
    if mut_type == "Del":
        return f"-{get_gap(rgen_seq, wt_seq)}"
    if mut_type == "Ins":
        return f"+{get_gap(wt_seq, rgen_seq)}"
    return None
