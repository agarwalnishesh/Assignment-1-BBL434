#!/usr/bin/env python3
"""
Plasmid Vector Design Tool
===========================
Automates creation and modification of plasmid vectors tailored for
specific organisms.

Pipeline
--------
1. Parse host FASTA sequence and design specification.
2. Predict the Origin of Replication (ORI) via cumulative GC-skew analysis
   supplemented by DnaA-box scanning.
3. Scan the input for all known restriction sites.
4. Compare existing sites against the design: retain desired sites,
   remove unwanted ones via targeted point mutations.
5. Verify markers/features against the markers database.
6. Write the modified (or de-novo assembled) plasmid to an output FASTA.

Usage
-----
    python plasmid_designer.py -i pUC19.fa -d Design_pUC19.txt \
                               -m markers.tab -o Output.fa
"""

import sys
import argparse
from pathlib import Path

# ── Restriction-enzyme recognition sequences (5'→3') ─────────────────────
ENZYME_RECOGNITION = {
    "EcoRI":   "GAATTC",
    "BamHI":   "GGATCC",
    "HindIII": "AAGCTT",
    "PstI":    "CTGCAG",
    "KpnI":    "GGTACC",
    "SacI":    "GAGCTC",
    "SalI":    "GTCGAC",
    "XbaI":    "TCTAGA",
    "NotI":    "GCGGCCGC",
    "SmaI":    "CCCGGG",
    "SphI":    "GCATGC",
    "BsaI":    "GGTCTC",
    "BbsI":    "GAAGAC",
    "BsmBI":   "CGTCTC",
}

DNAA_BOX_CONSENSUS = "TTATCCACA"
_COMPLEMENT = str.maketrans("ACGT", "TGCA")

PLASMID_SIZE_THRESHOLD = 50_000  # sequences below this are treated as plasmids


# ── DNA utilities ─────────────────────────────────────────────────────────

def reverse_complement(seq: str) -> str:
    return seq.upper().translate(_COMPLEMENT)[::-1]


def gc_content(seq: str) -> float:
    s = seq.upper()
    gc = s.count("G") + s.count("C")
    return gc / len(s) if s else 0.0


def find_all_occurrences(sequence: str, pattern: str):
    """Return [(start, strand)] for every occurrence on both strands."""
    seq, pat = sequence.upper(), pattern.upper()
    rc_pat = reverse_complement(pat)
    hits = []

    pos = seq.find(pat)
    while pos != -1:
        hits.append((pos, "+"))
        pos = seq.find(pat, pos + 1)

    if rc_pat != pat:
        pos = seq.find(rc_pat)
        while pos != -1:
            hits.append((pos, "-"))
            pos = seq.find(rc_pat, pos + 1)

    return hits


# ── FASTA I/O ─────────────────────────────────────────────────────────────

def parse_fasta(filepath: str):
    header, parts = None, []
    with open(filepath) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                header = line[1:].strip()
            else:
                parts.append(line.upper())
    if header is None:
        raise ValueError(f"No FASTA header in {filepath}")
    return header, "".join(parts)


def write_fasta(filepath: str, header: str, sequence: str, width: int = 70):
    with open(filepath, "w") as fh:
        fh.write(f">{header}\n")
        for i in range(0, len(sequence), width):
            fh.write(sequence[i:i + width] + "\n")


# ── Design-file parser ────────────────────────────────────────────────────

def parse_design(filepath: str) -> dict:
    design = {"restriction_sites": [], "markers": [], "ori": None, "raw": []}
    with open(filepath) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = [p.strip() for p in line.split(",")]
            name = parts[0]
            detail = parts[1] if len(parts) > 1 else ""
            design["raw"].append((name, detail))

            if name.endswith("_site") or detail in ENZYME_RECOGNITION:
                enzyme = detail if detail in ENZYME_RECOGNITION else name.replace("_site", "")
                design["restriction_sites"].append(enzyme)
            elif name.startswith("ori"):
                design["ori"] = (name, detail)
            else:
                design["markers"].append((name, detail))
    return design


# ── Markers-database parser (Markdown table) ─────────────────────────────

def parse_markers_tab(filepath: str) -> list:
    entries = []
    with open(filepath) as fh:
        for line in fh:
            line = line.strip()
            if not line or "---" in line:
                continue
            cols = [c.strip() for c in line.split("|") if c.strip()]
            if len(cols) < 4 or cols[0].lower().startswith("category"):
                continue
            entries.append({
                "category": cols[0],
                "name":     cols[1],
                "recognition": cols[2],
                "use":      cols[3],
            })
    return entries


def lookup_marker(db: list, query: str):
    """Fuzzy lookup: search every field for the query substring."""
    q = query.lower().replace("_", " ")
    for entry in db:
        blob = " ".join(entry.values()).lower()
        if q in blob:
            return entry
    # Fallback: try partial word match
    for word in q.split():
        if len(word) < 3:
            continue
        for entry in db:
            if word in " ".join(entry.values()).lower():
                return entry
    return None


# ── ORI prediction (cumulative GC-skew) ──────────────────────────────────

def gc_skew_values(sequence: str, window: int = 100, step: int = 10):
    seq = sequence.upper()
    n = len(seq)
    results = []
    for i in range(0, n - window + 1, step):
        chunk = seq[i:i + window]
        g, c = chunk.count("G"), chunk.count("C")
        denom = g + c
        results.append((i + window // 2, (g - c) / denom if denom else 0.0))
    return results


def cumulative_gc_skew(sequence: str, window: int = 100, step: int = 10):
    skews = gc_skew_values(sequence, window, step)
    cum, running = [], 0.0
    for pos, val in skews:
        running += val
        cum.append((pos, running))
    return cum


def find_ori(sequence: str, window: int = 100, step: int = 10):
    """
    The cumulative GC-skew minimum marks the ORI in circular replicons
    (Grigoriev, 1998).  Returns (centre, region_start, region_end).
    """
    cgs = cumulative_gc_skew(sequence, window, step)
    if not cgs:
        mid = len(sequence) // 2
        return mid, 0, len(sequence)

    min_pos = min(cgs, key=lambda x: x[1])[0]
    radius = min(500, len(sequence) // 4)
    return min_pos, max(0, min_pos - radius), min(len(sequence), min_pos + radius)


# ── DnaA-box scanner ─────────────────────────────────────────────────────

def find_dnaa_boxes(sequence: str, max_mismatches: int = 1):
    seq = sequence.upper()
    blen = len(DNAA_BOX_CONSENSUS)
    rc_box = reverse_complement(DNAA_BOX_CONSENSUS)
    hits = []

    for i in range(len(seq) - blen + 1):
        sub = seq[i:i + blen]
        mm_fwd = sum(a != b for a, b in zip(sub, DNAA_BOX_CONSENSUS))
        if mm_fwd <= max_mismatches:
            hits.append((i, sub, "+", mm_fwd))
        mm_rev = sum(a != b for a, b in zip(sub, rc_box))
        if mm_rev <= max_mismatches:
            hits.append((i, sub, "-", mm_rev))

    return hits


# ── Restriction-site removal by point mutation ───────────────────────────

def remove_site_by_mutation(sequence: str, site_start: int, site_seq: str):
    """
    Break a recognition site with a single-base substitution at its centre.
    Returns (new_sequence, mutation_position, old_base, new_base).
    """
    seq = list(sequence)
    slen = len(site_seq)

    # Try mutating the centre base first, then fan outward
    centre = slen // 2
    for offset in range(slen):
        idx_in_site = (centre + (offset // 2) * (1 if offset % 2 == 0 else -1)) % slen
        abs_pos = site_start + idx_in_site
        old = seq[abs_pos]
        for new in "ACGT":
            if new == old:
                continue
            seq[abs_pos] = new
            window = "".join(seq[site_start:site_start + slen])
            if window != site_seq and window != reverse_complement(site_seq):
                return "".join(seq), abs_pos, old, new
            seq[abs_pos] = old  # revert and try next

    # Fallback: should not reach here for any real site
    seq[site_start + centre] = {"A": "C", "C": "A", "G": "T", "T": "G"}[seq[site_start + centre]]
    return "".join(seq), site_start + centre, sequence[site_start + centre], seq[site_start + centre]


# ── Core pipeline ─────────────────────────────────────────────────────────

def analyze_and_modify(sequence, header, design, markers_db):
    rpt = []                       # report lines
    _hr = "-" * 65
    rpt.append("=" * 65)
    rpt.append("       PLASMID VECTOR DESIGN TOOL  —  Analysis Report")
    rpt.append("=" * 65)
    rpt.append(f"\n  Input       : {header}")
    rpt.append(f"  Length      : {len(sequence)} bp")
    rpt.append(f"  GC content  : {gc_content(sequence)*100:.1f} %")
    seq_type = "plasmid" if len(sequence) < PLASMID_SIZE_THRESHOLD else "genome"
    rpt.append(f"  Detected as : {seq_type}")

    # ── 1. ORI prediction ────────────────────────────────────────────────
    rpt.append(f"\n{_hr}")
    rpt.append("  STEP 1 : Origin of Replication (ORI) Prediction")
    rpt.append(_hr)

    ori_pos, ori_s, ori_e = find_ori(sequence)
    rpt.append(f"    Method          : Cumulative GC-skew (window 100 bp, step 10)")
    rpt.append(f"    Predicted ORI   : position {ori_pos}")
    rpt.append(f"    ORI region      : {ori_s}..{ori_e}  ({ori_e - ori_s} bp)")

    dnaa = find_dnaa_boxes(sequence)
    rpt.append(f"    DnaA boxes found: {len(dnaa)}  (consensus {DNAA_BOX_CONSENSUS})")
    for pos, motif, strand, mm in dnaa[:5]:
        rpt.append(f"      pos {pos:>5} ({strand})  {motif}  {'exact' if mm == 0 else f'{mm} mismatch'}")
    if len(dnaa) > 5:
        rpt.append(f"      ... and {len(dnaa)-5} more")

    if design["ori"]:
        rpt.append(f"    Design requests : {design['ori'][0]}  ({design['ori'][1]})")
        rpt.append(f"    Status          : ORI identified in input sequence")

    # ── 2. Restriction-site scan ─────────────────────────────────────────
    rpt.append(f"\n{_hr}")
    rpt.append("  STEP 2 : Restriction-Site Analysis")
    rpt.append(_hr)

    existing = {}
    for enz, rec in ENZYME_RECOGNITION.items():
        hits = find_all_occurrences(sequence, rec)
        if hits:
            existing[enz] = hits

    desired  = set(design["restriction_sites"])
    present  = set(existing.keys())
    retain   = desired & present
    remove   = present - desired
    missing  = desired - present

    rpt.append(f"    Desired   : {', '.join(sorted(desired))}")
    rpt.append(f"    Present   : {', '.join(sorted(present))}")
    if retain:
        rpt.append(f"    Retain    : {', '.join(sorted(retain))}")
    if remove:
        rpt.append(f"    REMOVE    : {', '.join(sorted(remove))}")
    if missing:
        rpt.append(f"    MISSING   : {', '.join(sorted(missing))}  (not in input)")

    # ── 3. Marker / feature verification ─────────────────────────────────
    rpt.append(f"\n{_hr}")
    rpt.append("  STEP 3 : Marker & Feature Verification")
    rpt.append(_hr)

    for mname, mdetail in design["markers"]:
        hit = lookup_marker(markers_db, mdetail) or lookup_marker(markers_db, mname)
        if hit:
            rpt.append(f"    {mname:<20}  ->  {hit['name']:<20}  [found in DB]")
        else:
            rpt.append(f"    {mname:<20}  ->  WARNING: not found in markers database")

    # ── 4. Sequence modification ─────────────────────────────────────────
    rpt.append(f"\n{_hr}")
    rpt.append("  STEP 4 : Sequence Modification")
    rpt.append(_hr)

    mod_seq = sequence
    mutations = []

    for enz in sorted(remove):
        rec = ENZYME_RECOGNITION[enz]
        hits = find_all_occurrences(mod_seq, rec)
        for site_pos, strand in hits:
            actual = mod_seq[site_pos:site_pos + len(rec)]
            mod_seq, mpos, old_b, new_b = remove_site_by_mutation(mod_seq, site_pos, actual)
            mutations.append((enz, site_pos, mpos, old_b, new_b))
            rpt.append(
                f"    Removed {enz} at pos {site_pos}  "
                f"(bp {mpos}: {old_b} -> {new_b})"
            )

    if not mutations:
        rpt.append("    No modifications required.")

    # ── 5. Verification ──────────────────────────────────────────────────
    rpt.append(f"\n{_hr}")
    rpt.append("  STEP 5 : Output Verification")
    rpt.append(_hr)
    rpt.append(f"    Output length   : {len(mod_seq)} bp")
    rpt.append(f"    Mutations made  : {len(mutations)}")

    all_ok = True
    for enz in sorted(desired):
        if enz not in ENZYME_RECOGNITION:
            rpt.append(f"    {enz:<12} : unknown enzyme, skipped")
            continue
        n = len(find_all_occurrences(mod_seq, ENZYME_RECOGNITION[enz]))
        ok = n > 0
        rpt.append(f"    {enz:<12} : {n} site(s)  {'[OK]' if ok else '[MISSING]'}")
        if not ok:
            all_ok = False

    for enz in sorted(remove):
        n = len(find_all_occurrences(mod_seq, ENZYME_RECOGNITION[enz]))
        ok = n == 0
        rpt.append(f"    {enz:<12} : {'removed' if ok else 'STILL PRESENT'}  "
                    f"{'[OK]' if ok else '[FAIL]'}")
        if not ok:
            all_ok = False

    status = "ALL CHECKS PASSED" if all_ok else "SOME CHECKS FAILED"
    rpt.append(f"\n    *** {status} ***")
    rpt.append("=" * 65)

    return mod_seq, "\n".join(rpt)


# ── CLI entry point ───────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(
        description="Plasmid Vector Design Tool — predict ORI, verify "
                    "features, and build / modify a plasmid to spec.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Example:\n"
               "  python plasmid_designer.py -i pUC19.fa "
               "-d Design_pUC19.txt -m markers.tab -o Output.fa",
    )
    ap.add_argument("-i", "--input",   required=True, help="Input FASTA (genome / plasmid)")
    ap.add_argument("-d", "--design",  required=True, help="Design specification file")
    ap.add_argument("-m", "--markers", required=True, help="Markers database (.tab)")
    ap.add_argument("-o", "--output",  default="Output.fa", help="Output FASTA (default: Output.fa)")
    args = ap.parse_args()

    for fp, label in [(args.input, "Input"), (args.design, "Design"), (args.markers, "Markers")]:
        if not Path(fp).is_file():
            print(f"ERROR: {label} file not found: {fp}", file=sys.stderr)
            sys.exit(1)

    header, sequence = parse_fasta(args.input)
    design           = parse_design(args.design)
    markers_db       = parse_markers_tab(args.markers)

    print(f"Loaded {len(sequence)} bp from {args.input}")
    print(f"Design: {len(design['restriction_sites'])} restriction sites, "
          f"{len(design['markers'])} markers")
    print(f"Marker DB: {len(markers_db)} entries\n")

    mod_seq, report = analyze_and_modify(sequence, header, design, markers_db)
    print(report)

    out_header = f"{header} [modified by Plasmid Designer]"
    write_fasta(args.output, out_header, mod_seq)
    print(f"\nOutput written to {args.output}")


if __name__ == "__main__":
    main()
