#!/usr/bin/env python3
import argparse
import json
import re
import shlex
import subprocess
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd


def normalize_peptide(peptide: str) -> str:
    """
    Normalize peptide strings across common Percolator/search-engine conventions:
    - strip flanking residues: K.PEPTIDE.R -> PEPTIDE
    - remove modifications: M[15.99], C(57.02), etc.
    - keep only A-Z
    """
    s = str(peptide).strip()

    # Strip flanking residues if present: X.PEPTIDE.Y
    m = re.match(r"^[A-Z\-]\.([^\.]+)\.[A-Z\-]$", s)
    if m:
        s = m.group(1)

    # Remove bracket/paren modifications
    s = re.sub(r"\[[^\]]*\]", "", s)
    s = re.sub(r"\([^\)]*\)", "", s)

    # Remove separators / charge / non-AA tokens
    s = re.sub(r"[^A-Z]", "", s.upper())
    return s


def find_col(df: pd.DataFrame, preferred: List[str], contains: Optional[str] = None) -> Optional[str]:
    for c in preferred:
        if c in df.columns:
            return c
    if contains:
        contains = contains.lower()
        for c in df.columns:
            if contains in c.lower():
                return c
    return None


def extract_scan_from_psmid(psmid: str) -> Optional[int]:
    """
    Common patterns:
    - scan=12345
    - file.12345.12345.2 (Comet/TPP style)
    """
    if psmid is None:
        return None
    s = str(psmid)

    m = re.search(r"scan=(\d+)", s)
    if m:
        return int(m.group(1))

    m = re.search(r"\.(\d+)\.(\d+)\.\d+$", s)
    if m:
        return int(m.group(1))

    return None


def scans_to_expr(scans: List[int]) -> str:
    """
    Convert sorted unique scan numbers to ThermoRawFileParser scan expression:
    e.g. [1,2,3,5,7,8] -> "1-3,5,7-8"
    """
    scans = sorted(set(int(x) for x in scans))
    if not scans:
        return ""

    ranges: List[Tuple[int, int]] = []
    start = prev = scans[0]
    for x in scans[1:]:
        if x == prev + 1:
            prev = x
        else:
            ranges.append((start, prev))
            start = prev = x
    ranges.append((start, prev))

    parts = []
    for a, b in ranges:
        parts.append(f"{a}-{b}" if a != b else f"{a}")
    return ",".join(parts)


def load_percolator(percolator_path: Path) -> pd.DataFrame:
    # autodetect delimiter (tab, comma, etc.)
    return pd.read_csv(percolator_path, sep=None, engine="python")


def select_psms_for_peptide(df: pd.DataFrame, target_peptide: str) -> pd.DataFrame:
    pep_col = find_col(df, preferred=["peptide", "Peptide"], contains="pept")
    if pep_col is None:
        raise RuntimeError(f"No peptide column found. Columns: {list(df.columns)}")

    df = df.copy()
    df["_pep_norm"] = df[pep_col].map(normalize_peptide)
    target_norm = normalize_peptide(target_peptide)
    hits = df[df["_pep_norm"] == target_norm].copy()
    return hits


def extract_scans_from_hits(hits: pd.DataFrame) -> List[int]:
    scan_col = find_col(
        hits,
        preferred=["scan", "Scan", "scan_number", "ScanNumber", "scannr", "ScanNr", "First Scan", "first_scan"],
        contains="scan",
    )

    scans: List[int] = []
    if scan_col is not None:
        tmp = pd.to_numeric(hits[scan_col], errors="coerce")
        scans = [int(x) for x in tmp.dropna().astype(int).tolist()]
        return sorted(set(scans))

    psmid_col = find_col(hits, preferred=["PSMId", "psm_id", "specId", "spectrumId"], contains="psmid")
    if psmid_col is None:
        raise RuntimeError(
            f"No scan-like column and no PSMId-like column found. Columns: {list(hits.columns)}"
        )

    for v in hits[psmid_col].tolist():
        sc = extract_scan_from_psmid(v)
        if sc is not None:
            scans.append(sc)

    scans = sorted(set(scans))
    return scans


def run_trfp_query_stdout(trfp_cmd: str, raw_path: Path, scan_expr: str, no_peak_picking: bool) -> List[Dict]:
    """
    Calls:
      ThermoRawFileParser query -i=<raw> -n=<scan_expr> -s
    where -s/--stdout pipes PROXI JSON to stdout and disables logging. :contentReference[oaicite:3]{index=3}
    """
    if not scan_expr:
        return []

    cmd = shlex.split(trfp_cmd) + [
        "query",
        f"-i={str(raw_path)}",
        f"-n={scan_expr}",
        "-s",
    ]
    if no_peak_picking:
        cmd.append("-p")

    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            "ThermoRawFileParser query failed.\n"
            f"Command: {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout}\n"
            f"STDERR:\n{proc.stderr}\n"
        )

    out = proc.stdout.strip()
    if not out:
        return []

    try:
        data = json.loads(out)
    except json.JSONDecodeError as e:
        raise RuntimeError(
            "Failed to parse JSON from ThermoRawFileParser stdout.\n"
            f"JSON error: {e}\n"
            f"First 500 chars of stdout:\n{out[:500]}\n"
        )

    # TRFP returns PROXI JSON spectra (list)
    if isinstance(data, dict) and "spectra" in data:
        return data["spectra"]
    if isinstance(data, list):
        return data
    return [data]


@dataclass
class OutputBundle:
    raw_file: str
    peptide_query: str
    scan_numbers: List[int]
    trfp_scan_expr: str
    psms: List[Dict]
    spectra_proxi: List[Dict]


def main() -> None:
    ap = argparse.ArgumentParser(description="Extract MS2 spectra as PROXI JSON from Thermo .raw by peptide via Percolator PSMs.")
    ap.add_argument("--raw", required=True, type=Path, help="Path to Thermo .raw file")
    ap.add_argument("--percolator", required=True, type=Path, help="Path to Percolator PSM output (TSV/CSV)")
    ap.add_argument("--peptide", required=True, type=str, help="Target peptide sequence (unmodified or with flanks/mods; will be normalized)")
    ap.add_argument("--out", required=True, type=Path, help="Output JSON path")
    ap.add_argument("--trfp-cmd", default="ThermoRawFileParser", type=str, help="ThermoRawFileParser command, supports multi-token strings")
    ap.add_argument("--qvalue-max", default=None, type=float, help="Optional filter if q-value column exists")
    ap.add_argument("--max-psms", default=None, type=int, help="Optional cap on number of PSMs (best q-value first)")
    ap.add_argument("--no-peak-picking", action="store_true", help="Pass -p to TRFP query")
    args = ap.parse_args()

    df = load_percolator(args.percolator)
    hits = select_psms_for_peptide(df, args.peptide)

    if hits.empty:
        bundle = OutputBundle(
            raw_file=str(args.raw),
            peptide_query=args.peptide,
            scan_numbers=[],
            trfp_scan_expr="",
            psms=[],
            spectra_proxi=[],
        )
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(asdict(bundle), indent=2))
        return

    # Optional q-value filtering if present
    qcol = find_col(hits, preferred=["q-value", "qvalue", "q_value"], contains="q")
    if args.qvalue_max is not None and qcol is not None:
        hits = hits[pd.to_numeric(hits[qcol], errors="coerce") <= float(args.qvalue_max)].copy()

    # Sort by q-value if available
    if qcol is not None:
        hits = hits.sort_values(qcol, ascending=True)

    if args.max_psms is not None:
        hits = hits.head(int(args.max_psms)).copy()

    scans = extract_scans_from_hits(hits)
    scan_expr = scans_to_expr(scans)
    spectra = run_trfp_query_stdout(args.trfp_cmd, args.raw, scan_expr, args.no_peak_picking)

    # Keep PSMs as JSON-serializable dicts, drop helper column
    drop_cols = [c for c in ["_pep_norm"] if c in hits.columns]
    psms = hits.drop(columns=drop_cols, errors="ignore").to_dict(orient="records")

    bundle = OutputBundle(
        raw_file=str(args.raw),
        peptide_query=args.peptide,
        scan_numbers=scans,
        trfp_scan_expr=scan_expr,
        psms=psms,
        spectra_proxi=spectra,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(asdict(bundle), indent=2))


if __name__ == "__main__":
    main()
