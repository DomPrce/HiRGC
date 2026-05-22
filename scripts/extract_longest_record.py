#!/usr/bin/env python3
"""Extract the single longest record from a multi-record FASTA.

NCBI Assembly downloads pack the main chromosome plus plasmid contigs into
one .fna file. For HiRGC benchmarking we want only the main chromosome
(the longest record). This script writes a new FASTA containing just that
record, preserving line wrapping.

Usage:
  extract_longest_record.py INPUT.fa OUTPUT.fa

Authors: Dominik Prce, Ivan Cosic
"""
from __future__ import annotations

import sys
from pathlib import Path


def parse_records(path: Path) -> list[tuple[str, list[str]]]:
  records: list[tuple[str, list[str]]] = []
  header: str | None = None
  body: list[str] = []
  with path.open() as f:
    for line in f:
      if line.startswith(">"):
        if header is not None:
          records.append((header, body))
        header = line.rstrip("\n").rstrip("\r")
        body = []
      else:
        body.append(line)
  if header is not None:
    records.append((header, body))
  return records


def record_length(record: tuple[str, list[str]]) -> int:
  return sum(len(line.strip()) for line in record[1])


def main(argv: list[str]) -> int:
  if len(argv) != 3:
    print(f"usage: {argv[0]} INPUT.fa OUTPUT.fa", file=sys.stderr)
    return 1
  src = Path(argv[1])
  dst = Path(argv[2])
  records = parse_records(src)
  if not records:
    print("no records in input", file=sys.stderr)
    return 1
  longest = max(records, key=record_length)
  print(f"[extract] {src.name}: kept '{longest[0][:60]}...' "
        f"({record_length(longest)} bp) out of {len(records)} records",
        file=sys.stderr)
  with dst.open("w") as f:
    f.write(longest[0] + "\n")
    f.writelines(longest[1])
  return 0


if __name__ == "__main__":
  raise SystemExit(main(sys.argv))
