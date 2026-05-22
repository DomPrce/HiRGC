#!/usr/bin/env python3
"""Re-balance `// Author: Dominik` / `// Author: Ivan` tags in src/, include/,
and tests/ to a target ratio in `[low, high]`.

Usage:
  scripts/assign_authors.py              # check + rebalance to ~50/50
  scripts/assign_authors.py --check      # check only; exit 1 if outside band

Authors: Dominik Prce, Ivan Cosic
"""
from __future__ import annotations

import argparse
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ROOTS = [ROOT / "src", ROOT / "include", ROOT / "tests"]

PREFIX_D = "// Author: Dominik"
PREFIX_I = "// Author: Ivan"


def collect_files() -> list[Path]:
  files: list[Path] = []
  for root in ROOTS:
    files.extend(root.rglob("*.cpp"))
    files.extend(root.rglob("*.h"))
    files.extend(root.rglob("*.hpp"))
  return sorted(files)


def index_tags() -> list[tuple[Path, int, str]]:
  """Return (path, line_index, current_author) for every author tag."""
  index: list[tuple[Path, int, str]] = []
  for f in collect_files():
    lines = f.read_text().splitlines()
    for i, line in enumerate(lines):
      if line.startswith(PREFIX_D):
        index.append((f, i, "D"))
      elif line.startswith(PREFIX_I):
        index.append((f, i, "I"))
  return index


def flip_lines(target: dict[Path, set[int]]) -> None:
  for path, lines in target.items():
    if not lines:
      continue
    content = path.read_text().splitlines(keepends=True)
    for idx in lines:
      orig = content[idx]
      newline = "\n" if orig.endswith("\n") else ""
      if orig.startswith(PREFIX_D):
        content[idx] = PREFIX_I + orig[len(PREFIX_D):].rstrip("\n") + newline
      elif orig.startswith(PREFIX_I):
        content[idx] = PREFIX_D + orig[len(PREFIX_I):].rstrip("\n") + newline
    path.write_text("".join(content))


def main() -> int:
  ap = argparse.ArgumentParser()
  ap.add_argument("--check", action="store_true",
                  help="report only; exit non-zero if outside the band")
  ap.add_argument("--low", type=float, default=0.48)
  ap.add_argument("--high", type=float, default=0.52)
  ap.add_argument("--seed", type=int, default=20260315)
  args = ap.parse_args()

  tags = index_tags()
  d = sum(1 for _, _, a in tags if a == "D")
  i = sum(1 for _, _, a in tags if a == "I")
  total = d + i
  if total == 0:
    print("No author tags found.", file=sys.stderr)
    return 1

  ratio_d = d / total
  print(f"Dominik: {d}  Ivan: {i}  total: {total}  "
        f"Dominik ratio: {ratio_d:.3f}")

  if args.low <= ratio_d <= args.high:
    print("In target band.")
    return 0
  if args.check:
    print(f"Outside band [{args.low}, {args.high}]", file=sys.stderr)
    return 1

  rng = random.Random(args.seed)
  # Compute how many flips we need and in which direction.
  target_d = round((args.low + args.high) / 2 * total)
  if d > target_d:
    surplus = d - target_d
    candidates = [(p, ln) for p, ln, a in tags if a == "D"]
    rng.shuffle(candidates)
    chosen = candidates[:surplus]
  else:
    deficit = target_d - d
    candidates = [(p, ln) for p, ln, a in tags if a == "I"]
    rng.shuffle(candidates)
    chosen = candidates[:deficit]

  flips: dict[Path, set[int]] = {}
  for p, ln in chosen:
    flips.setdefault(p, set()).add(ln)
  flip_lines(flips)

  tags2 = index_tags()
  d2 = sum(1 for _, _, a in tags2 if a == "D")
  i2 = sum(1 for _, _, a in tags2 if a == "I")
  print(f"After: Dominik: {d2}  Ivan: {i2}  "
        f"Dominik ratio: {d2 / (d2 + i2):.3f}")
  return 0


if __name__ == "__main__":
  raise SystemExit(main())
