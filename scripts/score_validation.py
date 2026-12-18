"""
Validation of the candidate-sentence ranking filter (score >= 9).

Two subcommands:

    sample    draw sample A (score >= 9) and sample B (score 3--8) from the
              corpus and write the annotation CSV
    evaluate  read the annotated CSV and report the share of sentences
              labelled as relevant bioactivity statements in A and in B

Usage (from repo root):
    python scripts/score_validation.py sample
    python scripts/score_validation.py evaluate

This measures the precision of a ranking filter on sentences.
"""

from __future__ import annotations

import argparse
import csv
import math
import random
import sqlite3
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from extract_candidates_v41 import classify_sentence, split_sentences

DEFAULT_DB = ROOT / "pubmed.db"
DEFAULT_CSV = ROOT / "docs" / "score_validation_sample.csv"
SEED = 20261214
N_PER_SAMPLE = 50

FIELDS = [
    "item_id",
    "pmid",
    "sentence",
    "relevant",
    "note",
    "sample",
    "score",
    "signals",
    "sentence_number",
]

SIGNAL_LABELS = [
    ("activity", "ACTIVITY"),
    ("quantitative", "VALUE"),
    ("relation", "RELATION"),
    ("method", "METHOD"),
]


def signals_of(flags: dict) -> str:
    return "+".join(label for key, label in SIGNAL_LABELS if flags[key])


def load_candidates(db_path: Path) -> list[dict]:
    con = sqlite3.connect(db_path)
    rows = con.execute(
        "SELECT pmid, full_text FROM articles "
        "WHERE full_text IS NOT NULL AND TRIM(full_text) != '' "
        "ORDER BY pmid"
    ).fetchall()
    con.close()

    candidates = []
    for pmid, text in rows:
        for number, sentence in enumerate(split_sentences(text), start=1):
            flags = classify_sentence(sentence)
            if flags["score"] < 3:
                continue
            candidates.append(
                {
                    "pmid": str(pmid),
                    "sentence_number": number,
                    "sentence": sentence,
                    "score": flags["score"],
                    "signals": signals_of(flags),
                }
            )
    return candidates


def print_distribution(title: str, items: list[dict]) -> None:
    counts = Counter((item["score"], item["signals"]) for item in items)
    print(f"{title}: {len(items):,}")
    for (score, signals), n in sorted(counts.items()):
        print(f"  score {score:>2}  {signals:<32} {n:>6,}")


def cmd_sample(args: argparse.Namespace) -> None:
    candidates = load_candidates(args.db)
    population_a = [c for c in candidates if c["score"] >= 9]
    population_b = [c for c in candidates if 3 <= c["score"] <= 8]

    print_distribution("Population A (score >= 9)", population_a)
    print_distribution("Population B (score 3--8)", population_b)

    rng = random.Random(args.seed)
    sample_a = rng.sample(population_a, args.n)
    sample_b = rng.sample(population_b, args.n)
    for item in sample_a:
        item["sample"] = "A"
    for item in sample_b:
        item["sample"] = "B"

    rows = sample_a + sample_b
    rng.shuffle(rows)
    for index, item in enumerate(rows, start=1):
        item["item_id"] = index
        item["relevant"] = ""
        item["note"] = ""

    print()
    print_distribution("Sample A", sample_a)
    print_distribution("Sample B", sample_b)

    args.csv.parent.mkdir(parents=True, exist_ok=True)
    with args.csv.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        for item in rows:
            writer.writerow({key: item[key] for key in FIELDS})

    print()
    print(f"Seed: {args.seed}")
    print(f"Written: {args.csv} ({len(rows)} rows)")


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return (math.nan, math.nan)
    p = k / n
    denom = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return (centre - half, centre + half)


def fisher_two_sided(a: int, b: int, c: int, d: int) -> float:
    """Two-sided Fisher exact test for the table [[a, b], [c, d]]."""
    row1, row2, col1 = a + b, c + d, a + c
    total = row1 + row2

    def prob(x: int) -> float:
        return (
            math.comb(col1, x)
            * math.comb(total - col1, row1 - x)
            / math.comb(total, row1)
        )

    observed = prob(a)
    low, high = max(0, col1 - row2), min(row1, col1)
    return min(
        1.0,
        sum(prob(x) for x in range(low, high + 1) if prob(x) <= observed * (1 + 1e-9)),
    )


def cmd_evaluate(args: argparse.Namespace) -> None:
    with args.csv.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))

    labels = {"yes": True, "no": False}
    missing = [r["item_id"] for r in rows if r["relevant"].strip().lower() not in labels]
    if missing:
        sys.exit(
            f"{len(missing)} rows without a yes/no label "
            f"(item_id: {', '.join(missing[:20])}{' ...' if len(missing) > 20 else ''})"
        )

    result = {}
    for group in ("A", "B"):
        subset = [r for r in rows if r["sample"] == group]
        yes = sum(labels[r["relevant"].strip().lower()] for r in subset)
        result[group] = (yes, len(subset))
        lo, hi = wilson(yes, len(subset))
        print(
            f"Sample {group}: {yes}/{len(subset)} relevant "
            f"= {100 * yes / len(subset):.1f}% (95% Wilson CI {100 * lo:.1f}--{100 * hi:.1f}%)"
        )

    print()
    print("By score:")
    by_score: dict[int, list[bool]] = {}
    for r in rows:
        by_score.setdefault(int(r["score"]), []).append(labels[r["relevant"].strip().lower()])
    for score in sorted(by_score):
        values = by_score[score]
        print(f"  score {score:>2}: {sum(values)}/{len(values)}")

    print()
    print("By signals:")
    by_signals: dict[str, list[bool]] = {}
    for r in rows:
        by_signals.setdefault(r["signals"], []).append(labels[r["relevant"].strip().lower()])
    for signals in sorted(by_signals, key=lambda s: -len(by_signals[s])):
        values = by_signals[signals]
        print(f"  {signals:<32} {sum(values)}/{len(values)}")

    (ya, na), (yb, nb) = result["A"], result["B"]
    p = fisher_two_sided(ya, na - ya, yb, nb - yb)
    print()
    print(f"Difference A - B: {100 * (ya / na - yb / nb):.1f} percentage points")
    print(f"Fisher exact test (two-sided): p = {p:.2g}")

    print()
    print("LaTeX rows:")
    for group, title in (("A", "A: score $\\geq$ 9"), ("B", "B: score 3--8")):
        yes, n = result[group]
        lo, hi = wilson(yes, n)
        print(
            f"{title} & {n} & {yes} & {100 * yes / n:.1f}\\% "
            f"& {100 * lo:.1f}--{100 * hi:.1f}\\% \\\\"
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)

    p_sample = sub.add_parser("sample", help="draw samples A and B")
    p_sample.add_argument("--db", type=Path, default=DEFAULT_DB)
    p_sample.add_argument("--csv", type=Path, default=DEFAULT_CSV)
    p_sample.add_argument("--n", type=int, default=N_PER_SAMPLE)
    p_sample.add_argument("--seed", type=int, default=SEED)
    p_sample.set_defaults(func=cmd_sample)

    p_eval = sub.add_parser("evaluate", help="summarise the annotated CSV")
    p_eval.add_argument("--csv", type=Path, default=DEFAULT_CSV)
    p_eval.set_defaults(func=cmd_evaluate)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
