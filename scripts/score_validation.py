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

This measures the precision of a ranking filter on sentences. It is not an
F1 score of relation extraction.
"""

from __future__ import annotations

import argparse
import csv
import random
import sqlite3
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from extract_candidates_v41 import classify_sentence, split_sentences  # noqa: E402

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

    for group in ("A", "B"):
        subset = [r for r in rows if r["sample"] == group]
        yes = sum(labels[r["relevant"].strip().lower()] for r in subset)
        print(
            f"Sample {group}: {yes}/{len(subset)} relevant "
            f"= {100 * yes / len(subset):.1f}%"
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
