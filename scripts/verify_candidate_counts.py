"""Candidate-sentence and KG counts reported in the thesis."""

import sqlite3
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from extract_candidates_v41 import classify_sentence, split_sentences

KG_TABLES = [
    ("kg_entities_v41", "entities"),
    ("kg_relations_v41", "relations"),
    ("kg_assertions_v41", "assertions"),
    ("kg_activity_v41", "activities"),
    ("kg_mentions_v41", "mentions"),
]


def main(db_path):
    connection = sqlite3.connect(db_path)
    n_articles = connection.execute(
        "SELECT COUNT(*) FROM articles "
        "WHERE full_text IS NOT NULL AND TRIM(full_text) != ''"
    ).fetchone()[0]
    query = connection.execute("SELECT query FROM searches LIMIT 1").fetchone()[0]
    kg = {
        key: connection.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
        for table, key in KG_TABLES
    }
    rows = connection.execute(
        "SELECT full_text FROM articles "
        "WHERE full_text IS NOT NULL AND TRIM(full_text) != ''"
    ).fetchall()
    connection.close()

    stats = Counter()
    for (text,) in rows:
        has_ge9 = has_q = has_both = False
        for sentence in split_sentences(text):
            stats["sentences"] += 1
            flags = classify_sentence(sentence)
            if flags["score"] > 0:
                stats["candidates"] += 1
            if flags["score"] in (1, 2):
                stats["score_1_2"] += 1
            if flags["score"] >= 9:
                stats["score_ge9"] += 1
                has_ge9 = True
            if flags["activity"]:
                stats["activity"] += 1
            if flags["quantitative"]:
                stats["quantitative"] += 1
                has_q = True
            if flags["activity"] and flags["quantitative"]:
                stats["act_and_quant"] += 1
                has_both = True
            elif flags["quantitative"]:
                stats["quant_not_act"] += 1
        if has_ge9:
            stats["articles_ge9"] += 1
        if has_q:
            stats["articles_quant"] += 1
        if has_both:
            stats["articles_both"] += 1

    s = stats["sentences"] or 1
    a = n_articles or 1

    print(f"DB: {db_path}")
    print(f"Query: {query}")
    print()
    print("=== Corpus / KG ===")
    print(f"Articles with full text: {n_articles}")
    for k, v in kg.items():
        print(f"  {k}: {v}")
    print()
    print("=== Sentences ===")
    print(f"All sentences:                     {stats['sentences']:,}")
    print(f"Candidates (score>0):              {stats['candidates']:,}  "
          f"({100 * stats['candidates'] / s:.1f}%)")
    print(f"Score 1-2 only:                    {stats['score_1_2']:,}  "
          f"({100 * stats['score_1_2'] / s:.1f}%)")
    print(f"ACTIVITY and VALUE:                {stats['act_and_quant']:,}  "
          f"({100 * stats['act_and_quant'] / s:.2f}%)")
    print(f"VALUE:                             {stats['quantitative']:,}  "
          f"({100 * stats['quantitative'] / s:.2f}%)")
    print(f"ACTIVITY:                          {stats['activity']:,}")
    print(f"VALUE without ACTIVITY:            {stats['quant_not_act']:,}")
    print(f"Score >= 9:                        {stats['score_ge9']:,}  "
          f"({100 * stats['score_ge9'] / s:.1f}%)")
    print()
    print("=== Articles ===")
    print(f">=1 ACTIVITY and VALUE:  {stats['articles_both']:,}  "
          f"({100 * stats['articles_both'] / a:.1f}%)")
    print(f">=1 VALUE:               {stats['articles_quant']:,}  "
          f"({100 * stats['articles_quant'] / a:.1f}%)")
    print(f">=1 score>=9:            {stats['articles_ge9']:,}  "
          f"({100 * stats['articles_ge9'] / a:.1f}%)")


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "pubmed.db"
    if not path.exists():
        sys.exit(f"Database not found: {path}")
    main(path)
