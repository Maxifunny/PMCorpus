"""Random sample of rule-extracted activities for manual checking."""

import csv
import random
import sqlite3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from populate_kg_v41 import EXTRACTION_METHOD

DATABASE = ROOT / "pubmed.db"
SAMPLE_SIZE = 100
SEED = 2026
OUTPUT_FILE = ROOT / f"kg_sample_{EXTRACTION_METHOD}.csv"

COLUMNS = [
    "activity_id", "pmid", "pmcid", "subject", "relation_type", "object",
    "activity_type", "comparator", "value", "unit", "raw_value",
    "evidence_type", "evidence_sentence", "correct", "note",
]


def get_activities():
    connection = sqlite3.connect(DATABASE)
    connection.row_factory = sqlite3.Row
    rows = connection.execute(
        """
        SELECT
            act.id AS activity_id,
            art.pmid,
            art.pmcid,
            subj.canonical_name AS subject,
            rel.relation_type,
            obj.canonical_name AS object,
            act.activity_type,
            act.comparator,
            act.value,
            act.unit,
            act.raw_value,
            asr.evidence_type,
            asr.evidence_sentence
        FROM kg_activity_v41 AS act
        JOIN kg_assertions_v41 AS asr ON asr.id = act.assertion_id
        JOIN kg_relations_v41 AS rel ON rel.id = asr.relation_id
        JOIN kg_entities_v41 AS subj ON subj.id = rel.subject_entity_id
        JOIN kg_entities_v41 AS obj ON obj.id = rel.object_entity_id
        JOIN articles AS art ON art.id = asr.article_id
        WHERE asr.extraction_method = ?
        ORDER BY act.id
        """,
        (EXTRACTION_METHOD,),
    ).fetchall()
    connection.close()
    return [dict(row) for row in rows]


def main():
    sys.stdout.reconfigure(encoding="utf-8")

    activities = get_activities()
    if not activities:
        sys.exit(f"No {EXTRACTION_METHOD} activities in {DATABASE}")

    sample = random.Random(SEED).sample(activities, min(SAMPLE_SIZE, len(activities)))

    with open(OUTPUT_FILE, "w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter=";")
        writer.writeheader()
        for row in sample:
            writer.writerow({**row, "correct": "", "note": ""})

    print(f"Sampled {len(sample)} of {len(activities):,} activities into {OUTPUT_FILE}.")


if __name__ == "__main__":
    main()
