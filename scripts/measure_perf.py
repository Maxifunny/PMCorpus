"""Measure the offline performance numbers used in the paper."""

import shutil
import sqlite3
import statistics
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from extract_candidates_v41 import extract_candidates
from pmc import xml_to_text
import knowledge_graph_v41 as kg
import populate_kg_v41 as pop

DATABASE = str(ROOT / "pubmed.db")
COPY_DATABASE = str(ROOT / "pubmed_perf.db")
ROOTS = [ROOT / "articles", ROOT / "articles_old", ROOT / "articles_in_silco"]
REPEATS = 10

KG_TABLES = [
    "kg_activity_v41",
    "kg_assertions_v41",
    "kg_mentions_v41",
    "kg_relations_v41",
    "kg_entities_v41",
]


def load_corpus():
    conn = sqlite3.connect(DATABASE)
    rows = conn.execute(
        """
        SELECT pmcid, full_text
        FROM articles
        WHERE full_text IS NOT NULL AND TRIM(full_text) != ''
        """
    ).fetchall()
    conn.close()
    return rows


def xml_paths(pmcs):
    paths = []
    for pmcid in pmcs:
        for root in ROOTS:
            cand = root / pmcid / "article.xml"
            if cand.exists():
                paths.append(cand)
                break
    return paths


def use_database(path):
    kg.DATABASE = path
    pop.DATABASE = path


def prepare_copy():
    shutil.copy2(DATABASE, COPY_DATABASE)
    conn = sqlite3.connect(COPY_DATABASE)
    conn.execute("PRAGMA foreign_keys = ON")
    for table in KG_TABLES:
        conn.execute("DROP TABLE IF EXISTS " + table)
    conn.commit()
    conn.close()


def measure_reconversion(paths):
    t0 = time.perf_counter()
    for path in paths:
        xml_to_text(path.read_text(encoding="utf-8", errors="ignore"))
    return time.perf_counter() - t0


def measure_candidates(texts):
    t0 = time.perf_counter()
    for text in texts:
        extract_candidates(text)
    return time.perf_counter() - t0


def populate_copy():
    use_database(COPY_DATABASE)
    kg.create_knowledge_graph_tables()
    articles = pop.load_articles()

    candidates = {}
    for article in articles:
        candidates[article["id"]] = pop.measurement_sentences(article["full_text"])

    texts = [article["full_text"] for article in articles]
    sentences = []
    for article_candidates in candidates.values():
        for candidate in article_candidates:
            sentences.append(candidate["sentence"])
    protein_lexicon = pop.build_protein_lexicon(texts, sentences)

    for article in articles:
        if pop.already_processed(article["id"]):
            continue
        pop.process_article(
            article,
            candidates[article["id"]],
            protein_lexicon,
        )

    stats = kg.get_statistics()
    use_database(DATABASE)
    return stats


def measure_populate():
    prepare_copy()
    t0 = time.perf_counter()
    stats = populate_copy()
    elapsed = time.perf_counter() - t0
    Path(COPY_DATABASE).unlink()
    return elapsed, stats


def measure_sql():
    conn = sqlite3.connect(DATABASE)
    t0 = time.perf_counter()

    conn.execute("SELECT COUNT(*) FROM kg_entities_v41").fetchone()
    conn.execute("SELECT COUNT(*) FROM kg_relations_v41").fetchone()
    conn.execute("SELECT COUNT(*) FROM kg_assertions_v41").fetchone()
    conn.execute("SELECT COUNT(*) FROM kg_activity_v41").fetchone()

    conn.execute(
        """
        SELECT
            articles.pmid,
            kg_activity_v41.activity_type,
            kg_activity_v41.value,
            kg_activity_v41.unit,
            kg_assertions_v41.evidence_sentence
        FROM kg_entities_v41 AS compound
        JOIN kg_relations_v41
            ON kg_relations_v41.subject_entity_id = compound.id
        JOIN kg_entities_v41 AS protein
            ON protein.id = kg_relations_v41.object_entity_id
        JOIN kg_assertions_v41
            ON kg_assertions_v41.relation_id = kg_relations_v41.id
        JOIN kg_activity_v41
            ON kg_activity_v41.assertion_id = kg_assertions_v41.id
        JOIN articles
            ON articles.id = kg_assertions_v41.article_id
        WHERE compound.canonical_name = 'erlotinib'
          AND kg_relations_v41.relation_type = 'INHIBITS'
          AND protein.canonical_name = 'EGFR'
        """
    ).fetchall()

    conn.execute(
        """
        SELECT
            compound.canonical_name,
            kg_relations_v41.relation_type,
            protein.canonical_name,
            kg_activity_v41.activity_type,
            kg_activity_v41.value,
            kg_activity_v41.unit,
            kg_assertions_v41.evidence_sentence
        FROM kg_assertions_v41
        JOIN kg_relations_v41
            ON kg_relations_v41.id = kg_assertions_v41.relation_id
        JOIN kg_entities_v41 AS compound
            ON compound.id = kg_relations_v41.subject_entity_id
        JOIN kg_entities_v41 AS protein
            ON protein.id = kg_relations_v41.object_entity_id
        JOIN kg_activity_v41
            ON kg_activity_v41.assertion_id = kg_assertions_v41.id
        JOIN articles
            ON articles.id = kg_assertions_v41.article_id
        WHERE articles.pmid = '36678580'
        """
    ).fetchall()

    elapsed = time.perf_counter() - t0
    conn.close()
    return elapsed


def print_summary(name, values):
    mean = statistics.mean(values)
    std = statistics.stdev(values)
    median = statistics.median(values)
    print(name)
    print(f"  mean:   {mean:.4f} s")
    print(f"  std:    {std:.4f} s")
    print(f"  median: {median:.4f} s")
    print()


def main():
    rows = load_corpus()
    pmcs = [row[0] for row in rows]
    texts = [row[1] for row in rows]
    paths = xml_paths(pmcs)

    print(f"Articles: {len(rows)}")
    print(f"XML files: {len(paths)}")
    print(f"Repeats: {REPEATS}")
    print()

    reconversion = []
    candidates = []
    populate = []
    sql = []

    for i in range(1, REPEATS + 1):
        print(f"=== Repeat {i}/{REPEATS} ===")

        elapsed = measure_reconversion(paths)
        reconversion.append(elapsed)
        print(f"Re-conversion: {elapsed:.2f} s")

        elapsed = measure_candidates(texts)
        candidates.append(elapsed)
        print(f"Candidates:    {elapsed:.2f} s")

        elapsed, stats = measure_populate()
        populate.append(elapsed)
        print(
            f"Populate KG:   {elapsed:.2f} s"
            f"  ({stats['assertions']} assertions, {stats['activities']} activities)"
        )

        elapsed = measure_sql()
        sql.append(elapsed)
        print(f"SQL queries:   {elapsed:.4f} s")
        print()

    print("=== Summary ===")
    print_summary("Offline re-conversion", reconversion)
    print_summary("Candidate extraction", candidates)
    print_summary("Knowledge-graph population", populate)
    print_summary("SQL queries", sql)



if __name__ == "__main__":
    main()
