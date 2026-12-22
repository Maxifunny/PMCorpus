"""Diagnose why some articles with score >= 9 sentences have no rule_v1 assertions."""

import argparse
import random
import sqlite3
import sys
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from extract_candidates_v41 import (
    classify_sentence,
    extract_candidates,
    split_sentences,
)
from populate_kg_v41 import (
    COMPOUND_LINK_PATTERN,
    EXTRACTION_METHOD,
    MEASUREMENT_PATTERN,
    TARGET_LINK_PATTERN,
    build_protein_lexicon,
    find_compounds,
    find_measurements,
    find_proteins,
    nearest,
)


DEFAULT_DB = "pubmed.db"
SCORE_THRESHOLD = 9
SAMPLE_SIZE = 40

CAUSES = (
    "would_extract",
    "nearest_fail",
    "no_protein",
    "no_compound",
    "no_compound_and_no_protein",
    "measurement_range_or_filtered",
    "measurement_parse_fail",
    "no_act_quant_sentence",
)


def has_high_score(text):
    return any(
        classify_sentence(sentence)["score"] >= SCORE_THRESHOLD
        for sentence in split_sentences(text)
    )


def load_articles(db_path):
    connection = sqlite3.connect(db_path)
    connection.row_factory = sqlite3.Row
    rows = connection.execute(
        """
        SELECT id, pmid, full_text
        FROM articles
        WHERE full_text IS NOT NULL
          AND TRIM(full_text) != ''
        ORDER BY id
        """
    ).fetchall()
    connection.close()
    return [dict(row) for row in rows]


def assertion_article_ids(db_path):
    connection = sqlite3.connect(db_path)
    rows = connection.execute(
        """
        SELECT DISTINCT article_id
        FROM kg_assertions_v41
        WHERE extraction_method = ?
        """,
        (EXTRACTION_METHOD,),
    ).fetchall()
    connection.close()
    return {row[0] for row in rows}


def measurement_candidates(text):
    _, candidates = extract_candidates(text)
    return [c for c in candidates if c["quantitative"] and c["activity"]]


def classify_sentence_failure(sentence, protein_lexicon):
    compounds = find_compounds(sentence)
    proteins = find_proteins(sentence, protein_lexicon)
    measurements = find_measurements(sentence)

    if not measurements:
        if MEASUREMENT_PATTERN.search(sentence) is None:
            return "measurement_parse_fail"
        return "measurement_range_or_filtered"

    if not compounds and not proteins:
        return "no_compound_and_no_protein"
    if not compounds:
        return "no_compound"
    if not proteins:
        return "no_protein"

    for measurement in measurements:
        compound = nearest(sentence, compounds, measurement, COMPOUND_LINK_PATTERN)
        protein = nearest(sentence, proteins, measurement, TARGET_LINK_PATTERN)
        if compound is not None and protein is not None:
            return "would_extract"
    return "nearest_fail"


def classify_article(text, protein_lexicon):
    candidates = measurement_candidates(text)
    if not candidates:
        return "no_act_quant_sentence", Counter({"no_act_quant_sentence": 1})

    reasons = Counter(
        classify_sentence_failure(c["sentence"], protein_lexicon) for c in candidates
    )
    if reasons["would_extract"]:
        return "would_extract", reasons
    top = max(reasons.values())
    tied = [r for r, n in reasons.items() if n == top]
    return min(tied, key=CAUSES.index), reasons


def corpus_counts(articles, assertion_ids):
    high_score = {a["id"] for a in articles if has_high_score(a["full_text"])}
    with_assert = assertion_ids & {a["id"] for a in articles}

    return {
        "n_articles": len(articles),
        "n_high_score": len(high_score),
        "n_with_assert": len(with_assert),
        "n_intersection": len(high_score & with_assert),
        "n_high_no_assert": len(high_score - with_assert),
        "n_assert_no_high": len(with_assert - high_score),
        "high_no_assert_ids": high_score - with_assert,
    }


def build_lexicon(articles):
    return build_protein_lexicon(
        [article["full_text"] for article in articles],
        [
            candidate["sentence"]
            for article in articles
            for candidate in measurement_candidates(article["full_text"])
        ],
    )


def sample_and_classify(articles, high_no_assert_ids, protein_lexicon, sample_size, seed):
    by_id = {article["id"]: article for article in articles}
    pool = sorted(high_no_assert_ids)
    if sample_size is None or sample_size >= len(pool):
        sample_ids = pool
    else:
        sample_ids = random.Random(seed).sample(pool, sample_size)

    article_reasons = Counter()
    sentence_reasons = Counter()
    examples = defaultdict(list)

    for article_id in sample_ids:
        article = by_id[article_id]
        reason, per_sentence = classify_article(article["full_text"], protein_lexicon)
        article_reasons[reason] += 1
        sentence_reasons.update(per_sentence)
        if len(examples[reason]) < 3:
            examples[reason].append(article["pmid"])

    return sample_ids, article_reasons, sentence_reasons, examples


def print_report(counts, sample_ids, article_reasons, sentence_reasons, examples):
    n = counts["n_articles"]
    print("=== Corpus counts (ranking vs population) ===")
    print(f"Articles with full text: {counts['n_articles']}")
    print(
        f"Articles with score>={SCORE_THRESHOLD}:               "
        f"{counts['n_high_score']} "
        f"({100 * counts['n_high_score'] / n:.1f}%)"
    )
    print(
        f"Articles with >=1 assertion ({EXTRACTION_METHOD}): "
        f"{counts['n_with_assert']} "
        f"({100 * counts['n_with_assert'] / n:.1f}%)"
    )
    print(f"Intersection (high-score AND assert): {counts['n_intersection']}")
    print(f"High-score, zero assertions:          {counts['n_high_no_assert']}")
    print(f"Assertions but no score>={SCORE_THRESHOLD}:           {counts['n_assert_no_high']}")
    print()
    print(f"=== Sample of high-score / zero-assertion articles (n={len(sample_ids)}) ===")
    print("Article-level primary cause:")
    for key, value in article_reasons.most_common():
        print(f"  {key:32s} {value:4d}  ({100 * value / len(sample_ids):5.1f}%)")
    print()
    print("Sentence-level reasons inside the sample (activity+value sentences):")
    total_s = sum(sentence_reasons.values()) or 1
    for key, value in sentence_reasons.most_common():
        print(f"  {key:32s} {value:4d}  ({100 * value / total_s:5.1f}%)")
    print()
    print("Example PMIDs by cause:")
    for key, pmids in examples.items():
        print(f"  {key}: {', '.join(pmids)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", default=DEFAULT_DB)
    parser.add_argument(
        "--sample",
        type=int,
        default=SAMPLE_SIZE,
        help=f"number of high-score / zero-assertion articles (default {SAMPLE_SIZE})",
    )
    parser.add_argument("--all", action="store_true", help="classify all of them")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    sys.stdout.reconfigure(encoding="utf-8")

    articles = load_articles(args.db)
    assertion_ids = assertion_article_ids(args.db)
    counts = corpus_counts(articles, assertion_ids)

    print("Building protein lexicon...")
    protein_lexicon = build_lexicon(articles)
    print(f"Protein lexicon size: {len(protein_lexicon)}")
    print()

    sample_size = None if args.all else args.sample
    sample_ids, article_reasons, sentence_reasons, examples = sample_and_classify(
        articles,
        counts["high_no_assert_ids"],
        protein_lexicon,
        sample_size,
        args.seed,
    )
    print_report(counts, sample_ids, article_reasons, sentence_reasons, examples)


if __name__ == "__main__":
    main()
