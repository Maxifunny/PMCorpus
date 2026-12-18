"""
Evaluation of rule_v1 relation extraction against a manually annotated sample.

    sample    draw the sample and write the annotation files
    evaluate  compute P/R/F1 from the annotated gold file
"""

import argparse
import csv
import json
import math
import random
import re
import sqlite3
import sys
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from extract_candidates_v41 import classify_sentence, split_sentences
import populate_kg_v41 as pop

DEFAULT_DB = ROOT / "pubmed.db"
DOCS = ROOT / "docs"
DEFAULT_SHEET = DOCS / "relation_eval_sentences.csv"
DEFAULT_GOLD = DOCS / "relation_eval_gold.csv"
DEFAULT_PREDICTIONS = DOCS / "relation_eval_predictions.csv"
DEFAULT_META = DOCS / "relation_eval_meta.csv"
DEFAULT_ERRORS = DOCS / "relation_eval_errors.csv"

SEED = 20261215
HIGH_SCORE = 9
NEGATIVES_PER_ARTICLE = 2
REL_TOL = 0.01

# example article from the thesis
EXCLUDED_PMIDS = {"36678580"}

STRATA = {
    "A1": "rule_v1 assertions; IC50 is the only parsed endpoint",
    "A2": "rule_v1 assertions; another endpoint (Ki, Kd, EC50, GI50, ED50, MIC) parsed",
    "B1": "score >= 9, no rule_v1 assertion; IC50 is the only parsed endpoint",
    "B2": "score >= 9, no rule_v1 assertion; another endpoint parsed",
}
ALLOCATION = {"A1": 15, "A2": 8, "B1": 6, "B2": 5}

DELIMITER = ";"

SHEET_FIELDS = [
    "item_id", "sentence_id", "pmid", "pmcid", "sentence",
    "auto_predictions", "annotated", "note",
]
GOLD_FIELDS = [
    "sentence_id", "compound", "protein", "activity_type",
    "comparator", "value", "unit", "note",
]
PREDICTION_FIELDS = [
    "sentence_id", "assertion_id", "activity_id", "compound", "compound_type",
    "relation_type", "protein", "activity_type", "comparator", "value",
    "unit", "raw_value",
]
META_FIELDS = [
    "sentence_id", "article_id", "pmid", "sentence_number", "occurrences",
    "stratum", "group", "score", "article_weight", "sentence_weight",
    "found_compounds", "found_proteins", "found_measurements",
]

ACTIVITY_TYPES = set(pop.ACTIVITY_TO_RELATION)
COMPARATORS = {"=", "<", ">", "≤", "≥", "~"}
TO_NANOMOLAR = {"pM": 1e-3, "nM": 1.0, "µM": 1e3, "mM": 1e6, "M": 1e9}
GREEK = {
    "α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta",
    "ε": "epsilon", "κ": "kappa", "μ": "mu", "µ": "mu",
}


def fold(text):
    text = unicodedata.normalize("NFKC", text).strip()
    return "".join(GREEK.get(character, character) for character in text).casefold()


def strip_pmid(name):
    """'2k [PMID 36678580]' -> '2k'"""
    return re.sub(r"\s*\[PMID \d+\]$", "", name.strip())


def norm_compound(text):
    text = strip_pmid(text)
    text = re.sub(r"^(?:compounds?|cpds?\.?)\s+", "", fold(text))
    return re.sub(r"[^\w]", "", text)


def norm_protein(text):
    return re.sub(r"[^\w]", "", fold(text))


def norm_activity(text):
    return re.sub(r"[\s\-_]", "", text).upper()


def norm_unit(text):
    text = text.strip().replace("μ", "µ")
    if re.fullmatch(r"[uU]M", text):
        return "µM"
    for unit in TO_NANOMOLAR:
        if text.lower() == unit.lower():
            return unit
    return text


def norm_comparator(text):
    text = text.strip()
    return {"": "=", "<=": "≤", ">=": "≥"}.get(text, text)


def parse_value(text):
    return float(text.strip().replace(",", "."))


def aliases(text, normaliser):
    return {normaliser(part) for part in text.split("|") if part.strip()}


def values_match(a, b, rel_tol):
    if a["unit"] in TO_NANOMOLAR and b["unit"] in TO_NANOMOLAR:
        x = a["value"] * TO_NANOMOLAR[a["unit"]]
        y = b["value"] * TO_NANOMOLAR[b["unit"]]
    elif a["unit"] == b["unit"]:
        x, y = a["value"], b["value"]
    else:
        return False
    return math.isclose(x, y, rel_tol=rel_tol, abs_tol=1e-12)


def load_articles(db_path):
    connection = sqlite3.connect(db_path)
    connection.row_factory = sqlite3.Row
    rows = connection.execute(
        "SELECT id, pmid, pmcid, full_text FROM articles "
        "WHERE full_text IS NOT NULL AND TRIM(full_text) != '' ORDER BY id"
    ).fetchall()
    connection.close()
    return [dict(row) for row in rows]


def load_predictions(db_path):
    connection = sqlite3.connect(db_path)
    connection.row_factory = sqlite3.Row
    rows = connection.execute(
        """
        SELECT
            asr.id AS assertion_id,
            asr.article_id,
            asr.evidence_sentence,
            act.id AS activity_id,
            subj.canonical_name AS compound,
            subj.entity_type AS compound_type,
            rel.relation_type,
            obj.canonical_name AS protein,
            act.activity_type,
            act.comparator,
            act.value,
            act.unit,
            act.raw_value
        FROM kg_assertions_v41 AS asr
        JOIN kg_relations_v41 AS rel ON rel.id = asr.relation_id
        JOIN kg_entities_v41 AS subj ON subj.id = rel.subject_entity_id
        JOIN kg_entities_v41 AS obj ON obj.id = rel.object_entity_id
        JOIN kg_activity_v41 AS act ON act.assertion_id = asr.id
        WHERE asr.extraction_method = ?
        ORDER BY asr.id, act.id
        """,
        (pop.EXTRACTION_METHOD,),
    ).fetchall()
    connection.close()
    return [dict(row) for row in rows]


def activity_value_sentences(text):
    sentences = split_sentences(text)
    occurrences = Counter(sentences)
    seen = set()
    result = []
    for number, sentence in enumerate(sentences, start=1):
        if sentence in seen:
            continue
        seen.add(sentence)
        flags = classify_sentence(sentence)
        if flags["activity"] and flags["quantitative"]:
            result.append(
                {
                    "sentence_number": number,
                    "sentence": sentence,
                    "score": flags["score"],
                    "occurrences": occurrences[sentence],
                }
            )
    return result


def other_endpoint(sentences):
    return any(
        measurement["activity_type"] != "IC50"
        for item in sentences
        for measurement in pop.find_measurements(item["sentence"])
    )


def fact_key(compound, relation, protein, measurement):
    return (
        norm_compound(compound), relation, norm_protein(protein),
        measurement["activity_type"], measurement["comparator"],
        round(float(measurement["value"]), 6), measurement["unit"],
    )


def stored_key(row):
    return fact_key(row["compound"], row["relation_type"], row["protein"], row)


def cmd_sample(args):
    articles = load_articles(args.db)
    predictions = load_predictions(args.db)
    with_assertions = {row["article_id"] for row in predictions}

    print("Reading ACTIVITY+VALUE sentences ...")
    av_sentences = {
        article["id"]: activity_value_sentences(article["full_text"])
        for article in articles
    }

    frame = defaultdict(list)
    for article in articles:
        if article["pmid"] in EXCLUDED_PMIDS:
            continue
        sentences = av_sentences[article["id"]]
        high = any(item["score"] >= HIGH_SCORE for item in sentences)
        if article["id"] in with_assertions:
            prefix = "A"
        elif high:
            prefix = "B"
        else:
            continue
        stratum = prefix + ("2" if other_endpoint(sentences) else "1")
        frame[stratum].append(article)

    print()
    print("Sampling frame (articles):")
    for stratum in STRATA:
        print(f"  {stratum}  {len(frame[stratum]):>4}  {STRATA[stratum]}")
    print(f"  excluded PMIDs: {', '.join(sorted(EXCLUDED_PMIDS))}")

    rng = random.Random(args.seed)
    allocation = dict(ALLOCATION)
    for item in args.alloc or []:
        stratum, n = item.split("=")
        allocation[stratum] = int(n)

    chosen = []
    for stratum in STRATA:
        population = frame[stratum]
        n = min(allocation[stratum], len(population))
        for article in rng.sample(population, n):
            chosen.append((stratum, len(population) / n, article))

    print()
    print("Building protein lexicon...")
    lexicon = pop.build_protein_lexicon(
        [article["full_text"] for article in articles],
        [
            item["sentence"]
            for sentences in av_sentences.values()
            for item in sentences
        ],
    )

    by_sentence = defaultdict(list)
    for row in predictions:
        by_sentence[(row["article_id"], row["evidence_sentence"])].append(row)

    sheet, metas, prediction_rows = [], [], []
    chosen.sort(key=lambda item: item[2]["pmid"])
    for stratum, article_weight, article in chosen:
        sentences = av_sentences[article["id"]]
        high = [item for item in sentences if item["score"] >= HIGH_SCORE]
        low = [item for item in sentences if item["score"] < HIGH_SCORE]
        negatives = rng.sample(low, min(args.negatives, len(low)))
        groups = [(item, "high", 1.0) for item in high] + [
            (item, "negative", len(low) / len(negatives)) for item in negatives
        ]
        groups.sort(key=lambda entry: entry[0]["sentence_number"])

        for item, group, sentence_weight in groups:
            sentence = item["sentence"]
            sentence_id = f"{article['pmid']}-{item['sentence_number']}"

            # repeated sentences are stored once per occurrence
            stored = by_sentence.get((article["id"], sentence), [])
            counts = Counter(stored_key(row) for row in stored)
            kept, used = [], Counter()
            for row in stored:
                key = stored_key(row)
                if used[key] < counts[key] // item["occurrences"]:
                    used[key] += 1
                    kept.append(row)

            for row in kept:
                prediction_rows.append(
                    {
                        "sentence_id": sentence_id,
                        **{key: row[key] for key in PREDICTION_FIELDS if key in row},
                        "compound": strip_pmid(row["compound"]),
                    }
                )

            display = "\n".join(
                f"{strip_pmid(row['compound'])} | "
                f"{row['relation_type']} | {row['protein']} | "
                f"{row['activity_type']} {row['comparator']} "
                f"{row['value']:g} {row['unit']}"
                for row in kept
            )
            sheet.append(
                {
                    "sentence_id": sentence_id,
                    "pmid": article["pmid"],
                    "pmcid": article["pmcid"],
                    "sentence": sentence,
                    "auto_predictions": display,
                    "annotated": "",
                    "note": "",
                }
            )
            metas.append(
                {
                    "sentence_id": sentence_id,
                    "article_id": article["id"],
                    "pmid": article["pmid"],
                    "sentence_number": item["sentence_number"],
                    "occurrences": item["occurrences"],
                    "stratum": stratum,
                    "group": group,
                    "score": item["score"],
                    "article_weight": f"{article_weight:.6g}",
                    "sentence_weight": f"{sentence_weight:.6g}",
                    "found_compounds": json.dumps(
                        sorted({c["text"] for c in pop.find_compounds(sentence)}),
                        ensure_ascii=False,
                    ),
                    "found_proteins": json.dumps(
                        sorted({p["text"] for p in pop.find_proteins(sentence, lexicon)}),
                        ensure_ascii=False,
                    ),
                    "found_measurements": json.dumps(
                        [
                            [m["activity_type"], m["comparator"], m["value"], m["unit"]]
                            for m in pop.find_measurements(sentence)
                        ],
                        ensure_ascii=False,
                    ),
                }
            )

    for index, row in enumerate(sheet, start=1):
        row["item_id"] = index

    DOCS.mkdir(parents=True, exist_ok=True)
    if args.gold.exists() and not args.force:
        sys.exit(f"{args.gold} already exists, use --force")
    write_csv(args.sheet, SHEET_FIELDS, sheet)
    write_csv(args.predictions, PREDICTION_FIELDS, prediction_rows)
    write_csv(args.meta, META_FIELDS, metas)
    write_csv(args.gold, GOLD_FIELDS, [])

    print()
    print("Sample:")
    for stratum in STRATA:
        rows = [m for m in metas if m["stratum"] == stratum]
        print(
            f"  {stratum}: {len({m['pmid'] for m in rows})} articles, "
            f"{sum(m['group'] == 'high' for m in rows)} score>={HIGH_SCORE} + "
            f"{sum(m['group'] == 'negative' for m in rows)} score 7-8 sentences, "
            f"{sum(p['sentence_id'] in {m['sentence_id'] for m in rows} for p in prediction_rows)} "
            "predicted activities"
        )
    print(
        f"  total: {len({m['pmid'] for m in metas})} articles, {len(metas)} sentences, "
        f"{len(prediction_rows)} predicted activities"
    )
    print()
    print(f"Seed: {args.seed}")
    for path in (args.sheet, args.gold, args.predictions, args.meta):
        print(f"Written: {path}")


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter=DELIMITER)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fields})


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        header = handle.readline()
        handle.seek(0)
        delimiter = ";" if header.count(";") >= header.count(",") else ","
        return [
            {key.strip(): (value or "").strip() for key, value in row.items() if key}
            for row in csv.DictReader(handle, delimiter=delimiter)
        ]


def load_gold(path, sentence_ids):
    facts, problems = [], []
    for line, row in enumerate(read_csv(path), start=2):
        if not any(row.values()):
            continue
        where = f"{path.name}:{line}"
        if row["sentence_id"] not in sentence_ids:
            problems.append(f"{where} unknown sentence_id {row['sentence_id']!r}")
            continue
        activity = norm_activity(row["activity_type"])
        if activity not in ACTIVITY_TYPES:
            problems.append(f"{where} activity_type {row['activity_type']!r} not in {sorted(ACTIVITY_TYPES)}")
            continue
        comparator = norm_comparator(row.get("comparator", ""))
        if comparator not in COMPARATORS:
            problems.append(f"{where} comparator {row['comparator']!r}")
            continue
        try:
            value = parse_value(row["value"])
        except ValueError:
            problems.append(f"{where} value {row['value']!r} is not a number")
            continue
        if not row["compound"] or not row["protein"] or not row["unit"]:
            problems.append(f"{where} compound, protein and unit are required")
            continue
        facts.append(
            {
                "sentence_id": row["sentence_id"],
                "compound": row["compound"],
                "protein": row["protein"],
                "compounds": aliases(row["compound"], norm_compound),
                "proteins": aliases(row["protein"], norm_protein),
                "activity_type": activity,
                "relation_type": pop.ACTIVITY_TO_RELATION[activity],
                "comparator": comparator,
                "value": value,
                "unit": norm_unit(row["unit"]),
                "note": row.get("note", ""),
            }
        )
    if problems:
        sys.exit("Gold file problems:\n  " + "\n  ".join(problems))
    return facts


def load_predicted(path):
    rows = []
    for row in read_csv(path):
        rows.append(
            {
                **row,
                "compounds": {norm_compound(row["compound"])},
                "proteins": {norm_protein(row["protein"])},
                "activity_type": norm_activity(row["activity_type"]),
                "comparator": norm_comparator(row["comparator"]),
                "value": parse_value(row["value"]),
                "unit": norm_unit(row["unit"]),
            }
        )
    return rows


def same_entity(a, b):
    return bool(a & b)


def activity_match(prediction, gold, rel_tol):
    return (
        same_entity(prediction["compounds"], gold["compounds"])
        and same_entity(prediction["proteins"], gold["proteins"])
        and prediction["activity_type"] == gold["activity_type"]
        and prediction["comparator"] == gold["comparator"]
        and values_match(prediction, gold, rel_tol)
    )


def assertion_match(prediction, gold):
    return (
        same_entity(prediction["compounds"], gold["compounds"])
        and same_entity(prediction["proteins"], gold["proteins"])
        and prediction["relation_type"] == gold["relation_type"]
    )


def one_to_one(predictions, golds, match):
    free = list(range(len(golds)))
    pairs, unmatched = [], []
    for prediction in predictions:
        hit = next((g for g in free if match(prediction, golds[g])), None)
        if hit is None:
            unmatched.append(prediction)
        else:
            free.remove(hit)
            pairs.append((prediction, golds[hit]))
    return pairs, unmatched, [golds[g] for g in free]


def assertions_of(facts):
    seen, result = [], []
    for fact in facts:
        if not any(assertion_match(fact, other) for other in seen):
            seen.append(fact)
            result.append(fact)
    return result


def classify_fp(prediction, golds, rel_tol):
    def near(gold, compound=True, protein=True, value=True):
        return (
            (not compound or same_entity(prediction["compounds"], gold["compounds"]))
            and (not protein or same_entity(prediction["proteins"], gold["proteins"]))
            and (not value or values_match(prediction, gold, rel_tol))
            and gold["activity_type"] == prediction["activity_type"]
        )

    if any(near(g) for g in golds):
        return "wrong comparator"
    if any(near(g, value=False) for g in golds):
        return "wrong value or unit"
    if any(near(g, compound=False) for g in golds):
        return "wrong compound (pairing)"
    if any(near(g, protein=False) for g in golds):
        return "wrong target (pairing)"
    if any(near(g, compound=False, protein=False) for g in golds):
        return "wrong compound and target"
    return "no gold fact for this value"


def classify_fn(gold, meta, sentence, rel_tol):
    measurements = [
        {"activity_type": m[0], "comparator": m[1], "value": float(m[2]), "unit": m[3]}
        for m in json.loads(meta["found_measurements"])
    ]
    if not any(
        m["activity_type"] == gold["activity_type"] and values_match(m, gold, rel_tol)
        for m in measurements
    ):
        return "measurement not parsed"
    compounds = {norm_compound(c) for c in json.loads(meta["found_compounds"])}
    if not gold["compounds"] & compounds:
        return "compound not recognised"
    proteins = {norm_protein(p) for p in json.loads(meta["found_proteins"])}
    if not gold["proteins"] & proteins:
        return "target not in protein lexicon"
    if re.search(r"\brespectively\b", sentence, re.IGNORECASE):
        return "pairing ('respectively')"
    return "pairing (nearest mention)"


def prf(tp, fp, fn):
    p = tp / (tp + fp) if tp + fp else math.nan
    r = tp / (tp + fn) if tp + fn else math.nan
    f = 2 * p * r / (p + r) if tp else (0.0 if fp + fn else math.nan)
    return p, r, f


def pct(x):
    return "  n/a" if math.isnan(x) else f"{100 * x:5.1f}"


def cmd_evaluate(args):
    sheet = read_csv(args.sheet)
    metas = {row["sentence_id"]: row for row in read_csv(args.meta)}
    sentences = {row["sentence_id"]: row for row in sheet}

    pending = [sid for sid, row in sentences.items() if row["annotated"].lower() != "yes"]
    if pending:
        sys.exit(f"{len(pending)} sentences not annotated yet")

    gold = load_gold(args.gold, set(sentences))
    predicted = load_predicted(args.predictions)

    gold_by = defaultdict(list)
    for fact in gold:
        gold_by[fact["sentence_id"]].append(fact)
    pred_by = defaultdict(list)
    for fact in predicted:
        pred_by[fact["sentence_id"]].append(fact)

    per_sentence, errors = [], []
    fp_causes = {"activity": Counter(), "assertion": Counter()}
    fn_causes = {"activity": Counter(), "assertion": Counter()}
    for sid in sorted(sentences, key=lambda s: int(sentences[s]["item_id"])):
        meta = metas[sid]
        sentence = sentences[sid]["sentence"]
        row = {
            "group": meta["group"],
            "weight": float(meta["article_weight"]) * float(meta["sentence_weight"]),
        }
        levels = {
            "activity": (pred_by[sid], gold_by[sid],
                         lambda p, g: activity_match(p, g, args.rel_tol)),
            "assertion": (assertions_of(pred_by[sid]), assertions_of(gold_by[sid]),
                          assertion_match),
        }
        for level, (preds, golds, match) in levels.items():
            pairs, fps, fns = one_to_one(preds, golds, match)
            row[level] = {"tp": len(pairs), "fp": len(fps), "fn": len(fns)}
            for prediction in fps:
                cause = classify_fp(prediction, gold_by[sid], args.rel_tol) \
                    if level == "activity" else "no gold assertion"
                fp_causes[level][cause] += 1
                errors.append(error_row(level, "FP", cause, sid, meta, prediction, sentence))
            for fact in fns:
                cause = classify_fn(fact, meta, sentence, args.rel_tol) \
                    if level == "activity" else "no predicted assertion"
                fn_causes[level][cause] += 1
                errors.append(error_row(level, "FN", cause, sid, meta, fact, sentence))
        row["has_gold"] = bool(gold_by[sid])
        per_sentence.append(row)

    print(f"Articles:  {len({m['pmid'] for m in metas.values()})}")
    print(f"Sentences: {len(per_sentence)} "
          f"({sum(r['group'] == 'high' for r in per_sentence)} score>={HIGH_SCORE}, "
          f"{sum(r['group'] == 'negative' for r in per_sentence)} score 7-8)")
    print(f"Sentences with >=1 gold fact: {sum(r['has_gold'] for r in per_sentence)}")
    print(f"Gold activities: {len(gold)}   Predicted activities: {len(predicted)}")
    print(f"Value tolerance: relative {args.rel_tol:g} after conversion to nM")
    print()

    for level in ("activity", "assertion"):
        tp = sum(r[level]["tp"] for r in per_sentence)
        fp = sum(r[level]["fp"] for r in per_sentence)
        fn = sum(r[level]["fn"] for r in per_sentence)
        wtp = sum(r["weight"] * r[level]["tp"] for r in per_sentence)
        wfp = sum(r["weight"] * r[level]["fp"] for r in per_sentence)
        wfn = sum(r["weight"] * r[level]["fn"] for r in per_sentence)

        print(f"== {level} level ==")
        print(f"  TP {tp}  FP {fp}  FN {fn}")
        for name, value in zip(("P ", "R ", "F1"), prf(tp, fp, fn)):
            print(f"  {name} {pct(value)}%")
        print("  frame-weighted estimate:")
        for name, value in zip(("P ", "R ", "F1"), prf(wtp, wfp, wfn)):
            print(f"  {name} {pct(value)}%")
        print()

    print("== error analysis (activity level) ==")
    print("False positives:")
    for cause, n in fp_causes["activity"].most_common():
        print(f"  {cause:<32} {n:>4}")
    print("False negatives:")
    for cause, n in fn_causes["activity"].most_common():
        print(f"  {cause:<32} {n:>4}")
    print()

    write_csv(args.errors, list(errors[0]) if errors else ["level"], errors)
    print(f"Written: {args.errors} ({len(errors)} rows)")


def error_row(level, kind, cause, sid, meta, fact, sentence):
    return {
        "level": level,
        "kind": kind,
        "cause": cause,
        "sentence_id": sid,
        "stratum": meta["stratum"],
        "group": meta["group"],
        "compound": fact["compound"],
        "relation_type": fact["relation_type"],
        "protein": fact["protein"],
        "activity_type": fact["activity_type"],
        "comparator": fact["comparator"],
        "value": f"{fact['value']:g}",
        "unit": fact["unit"],
        "sentence": sentence,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)

    p_sample = sub.add_parser("sample", help="draw the stratified sample and write the annotation pack")
    p_sample.add_argument("--db", type=Path, default=DEFAULT_DB)
    p_sample.add_argument("--seed", type=int, default=SEED)
    p_sample.add_argument("--negatives", type=int, default=NEGATIVES_PER_ARTICLE,
                          help="score 7-8 ACTIVITY+VALUE sentences per article")
    p_sample.add_argument("--alloc", nargs="*", metavar="STRATUM=N",
                          help=f"articles per stratum (default {ALLOCATION})")
    p_sample.add_argument("--force", action="store_true",
                          help="overwrite an existing gold file")
    p_sample.set_defaults(func=cmd_sample)

    p_eval = sub.add_parser("evaluate", help="compute P/R/F1 from the gold file")
    p_eval.add_argument("--gold", type=Path, default=DEFAULT_GOLD)
    p_eval.add_argument("--rel-tol", type=float, default=REL_TOL)
    p_eval.add_argument("--errors", type=Path, default=DEFAULT_ERRORS)
    p_eval.set_defaults(func=cmd_evaluate)

    for p in (p_sample, p_eval):
        p.add_argument("--sheet", type=Path, default=DEFAULT_SHEET)
        p.add_argument("--predictions", type=Path, default=DEFAULT_PREDICTIONS)
        p.add_argument("--meta", type=Path, default=DEFAULT_META)
    p_sample.add_argument("--gold", type=Path, default=DEFAULT_GOLD)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
