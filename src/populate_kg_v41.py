

import re
import sqlite3
import sys
from collections import Counter,defaultdict

import knowledge_graph_v41 as kg

from extract_candidates_v41 import extract_candidates


DATABASE = "pubmed.db"
EXTRACTION_METHOD = "rule_v1"

MIN_PROTEIN_CONTEXTS = 2
# --------------------------------------------------------
# Measurments
# --------------------------------------------------------

MEASUREMENT_PATTERN = re.compile(
    r"(?P<endpoint>IC[\s\-]?50|EC[\s\-]?50|GI[\s\-]?50|"
    r"ED[\s\-]?50|\bK\s?i\b|\bK\s?d\b|\bMIC\b)"
    r"[^.;]{0,40}?"
    r"(?P<comparator>[<>≤≥~=])?\s*"
    r"(?P<value>\d+(?:\.\d+)?)"
    r"(?:\s*±\s*\d+(?:\.\d+)?)?"
    r"\s*(?P<unit>pM|nM|µM|μM|uM|mM|M)\b",
    re.IGNORECASE,
)
RANGE_PREFIX_PATTERN = re.compile(
    r"(?:[\-–−]|\bto)\s*$"
)

UNITS = {
    "pm": "pM",
    "nm": "nM",
    "µm": "µM",
    "μm": "µM",
    "um": "µM",
    "mm": "mM",
    "m": "M",
}

ACTIVITY_TO_RELATION = {
    "IC50": "INHIBITS",
    "GI50": "INHIBITS",
    "MIC": "INHIBITS",
    "KI": "BINDS_TO",
    "KD": "BINDS_TO",
    "EC50": "TARGETS",
    "ED50": "TARGETS",
}
# --------------------------------------------------------
# Compounds
# --------------------------------------------------------


LOCAL_LABEL_PATTERN = re.compile(
    r"\b(?i:compounds?)\s+(?P<numbered>\d{1,3}[a-z]{0,2})\b"
    r"|(?<![\w.])(?P<label>\d{1,3}[a-z]{1,2})(?!\w)"
)

# Suffixes that make "12h", "1st" or "5mg" look like labels.
NON_LABEL_SUFFIXES = {
    "st", "nd", "rd", "th",
    "mg", "ml", "kg", "cm", "nm", "mm", "um",
    "ms", "ns", "ps", "bp", "kb",
    "s", "x",
}

INCUBATION_HOURS = {"12", "24", "36", "48", "72", "96"}

FIGURE_PREFIX_PATTERN = re.compile(
    r"(?:Fig\.?|Figure|Table|Scheme)\s*S?$",
    re.IGNORECASE,
)

INN_STEMS = (
    "tinib", "anib", "ciclib", "parib", "rafenib", "coxib",
    "mab", "pril", "sartan", "olol", "statin", "vir",
    "mycin", "cillin", "floxacin", "dipine", "setron",
    "prazole", "lukast", "gliptin", "gliflozin", "oxetine",
    "triptan", "dronate", "platin", "rubicin", "taxel",
    "caine", "profen",
)

DRUG_PATTERN = re.compile(
    r"\b[a-z]{2,}(?:" + "|".join(INN_STEMS) + r")\b",
    re.IGNORECASE,
)

# --------------------------------------------------------
# Protein targets
# --------------------------------------------------------
SYMBOL_PATTERN = re.compile(
    r"(?<![\w\-])[A-Za-z][A-Za-z0-9]*(?:-[A-Za-z0-9]+)?(?![\w\-])"
)
ENDPOINT_PATTERN = re.compile(
    r"^(?:IC|EC|GI|ED)[\-]?50$|^(?:IC|EC|GI|ED|KI|KD|MIC)$",
    re.IGNORECASE,
)

ROMAN_NUMERAL_PATTERN = re.compile(r"^[IVXL]+$")

MUTATION_PATTERN = re.compile(r"^[A-Z]\d+[A-Z]$")

ISOFORM_SUFFIX_PATTERN = re.compile(r"^-?[A-Z0-9]{1,3}$")

TARGET_LINK_PATTERN = re.compile(
    r"^\W*(?:against|on|for|towards?|of)\s+"
    r"(?:the\s+)?(?:human\s+)?$",
    re.IGNORECASE,
)
COMPOUND_LINK_PATTERN = re.compile(
    r"^\W*(?:for|of|by|with)\s+(?:the\s+)?(?:compounds?\s+)?$",
    re.IGNORECASE,
)
PROTEIN_NEXT_PATTERN = re.compile(
    r"\s*(?:inhibitors?|inhibition|enzymes?|kinases?|receptors?|"
    r"proteases?|isoforms?|isozymes?|proteins?|active\s+site|"
    r"binding\s+(?:site|pocket)|catalytic)\b",
    re.IGNORECASE,
)
PROTEIN_PREVIOUS_PATTERN = re.compile(
    r"(?:inhibition\s+of|inhibitors?\s+of|binding\s+to|"
    r"affinity\s+(?:for|to)|selectivity\s+(?:for|over))"
    r"\s+(?:the\s+)?(?:human\s+)?$",
    re.IGNORECASE,
)
CELL_NEXT_PATTERN = re.compile(
    r"\s*(?:cells?|cell\s+lines?|cancer\s+cells?|xenografts?)\b",
    re.IGNORECASE,
)
ORGANISM_NEXT_PATTERN = re.compile(
    r"\s*(?:strains?|infections?|infected|replication|virus|"
    r"isolates?|bacteria|growth)\b",
    re.IGNORECASE,
)
OTHER_NEXT_PATTERN = re.compile(
    r"\s*(?:IDs?|codes?|entry|entries|accession|"
    r"radicals?|scavenging)\b",
    re.IGNORECASE,
)

MIN_WORD_OCCURRENCES = 2

# --------------------------------------------------------
# Evidence type
# --------------------------------------------------------


EVIDENCE_PATTERNS = (
    ("IN_VIVO", re.compile(r"\bin\s+vivo\b", re.IGNORECASE)),
    ("IN_VITRO", re.compile(
        r"\bin\s+vitro\b|\bassays?\b|\benzymatic\b",
        re.IGNORECASE,
    )),
    ("COMPUTATIONAL", re.compile(
        r"\bdocking\b|\bmolecular\s+dynamics\b|"
        r"\bvirtual\s+screening\b|\bin\s+silico\b",
        re.IGNORECASE,
    )),
)



# --------------------------------------------------------
# Recognition
# --------------------------------------------------------
def is_symbol(text):
    if not 3 <= len(text) <= 15:
        return False
    if(
        ENDPOINT_PATTERN.match(text) or
        ROMAN_NUMERAL_PATTERN.match(text)
        or MUTATION_PATTERN.match(text)
    ):
        return False
    return sum(character.isupper()  for character in text) >= 2

def find_measurements(sentence):

    measurements = []
    for match in MEASUREMENT_PATTERN.finditer(sentence):

        prefix = sentence[:match.start("value")].rstrip()

        if match.group("comparator"):
            prefix = prefix[:-1].rstrip()

        if RANGE_PREFIX_PATTERN.search(prefix):
            continue    

        activity_type = re.sub(
                    r"[\s\-]",
                    "",
                    match.group("endpoint"),
                ).upper()    

        measurements.append(
                    {
                        "activity_type": activity_type,
                        "comparator": match.group("comparator") or "=",
                        "value": float(match.group("value")),
                        "unit": UNITS[match.group("unit").lower()],
                        "raw_value": match.group(0),
                        "start": match.start(),
                        "end": match.end(),
                    }
                )
    return measurements




def find_compounds(sentence):

    compounds = []
    for match in LOCAL_LABEL_PATTERN.finditer(sentence):

        group = (
            "numbered"
            if match.group("numbered")
            else "label"
        )

        label = match.group(group)

        digits = re.match(r"\d+", label).group(0)
        suffix = label[len(digits):]

        if suffix in NON_LABEL_SUFFIXES:
            continue

        if suffix == "h" and digits in INCUBATION_HOURS:
            continue

        if FIGURE_PREFIX_PATTERN.search(
            sentence[:match.start(group)].rstrip()
        ):
            continue

        compounds.append(
            {
                "text":label,
                "kind":"label",
                "start":match.start(group),
                "end":match.end(group),
            }
        )
    for match in DRUG_PATTERN.finditer(sentence):

        compounds.append(
           {
               "text":match.group(0),
                "kind":"drug",
                "start":match.start(),
                "end":match.end(),
               
           } 
        )        

    return compounds




def find_proteins(sentence, protein_lexicon):    
     return [
            {
                "text": match.group(0),
                "start": match.start(),
                "end": match.end(),
            }
            for match in SYMBOL_PATTERN.finditer(sentence)
            if match.group(0) in protein_lexicon
        ]

def nearest(sentence, mentions, measurement, link_pattern):
    """
    Nearest mention ending before the measurement; if there
    is none, the first mention after it, provided that the
    text in between matches link_pattern.
    """
    before = [
        mention for mention in mentions
        if mention["end"] <= measurement["start"]
    ]

    if before:
        return max(before,key=lambda mention:mention["end"])

    after =[
        mention for mention in mentions
        if mention["start"] >= measurement["end"]
    ]

    if not after:
        return None
    first = min(after,key=lambda mention:mention["start"])

    if link_pattern.match(
        sentence[measurement["end"]:first["start"]]
    ):
        return first

    return None 

def evidence_type(sentence):
    for name, pattern in EVIDENCE_PATTERNS:

        if pattern.search(sentence):
            return name
    return None     


# --------------------------------------------------------
# Corpus level protein lexicon
# --------------------------------------------------------
def classify_context(text, start, end):
    following = text[end:end+40]
    if CELL_NEXT_PATTERN.match(following):
        return "cell"
    if ORGANISM_NEXT_PATTERN.match(following):
        return "organism"
    if OTHER_NEXT_PATTERN.match(following):
        return "other"
    if PROTEIN_NEXT_PATTERN.match(following):
        return "protein"
    if PROTEIN_PREVIOUS_PATTERN.search(
        text[max(0,start-40):start]
    ):
        return "protein"
    return None 

def build_protein_lexicon(texts,sentences):
    """
    Determine the type of every symbol in a candidate sentence by aggregating its
    context occurrences across all texts. A symbol is classified as a protein if it
    meets the MIN_PROTEIN_CONTEXTS threshold and its protein contexts outnumber its
    cell-line, organism, and identifier/reagent contexts combined. Symbols whose
    lowercase form functions as an ordinary word in the corpus are rejected.
    Additionally, a symbol with no opposing context is classified as a protein if it
    is an isoform of an established protein family symbol.
    """


    symbols = {
        match.group(0)
        for sentence in sentences
        for match in SYMBOL_PATTERN.finditer(sentence)
        if is_symbol(match.group(0))

    }
    if not symbols:
        return set()

    families = {
        symbol[:length].rstrip("-")
        for symbol in symbols
        for length in range(3,len(symbol))
        if ISOFORM_SUFFIX_PATTERN.match(symbol[length:])
    }    

    counted = symbols | {
       family for family in families if is_symbol(family) 
    }
    symbol_pattern = re.compile(
        r"(?<![\w\-])(?:"
        + "|".join(
            re.escape(symbol)
            for symbol in sorted(counted, key=len, reverse=True)
        )
        + r")(?![\w\-])"
    )

    lower_forms = {symbol.lower() for symbol in counted}

    word_pattern = re.compile(r"\b[a-z][a-z0-9\-]*\b")
    contexts = defaultdict(Counter)
    occurences = Counter()
    word_counts = Counter()
    for text in texts:
        for match in symbol_pattern.finditer(text):
            occurences[match.group(0)] +=1

            context = classify_context(
                text,
                match.start(),
                match.end())

            if context:
                contexts[match.group(0)][context] += 1

        for match in word_pattern.finditer(text):

            if match.group(0) in lower_forms:
                word_counts[match.group(0)] +=1

    for symbol in counted: 
        lower_count = word_counts[symbol.lower()]
        
        if(
            lower_count >= MIN_WORD_OCCURRENCES
            and lower_count >= occurences[symbol]
        ):
            contexts[symbol]["word"] +=1     


    def against(counts):
        return (
            counts["cell"]
            + counts["organism"]
            + counts["other"]
            + counts["word"]
        )
    typed = {
        symbol
        for symbol, counts in contexts.items()
        if counts["protein"] >= MIN_PROTEIN_CONTEXTS
        and counts["word"] == 0
        and counts["protein"] > against(counts)
    }
    proteins = typed & symbols

    isoforms = {
        symbol
        for symbol in symbols - proteins
        if against(contexts[symbol]) == 0
        and any(
            len(family) >=3
            and symbol.startswith(family)
            and ISOFORM_SUFFIX_PATTERN.match(symbol[len(family):])
            for family in typed
        )
    }

    return proteins | isoforms

# --------------------------------------------------------
# Database
# --------------------------------------------------------


def load_articles():
    connection = sqlite3.connect(DATABASE)
    connection.row_factory = sqlite3.Row

    rows = connection.execute(
        """
        SELECT id, pmid, pmcid, full_text
        FROM articles
        WHERE full_text IS NOT NULL
            AND full_text != ''
        ORDER BY id    

        """
    ).fetchall()
    connection.close()
    return [dict(row) for row in rows]

def already_processed(article_id):

    connection = kg.get_connection()

    row = connection.execute(
         """
        SELECT 1
        FROM kg_assertions_v41
        WHERE article_id = ?
            AND extraction_method = ?
        LIMIT 1
        """,
        (article_id, EXTRACTION_METHOD),
    ).fetchone()

    connection.close()
    return row is not None

def get_entity(compound_or_protein, pmid):

    if "kind" not in compound_or_protein:

        return kg.get_or_create_entity(
            compound_or_protein["text"],
            "PROTEIN",
        )

    if compound_or_protein["kind"] == "drug":

        return kg.get_or_create_entity(
            compound_or_protein["text"].lower(),
            "DRUG",
        )

    # Labels such as "2f" are only unique within one article.
    return kg.get_or_create_entity(
        f"{compound_or_protein['text']} [PMID {pmid}]",
        "COMPOUND",
    )

# --------------------------------------------------------
# Extraction
# --------------------------------------------------------

def measurement_sentences(text):

    a,candidates = extract_candidates(text)

    return[
        candidate
        for candidate in candidates
        if candidate ["quantitative"] and candidate ["activity"]
    ]

def extract_facts(sentence,protein_lexicon):
    """
    Return (compound, relation_type, protein, measurements) tuples 
    found in one sentence.
    """
    compounds = find_compounds(sentence)
    proteins = find_proteins(sentence,protein_lexicon)

    facts = defaultdict(list)
    mentions = {}

    for measurement in find_measurements(sentence):
        compound = nearest(
            sentence,compounds,measurement,COMPOUND_LINK_PATTERN
        )
        protein = nearest(
            sentence,proteins,measurement,TARGET_LINK_PATTERN
        )
        if compound is None or protein is None:
            continue
        
        key = (
            compound["kind"],
            compound["text"],
            ACTIVITY_TO_RELATION[measurement["activity_type"]],
            protein["text"],
        )

        mentions[key] = (compound, protein)
        facts[key].append(measurement)

    return [
        (
            mentions[key][0],
            key[2],
            mentions[key][1],
            measurements,
        )
        for key, measurements in facts.items()
    ]





def process_article(article, candidates, protein_lexicon):
    
    counts = Counter()
    for candidate in candidates:
        sentence = candidate["sentence"]
        confidence = round(candidate["score"]/10,2)

        for compound,relation_type,protein, measurements in extract_facts(sentence,protein_lexicon):
            
            subject_id = get_entity(compound,article["pmid"])
            object_id = get_entity(protein,article["pmid"])
            for entity_id, mention in (
                (subject_id,compound),
                (object_id,protein)
            ):
                kg.add_mention(
                    article_id=article["id"],
                    entity_id=entity_id,
                    surface_form=mention["text"],
                    sentence=sentence,
                    extraction_method=EXTRACTION_METHOD,
                    confidence=confidence
                )

            relation_id = kg.get_or_create_relation(
                subject_entity_id=subject_id,
                relation_type=relation_type,
                object_entity_id=object_id,
            )

            assertion_id = kg.add_assertion(
                relation_id=relation_id,
                article_id=article["id"],
                evidence_sentence=sentence,
                evidence_type=evidence_type(sentence),
                extraction_method=EXTRACTION_METHOD,
                confidence=confidence,
            )

            for measurement in  measurements:
                kg.add_activity(
                    assertion_id=assertion_id,
                    activity_type=measurement["activity_type"],
                    value=measurement["value"],
                    unit = measurement["unit"],
                    comparator=measurement["comparator"],
                    raw_value=measurement["raw_value"]
                )
            
            counts["assertions"] += 1
            counts["activities"] += len(measurements)


    counts["articles"] += 1

    return counts





def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pmid = input(
        "PMID[Enter = all articles]"
    )
    kg.create_knowledge_graph_tables()
    articles = load_articles()

    print()
    print(f"Articles with full text: {len(articles):,}")

    candidates = { 
        article["id"]: measurement_sentences(article["full_text"])
        for article in articles                                
    }

    print(
        "Sentences with activity and value: "
        f"{sum(len(c) for c in candidates.values()):,}"
    )
    protein_lexicon = build_protein_lexicon(
        [article["full_text"] for article in articles],
        [
            candidate["sentence"]
            for article_candidates in candidates.values()
            for candidate in article_candidates
        ],
    )
    print(
        "Protein symbols typed from corpus contexts: "
        f"{len(protein_lexicon):,}"
    )
    selected = [
       article for article in articles
       if not pmid or article["pmid"] == pmid
    ]
    if not selected:
        print(f"PMID {pmid} not found.")
        return
    
    totals = Counter()

    for article in selected:

        if already_processed(article["id"]):

            totals["skipped"] += 1
            continue
        totals.update(
            process_article(
                article,
                candidates[article["id"]],
                protein_lexicon,
            )
        )
    print()    

if __name__ == "__main__":
    main()    