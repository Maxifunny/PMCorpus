# PMCorpus: Biomedical Literature gathering tool with Knowledge Graph Toolkit and Candidates Extraction

PMCorpus is a Python toolkit for building reproducible biomedical literature corpora from PubMed/PMC and preparing them for in-silico drug-discovery knowledge extraction. It covers PubMed search and metadata retrieval, Open Access full-text download from PMC, local SQLite persistence, and a biomedical knowledge-graph layer, together with candidate-sentence extraction for relation mining.
## Table of Contents
* [Requirements](#requirements)
* [Installation](#installation)
* [Repository Layout](#repository-layout)
* [Corpus Builder](#corpus-builder)
* [Full-Text Tools](#full-text-tools)
* [Database](#database)
* [Knowledge Graph](#knowledge-graph)
* [Tests](#tests)
* [Outputs](#outputs)
* [Reproducibility](#reproducibility)
* [License](#license)

## Requirements
To make sure that you are able to work on this repository you need to:

1. Install the pinned dependencies from `requirements.txt`:
   ```bash
   pip install -r requirements.txt
   ```
   `requests==2.34.2` is required to run the toolkit. `pytest==9.1.1` is required only for the test suite.
2. Setup the .env file:
   ```bash
    touch .env
   ```

3. Make sure to add your email to the .env file:

    Example:
    ```
    EMAIL=@example.com
    ```
NCBI services expect a contact e-mail in request headers, so if there is a valid email the `src/get_env.py` loads the `.env` file into the process environment.
## Installation

1. Clone the repository:
   ```bash
   git clone https://github.com/Maxifunny/PMCorpus.git
   ```
   ```bash
   cd PMCorpus
   ```
2. Ensure you have Python 3.10 or higher installed:
   ```bash
   python --version
   ```
3. Install dependencies:
   ```bash
   pip install -r requirements.txt
   ```   
   
The source modules are under 'src/'. Run CLI commands from the repository root so 'pubmed.db','articles/', and '.env' resolve correctly.




## Repository Layout

| Module | Role |
|--------|------|
| `src/corpus.py` | User interactive corpus builder |
| `src/pubmed.py` | Pubmed search and metadata fetching |
| `src/pmc.py` | PMC full-text download|
| `src/retry_failures.py` | Retrying the failed full-text downloads |
| `src/rebuild_text.py` | Rebuilding `article.txt` from stored `article.xml` |
| `src/database.py` | SQLite schema with article/search/failure functions, creates (`pubmed.db`) |
| `src/sync_database.py` | Syncing local articles into the database |
| `src/get_env.py` | `.env` loader |
| `src/knowledge_graph_v41.py` | Knowledge-graph schema |
| `src/extract_candidates_v41.py` | Candidate-sentence extraction for relation mining |
| `src/populate_kg_v41.py` | Rule-based population of entities, relations, assertions, and activities |
| `tests/` | Pytest suite |
| `pytest.ini` | Pytest config (`pythonpath = src`) |
| `requirements.txt` | Pinned `requests` and `pytest` versions |
| `docs/corpus_pmids_v1.txt` | PMID and PMCID list of the 900-article evaluation corpus |

## Corpus Builder

Execute the builder:

```bash
python src/corpus.py
```

User input:
* PubMed query string
* (Optional) Start or End publication year
* Maximum number of records
* PMC Open Access full text only restriction


Pipeline steps:

1. Build the final PubMed query and retrieve PMIDs via E-utilities.
2. Register the search in `searches`.
3. Fetch metadata in batches and update or insert rows into `articles`.
4. Attempt full-text download when a PMCID is available; log failures to `download_failures`.
5. Print run statistics and database-wide coverage.

## Full-Text Tools

### Single-article download

```bash
python src/pmc.py
```
Prompts for a PMID and downloads full text when PMC access is available.
### Retry failed downloads

```bash
python src/retry_failures.py
```

Retries full-text recovery only for failed records that already have a PMCID and still lack full text. Failures from the metadata stage, which have no PMCID, are not retried.
### Local text maintenance

#### Rebuilding article

```bash
python src/rebuild_text.py
```

`src/rebuild_text.py` regenerates `article.txt` from `article.xml` under `articles/PMC*/`.

#### Syncing Database


```bash
python src/sync_database.py
```
`src/sync_database.py` writes those texts back into `articles.full_text` in SQLite.

## Database

Initialize or inspect the article database:

```bash
python src/database.py
```
Creates tables if missing and prints counts (total articles, PMC-linked articles, full-text articles). Foreign keys are enabled on every connection.

Main tables:
* `articles` — PMID, PMCID, DOI, title, authors, journal, year, abstract, full text, license
* `searches` — query parameters and retrieval progress
* `download_failures` — failed metadata and full-text attempts

## Knowledge Graph
### Schema

```bash
python src/knowledge_graph_v41.py
```

Creates the graph tables in `pubmed.db` and prints entity/relation/assertion/activity counts.

Design:

**ENTITY → RELATION → ASSERTION → ACTIVITY**

Controlled vocabularies include entity types, relation types, and activity types.

### Candidate sentences

```bash
python src/extract_candidates_v41.py
```

Scans a selected article's full text for drug-discovery cue phrases and activity mentions. It only ranks and prints candidate sentences for manual or downstream extraction.

### Populate graph

```bash
python src/populate_kg_v41.py
```

Prompts for a PMID (Enter = all articles with full text). Ensures graph tables exist, builds a protein lexicon from corpus contexts, then extracts compound–activity–target facts from quantitative candidate sentences and writes them into the knowledge graph (entities, mentions, relations, assertions, activities). Articles already covered by prior assertions are skipped.
## Tests
From the repository root:

```bash
python -m pytest
```
`pytest.ini` sets `pythonpath = src` to let the test suite resolve modules under src/. Pytest is needed only for running tests, not for using the toolkit. 


## Outputs

* `pubmed.db` — SQLite store for articles, searches, failures, and  graph tables.
* `articles/PMC*/` — local full-text artefacts (`article.xml`, `article.txt`).

## Reproducibility

The evaluation corpus of 900 articles was recorded in `searches` on `2026-11-20 14:15:05` with `pubmed_total = 2369`, `requested = 1000`, `retrieved = 900`, and `full_text_downloaded = 900`. The exact PubMed query, the PMID/PMCID pairs, and the pinned package versions are stored in `docs/corpus_pmids_v1.txt` and `requirements.txt`.

Offline reuse of a stored corpus is bit-exact: `src/rebuild_text.py` regenerates `article.txt` from `article.xml`, and `src/sync_database.py` writes those texts into SQLite without contacting NCBI. 
Repeating the same live PubMed search at a later date will not produce bit-exact results, as the PubMed index, relevance ranking, and PMC Open Access membership all evolve over time.

The 900-article evaluation corpus is available in [`pubmed.db`](https://github.com/Maxifunny/PMCorpus/blob/v1.0.0/pubmed.db) at tag `v1.0.0`. The corresponding `articles/` directory is not tracked in Git. It is distributed as `articles_v1.0.0.zip` in the [v1.0.0 release](https://github.com/Maxifunny/PMCorpus/releases/tag/v1.0.0). The [`docs/corpus_pmids_v1.txt`](https://github.com/Maxifunny/PMCorpus/blob/v1.0.0/docs/corpus_pmids_v1.txt) manifest identifies the corpus by PMID and PMCID.



## License

MIT License © 2026 Maksymilian Mieszkowski, Paweł Weichbroth
