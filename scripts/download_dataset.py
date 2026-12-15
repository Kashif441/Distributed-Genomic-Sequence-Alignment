#!/usr/bin/env python3
"""Download genuine reference sequences from NCBI into data/real/.

Examples
  python scripts/download_dataset.py                       # all categories in data/sources.json
  python scripts/download_dataset.py --categories plant_rbcl human_genes
  python scripts/download_dataset.py --accession NM_000518.5 NR_024570.1
  python scripts/download_dataset.py --refresh             # rebuild genuine categories
  python scripts/download_dataset.py --expand              # grow the library towards ~1,000 records

Set NCBI_API_KEY (optional, raises the rate limit) and NCBI_EMAIL (optional,
recommended by NCBI) in the environment if desired.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from genomealign import config, datasets  # noqa: E402
from genomealign.fasta import SequenceError  # noqa: E402
from genomealign.ncbi import EntrezClient, NCBIError  # noqa: E402


def target_matches(record, category: str, target: str) -> bool:
    if category == "human_genes":
        return record.gene.upper() == target.upper()
    return record.organism.lower().startswith(target.lower())


def download_category(client: EntrezClient, key: str, source: dict, candidates: int) -> None:
    label = source["label"]
    print(f"\n== {label} ({key})")
    pairs, missing = [], []
    known = datasets.known_accessions()
    for target in source["targets"]:
        term = source["term_template"].format(name=target)
        try:
            uids = client.search(term, retmax=candidates)
            records = client.fetch(uids) if uids else []
        except NCBIError as error:
            print(f"   ! {target}: {error}")
            missing.append(target)
            continue
        chosen = None
        for record in records:
            if record.accession in known or record.accession.split(".")[0] in known:
                chosen = "present"
                break
            if not record.sequence or not target_matches(record, key, target):
                continue
            try:
                chosen = datasets.genbank_to_entry(record, key, label, term)
                break
            except SequenceError as error:
                print(f"   - skip {record.accession}: {error}")
        if chosen == "present":
            print(f"   = {target}: already present")
        elif chosen is None:
            print(f"   ! {target}: no suitable record found")
            missing.append(target)
        else:
            fasta_record, entry = chosen
            pairs.append(chosen)
            known.update({entry["accession"], entry["accession_base"]})
            print(f"   + {entry['accession']:<14} {entry['length']:>5} bp  "
                  f"{entry['organism']} | {entry['gene'] or entry['product']}")
    added = datasets.add_genuine_records(pairs, key)
    print(f"   {added} record(s) added; {len(missing)} target(s) without a record")


def expand_category(client: EntrezClient, key: str, source: dict, batch: int = 100) -> None:
    """Adds up to `bulk_target` genuine records from one broad Entrez query.

    One record per organism (per gene for human transcripts) keeps the library diverse.
    """
    label, target = source["label"], int(source.get("bulk_target", 0))
    term = source.get("bulk_term")
    if not term or target <= 0:
        return
    print(f"\n== {label} ({key}): up to {target} records")
    data = datasets.load_metadata()
    known = datasets.known_accessions(data)
    def identity(item) -> str:
        field = "gene" if key == "human_genes" else "organism"
        value = item.get(field, "") if isinstance(item, dict) else getattr(item, field, "")
        return (value or "").strip().lower()
    seen = {identity(r) for r in data["records"] if r.get("category") == key}
    try:
        uids = client.search(term, retmax=target * 4)
    except NCBIError as error:
        print(f"   ! search failed: {error}")
        return
    pairs = []
    for start in range(0, len(uids), batch):
        if len(pairs) >= target:
            break
        try:
            records = client.fetch(uids[start:start + batch])
        except NCBIError as error:
            print(f"   ! fetch failed: {error}")
            continue
        for record in records:
            if len(pairs) >= target:
                break
            ident = identity(record)
            if (not record.sequence or not ident or ident in seen or record.accession in known
                    or record.accession.split(".")[0] in known):
                continue
            try:
                fasta_record, entry = datasets.genbank_to_entry(record, key, label, term)
            except SequenceError:
                continue
            pairs.append((fasta_record, entry))
            seen.add(ident)
            known.update({entry["accession"], entry["accession_base"]})
        print(f"   … {len(pairs)} selected after {min(start + batch, len(uids))} candidates", flush=True)
    added = datasets.add_genuine_records(pairs, key)
    print(f"   {added} record(s) added")


def refresh(categories: list[str]) -> None:
    data = datasets.load_metadata()
    data["records"] = [r for r in data["records"] if r.get("category") not in categories]
    datasets.save_metadata(data)
    for key in categories:
        path = config.REAL_DIR / f"{key}.fasta"
        if path.exists():
            path.unlink()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--categories", nargs="*", help="category keys from data/sources.json")
    parser.add_argument("--accession", nargs="*", help="import specific accession numbers")
    parser.add_argument("--candidates", type=int, default=5,
                        help="search hits examined per target (default 5)")
    parser.add_argument("--expand", action="store_true",
                        help="add bulk records per category (bulk_term/bulk_target in sources.json)")
    parser.add_argument("--refresh", action="store_true",
                        help="remove the selected categories before downloading")
    args = parser.parse_args()

    client = EntrezClient()
    if args.accession:
        report = datasets.import_accessions(" ".join(args.accession), client)
        print("added:", ", ".join(report["added"]) or "none")
        for line in report["skipped"]:
            print("skipped:", line)
        return 0

    sources = datasets.load_sources()["categories"]
    categories = args.categories or list(sources)
    unknown = [c for c in categories if c not in sources]
    if unknown:
        parser.error(f"unknown categories: {', '.join(unknown)}")
    if args.refresh:
        refresh(categories)
    for key in categories:
        if args.expand:
            expand_category(client, key, sources[key])
        else:
            download_category(client, key, sources[key], args.candidates)
    total = len(datasets.load_metadata()["records"])
    print(f"\nmetadata.json now lists {total} record(s).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
