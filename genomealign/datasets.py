"""Reference library management: genuine NCBI records, user libraries, synthetic sets.

Statistics are always computed from the FASTA files on disk; metadata.json
carries provenance (accession, organism, gene, source URL, retrieval date).
"""

from __future__ import annotations

import json
import os
import re
import tempfile
from dataclasses import dataclass, field
from datetime import date, datetime, timezone
from functools import lru_cache
from pathlib import Path

from . import config
from .fasta import FastaRecord, SequenceError, composition, normalize_dna, parse_fasta, to_fasta

GENUINE = "genuine"
CUSTOM = "custom"
SYNTHETIC = "synthetic"
IMPORTED_CATEGORY = "imported"


@dataclass
class Library:
    key: str
    label: str
    kind: str                       # genuine | custom | synthetic
    fasta_paths: list[Path]
    description: str = ""
    record_count: int = 0
    total_bases: int = 0
    categories: list[str] = field(default_factory=list)


# ----------------------------------------------------------------- metadata

def load_metadata(path: Path | None = None) -> dict:
    path = path or config.METADATA_PATH
    if not path.exists():
        return {"schema_version": 1, "records": []}
    with open(path, encoding="utf-8") as handle:
        data = json.load(handle)
    data.setdefault("records", [])
    return data


def save_metadata(data: dict, path: Path | None = None) -> None:
    path = path or config.METADATA_PATH
    data["schema_version"] = 1
    data["updated"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    data["records"].sort(key=lambda r: (r.get("category", ""), r.get("accession", "")))
    path.parent.mkdir(parents=True, exist_ok=True)
    # Atomic replace so a crash never leaves a truncated metadata file.
    fd, temporary = tempfile.mkstemp(dir=path.parent, prefix=".metadata-", suffix=".json")
    with os.fdopen(fd, "w", encoding="utf-8") as handle:
        json.dump(data, handle, indent=2, ensure_ascii=False)
        handle.write("\n")
    os.replace(temporary, path)
    read_fasta_file.cache_clear()


def load_sources(path: Path | None = None) -> dict:
    with open(path or config.SOURCES_PATH, encoding="utf-8") as handle:
        return json.load(handle)


def metadata_index(data: dict | None = None) -> dict[str, dict]:
    data = data or load_metadata()
    return {record["accession"]: record for record in data["records"]}


# -------------------------------------------------------------------- FASTA

@lru_cache(maxsize=64)
def _read_fasta_cached(path: str, mtime: float, size: int) -> tuple[FastaRecord, ...]:
    with open(path, encoding="utf-8") as handle:
        return tuple(parse_fasta(handle.read(), allow_plain=False, label=Path(path).name))


def read_fasta_file(path: Path) -> list[FastaRecord]:
    stat = path.stat()
    return list(_read_fasta_cached(str(path), stat.st_mtime, stat.st_size))


read_fasta_file.cache_clear = _read_fasta_cached.cache_clear  # type: ignore[attr-defined]


def append_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a", encoding="utf-8") as handle:
        handle.write(to_fasta(records))
    read_fasta_file.cache_clear()


# ---------------------------------------------------------------- libraries

def _library_stats(library: Library) -> Library:
    count, bases = 0, 0
    for path in library.fasta_paths:
        for record in read_fasta_file(path):
            count += 1
            bases += len(record.sequence)
    library.record_count, library.total_bases = count, bases
    return library


def list_libraries() -> list[Library]:
    """All searchable libraries, with statistics computed from the files."""
    libraries: list[Library] = []
    sources = load_sources()["categories"] if config.SOURCES_PATH.exists() else {}
    genuine_paths = []
    for key, source in sources.items():
        path = config.REAL_DIR / f"{key}.fasta"
        if path.exists():
            genuine_paths.append(path)
            libraries.append(_library_stats(Library(
                key=f"real:{key}", label=source["label"], kind=GENUINE, fasta_paths=[path],
                description=source.get("note", ""), categories=[key])))
    imported = config.REAL_DIR / f"{IMPORTED_CATEGORY}.fasta"
    if imported.exists():
        genuine_paths.append(imported)
        libraries.append(_library_stats(Library(
            key=f"real:{IMPORTED_CATEGORY}", label="Imported NCBI records", kind=GENUINE,
            fasta_paths=[imported], description="Records imported by accession number.",
            categories=[IMPORTED_CATEGORY])))
    if len(genuine_paths) > 1:
        libraries.insert(0, _library_stats(Library(
            key="real:all", label="All genuine references", kind=GENUINE,
            fasta_paths=list(genuine_paths),
            description="Every NCBI record in the local library.",
            categories=[lib.categories[0] for lib in libraries])))
    for path in sorted(config.CUSTOM_DIR.glob("*.fasta")):
        libraries.append(_library_stats(Library(
            key=f"custom:{path.stem}", label=f"Custom · {path.stem}", kind=CUSTOM,
            fasta_paths=[path], description="User-supplied FASTA library (unverified)."
        )))
    for manifest_path in sorted(config.SYNTHETIC_DIR.glob("*/manifest.json")):
        references = manifest_path.parent / "references.fasta"
        if references.exists():
            libraries.append(_library_stats(Library(
                key=f"synthetic:{manifest_path.parent.name}",
                label=f"Synthetic · {manifest_path.parent.name}", kind=SYNTHETIC,
                fasta_paths=[references],
                description="Reproducible synthetic benchmark data (not biological).")))
    return libraries


def get_library(key: str) -> Library:
    for library in list_libraries():
        if library.key == key:
            return library
    raise KeyError(f"Reference library '{key}' is not available.")


def library_records(library: Library) -> list[dict]:
    """Records of a library merged with their provenance metadata."""
    index = metadata_index()
    rows = []
    for path in library.fasta_paths:
        for record in read_fasta_file(path):
            meta = index.get(record.identifier, {})
            stats = composition(record.sequence)
            rows.append({
                "accession": record.identifier,
                "organism": meta.get("organism", ""),
                "gene": meta.get("gene", "") or meta.get("product", ""),
                "definition": meta.get("definition", record.description),
                "category": meta.get("category", library.kind),
                "category_label": meta.get("category_label", library.label),
                "length": len(record.sequence),
                "gc_percent": stats["gc_percent"],
                "source_url": meta.get("source_url", ""),
                "retrieved": meta.get("retrieved", ""),
                "kind": library.kind,
                "sequence": record.sequence,
            })
    return rows


def find_record(accession: str) -> dict | None:
    for library in list_libraries():
        if library.key == "real:all":
            continue
        for row in library_records(library):
            if row["accession"] == accession:
                return row
    return None


# -------------------------------------------------------- genuine additions

def genbank_to_entry(record, category: str, category_label: str, query: str) -> tuple[FastaRecord, dict]:
    sequence, converted = normalize_dna(record.sequence, label=record.accession,
                                        max_length=config.MAX_REFERENCE_LENGTH)
    gene = record.gene or record.product
    description = " | ".join(part for part in (record.organism, gene, category_label) if part)
    fasta_record = FastaRecord(record.accession, description, sequence, converted)
    accession_base, _, version = record.accession.partition(".")
    entry = {
        "accession": record.accession,
        "accession_base": accession_base,
        "version": int(version) if version.isdigit() else None,
        "organism": record.organism,
        "taxonomy": record.taxonomy,
        "definition": record.definition,
        "gene": record.gene,
        "product": record.product,
        "molecule": record.molecule,
        "length": len(sequence),
        "gc_percent": round(composition(sequence)["gc_percent"], 3),
        "ambiguous_bases_converted": converted,
        "category": category,
        "category_label": category_label,
        "fasta_file": f"real/{category}.fasta",
        "fragment": None,  # whole records are stored; never truncated
        "source": "NCBI Nucleotide (GenBank/RefSeq)",
        "source_url": record.source_url,
        "retrieved": record.retrieved,
        "query": query,
        "genuine": True,
    }
    return fasta_record, entry


def known_accessions(data: dict | None = None) -> set[str]:
    data = data or load_metadata()
    known = set()
    for record in data["records"]:
        known.add(record["accession"])
        known.add(record.get("accession_base") or record["accession"].split(".")[0])
    return known


def add_genuine_records(pairs: list[tuple[FastaRecord, dict]], category: str) -> int:
    """Appends records not already present (by accession and base accession)."""
    data = load_metadata()
    known = known_accessions(data)
    new = [(f, e) for f, e in pairs
           if e["accession"] not in known and e["accession_base"] not in known]
    if not new:
        return 0
    append_fasta(config.REAL_DIR / f"{category}.fasta", [f for f, _ in new])
    data["records"].extend(e for _, e in new)
    save_metadata(data)
    return len(new)


_ACCESSION = re.compile(r"^[A-Za-z]{1,6}_?\d{4,10}(\.\d{1,3})?$")


def parse_accession_list(text: str) -> list[str]:
    tokens = [t for t in re.split(r"[\s,;]+", text or "") if t]
    if not tokens:
        raise SequenceError("Enter at least one accession number.")
    if len(tokens) > config.MAX_IMPORT_ACCESSIONS:
        raise SequenceError(f"Import at most {config.MAX_IMPORT_ACCESSIONS} accessions at a time.")
    bad = [t for t in tokens if not _ACCESSION.match(t)]
    if bad:
        raise SequenceError(f"Not a valid NCBI nucleotide accession: {', '.join(bad[:5])}.")
    return list(dict.fromkeys(t.upper() for t in tokens))


def import_accessions(text: str, client=None) -> dict:
    """Downloads records by accession into the 'imported' genuine library."""
    from .ncbi import EntrezClient
    accessions = parse_accession_list(text)
    client = client or EntrezClient()
    fetched = client.fetch(accessions)
    report = {"requested": accessions, "added": [], "skipped": []}
    pairs = []
    known = known_accessions()
    for record in fetched:
        if record.accession in known or record.accession.split(".")[0] in known:
            report["skipped"].append(f"{record.accession}: already in the library")
            continue
        try:
            pairs.append(genbank_to_entry(record, IMPORTED_CATEGORY, "Imported NCBI records",
                                          f"accession import {record.accession}"))
            report["added"].append(record.accession)
        except SequenceError as error:
            report["skipped"].append(f"{record.accession}: {error}")
    returned = {r.accession.split(".")[0] for r in fetched}
    for accession in accessions:
        if accession.split(".")[0] not in returned:
            report["skipped"].append(f"{accession}: not returned by NCBI")
    add_genuine_records(pairs, IMPORTED_CATEGORY)
    return report


# ------------------------------------------------------------ custom uploads

def slugify(name: str) -> str:
    slug = re.sub(r"[^a-z0-9]+", "-", name.lower()).strip("-")[:40]
    if not slug:
        raise SequenceError("Give the library a name containing letters or digits.")
    return slug


def save_custom_library(name: str, fasta_text: str) -> tuple[Library, list[str]]:
    slug = slugify(name)
    path = config.CUSTOM_DIR / f"{slug}.fasta"
    if path.exists():
        raise SequenceError(f"A custom library named '{slug}' already exists.")
    records = parse_fasta(fasta_text, max_record_length=config.MAX_REFERENCE_LENGTH,
                          allow_plain=False, label="Uploaded library")
    genuine_ids = known_accessions()
    clashes = [r.identifier for r in records if r.identifier in genuine_ids]
    if clashes:
        raise SequenceError("These identifiers already belong to genuine NCBI records: "
                            + ", ".join(clashes[:5]))
    warnings = [w for r in records for w in r.warnings]
    config.CUSTOM_DIR.mkdir(parents=True, exist_ok=True)
    path.write_text(to_fasta(records), encoding="utf-8")
    data = load_metadata()
    for record in records:
        data["records"].append({
            "accession": record.identifier,
            "accession_base": record.identifier,
            "organism": "",
            "definition": record.description,
            "gene": "",
            "length": len(record.sequence),
            "category": f"custom:{slug}",
            "category_label": f"Custom · {slug}",
            "fasta_file": f"custom/{slug}.fasta",
            "source": "User upload (not verified against NCBI)",
            "source_url": "",
            "retrieved": date.today().isoformat(),
            "ambiguous_bases_converted": record.converted_ambiguous,
            "genuine": False,
        })
    save_metadata(data)
    return get_library(f"custom:{slug}"), warnings
