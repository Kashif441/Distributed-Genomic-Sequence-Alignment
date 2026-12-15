"""Reproducible synthetic DNA datasets for controlled testing and benchmarking.

Synthetic records are never mixed with genuine biological data: they live in
data/synthetic/<name>/, carry SYN_ identifiers and a manifest marked
"synthetic": true.
"""

from __future__ import annotations

import json
import random
import re
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path

from . import config
from .fasta import FastaRecord, to_fasta

GENERATOR_VERSION = 1
BASES = "ACGT"


@dataclass
class SyntheticSpec:
    name: str
    length: int = 1000              # ancestor (reference) length
    references: int = 32
    query_length: int = 500
    seed: int = 42
    substitution_rate: float = 0.05
    insertion_rate: float = 0.01
    deletion_rate: float = 0.01
    query_source: int = 0           # index of the reference the query is drawn from

    def validate(self) -> None:
        if not re.fullmatch(r"[a-z0-9][a-z0-9_-]{0,47}", self.name):
            raise ValueError("Name must use lowercase letters, digits, '-' or '_' (max 48).")
        if not 20 <= self.length <= config.MAX_REFERENCE_LENGTH - 500:
            raise ValueError(f"Length must be between 20 and {config.MAX_REFERENCE_LENGTH - 500}.")
        if not 1 <= self.references <= 2000:
            raise ValueError("Reference count must be between 1 and 2000.")
        if not 10 <= self.query_length <= min(self.length, config.MAX_SEARCH_QUERY_LENGTH):
            raise ValueError("Query length must be between 10 and the reference length "
                             f"(and at most {config.MAX_SEARCH_QUERY_LENGTH}).")
        for label, rate in (("substitution", self.substitution_rate),
                            ("insertion", self.insertion_rate),
                            ("deletion", self.deletion_rate)):
            if not 0.0 <= rate <= 0.5:
                raise ValueError(f"The {label} rate must be between 0 and 0.5.")
        if not 0 <= self.query_source < self.references:
            raise ValueError("query_source must index an existing reference.")


def mutate(sequence: str, rng: random.Random, substitution: float, insertion: float,
           deletion: float) -> str:
    out = []
    for base in sequence:
        roll = rng.random()
        if roll < deletion:
            continue
        if roll < deletion + substitution:
            out.append(rng.choice([b for b in BASES if b != base]))
        else:
            out.append(base)
        if rng.random() < insertion:
            out.append(rng.choice(BASES))
    return "".join(out) or rng.choice(BASES)


def generate(spec: SyntheticSpec) -> dict:
    """Generates the dataset in memory; identical spec -> identical output."""
    spec.validate()
    rng = random.Random(spec.seed)
    ancestor = "".join(rng.choice(BASES) for _ in range(spec.length))
    references = []
    for index in range(spec.references):
        sequence = mutate(ancestor, rng, spec.substitution_rate, spec.insertion_rate,
                          spec.deletion_rate)
        references.append(FastaRecord(f"SYN_{spec.name}_{index + 1:04d}",
                                      f"synthetic reference {index + 1} (seed {spec.seed})",
                                      sequence))
    source = references[spec.query_source].sequence
    length = min(spec.query_length, len(source))
    offset = rng.randint(0, len(source) - length)
    query = mutate(source[offset:offset + length], rng, spec.substitution_rate / 2,
                   spec.insertion_rate / 2, spec.deletion_rate / 2)
    return {
        "spec": spec,
        "ancestor": ancestor,
        "references": references,
        "query": FastaRecord(f"SYN_{spec.name}_query",
                             f"synthetic query from {references[spec.query_source].identifier}"
                             f" offset {offset}", query),
        "query_offset": offset,
    }


def write(dataset: dict, root: Path | None = None, overwrite: bool = False) -> Path:
    root = root or config.SYNTHETIC_DIR
    spec: SyntheticSpec = dataset["spec"]
    folder = root / spec.name
    if folder.exists() and not overwrite:
        raise FileExistsError(f"Synthetic dataset '{spec.name}' already exists.")
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "references.fasta").write_text(to_fasta(dataset["references"]), encoding="utf-8")
    (folder / "query.fasta").write_text(to_fasta([dataset["query"]]), encoding="utf-8")
    lengths = [len(r.sequence) for r in dataset["references"]]
    manifest = {
        "synthetic": True,
        "warning": "Synthetic data generated for testing and benchmarking. Not biological.",
        "generator": "scripts/generate_dataset.py",
        "generator_version": GENERATOR_VERSION,
        "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "parameters": asdict(spec),
        "query_source": dataset["references"][spec.query_source].identifier,
        "query_offset": dataset["query_offset"],
        "query_length": len(dataset["query"].sequence),
        "reference_count": len(lengths),
        "reference_length_min": min(lengths),
        "reference_length_max": max(lengths),
        "total_bases": sum(lengths),
    }
    (folder / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return folder


def load_query(name: str, root: Path | None = None) -> str:
    root = root or config.SYNTHETIC_DIR
    from .fasta import parse_fasta
    text = (root / name / "query.fasta").read_text(encoding="utf-8")
    return parse_fasta(text)[0].sequence


def load_manifest(name: str, root: Path | None = None) -> dict:
    root = root or config.SYNTHETIC_DIR
    return json.loads((root / name / "manifest.json").read_text(encoding="utf-8"))
