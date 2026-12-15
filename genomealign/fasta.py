"""Safe FASTA parsing, DNA validation and sequence statistics."""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from . import config

# IUPAC ambiguity codes other than N. They are converted to N (unknown base),
# which the engine scores as a mismatch, and the conversion is always reported.
IUPAC_AMBIGUITY = set("RYKMSWBDHV")
VALID_BASES = set("ACGTN")
_WHITESPACE = re.compile(r"\s+")


class SequenceError(ValueError):
    """Raised for invalid DNA or FASTA input, with a user-readable message."""


@dataclass
class FastaRecord:
    identifier: str
    description: str
    sequence: str
    converted_ambiguous: int = 0
    warnings: list[str] = field(default_factory=list)

    @property
    def header(self) -> str:
        return f"{self.identifier} {self.description}".strip()


def normalize_dna(raw: str, *, label: str = "Sequence", allow_iupac: bool = True,
                  max_length: int | None = None) -> tuple[str, int]:
    """Uppercases, strips whitespace and validates a DNA string.

    Returns (sequence, number_of_IUPAC_codes_converted_to_N).
    """
    sequence = _WHITESPACE.sub("", raw or "").upper()
    if not sequence:
        raise SequenceError(f"{label} is empty.")
    converted = 0
    invalid = set()
    chars = []
    for base in sequence:
        if base in VALID_BASES:
            chars.append(base)
        elif allow_iupac and base in IUPAC_AMBIGUITY:
            chars.append("N")
            converted += 1
        else:
            invalid.add(base)
    if invalid:
        shown = ", ".join(sorted(repr(c) for c in invalid)[:6])
        hint = " (RNA 'U' is not accepted; supply DNA)" if "U" in invalid else ""
        raise SequenceError(
            f"{label} contains characters other than A, C, G, T and N: {shown}{hint}.")
    if max_length is not None and len(chars) > max_length:
        raise SequenceError(f"{label} has {len(chars):,} bases; the limit is {max_length:,}.")
    return "".join(chars), converted


def parse_fasta(text: str, *, max_records: int = config.MAX_FASTA_RECORDS,
                max_record_length: int | None = None, allow_plain: bool = True,
                label: str = "FASTA input") -> list[FastaRecord]:
    """Parses FASTA text. A header-less plain sequence is accepted if allow_plain."""
    if len(text.encode("utf-8", errors="ignore")) > config.MAX_UPLOAD_BYTES:
        raise SequenceError(
            f"{label} is larger than {config.MAX_UPLOAD_BYTES // (1024 * 1024)} MB.")
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    records: list[FastaRecord] = []
    identifier = None
    description = ""
    chunks: list[str] = []
    seen: set[str] = set()

    def flush():
        if identifier is None:
            return
        sequence, converted = normalize_dna(
            "".join(chunks), label=f"Record {identifier}", max_length=max_record_length)
        record = FastaRecord(identifier, description, sequence, converted)
        if converted:
            record.warnings.append(
                f"{identifier}: {converted} IUPAC ambiguity code(s) converted to N.")
        records.append(record)

    for line in lines:
        line = line.strip()
        if not line or line.startswith(";"):
            continue
        if line.startswith(">"):
            flush()
            header = line[1:].strip()
            if not header:
                raise SequenceError(f"{label} contains an empty FASTA header.")
            parts = header.split(None, 1)
            identifier = re.sub(r"[^A-Za-z0-9_.:|-]", "_", parts[0])[:80]
            description = parts[1][:300] if len(parts) > 1 else ""
            if identifier in seen:
                raise SequenceError(f"{label} contains the identifier {identifier} twice.")
            seen.add(identifier)
            chunks = []
            if len(records) >= max_records:
                raise SequenceError(f"{label} has more than {max_records:,} records.")
        else:
            if identifier is None:
                if not allow_plain:
                    raise SequenceError(f"{label} has sequence data before the first '>' header.")
                identifier, description, chunks = "sequence_1", "", []
                seen.add(identifier)
            chunks.append(line)
    flush()
    if not records:
        raise SequenceError(f"{label} contains no sequences.")
    return records


def to_fasta(records, width: int = 70) -> str:
    out = []
    for record in records:
        out.append(f">{record.header}")
        sequence = record.sequence
        out.extend(sequence[i:i + width] for i in range(0, len(sequence), width))
    return "\n".join(out) + "\n"


def composition(sequence: str) -> dict:
    """Base counts and GC content (GC over unambiguous bases only)."""
    counts = {base: sequence.count(base) for base in "ACGTN"}
    unambiguous = counts["A"] + counts["C"] + counts["G"] + counts["T"]
    gc = (counts["G"] + counts["C"]) / unambiguous * 100 if unambiguous else 0.0
    return {"length": len(sequence), "counts": counts, "gc_percent": gc}


def reverse_complement(sequence: str) -> str:
    table = str.maketrans("ACGTN", "TGCAN")
    return sequence.translate(table)[::-1]
