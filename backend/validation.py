import random


MAX_SEQUENCE_LENGTH = 100_000
MAX_MATRIX_CELLS = 2_000_000
MAX_MATRIX_EXPORT_CELLS = 40_000
MAX_FASTA_FILE_BYTES = 1_000_000
MAX_SYNTHETIC_SEQUENCE_LENGTH = 1_400
DNA_BASES = "ACGTN"


class InputError(ValueError):
    """Raised when DNA or FASTA input is invalid."""


def normalize_sequence(sequence, label="DNA sequence"):
    if not isinstance(sequence, str):
        raise InputError(f"{label} must be text.")
    if len(sequence) > MAX_SEQUENCE_LENGTH * 2:
        raise InputError(
            f"{label} is too large. The input limit is "
            f"{MAX_SEQUENCE_LENGTH:,} bases."
        )

    normalized = "".join(sequence.split()).upper()
    if not normalized:
        raise InputError(f"{label} must not be empty.")
    if len(normalized) > MAX_SEQUENCE_LENGTH:
        raise InputError(
            f"{label} is too long. The input limit is "
            f"{MAX_SEQUENCE_LENGTH:,} bases."
        )

    invalid_bases = sorted(set(normalized) - set(DNA_BASES))
    if invalid_bases:
        invalid_text = ", ".join(repr(base) for base in invalid_bases)
        raise InputError(
            f"{label} contains invalid character(s): {invalid_text}. "
            "Use only A, C, G, T, or N."
        )
    return normalized


def parse_fasta_bytes(contents, filename="FASTA file"):
    if len(contents) > MAX_FASTA_FILE_BYTES:
        raise InputError(
            f"{filename} exceeds the {MAX_FASTA_FILE_BYTES:,}-byte upload limit."
        )

    try:
        text = contents.decode("utf-8-sig")
    except UnicodeDecodeError as error:
        raise InputError(f"{filename} must be a UTF-8 FASTA file.") from error

    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines or not lines[0].startswith(">"):
        raise InputError(f"{filename} must start with a FASTA header beginning with '>'.")
    if not lines[0][1:].strip():
        raise InputError(f"{filename} has an empty FASTA header.")
    if any(line.startswith(">") for line in lines[1:]):
        raise InputError(
            f"{filename} must contain exactly one FASTA record per sequence upload."
        )
    if len(lines) == 1:
        raise InputError(f"{filename} contains a header but no sequence.")

    return normalize_sequence("".join(lines[1:]), filename)


def get_sequence(manual_sequence, uploaded_file, label):
    if uploaded_file is None:
        return normalize_sequence(manual_sequence, label)

    if uploaded_file.size > MAX_FASTA_FILE_BYTES:
        raise InputError(
            f"{uploaded_file.name} exceeds the "
            f"{MAX_FASTA_FILE_BYTES:,}-byte upload limit."
        )
    return parse_fasta_bytes(uploaded_file.getvalue(), uploaded_file.name)


def load_fasta_file(path):
    try:
        contents = path.read_bytes()
    except OSError as error:
        raise InputError(f"Could not read sample FASTA file {path}: {error}") from error
    return parse_fasta_bytes(contents, path.name)


def validate_matrix_size(sequence1, sequence2, max_cells=MAX_MATRIX_CELLS):
    cell_count = (len(sequence1) + 1) * (len(sequence2) + 1)
    if cell_count > max_cells:
        raise InputError(
            "These sequences would require "
            f"{cell_count:,} scoring-matrix cells. The dashboard limit is "
            f"{max_cells:,}; use shorter sequences."
        )
    return cell_count


def generate_synthetic_sequences(length, seed):
    if not isinstance(length, int) or not 1 <= length <= MAX_SYNTHETIC_SEQUENCE_LENGTH:
        raise InputError(
            f"Synthetic sequence length must be between 1 and "
            f"{MAX_SYNTHETIC_SEQUENCE_LENGTH:,} bases."
        )
    if not isinstance(seed, int) or seed < 0:
        raise InputError("Synthetic sequence seed must be a non-negative integer.")

    generator = random.Random(seed)
    reference = "".join(generator.choices("ACGT", k=length))
    query = "".join(generator.choices("ACGT", k=length))
    return reference, query
