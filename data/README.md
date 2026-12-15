# GenomeAlign data

| Path | Contents | Origin |
|---|---|---|
| `real/*.fasta` | Genuine nucleotide records, one FASTA file per category | NCBI Nucleotide (GenBank / RefSeq) |
| `metadata.json` | Provenance for every record (see fields below) | written by the download script |
| `sources.json` | Selection criteria: target organisms / genes and Entrez filters | hand-written configuration |
| `custom/*.fasta` | User-uploaded libraries (unverified, kept separate) | created from the web app |
| `synthetic/<name>/` | Reproducible synthetic datasets + `manifest.json` | `scripts/generate_dataset.py` |
| `test_cases/known_answers.json` | Hand-verified alignment fixtures and invalid inputs | used by the test suites |

## Genuine reference library

Downloaded on 2026-12-15 with `scripts/download_dataset.py` through the NCBI
E-utilities API (`esearch` + `efetch`, GenBank XML). **1,000 records** in four
categories (a curated core of 70, grown with `--expand`):

| Category | Records | Selection (from `sources.json`) |
|---|---|---|
| Bacterial 16S rRNA | 400 | RefSeq Targeted Loci, BioProject PRJNA33175, 1,200–1,600 bp, one per target species |
| Animal mitochondrial COI | 270 | `COI[Gene] OR COX1[Gene]`, 500–800 bp (barcode length) |
| Plant chloroplast rbcL | 205 | `rbcL[Gene]`, 500–1,500 bp (excludes whole plastomes) |
| Human gene transcripts | 125 | RefSeq Select mRNA (`NM_`), 300–7,000 bp |

Expansion adds one record per organism (per gene for human) using each category's
`bulk_term`. 25 records have the same sequence as another record, because closely
related species can share an identical marker region.

Sequences, accessions, organisms and annotations come only from NCBI. Nothing
is hard-coded in application logic. `sources.json` lists only *which*
organisms or genes to request. Two targets were renamed in NCBI taxonomy and
are requested under their current names: *Magallana gigas* (formerly
*Crassostrea gigas*) and *Lathyrus oleraceus* (formerly *Pisum sativum*).

### Metadata fields (`metadata.json`)

`accession` (accession.version), `accession_base`, `version`, `organism`,
`taxonomy`, `definition`, `gene`, `product`, `molecule`, `length`,
`gc_percent`, `ambiguous_bases_converted`, `category`, `category_label`,
`fasta_file`, `fragment` (always `null`: whole records are stored, never
truncated), `source`, `source_url`, `retrieved` (ISO date), `query` (the exact
Entrez term used) and `genuine`.

### Normalisation

Sequences are stored uppercase. IUPAC ambiguity codes other than N
(R, Y, K, M, S, W, B, D, H, V) are converted to **N**, and the number converted
is recorded per record (189 bases across 34 records). The
engine scores N as a mismatch against everything, including another N.

## Commands

```sh
# (re)populate the genuine library; rate-limited, retries, duplicate-safe
python scripts/download_dataset.py
python scripts/download_dataset.py --categories plant_rbcl human_genes
python scripts/download_dataset.py --expand             # grow towards ~1,000 records
python scripts/download_dataset.py --refresh            # rebuild categories
python scripts/download_dataset.py --accession NM_000518.5 NR_024570.1

# synthetic datasets (clearly marked "synthetic": true)
python scripts/generate_dataset.py --standard           # len100, len500, len1000, len2000
python scripts/generate_dataset.py --name demo --length 1000 --references 32 --seed 7 \
    --substitution-rate 0.05 --insertion-rate 0.01 --deletion-rate 0.01
```

Optional environment variables for NCBI: `NCBI_API_KEY` (raises the rate limit
from 3 to 10 requests per second) and `NCBI_EMAIL` (contact address NCBI asks
tools to provide). Neither is required.

## Synthetic datasets

Each reference is an independently mutated copy of one random ancestor
(substitutions, insertions and deletions at the configured rates). The query
is a mutated fragment of one reference, which `manifest.json` names. The same
parameters and seed always produce byte-identical files. Synthetic records use
`SYN_` identifiers and are never mixed with genuine data.

| Set | References | Length | Query | Used for |
|---|---|---|---|---|
| `len100` | 256 | ~100 bp | 100 bp | small-workload benchmarks |
| `len500` | 128 | ~500 bp | 500 bp | benchmarks |
| `len1000` | 96 | ~1,000 bp | ~1,000 bp | standard search benchmark |
| `len2000` | 64 | ~2,000 bp | ~2,000 bp | standard search benchmark |
