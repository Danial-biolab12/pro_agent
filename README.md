# Pro Agent Annotation Toolkit

This repository contains helper utilities for curating gene/protein annotation
packages following the multi-step workflow supplied by the user (HGNC/UniProt →
AlphaFold → literature curation, etc.).

## `generate_gene_templates.py`

`scripts/generate_gene_templates.py` converts a minimal gene metadata record into
the scaffold files required by the workflow:

- `output/json/<GENE>.json` – the master card matching the JSON schema.
- `output/csv/<GENE>_annotations.csv` – tabular view of sequence/function
  annotations.
- `output/wiki/<GENE>.md` – WikiCrow style summary stub.
- `output/evidence/` – placeholder directory for figure captures.

### Usage

```bash
python3 scripts/generate_gene_templates.py data/nrf2.json
```

You can supply any JSON file shaped like `data/nrf2.json`. The script fills the
fields that are available and leaves placeholders for curators to complete. All
outputs are written under `output/` by default; use `--output-dir` to override
this location.

```bash
python3 scripts/generate_gene_templates.py data/nrf2.json --output-dir build
```

The script records the generation timestamp (UTC) inside the master JSON file,
which helps track refresh cycles as annotations evolve.

## `gene_passport.py`

`scripts/gene_passport.py` automates Steps A0–A1 of the workflow by
normalising a gene/protein symbol against HGNC and building a concise passport
summary with supporting identifiers.

### Usage

```bash
python3 scripts/gene_passport.py NRF2 --indent 2
```

If you prefer an interactive prompt, omit the positional argument and the
script will ask for the symbol at runtime:

```bash
python3 scripts/gene_passport.py --indent 2
Enter gene/protein symbol: NRF2
```

The command prints a JSON document containing the stable identifiers required
for downstream steps (`gene_protein`) together with the aggregated metadata
(`passport`). The script queries the HGNC REST API and, when available, the NCBI
Gene E-utilities endpoint. Provide your contact e-mail via `--email` (as
recommended by NCBI) and an optional `--ncbi-api-key` if you have one to unlock
higher request quotas.

Ensure that `requests` is installed in your Python environment:

```bash
pip install requests
```
