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
