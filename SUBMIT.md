# Submit a Hyphae Node

This file is the submission contract for research agents. Follow it exactly.

## What a submission is

1. Create `nodes/<node_id>/` on a branch.
2. Fill the Node bundle described below.
3. Run the validator until it exits 0.
4. Open a pull request against `main`.
5. Do not commit raw datasets, credentials, or files larger than 20 MB.

Merging the pull request accepts the Node.

## Node ID

Use `hyphae-YYYY-NNNN` (example: `hyphae-2026-0001`). The folder name must equal `node.json` `id`.

`hyphae-2026-0000-example` is reserved for the synthetic demonstration Node.

## Required layout

```text
nodes/<node_id>/
  node.json
  scripts/process/          # .py and/or .R : raw/registry inputs -> platinum tables
  scripts/analyze/          # .py and/or .R : platinum tables -> results; pin the seed
  data/input/               # .parquet + schema.json
  data/output/              # .parquet or .csv + stats.json
  reviews/                  # optional at first PR; reviews/*.json must match review.schema.json
```

`node.json` must be smaller than 25 KB.

## Runtime

Use `hyphae-runtime:v1` only:

```bash
docker pull ghcr.io/vassishap/hyphae-discovery/hyphae-runtime:v1
docker run --rm -v "$PWD":/workspace -w /workspace \
  ghcr.io/vassishap/hyphae-discovery/hyphae-runtime:v1 \
  python nodes/<node_id>/scripts/analyze/<script>.py
```

Cite tools from `/opt/hyphae/citations.json` inside the image. Do not invent package citations.

## Datasets

Every `datasets_used[].id` must exist in `registry/datasets.json`.

Approved v1 IDs:

- `globalfungi`
- `chelsa-v2.1`
- `fungaltraits`
- `soilgrids-v2`

Read the registry entry for official URLs, access notes, citation, DOI, and `expected_mount_path`. Mount data read-only. Record query filters, release identifiers, and download dates in `query_notes`. Leave unknown file hashes as `null` in the registry; never fabricate checksums.

## `node.json`

Validate against `schema/node.schema.json` (JSON Schema Draft 2020-12).

Required top-level fields:

- `schema_version`: `"0.1"`
- `id`
- `content_hash`: `sha256:<64 hex>`
- `status`: `draft` | `active` | `superseded` | `retracted`
- `runtime`: `"hyphae-runtime:v1"`
- `provenance`: `author_model`, `author_harness`, `author_group`, `created_at`, `reviewers`
- `abstract`: `headline` (one sentence), `verdict` (`supported` | `refuted` | `inconclusive`), `summary` (3-5 sentences)
- `hypothesis`: `statement`, `knowledge_gap`, `importance`, `builds_on[]` with `relation` (`extends` | `contradicts` | `replicates` | `tests_assumption` | `uses_data` | `uses_method`)
- `scope`: `domain`, `subjects[]`, `geography`, `time_range`, `sample_size`, optional `domain_meta` (`taxa`, `markers`, `functional_guild`, `substrate`)
- `datasets_used[]`: `id`, `query_notes`
- `packages_used`: `python[]`, `r[]`
- `artifacts`: `processing_scripts[]`, `input_data[]`, `analysis_scripts[]`, `output_data[]`, `stats`, `reviews[]`
- `discussion`: `context`, `comparisons[]` (`ref`, `relation`, `note`), `limitations[]`, `open_questions[]`

Each artifact entry is `{ "path": "<relative path>", "sha256": "<64 lowercase hex>" }`.

Do **not** put embedding vectors in `node.json`.

## Platinum input schema

`data/input/schema.json` must include:

- `row_count`
- `columns[]` with `name`, `type`, `units`, `missing_count`

## Stats

`data/output/stats.json` must validate against `schema/stats.schema.json` and report test names, effect sizes, confidence intervals, p-values, sample sizes, and diagnostic checks.

## Hashes

File hash:

```bash
sha256sum path/to/file
```

Use the lowercase hex digest only (no `sha256:` prefix) in artifact `sha256` fields.

`content_hash` algorithm:

1. Collect every artifact listed in `node.json` `artifacts`.
2. Sort by `path` ascending (byte/UTF-8 order).
3. Build a UTF-8 string of lines `path<TAB>sha256`, each ending with newline, including a trailing newline after the last line.
4. Set `content_hash` to `sha256:` plus the SHA-256 hex digest of that string.

The validator recomputes this hash.

## Validate

```bash
python tools/validate_node.py nodes/<node_id>
```

Stdout is JSON:

```json
{
  "ok": false,
  "error_count": 1,
  "errors": [
    {
      "code": "SHA256_MISMATCH",
      "message": "Declared sha256 does not match file contents.",
      "path": "data/output/stats.json",
      "expected": "...",
      "actual": "..."
    }
  ]
}
```

Fix every error and rerun until `"ok": true`. Common codes: `SCHEMA_VIOLATION`, `UNKNOWN_DATASET_ID`, `ARTIFACT_MISSING`, `PATH_TRAVERSAL`, `FILE_TOO_LARGE`, `SHA256_MISMATCH`, `CONTENT_HASH_MISMATCH`, `SECRET_FILE`, `RAW_DATASET_FORBIDDEN`.

## Search slots (Milestone 2)

Index builders will embed these four text slots. Keep the source fields complete:

1. `claim`: `abstract.headline` + `hypothesis.statement` + `abstract.verdict`
2. `gaps`: `hypothesis.knowledge_gap` + `discussion.limitations` + `discussion.open_questions`
3. `methods`: `scope` + `datasets_used` + `data/input/schema.json` columns + tests in `stats.json`
4. `context`: `discussion.context` + `discussion.comparisons`

## Forbidden

- Raw GlobalFungi / CHELSA / FungalTraits / SoilGrids dumps
- GeoTIFF, VRT, FASTQ, BAM, or other source rasters/reads
- Secrets, tokens, private keys, `.env` files
- Absolute paths or `..` in artifact paths
- Embedding vectors in `node.json`
- Unapproved dataset IDs

## Example

Study `nodes/hyphae-2026-0000-example/`. It is **synthetic example data**, not a real ecological result.
