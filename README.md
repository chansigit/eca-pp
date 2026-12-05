<p align="center">
  <img src="assets/eca-pp-logo.svg" alt="ECA-PP logo: cells of every size and colour pass one gate and leave as one even grid" width="160" height="160">
</p>

<h1 align="center">ECA-PP: Standardized Single-Cell Preprocessing</h1>

<p align="center">
  <strong>Give real-world single-cell data a consistent starting point.</strong>
</p>

<p align="center">
  <a href="https://github.com/chansigit/eca-pp/tags"><img src="https://img.shields.io/github/v/tag/chansigit/eca-pp?style=flat&amp;logo=github&amp;logoColor=white&amp;color=258B81" alt="ECA-PP latest release"></a>
  <a href="pyproject.toml"><img src="https://img.shields.io/badge/Python-3.12-3776AB?style=flat&amp;logo=python&amp;logoColor=white" alt="Python 3.12"></a>
  <a href="#where-it-fits"><img src="https://img.shields.io/badge/Input-H5AD-64748B?style=flat" alt="Starts from H5AD data"></a>
  <a href="https://github.com/chansigit/eca-rsi"><img src="https://img.shields.io/badge/Ecosystem-Ensemble_Cell_Atlas-258B81?style=flat" alt="Part of the Ensemble Cell Atlas ecosystem"></a>
</p>

<p align="center">
  <a href="#why-standardize-before-analysis">Why ECA-PP?</a>
  &nbsp;&nbsp;&nbsp;
  <a href="#what-you-get">What you get</a>
  &nbsp;&nbsp;&nbsp;
  <a href="#try-it">Try it</a>
  &nbsp;&nbsp;&nbsp;
  <a href="#faq">FAQ</a>
  &nbsp;&nbsp;&nbsp;
  <a href="#further-reading">Further reading</a>
</p>

<br>

ECA-PP prepares published single-cell RNA sequencing datasets for reuse. Starting
from an **H5AD file**, it finds expression counts, standardizes gene names,
calculates quality-control measurements, and identifies useful batch and
cell-type metadata. You get prepared data and a record of the evidence behind
each decision.

ECA-PP belongs to the **Ensemble Cell Atlas (ECA)** ecosystem. It handles routine
preprocessing for **[ECA-RSI](https://github.com/chansigit/eca-rsi)**
(Recursive Self-Improvement), ECA's automated data governance system, so that
system can focus on quality assessment, annotation, and iterative refinement.
You can also use ECA-PP independently in your own pipeline.

<br>

<a id="why-standardize-before-analysis"></a>

## 🔬 Why standardize before analysis?

Public single-cell data reflects the choices of many different authors.
Expression matrices arrive as text tables, sparse matrix files, Seurat objects,
or H5AD files, often with metadata in separate supplements. Converting them into
one format solves only part of the problem.

Inside an H5AD file, expression values may be raw, normalized, or scaled. Gene
names may mix old symbols and Ensembl IDs. Sample and cell-type columns may use
unfamiliar names, duplicate one another, or contain missing values. Even existing
QC measurements may have been calculated using different gene sets.

ECA-PP gives these recurring problems a shared treatment:

- **Consistent preprocessing across studies.** Counts checks, gene mapping, and
  QC use a common implementation. QC and normalized expression are calculated
  on the same final gene set.

- **Metadata choices supported by data.** Small integration trials test batch
  candidates for improved mixing and preservation of cell-type structure. The
  goal is the same cell type aligning across samples; a candidate that
  genuinely mixes the data is adopted whether its origin is technical or
  biological (a condition/other-classified column is flagged when adopted,
  not blocked).

- **Automation you can inspect.** Model suggestions pass programmatic checks;
  built-in rules keep column identification moving when a model is unavailable.
  Decisions, changes, and unresolved questions are recorded for review.

<br>

<a id="what-you-get"></a>

## 📦 What you get

- **A standardized dataset.** A compact, compressed H5AD holding integer counts
  on a fixed gene list per species, standardized gene names, QC measurements,
  and author metadata.

- **Guidance for downstream analysis.** Proposed batch and existing cell-type
  columns, evidence for each selection, and an assessment of whether batch
  correction is needed.

- **A record of what happened.** Each step writes a `result.json` describing its
  outcome, changes, and issues that need attention. Your source file stays unchanged.

<br>

## Where it fits

General-purpose agents can usually download files, unpack archives, and script
conversions into `.h5ad`, the AnnData format used by Scanpy. **ECA-PP starts at
H5AD**, where decisions about counts, gene identity, QC, and batch structure need
domain-specific standards applied consistently across studies.

| Stage | Responsibility |
| --- | --- |
| Upstream tools or agents | Gather published files and convert them into H5AD. |
| ECA-PP | Standardize the data and evaluate metadata using shared rules and recorded evidence. |
| ECA-RSI | Coordinate subsequent quality review, annotation, and iterative refinement. |

ECA-PP currently prepares data and evaluates metadata. It does not assign new
biological cell-type labels, filter individual low-quality cells or doublets,
or produce a final integrated atlas.

Follow the main path below; the lower branches show required review, dataset
rejection, and the trial loop used to evaluate metadata. Click the diagram for
an interactive version with search, zoom, and guided views.

<p align="center">
  <a href="https://raw.githack.com/chansigit/eca-pp/main/docs/workflow.html">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="assets/eca-pp-workflow-dark.svg">
      <img src="assets/eca-pp-workflow-light.svg" alt="ECA-PP workflow: input H5AD, standardization, prepared data, metadata identification with integration trials, recorded decisions, and handoff to ECA-RSI. Unresolved standardization choices need review; unsuitable inputs are rejected." width="1100">
    </picture>
  </a>
</p>

<br>

<a id="try-it"></a>

## 🚀 Try it

### 1. Install

ECA-PP runs on CPUs under Linux with Python 3.12: its integration trials use our build of
[brisc](https://github.com/chansigit/brisc), made for CPython 3.12 and glibc 2.39 or newer,
and our [eca-harmony](https://github.com/chansigit/eca-harmony) for Harmony.
Install release v0.6.6 from GitHub, preferably in a dedicated environment:

```bash
pip install \
  "stangene @ https://github.com/chansigit/stangene/archive/3a1e99813ce7ae4b25f045e2185d925ce3cf0b68.tar.gz" \
  "stancounts @ https://github.com/chansigit/stancounts/archive/cc24b86964d3858ee10c0231e0aeb5c547477f5f.tar.gz" \
  "eca-pp[probe,openai] @ https://github.com/chansigit/eca-pp/archive/refs/tags/v0.6.6.tar.gz" \
  --find-links https://github.com/chansigit/brisc/releases/expanded_assets/wheel-0.2.7.dev6-gf7b9812 \
  --find-links https://github.com/chansigit/eca-harmony/releases/expanded_assets/v0.2.2
```

The first two lines install [stangene](https://github.com/chansigit/stangene) and
[stancounts](https://github.com/chansigit/stancounts), the gene-mapping and counts-recovery
dependencies, at the commits this release was tested with; PyPI does not have these versions.
The two `--find-links` are where pip finds the brisc and eca-harmony builds; without them
the install fails. To work on ECA-PP itself, clone this repository and run
`pip install ".[probe,openai]"` with the same `stangene`, `stancounts` and `--find-links` arguments.

### 2. Run it

One command does both steps below. `IN` and `OUT` are absolute paths:

```bash
eca-pp run /data/your-data.h5ad -o /data/results
```

It writes `/data/results/standardize/` and `/data/results/identify_columns/`, and
takes the options of both steps (`eca-pp run --help`). The second step runs when
the first one succeeds. The rest of this section runs the steps one at a time.

### 2a. Standardize your dataset

Replace `your-data.h5ad` with your input file:

```bash
eca-pp standardize your-data.h5ad -o results/standardize
```

Open **`results/standardize/result.json`** to check the outcome. A successful run
produces `standardized.h5ad`. If a required choice is unresolved, such as the
species, the report explains what needs clarification before you continue.

<details>
<summary>Dataset size checks and gene filtering</summary>

The default checks require at least **100 cells and 5,000 detected genes across
the whole dataset**. A gene is detected if it has a nonzero count in at least one
cell. **This is not a requirement for each cell to express 5,000 genes.**

By default, features that cannot be mapped to a canonical gene are removed from
the output. Use `--keep-unmapped` to retain them. The dataset-level gene threshold
is checked again after gene mapping and filtering.

See the [tutorial's options](https://github.com/chansigit/eca-pp/blob/main/docs/tutorial.md#4-常用参数) for adjusting size checks
or specifying the species and counts layer.

</details>

### 2b. Identify batch and cell-type columns

After successful standardization, run:

```bash
eca-pp identify-columns results/standardize/standardized.h5ad \
  -o results/columns
```

For AI-assisted decisions, set `ARK_API_KEY` in your environment before running
this command. The default uses Doubao Turbo through the OpenAI Agents SDK.
Without model credentials, ECA-PP uses built-in rules and integration trials.

Read **`results/columns/result.json`** for the selected columns and supporting
evidence. For example, ECA-PP may identify a sequencing channel as the batch but
conclude that the cells are already sufficiently mixed and correction is unnecessary.

If you already know the batch, name it: `--batch donor` runs the integration trial on that
column alone, and `--batch none` records that the data have no batch and runs no trial.
The cell-type column is still identified either way.

<details>
<summary>Find the output files</summary>

| File | Contents |
| --- | --- |
| `results/standardize/standardized.h5ad` | Prepared expression data, gene identifiers, and QC measurements. |
| `results/standardize/result.json` | Input checks, counts source, species, gene changes, and review notes. |
| `results/columns/result.json` | Selected metadata, correction assessment, decisions, and trial results. |
| `results/columns/batch.tsv` | Batch labels when the selected grouping is derived from barcodes or multiple columns; created only when needed. |

</details>

<br>

## FAQ

### Does ECA-PP change my original data?

The source file stays unchanged. ECA-PP writes a separate dataset, preserves
author metadata, and backs up fields it replaces. Gene mapping and filtering
changes are recorded. Standardization may reject a whole dataset that fails its
checks, but does not remove individual cells from an accepted dataset.

### What does an empty batch or cell-type result mean?

`null` means no suitable column was selected. This can be a valid outcome when
evidence is insufficient. A selected batch with `correction: "unnecessary"`
means the cells are already mixed across it; for a batch named with `--batch` it can
also mean the trial could not test it, and the evidence then says `probe: not tested:`.
A batch named with `--batch` can also
end with `"ineffective"` (Harmony converged but did not mix the batches) or
`"not_converged"` (Harmony did not converge, even with 100 iterations, or failed;
the evidence says which); neither
supports correcting it. Neither conclusion should be
confused with an execution error; check the outcome and reasons in `result.json`.

### Do I need an AI model?

Standardization runs locally by default; optional AI assistance is available for
unresolved species inference. Column identification uses a model when configured
and falls back to built-in rules when it is unavailable. See the
[model configuration guide](https://github.com/chansigit/eca-pp/blob/main/docs/tutorial.md#8-识别批次列--细胞类型列identify-columns)
for backend and model choices.

### Can I recover counts from normalized data?

ECA-PP uses [stancounts](https://github.com/chansigit/stancounts) to recover counts
from supported transformed inputs when possible. Recovery depends on the data;
unsupported or ambiguous cases are reported rather than silently treated as raw counts.

<br>

<a id="further-reading"></a>

## 📖 Further reading

**For users:** the [hands-on tutorial](https://github.com/chansigit/eca-pp/blob/main/docs/tutorial.md) walks through a real
mouse dataset, result interpretation, common options, model setup, and reruns.
The tutorial is currently in Chinese. Each command also provides `--help`.

**For developers:** the [standardization specification](https://github.com/chansigit/eca-pp/blob/main/docs/standardize-spec.md)
and [column-identification specification](https://github.com/chansigit/eca-pp/blob/main/docs/identify-columns-spec.md) describe
methods, interfaces, and tests. Download the
[interactive architecture diagram](https://github.com/chansigit/eca-pp/blob/main/docs/architecture.html) to open it in a browser.

**Continue in the ECA ecosystem:** [ECA-RSI](https://github.com/chansigit/eca-rsi)
coordinates downstream analysis, including sample-level QC and annotation with
[OSP](https://github.com/chansigit/osp).

For questions, unexpected results, or feature requests,
[open an issue](https://github.com/chansigit/eca-pp/issues).
