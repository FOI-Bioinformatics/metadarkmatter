# Functionality Audit, Gap Analysis and SWOT

Status: 2026-12-23. Audit of the v0.2.0+ main branch (b506ccd). Companion
to `PRODUCTION_READINESS.md` (engineering readiness), `STATISTICS_AUDIT.md`
(classifier math) and `CALIBRATION_RESULTS.md` (empirical validation).

## Method

- Enumerated the CLI surface (17 command groups) and read README,
  PRODUCTION_READINESS, CALIBRATION_RESULTS, STATISTICAL_ASSUMPTIONS,
  STATISTICS_AUDIT and the SRR25038281 case study.
- Inspected the code paths most likely to contain functional gaps:
  paired-end handling, Kraken2 extraction, the pipeline orchestrator,
  alignment target limits.
- Ran the full test suite with coverage: 1991 passed, 16 skipped,
  80% branch coverage.
- External tools and live data were not exercised in this audit.

## Summary

The engineering is in good shape. The principal limitation is
scientific validation rather than code quality: with the shipped
defaults, per-read top-1 accuracy on three labelled synthetic corpora
is 22-27%. Several functional defects were identified; all are
bounded and fixable.

## Functional inventory

| Area | Capability | Maturity |
|---|---|---|
| Reference acquisition | GTDB query, NCBI fetch, metadata, species representatives | Good; GTDB API schema has changed once already |
| Read pre-filtering | `kraken2 classify/extract` | Functional; scope gap (F3) |
| Alignment | BLASTN, MMseqs2, Diamond BLASTX, Bowtie2 mapping | BLAST single-end only |
| ANI / AAI | fastANI / skani, Diamond AAI, representatives-only mode | Good; skani wrapper 13% covered |
| Classification | Bayesian 6-category posterior + legacy thresholds, family validation, streaming, sensitivity sweep, `score evaluate` | Well engineered; accuracy not validated |
| Novel diversity | Clustering, `extract-novel`, phylogenetic placement | Deterministic since 845fa26 |
| Reporting | Offline HTML, multi-sample, phylogeny tab, heatmaps | Good; output size grows quickly (102 MB for one isolate) |
| Operations | `run pipeline`, `doctor`, validators, Containerfile, `uv.lock`, CI (ruff, strict mypy, coverage gate) | Strong |

Codebase size: 44.6k source lines, 41.2k test lines, 25 documentation
files (13.9k lines). 171 commits between 2026-01 and 2026-06, single
contributor.

## Findings

### F1. License inconsistency

`LICENSE` is GPL-3.0; `pyproject.toml` declares `license = "MIT"` and
the README badge and License section state MIT. This must be resolved
before any distribution.

### F2. Paired-end handling

- `blast align` accepts only `--query`. `run pipeline` defaults to
  `aligner = blast` (`models/pipeline_config.py`), so R2 is dropped
  without a warning (`core/pipeline/orchestrator.py`, align step).
- `_concatenate_paired_reads` (`cli/mmseqs2.py`) concatenates R1 and R2
  without disambiguating read identifiers. SRA- and Illumina-style
  headers give both mates the same first token, and the classifier
  groups by `qseqid`, so mates are expected to merge into one "read"
  (halved counts, pooled evidence). Inferred from code; not tested.
- In the same function, gzip detection inspects only R1, and the read
  count assumes two-line FASTA records.

### F3. Kraken2 pre-filter removes candidate novel reads

`kraken2 extract` keeps reads assigned to the target taxid (and
optionally its children). Reads from a novel genus are frequently
unclassified or assigned above family rank by Kraken2's LCA, and are
therefore excluded before classification. The bias is not documented.
The family-validation logic (Off-target calls) is designed for
broad-database alignments and could handle such reads, but the
pipeline does not use it.

### F4. Scientific validation

- Per-read top-1 accuracy with hand-tuned defaults is 22-27% on the
  Francisella, Pseudomonas and Lactobacillus corpora
  (`CALIBRATION_RESULTS.md`).
- `STATISTICAL_ASSUMPTIONS.md` section 13 argues, reasonably, that
  per-genome labels are not recoverable per read. No evaluation exists
  at the level users act on (cluster or sample).
- The single real-data case study is one isolate without ground
  truth. Its reads span all categories (33.6% Known Species, 7.5% Novel
  Genus), so per-read fractions should not be read as sample
  composition.
- No comparison with other tools is reported.

### F5. Target limit may truncate competitors (risk, not verified)

`--max-targets` / `--max-seqs` default to 500 per query and count
contigs, not genomes. With fragmented assemblies and `--all-genomes` on
large families, competing genomes can be truncated, which would
underestimate placement uncertainty and favour confident novel calls.
BLAST `max_target_seqs` early termination adds to this.

### F6. Documentation drift

- `CLI_REFERENCE.md` still documents `--bayesian` as opt-in with four
  categories and maximum entropy 2.0 (now always on, six categories,
  maximum 2.585).
- README lists four categories.
- `PRODUCTION_READINESS.md` and `TECHNICAL_MANUAL.md` contain local
  absolute paths.
- At least six long reference documents overlap in content.

### F7. Coverage holes

`external/skani.py` 13%, `external/prodigal.py` 16%,
`cli/validate.py` 19%, `external/ncbi_datasets.py` 39%,
`core/aai_matrix_builder.py` 41%, `cli/ani.py` 44%.

### F8. Pipeline scope

`run pipeline` has no protein/AAI mode, no paired-end BLAST, and
handles one family per run.

## Gap analysis

| Area | Current | Required | Impact | Effort |
|---|---|---|---|---|
| License | MIT / GPL-3.0 both stated | One license | High (legal) | Trivial |
| Paired-end | R1 only (BLAST); mates likely merged (MMseqs2) | Both mates used or explicit warning; unique mate IDs or deliberate pair-level calls | High (silent count change) | Small |
| Novel-read sensitivity | Kraken2 family filter only | Option to retain unclassified / higher-rank reads; quantify loss on a synthetic corpus | High (core use case) | Small-medium |
| Validation | 22-27% per-read accuracy; one isolate | Cluster- or sample-level benchmark on a held-out family; precision of novel calls; at least one comparator tool | High (credibility, publication) | Medium-large |
| Competitor truncation | Fixed 500 contig targets | Warn at saturation or genome-aware limit | Medium (false novelty) | Small |
| Pipeline | BLAST/MMseqs2, nucleotide only | Protein mode, paired-end | Medium | Medium |
| Documentation | Stale flags, overlapping manuals | CLI reference generated from Typer; consolidation | Medium | Small-medium |
| Tests | Wrappers 13-44% | Mock-based tests for skani, NCBI, AAI | Low-medium | Small |
| Workflow managers | Shell script, `run pipeline` | Nextflow / nf-core module (optional) | Medium (adoption) | Medium |
| Long reads | Not supported | Scope decision | Unknown | Large |

## SWOT

### Strengths

- Distinct concept: ANI-weighted placement uncertainty separates
  ambiguity within known taxa from novelty.
- End-to-end toolkit with nucleotide and protein modes, a scalable
  representative-genome architecture, and streaming classification.
- Engineering quality above the norm for research software: strict
  mypy, byte-identical reproducible reports, lockfile, container, CI
  gates.
- Assumptions and negative results are documented openly
  (`STATISTICAL_ASSUMPTIONS.md` section 13).

### Weaknesses

- Per-read classification accuracy is low and unvalidated; several
  parameters are heuristic (prior boosts, coverage-weight strength,
  inferred-uncertainty slopes).
- Categories are defined by genome-level ANI while the evidence is per
  read.
- Paired-end handling and the Kraken2 pre-filter weaken the main use
  case.
- Single maintainer; no comparator benchmark; license inconsistency;
  documentation drift.

### Opportunities

- Evaluate and report at cluster or sample level, where read-level
  noise averages out.
- Pair-aware classification (two observations per fragment).
- Hand-off to genome-resolved metagenomics (prioritising reads or bins
  for assembly).
- An nf-core-style module would ease HPC adoption.
- Publication as an application note or JOSS paper positioned as
  read-level novelty quantification for a target family, once F4 is
  addressed.
- Biosurveillance settings, where flagging divergent lineages is
  useful.

### Threats

- Established tools address overlapping questions (SingleM, GTDB-Tk on
  MAGs, sourmash, MiGA, Kraken2/Bracken); without a comparison,
  reviewers and users will default to them.
- False novel calls carry real cost in surveillance settings if
  outputs are over-interpreted.
- Upstream drift: GTDB API schema and releases, external tool
  versions.
- Six months without commits and a single maintainer.

## Recommended order

1. Resolve the license.
2. Paired-end: warn or fail on R2 with BLAST in the pipeline;
   disambiguate mate IDs in the MMseqs2 path (or adopt pair-level
   calls deliberately); add a regression test.
3. Add an option to retain Kraken2-unclassified and higher-rank reads;
   quantify the novel-genus read loss on an existing synthetic corpus.
4. Warn when alignments saturate the target limit; consider a
   genome-aware limit.
5. Cluster- or sample-level benchmark on a held-out family, with
   precision of Novel Species / Novel Genus calls and one comparator
   tool.
6. Generate the CLI reference from Typer, remove absolute paths, merge
   overlapping manuals.
7. Tests for the skani, NCBI and AAI paths.

Items 1-4 are small and suitable for a patch release.
