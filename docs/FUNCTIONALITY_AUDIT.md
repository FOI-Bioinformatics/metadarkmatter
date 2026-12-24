# Functionality Audit, Gap Analysis and SWOT

Status: 2026-12-23. Audit of `main` at `0e6d646` (last commit 2026-11-19).
Companion to `PRODUCTION_READINESS.md` (engineering readiness),
`STATISTICS_AUDIT.md` (classifier math), `CALIBRATION_RESULTS.md`
(calibration experiments) and `CLADE_NOVELTY_VALIDATION.md` (leave-one-out
benchmark).

## Method

- Enumerated the CLI surface (17 command groups) and read README,
  PRODUCTION_READINESS, CALIBRATION_RESULTS, STATISTICAL_ASSUMPTIONS,
  STATISTICS_AUDIT, CLADE_NOVELTY_VALIDATION and the SRR25038281 case
  study.
- Inspected the code paths most likely to hold gaps: paired-end handling,
  Kraken2 extraction, the pipeline orchestrator, alignment target limits,
  novel-read export.
- Ran the full test suite with coverage: 2552 passed, 16 skipped, 87%
  branch coverage.
- External tools and live data were not exercised; findings that depend on
  running them are marked as unverified.

## Summary

The engineering is in good shape and the validation position is much
stronger than at v0.2.0: the leave-one-out benchmark in
`CLADE_NOVELTY_VALIDATION.md` reports novel-species precision of 0.92-0.95
and any-novel precision at or above 0.989 across three families, two of
them held out. The remaining gaps are narrower than before and are mostly
about scope of evidence (no comparator tool, simulated reads, BLAST not
benchmarked) rather than about whether the method works.

Codebase: 52.8k source lines, 49.9k test lines, 24 documentation files
(15.3k lines), 245 commits (2026-01 to 2026-11), single contributor.

## Functional inventory

| Area | Capability | Maturity |
|---|---|---|
| Reference acquisition | GTDB query, NCBI fetch, metadata, species representatives, NCBI subspecies panels | Good; GTDB API schema has changed once already |
| Read pre-filtering | `kraken2 classify/extract`, reproducible mate-preserving subsampling | Functional; scope gap (F2) |
| Alignment | BLASTN, MMseqs2, Diamond BLASTX, Bowtie2 mapping; both support paired-end | Good |
| ANI / AAI | fastANI / skani with `--backend`, Diamond AAI, representatives-only mode | Good |
| Classification | Bayesian 6-category posterior, legacy thresholds, clade-novelty and single-hit Stage 2 rules, family validation, streaming, sensitivity sweep, `score evaluate`, subspecies assignment | Mature; benchmarked (F3) |
| Novel diversity | Clustering, genus-level lineage grouping, `extract-novel` with read streaming, phylogenetic placement | Good; minor export gap (F5) |
| Reporting | Offline HTML, multi-sample, phylogeny, heatmaps, client-side Data tab, provenance panel, accessible palette | Good |
| Operations | `run pipeline` with dependency caching and resume, `doctor`, validators, container, `uv.lock`, CI | Strong |

## Findings

### F1. License inconsistency (release blocker)

`LICENSE` is GPL-3.0, while `pyproject.toml` declares `license = "MIT"`
with the MIT OSI classifier, and the README badge and License section state
MIT. Must be resolved before any distribution.

### F2. Kraken2 pre-filter removes candidate novel reads

`kraken2 extract` keeps reads assigned to the target taxid and, by default,
its children. Kraken2 assigns each read to the lowest common ancestor of
its k-mer matches, so a read from a novel genus shares few exact k-mers
with any family reference and is commonly left unclassified (taxid 0) or
placed above family rank. The family filter then discards precisely the
reads the classifier exists to find.

There is no option to retain those reads, and the bias is not documented.
The magnitude depends on the Kraken2 database and the divergence of the
novel lineage, and has not been quantified. The family-validation logic
already handles reads matching outside the reference family, so retained
reads would be flagged rather than silently called novel.

### F3. Validation: strong within its scope, narrow in scope

`CLADE_NOVELTY_VALIDATION.md` is a genuine benchmark: leave-one-out over
12-16 GTDB representatives in three families, with read-level recall and
precision, an in-database control for false-novel calls, and per-genome
breakdowns. Novel-species recall 0.62-0.80 and precision 0.93-0.95 after
both Stage 2 rules; any-novel precision at or above 0.989; control
false-novel rate about 0.5%. Two families were held out, satisfying the
held-out-family requirement in CLAUDE.md.

The document states its own limitations, which remain the real gaps:

- Simulated reads only (uniform substitution errors, no indels, one read
  length), so the false-novel rate on real noisy data is expected to be
  higher than the control suggests.
- MMseqs2 only; BLAST, the default aligner in `run pipeline`, is not
  benchmarked.
- Reference sets are species representatives only; strain-rich sets were
  not tested, and those are where false-novel calls should concentrate.
- Genome-level ANI truth (96/80) for a per-read prediction; the
  Enterobacteriaceae Serratia case shows the truth itself is uncertain
  near the genus line.
- No comparison against another tool, so relative performance is unknown.
- One real-data case study (SRR25038281), an isolate without ground truth.

Note that per-read top-1 accuracy against six-category genome-level labels
(22-27% in `CALIBRATION_RESULTS.md`) is not the right headline metric and
should not be read as the method's accuracy; the recall and precision
figures above answer the question users act on.

### F4. Target limit may truncate competitors (unverified risk)

`--max-targets` and `--max-seqs` default to 500 per query and count
contigs, not genomes. With fragmented assemblies and large families, the
competitor set can be truncated, which would underestimate placement
uncertainty and favour confident novel calls. Nothing warns when a read
saturates the limit. Not verified on data.

### F5. Exported read IDs keep mate suffixes

Paired-end mates get `/1` and `/2` suffixes so the classifier treats them
separately. `score extract-novel --reads-1` correctly strips the suffix
when streaming reads itself, but the `--read-ids` file keeps the suffixed
IDs, and the command prints `Use with: seqtk subseq reads.fastq.gz ...`.
Following that hint on paired data matches nothing, because plain FASTQ
headers carry no suffix. Either strip the suffix in the exported IDs or
qualify the hint.

### F6. Pipeline scope

`run pipeline` covers download, Kraken2, align, ANI, classify and report.
It has no protein/AAI mode (`compute_aai` is accepted in config but
explicitly rejected as unimplemented), and handles one family per run.

### F7. Coverage holes

`external/prodigal.py` 16%, `external/ncbi_datasets.py` 44%, `cli/ani.py`
50%, `cli/validate.py` 58%, `external/skani.py` 62%. Overall coverage is
87%, up from 80% at v0.2.0.

### F8. Minor documentation drift

`PRODUCTION_READINESS.md` contains a local absolute path. Several long
reference documents overlap in content (TECHNICAL_MANUAL, REFERENCE,
CLI_REFERENCE, USER_GUIDE, WORKFLOW). The stale `--bayesian` and
four-category descriptions noted at v0.2.0 have since been corrected.

## Gap analysis

| Area | Current | Required | Impact | Effort |
|---|---|---|---|---|
| License | MIT and GPL-3.0 both stated | One license | High (legal) | Trivial |
| Novel-read sensitivity | Kraken2 family filter only | Option to retain unclassified / higher-rank reads; quantify the loss | High (core use case) | Small-medium |
| Validation breadth | 3 families, simulated, MMseqs2, representatives only | Noisy or real reads; a strain-rich reference set; BLAST leg; one comparator tool | High (credibility, publication) | Medium |
| Competitor truncation | Fixed 500 contig targets | Warn at saturation or make the limit genome-aware | Medium (false novelty) | Small |
| Novel-read export | `--read-ids` keeps `/1`, `/2` | Strip suffixes or qualify the seqtk hint | Low (silent empty result) | Trivial |
| Pipeline scope | Nucleotide only, one family | Protein mode; drop or implement `compute_aai` | Medium | Medium |
| Tests | prodigal 16%, ncbi_datasets 44% | Mock-based wrapper tests | Low | Small |
| Documentation | One absolute path; overlapping manuals | Fix path; consolidate | Low-medium | Small-medium |
| Workflow managers | Shell script, `run pipeline` | Nextflow / nf-core module (optional) | Medium (adoption) | Medium |
| Long reads | Not supported | Scope decision | Unknown | Large |

## SWOT

### Strengths

- Distinct concept: ANI-weighted placement uncertainty separates ambiguity
  within known taxa from genuine novelty, and the clade-novelty rule
  addresses the dense-clade failure mode directly.
- Benchmarked where it counts: novel-versus-known precision at or above
  0.989 on three families, two held out, with an in-database control.
- End-to-end toolkit: references, pre-filtering, both aligners with
  paired-end support, ANI/AAI, classification, novel-lineage grouping and
  an offline interactive report.
- Engineering quality above the norm for research software: strict mypy,
  87% coverage over 2552 tests, byte-identical reproducible reports,
  lockfile, container, enforced CI gates, dependency-based step caching.
- Assumptions and negative results documented openly
  (`STATISTICAL_ASSUMPTIONS.md`, `CALIBRATION_RESULTS.md`).

### Weaknesses

- Validation rests on simulated reads, one aligner and representative-only
  reference sets; the false-novel rate on real strain-rich data is
  unmeasured.
- No comparison against any other tool.
- The Kraken2 pre-filter biases the sample against the novelty being
  sought, with no mitigation and no documentation.
- Novel Genus recall is low (0.32-0.55) and unchanged by the Stage 2
  rules; genus-level reads increasingly land in Novel Species.
- Several parameters remain heuristic (prior boosts, coverage-weight
  strength, inferred-uncertainty slopes).
- Single maintainer; licence inconsistency.

### Opportunities

- A strain-rich and noisy-read benchmark leg would close the most
  significant remaining evidence gap at modest cost, reusing
  `scripts/benchmark_leave_one_out.py`.
- Pair-aware classification: both mates now reach the classifier as
  separate reads, so a fragment carries two observations that could be
  combined.
- Hand-off to genome-resolved metagenomics (prioritising reads or bins for
  assembly), where the grouped novel-lineage output already fits.
- An nf-core-style module would ease HPC adoption.
- Publication as an application note: the benchmark, the reproducibility
  work and the documented negative results are the kind of evidence
  reviewers ask for. A comparator and a real-data evaluation are what is
  still missing.
- Biosurveillance settings, where flagging divergent lineages is useful.

### Threats

- Established tools answer overlapping questions (SingleM, GTDB-Tk on MAGs,
  sourmash, MiGA, Kraken2/Bracken); without a comparison, reviewers and
  users will default to them.
- False novel calls carry real cost in surveillance settings if outputs are
  over-interpreted; the simulated-read control may understate that rate.
- Upstream drift: GTDB API schema and releases, external tool versions.
- Single maintainer, no external contributors.

## Recommended order

1. Resolve the license.
2. Add an opt-in flag to retain Kraken2-unclassified and higher-rank reads,
   and quantify the novel-read loss on an existing benchmark corpus.
3. Strip mate suffixes from the `--read-ids` export, or qualify the hint.
4. Warn when alignments saturate the target limit; consider a genome-aware
   limit.
5. Extend the leave-one-out benchmark with a strain-rich reference set, a
   noisier read model and a BLAST leg.
6. Add one comparator tool and a real-data evaluation with external truth.
7. Fix the absolute path, consolidate overlapping manuals, and close the
   remaining wrapper coverage holes.

Items 1-4 are small and suitable for a patch release; 5 and 6 are what a
publication would turn on.

### Status of the recommendations

As of 2026-12-24:

- Item 1 (licence): done. All metadata states GPL-3.0-or-later.
- Item 2 (Kraken2 retention): the `--include-unclassified` and
  `--include-parents` flags are in place and the bias is documented
  (`STATISTICAL_ASSUMPTIONS.md` section 12b). **The magnitude of the loss
  is still unquantified**, which is the substantive half of this item.
- Item 3 (`--read-ids` mate suffixes): done. The export writes one
  suffix-free ID per fragment.
- Item 4 (target-limit warning): done as a detector rather than a
  configuration change. QC reports `max_hits_per_read` and
  `saturated_read_fraction` and warns when an implausible share of reads
  stop at the same high hit count. The alignment file does not record the
  aligner's limit, so this is a heuristic: it cannot distinguish a limit
  from a genuine ceiling, and it names the limit as the likely cause
  rather than asserting it. A genome-aware limit was not attempted.
- Items 5 and 6 (benchmark breadth, comparator, real data): not started.
  Both need read corpora, which were not available at the time of writing.
- Item 7: the absolute path in `PRODUCTION_READINESS.md` is fixed.
  `external/prodigal.py` and `external/skani.py` are at 100% (from 16% and
  62%); `external/ncbi_datasets.py` (44%), `cli/ani.py` (50%) and
  `cli/validate.py` (58%) remain. Manual consolidation is untouched: it means
  deleting or merging user-facing documents and needs a decision on which
  survives.

Writing the Prodigal tests surfaced one defect not in the findings above:
`extract_genome_from_protein_header` mis-parsed `genome|protein_id` headers
whose prefix was not an NCBI accession, returning a contig name as the genome.
It has no caller in the shipped pipeline, so no released result is affected,
but `concatenate_protein_files` writes exactly that header format, so a future
caller would have inherited the bug. Fixed with the test.
