# ont-insertion-locator

Given a construct sequence and a reference genome, find where the construct
integrated and show what the inserted sequence looks like, from ONT long reads.

It answers two questions:

- **Where did it land?** The breakpoints, as contig and position on the
  reference, with the gene at or nearest to each one.
- **What does the insertion look like?** The arrangement of the construct's own
  segments along each read, including how many copies of it are present.

Nothing about a species is assumed. The reference genome is whatever you point
it at; annotation is optional; main chromosomes are told apart from scaffolds
by length rather than by naming convention.

## Installation

```bash
git clone https://github.com/dsh1201/ont-insertion-locator.git
cd ont-insertion-locator
conda env create -f environment.yml      # or: mamba env create -f environment.yml
conda activate ont-insertion-locator
pip install -e .
```

The tools pulled in are `minimap2` (alignment), `samtools` (BAM handling) and
`blast` (only for `detect-anchor`), plus `matplotlib` and `pyyaml`. Without
conda, install those yourself and put them on `PATH`.

Memory is dominated by the genome index: roughly 1.5x the genome's `.mmi` size,
so about 12 GB for a human genome and well under 1 GB for *Arabidopsis*. A
genome much larger than human needs proportionally more.

## Input

| Input | Required | Notes |
|---|---|---|
| Reads | yes | One or more FASTQ(.gz) files, raw or already filtered |
| Genome | yes | FASTA, or a prebuilt `.mmi`; no default, any species |
| Construct | yes | FASTA with exactly one sequence |
| Segment table | yes | TSV describing the construct's parts (below) |
| Annotation | no | GFF3 or GTF, for gene names |

### The segment table

The construct is described once, as a table. Coordinates are 1-based and
inclusive, relative to the construct sequence:

```
name	start	end	role	anchor
5HA	1	500	homology_5	no
vector_anchor	501	2100	other	yes
payload	2101	3500	payload	no
3HA	3501	4000	homology_3	no
```

- `role` is one of `homology_5`, `homology_3`, `payload`, `other`.
- `anchor` marks the segment used to recognise reads: a stretch of the
  construct with **no similarity to the genome**, so a read carrying it must
  carry the construct. At least one is required, and an arm cannot be one.
- The homology arms are optional. When present, each site is additionally
  reported as on-target or off-target.

`detect-anchor` drafts this table for you by comparing the construct against
the genome:

```bash
insertion-locator detect-anchor --genome genome.fa --construct construct.fa -o segments.draft.tsv
```

Review the draft: name the segments and set the roles. If no region of the
construct is free of genomic similarity, it says so rather than picking one.

### The run file

One YAML file per analysis records the inputs, the species and the thresholds,
so a case can be rerun later from that file alone. Relative paths in it are
resolved against the file's own directory.

```yaml
sample: MY_SAMPLE
reads:
  - reads.fastq.gz
genome: /path/to/genome.fa
construct: construct.fa
segments: segments.tsv
annotation: /path/to/annotation.gff3   # optional
output: results/MY_SAMPLE
threads: 24
```

See [`config/example.yaml`](config/example.yaml) for every setting with its
default. Any of them can be overridden on the command line:

```bash
insertion-locator run -c case.yaml --set locate.min_support=3
```

## Running

```bash
insertion-locator run -c case.yaml
```

Stages run in order and each writes its own output, so a rerun picks up where
it left off; `--force` recomputes. This matters because the first stage is the
only one that reads the whole FASTQ.

Reuse is checked against the inputs. If the reads, construct, segment table,
genome, `min_read_length` or a `recall.*` setting differ from those that made
the cached reads or alignments, the run stops and names what changed; pass
`--force` or use another output directory. The FASTQ and genome are compared by
name and size, so moving them does not force a rescan. `locate.*` and other
later settings need no `--force`, since breakpoints are rebuilt on every run.

| Stage | What it does |
|---|---|
| `recall` | One pass of minimap2 over every read, keeping those carrying the anchor |
| `locate` | Aligns the recalled reads to genome and construct, then calls breakpoints |
| `structure` | Describes each read's feature order and copy number |
| `plot` | Draws the figures |
| `report` | Builds the HTML report |

Run a single stage with `insertion-locator plot -c case.yaml`, or a subset with
`run --stage plot --stage report`. `insertion-locator validate -c case.yaml`
checks the inputs and stops.

## How a breakpoint is decided

Each recalled read is aligned to the genome and to the construct separately,
and both alignments are placed on that read's own coordinates. Where they
overlap, the construct owns the interval, with one exception: a homology arm
whose genome alignment continues well past the arm is genome sequence, so the
junction moves to the arm's inner edge. A breakpoint is then any place where a
genome stretch meets a construct stretch, reported as the last genomic base
before the construct begins.

Breakpoints within `locate.cluster_window` of each other merge; clusters that
share a read, or sit within `locate.site_distance`, become one site, so the two
ends of one insertion are reported as two breakpoints of the same site.

**On-target** is decided by locating the homology arms on the genome and
checking whether the breakpoint lies there. A junction that merely has the
shape of an arm junction, at a locus the arms do not come from, is off-target.

## Output

```
results/MY_SAMPLE/
  MY_SAMPLE.insertion_report.html   single-file report, figures embedded
  run_config.yaml                   the settings this run used
  01.recall/   reads.fastq.gz, anchor_hits.tsv, summary.json, inputs.json
  02.align/    genome.bam, construct.bam (+ .bai), inputs.json
  03.results/  breakpoints.tsv, read_junctions.tsv, read_structure.tsv
  04.figures/  sites_overview.png, site_<n>.png
```

`breakpoints.tsv` is the main result: one row per breakpoint, with supporting
read count, MAPQ, contig class, on/off-target, gene, and a `confidence` of
high or low plus the `flags` that explain it.

Nothing is discarded quietly. Each of these is reported and flagged instead:

| Flag | Meaning |
|---|---|
| `low_support` | Fewer reads than `locate.min_support` |
| `low_mapq` | No supporting read reaches `locate.high_mapq` |
| `multi_mapping` | The supporting read could sit in several places |
| `non_primary_contig` | On a scaffold or organelle contig, not a main chromosome |
| `gapped_junction` | Sequence neither reference claimed lies at the junction, so the position is uncertain by that much (`median_read_gap`); there is no size limit, however wide it is |
| `anchor_only` | No read shows this construct's payload, and at least one continues past where it belongs: another construct sharing the backbone, or a truncated integration of this one |
| `payload_not_reached` | No read shows the payload, but every read ended before reaching it, so its presence is unknown |

`anchor_only` matters whenever a project builds several constructs on one
vector. The anchor recalls reads from all of them, and `n_reads_with_payload`
separates sites showing this construct's payload from those that do not. To
attribute a site to a sibling, run that construct's own sequence and segments.

## Copy number

Copy number is read directly off each read, with no assembly. A read reaching
genome on both sides of the insertion gives an exact count; one that runs off
the end gives a lower bound, written `>=N`; a read carrying less than one whole
unit is `partial`. A tandem array longer than the read cannot be resolved, and
is reported as a lower bound rather than guessed at.
`arrangement` says whether the copies run `head_to_tail` or include an
`inverted` one.

## Tests

```bash
pytest -q
```

The suite builds synthetic cases with known answers - an on-target knock-in, an
off-target tandem pair, a three-copy array, an inverted copy, Ensembl-style and
`Chr`-style contig names, an organelle contig - and asserts the breakpoints and
copy numbers that come back. Tests needing `minimap2` skip without it.
