<p><img src="docs/assets/bituga-icon.svg" alt="BiTUGA pixel icon: two trait groups connected to an assembled unitig" width="96"></p>

# BiTUGA

**Scalable prevalence-based unitig association testing for binary traits.**

Find genomic sequences associated with a binary trait, starting from short-read
FASTQs and a sample table. BiTUGA selects k-mers by their prevalence across two
trait groups, assembles them into unitigs, and tests which unitigs are associated
with the trait. No reference genome is required.

Designed for large, highly repetitive genomes, including studies of
sex-determining regions. Prevalence means the fraction of samples carrying a
sequence; a unitig is a sequence assembled from overlapping k-mers.

## Workflow

![Five BiTUGA passes: count k-mers with KMC, select by prevalence, assemble unitigs with BCALM, verify presence in each sample with MiniMatcher, and test associations with Fisher's exact test](docs/assets/workflow.svg)

Bring single-end or paired-end short reads, including raw FASTQs, and one binary
trait label per sample. The five passes produce association tables, significant
unitig sequences and diagnostic plots.

## Install

You need Linux or macOS, Git, Bash, Python 3, `make`, CMake (≥3.10), and C/C++
compilers. The C++ compiler and standard library must support C++20 and
`std::format` (for example, GCC 13+ or a recent Apple Clang).

```bash
git clone https://github.com/JMittelbach/BiTUGA.git
cd BiTUGA
make all
python3 -m pip install matplotlib
```

`make all` initializes the pinned KMC and BCALM dependencies, builds the native
tools, and runs the statistics tests and smoke checks. Matplotlib is used for
plots; use `--skip-plots` to run without plotting.

<details>
<summary>Build steps and compiler selection</summary>

Run the build steps separately with `make deps`, `make build`, and `make test`.
Dependency setup initializes KMC and BCALM at the commits tracked by this
repository and removes KMC's unused `3rd_party/cloudflare` submodule.

Check your compiler with `c++ --version`. To select an installed Homebrew GCC on
macOS, for example:

```bash
export CC=$(command -v gcc-15)
export CXX=$(command -v g++-15)
make clean
make all
```

The core tools are KMC, BCALM, MiniMatcher and `merge2stats`. Fisher's tests and
multiple-testing correction use the pipeline's Python implementation; no
external Python statistics package is needed.

</details>

## Prepare your samples

Create a two-column trait table with a header and one row per sample. Use
exactly two distinct trait labels, for example `0` and `1`:

```tsv
sample_id	trait
SAMPLE_001	0
SAMPLE_002	1
SAMPLE_003	1
SAMPLE_004	0
```

Start from [trait_info_example.tsv](trait_info_example.tsv) and replace the
example rows with your own samples and labels. TSV, CSV and TXT are supported.
Use sample IDs that occur unambiguously in the read filenames, such as
`SAMPLE_001_R1.fastq.gz` and `SAMPLE_001_R2.fastq.gz`. The input directory scanner
accepts `.fastq`, `.fq` and their gzipped versions.

## Run your study

Replace the input paths below with your reads and trait table:

```bash
./BiTUGA.sh \
  --input-dir /path/to/reads \
  --trait-info /path/to/trait_info.tsv \
  --out-dir /path/to/runs/run1 \
  --threads 12 \
  --mem-gb 16
```

Repeat `--input-dir` for multiple read directories. BiTUGA creates `metadata.tsv`
in the output directory if it is missing. To prepare and inspect the sample-to-read
assignments before a full run, add `--make-metadata-only` to the command above.
An existing metadata table can be supplied with `--metadata`.

`--mem-gb` limits KMC memory; it is not a memory cap for the entire pipeline.
Adjust resources to the size of your study.

## Explore your results

Look inside the directory passed to `--out-dir`:

| Output | What it contains |
|---|---|
| `results/significant_unitigs.fa` | Unitig sequences passing the selected significance criteria |
| `results/statistics/` | Association results, per-group counts and prevalence, p-values, correction summaries and q-values where applicable |
| `results/unitig_presence.tsv` | Unitig presence across samples |
| `results/unitigs.fa` | Assembled unitigs |
| `results/candidate_kmers.fasta` | K-mers retained for assembly |
| `results/statistics/plots/` | Diagnostic plots for k-mers, unitig lengths, p-values and the pipeline funnel |
| `logging/` | Commands, settings and pass logs |
| `metadata.tsv` | Generated sample, trait and input-file metadata |

**Check the significance mode used in your run.** The default `--fdr auto`
uses Benjamini–Hochberg (BH) when feasible and otherwise falls back to a raw
p-value threshold. Use `--fdr bh` to require BH correction explicitly. The
resolved mode is recorded in the association statistics and logs.

## Settings and reruns

See `./BiTUGA.sh --help` for a short overview or `./BiTUGA.sh --help+` for all
options.

| Setting | Default / purpose |
|---|---|
| `--k` | K-mer length: `31` |
| `--ci` / `--cx` | KMC count limits: `2` / `4294967295` |
| `--prev-min` / `--prev-max` | Global k-mer prevalence; adaptive by default, static baseline `0.25` / `0.75` |
| `--group-contrast` | Keep k-mers present in ≥50% of one group and ≤30% of the other |
| `--fdr` | `auto`, `bh`, `storey` or `none`; default `auto` |
| `--fdr-alpha` | FDR threshold: `0.05` |
| `--raw-p-threshold` | Raw p-value threshold when FDR is not used: `0.01` |
| `--query-split-size` | MiniMatcher read batch size: `262144` |
| `--sample-jobs` | Concurrent samples in Pass IV: `1` |
| `--start-pass` / `--end-pass` | Run a subset of passes, numbered `0`–`5` (metadata is Pass 0) |

<details>
<summary>What happens in each pass</summary>

| Pass | Action | Main controls |
|---|---|---|
| I · Count | KMC counts sample k-mers and builds pooled databases | `--k`, `--ci`, `--cx`, `--threads`, `--mem-gb` |
| II · Select | Filter k-mers by global and group prevalence | `--prev-min`, `--prev-max`, `--group-min`, `--group-max`, `--group-contrast` |
| III · Assemble | BCALM assembles retained k-mers into unitigs, followed by unitig filtering | `--k`, `--augment-singleton-unitigs` |
| IV · Verify | MiniMatcher matches each sample's reads against unitigs and derives presence calls | `--min-carrier`, `--nt-threads`, `--query-split-size`, `--sample-jobs` |
| V · Test | Fisher's exact tests compare the two groups; export significant unitigs | `--fdr`, `--fdr-alpha`, `--raw-p-threshold`, `--fisher-min-delta-prev` |

Pass IV uses the assembled unitigs as its matching reference; it does not require
a reference genome. Read support and coverage determine whether each unitig is
present in a sample.

</details>

<details>
<summary>Prevalence filters and significance</summary>

Pass II applies global prevalence bounds and optional group contrast. With
`--adaptive-prev auto` (the default), bounds can adapt to unbalanced groups.
Use explicit `--prev-min` / `--prev-max` values or `--adaptive-prev off` to
control this behavior. Group bounds default to `0.0` / `1.0`;
`--group-contrast` sets them to `0.50` / `0.30` unless explicitly overridden.

Pass V filters unitigs before testing. Its static global prevalence bounds are
`0.10` / `0.90`, with adaptive thresholds enabled by default. Control these with
`--fisher-min-global-prev`, `--fisher-max-global-prev` and
`--adaptive-fisher-prev`.

Correction modes are `bh` (Benjamini–Hochberg), `storey` (Storey q-values),
`none` (raw p-values), and `auto` (BH if feasible, otherwise raw p-values).
Raw p-value selection does not control the false discovery rate. Thresholds
apply to the unitigs retained for testing.

</details>

<details>
<summary>Resource tuning and restarting a run</summary>

For Pass IV, reduce `--query-split-size` if memory is tight; typical batch sizes
are powers of two from `65536` to `524288`. Replicated seeds can be capped with
`--max-replicate-ref` and `--max-replicate-qry`.

`--sample-jobs 2 --nt-threads 16` runs up to two samples with eight matcher
threads each. Each concurrent sample needs its own memory and temporary disk
space. The matcher thread budget excludes postprocessing and input/output work.

Completed passes are tracked by checkpoints. After changing parameters, restart
from the earliest affected pass using `--start-pass`; the preceding passes must
have valid outputs and checkpoints. Selected and downstream outputs are cleared,
so keep a separate output directory if you need to retain the previous results.
Use `--end-pass` to stop after a specific pass.

Under SLURM, `SLURM_MEM_PER_NODE` is typically in MB. Convert it before passing
it to `--mem-gb`, for example `--mem-gb $((SLURM_MEM_PER_NODE/1024))`.

</details>

<details>
<summary>Repository layout and development checks</summary>

```text
BiTUGA.sh              Main pipeline entry point
bin/                   Python/shell helpers and compiled tools
src/                   C++ sources and pinned external dependencies
patches/               Build patches for external tools
trait_info_example.tsv Example trait table
utils/                 Study-specific helpers
tests/                 Synthetic statistics and execution tests
```

Run `make test-stats` for the Python tests or `make test` to build the tools and
run all tests and smoke checks.

</details>

## Citation

If you use BiTUGA in your research, please cite:

> **Mittelbach, J., Kersten, B., & Kurtz, S. (2026).** *BiTUGA: scalable prevalence-based unitig association testing for binary traits.* **G3 Genes|Genomes|Genetics**, jkag149. [doi:10.1093/g3journal/jkag149](https://doi.org/10.1093/g3journal/jkag149)

<details>
<summary>BibTeX</summary>

```bibtex
@article{Mittelbach2026BiTUGA,
  author  = {Mittelbach, Jannes and Kersten, Birgit and Kurtz, Stefan},
  title   = {BiTUGA: scalable prevalence-based unitig association testing for binary traits},
  journal = {G3 Genes|Genomes|Genetics},
  year    = {2026},
  pages   = {jkag149},
  doi     = {10.1093/g3journal/jkag149},
  url     = {https://doi.org/10.1093/g3journal/jkag149}
}
```

</details>

## License

[MIT](LICENSE).
