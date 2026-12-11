# annotsv-rs

Multi-threaded native Rust engine for core human structural variant (SV) annotation and non-HPO ACMG/ClinGen ranking compatible with AnnotSV 3.5.10. It reads the unmodified `Annotations_Human` database directly without Tcl or `bedtools` and reproduces AnnotSV 3.5.10 TSV output byte for byte by default.

## Benchmark

Measured on three real GRCh38 datasets extracted from HGSVC 2024 v1.0 (unmodified 19.8 GB `Annotations_Human_3.5` database, RefSeq, `-annotationMode both`, Apple M5 Max with 18 CPU cores and 128 GB RAM; binary MiB/GiB RSS via `/usr/bin/time -l`, decimal MB/GB on-disk file sizes):

| HGSVC 2024 workload | Configuration | Runtime | Peak RSS | Speedup | Output parity |
|---|---|---:|---:|---:|---|
| `chr22` subset (3,884 SVs, 65 samples, 6,317 rows) | AnnotSV 3.5.10 (1T) | 18.79 s | 1.04 GiB | 1.0× | Reference |
| `chr22` subset (auto `ChromMask`) | `annotsv-rs` (1T, `.tsv`) | 0.43 s | 100 MiB | 43.5× | Exact SHA-256 |
| `chr22` subset (auto `ChromMask`) | `annotsv-rs` (4T, `.tsv`) | 0.22 s | 126 MiB | 83.9× | Exact SHA-256 |
| Single proband `HG00096` (26,152 SVs, 40,771 rows) | AnnotSV 3.5.10 (1T) | 87.27 s | 2.57 GiB | 1.0× | Reference |
| Single proband `HG00096` | `annotsv-rs` (1T, `.tsv`) | 1.46 s | 421 MiB | 59.8× | Exact SHA-256 |
| Single proband `HG00096` | `annotsv-rs` (4T, `.tsv`) | 0.70 s | 447 MiB | 125.6× | Exact SHA-256 |
| Single proband `HG00096` | `annotsv-rs` (18T, `.tsv`) | 0.58 s | 535 MiB | 150.2× | Exact SHA-256 |
| Full cohort (176,231 SVs, 65 samples, 277,036 rows, 953.1 MB) | AnnotSV 3.5.10 (1T) | 574 s (9 min 34 s) | 15.5 GiB | 1.0× | Reference |
| Full cohort | `annotsv-rs` (1T, `.tsv`) | 5.37 s | 1.13 GiB | 106.9× | Exact SHA-256 |
| Full cohort | `annotsv-rs` (4T, `.tsv`) | 2.89 s | 1.16 GiB | 199.0× | Exact SHA-256 |
| Full cohort | `annotsv-rs` (18T, `.tsv`) | 2.38 s | 1.27 GiB | 241.2× | Exact SHA-256 |
| Full cohort (178.1 MB parallel `.tsv.gz`) | `annotsv-rs` (18T, `.tsv.gz`) | 2.51 s | 1.24 GiB | 228.6× | Exact SHA-256 (decompressed) |

SHA-256 of the full-cohort 953,078,129-byte `.annotated.tsv` output (both AnnotSV 3.5.10 and `annotsv-rs` default mode):

```text
8c46d9cf15762f00f770cfd63e2f940fcc5fda2902c46526fb37d431e7cd4a3a
```

## Build

Requires **Rust 1.82+**.

```bash
cargo build --release --locked
```

The release binary is written to `target/release/annotsv-rs` (~1.2 MB). To expose it on your `PATH` alongside an `AnnotSV` symlink:

```bash
ln -sf "$(pwd)/target/release/annotsv-rs" /usr/local/bin/AnnotSV
```

## Usage

Both classic AnnotSV flags (`-SVinputFile`) and POSIX flags (`--input`) are accepted.

AnnotSV style:

```bash
annotsv-rs \
  -SVinputFile variants.vcf.gz \
  -outputFile variants.annotated.tsv \
  -annotationsDir /opt/homebrew/share/AnnotSV \
  -genomeBuild GRCh38 \
  -annotationMode both
```

POSIX style with parallel gzipped output and a thread limit:

```bash
annotsv-rs \
  --input variants.vcf.gz \
  --output variants.annotated.tsv.gz \
  --annotations-dir /opt/homebrew/share/AnnotSV \
  --genome-build GRCh38 \
  --threads 4
```

If `-annotationsDir` is omitted, `annotsv-rs` searches for `Annotations_Human` in:

1. `$ANNOTSV_ANNOTATIONS_DIR`
2. `$ANNOTSV/share/AnnotSV` and `$ANNOTSV`
3. `/opt/homebrew/share/AnnotSV`
4. `/usr/local/share/AnnotSV`
5. `/opt/annotsv/share/AnnotSV`

## Options

| AnnotSV flag | POSIX flag | Default | Description |
|---|---|---|---|
| `-SVinputFile` | `--input`, `-i` | required | Input `.vcf`, `.vcf.gz`, `.vcf.bgz`, `.bed`, `.bed.gz`, or `.bed.bgz` (gzip detected by magic bytes; BED vs VCF by extension; 8-column sites-only VCFs supported) |
| `-outputFile` | `--output`, `-o` | `<input>.annotated.tsv` | Output `.tsv` or `.tsv.gz` (`.tsv` appended automatically if omitted; `.bgz` output rejected because output uses multi-member gzip, not BGZF) |
| `-outputDir` | `--output-dir` | input directory | Base directory for relative `-outputFile` |
| `-annotationsDir` | `--annotations-dir` | auto | Directory containing `Annotations_Human/` |
| `-genomeBuild` | `--genome-build` | `GRCh38` | `GRCh38`/`hg38`, `GRCh37`/`hg19`, or `CHM13`/`hs1` |
| `-tx` | `--tx` | `RefSeq` | `RefSeq` or `ENSEMBL` |
| `-annotationMode` | `--annotation-mode` | `both` | `both`, `full`, or `split` (alias: `-typeOfAnnotation`) |
| `-svtBEDcol` | `--svt-bed-col` | none | 1-based SV type column for BED input (e.g. `4`) |
| `-samplesidBEDcol` | `--samplesid-bed-col` | none | 1-based `Samples_ID` column for BED input (e.g. `5`) |
| `-overwrite` | `--overwrite` | `1` | Overwrite existing output file (`0` fails fast if output exists) |
| `-SVminSize` | `--sv-min-size` | `50` | Minimum SV length in bp |
| `-benignAF` | `--benign-af` | `0.01` | Benign population SV allele frequency cutoff in `[0, 1]` |
| `-overlap` | `--overlap` | `100` | Overlap percentage (`100` only; fractional thresholds fail fast) |
| `-promoterSize` | `--promoter-size` | `500` | Promoter track size in bp (generated dynamically from genes if not prebuilt) |
| `-missingGTinSamplesid` | `--missing-gt-in-samplesid` | `1` | Include `./.` and `.|.` (and `.` under `--fix-upstream-bugs`) in `Samples_ID` |
| `-REselect1` | `--re-select1` | `1` | Keep only morbid, HI=3, or TS=3 genes in `RE_gene` |
| `-REselect2` | `--re-select2` | `1` | Exclude SV overlapped genes from `RE_gene` |
| `-includeCI` | `--include-ci` | `1` | Expand SV coordinates using `CIPOS` and `CIEND` |
| `-SVinputInfo` | `--sv-input-info` | `1` | Include VCF `ID`, `QUAL`, `FILTER`, `INFO` (and BED extra columns) |
| `-rankFiltering` | `--rank-filtering` | `1-5,NA` | Keep only SVs matching the specified ACMG classes (e.g. `3-5`, `1,2,NA`) |
| `-bracketedAltMaxSize` | `--bracketed-alt-max-size` | `10` | Max size in Mb for square-bracketed SVs before falling back to `BND` |
| `-bracketedAltMode` | `--bracketed-alt-mode` | `ALL` | Allowed square-bracketed SV types (`ALL` or comma-separated `DEL,DUP,INS,INV`) |
| | `--threads`, `-t` | auto | Worker threads (respects `RAYON_NUM_THREADS`, `SLURM_CPUS_PER_TASK`, `PBS_NP`, `NSLOTS`, `LSB_DJOB_NUMPROC`, `OMP_NUM_THREADS`, and container CPU quotas) |
| | `--fix-upstream-bugs` | `false` | Enable fixes for known upstream AnnotSV 3.5.10 Tcl bugs |
| | `--quiet`, `-q` | `false` | Suppress log output |

## Compatibility notes

Default mode matches AnnotSV 3.5.10 output byte for byte, including known upstream 3.5.10 Tcl quirks:

1. `AnnotSV-benignsv.tcl` (lines 1749 and 1763): `po_B_*_allG_*` is always empty and `po_B_*_someG_*` interleaves `coord source` pairs (fixed upstream in post-3.5.10 PR #363).
2. `AnnotSV-benignsv.tcl` (line 1720): multiple SVs at the same `(chrom, start, end)` repeat `po_B_*` hits by coordinate multiplicity.
3. `AnnotSV-pathogenicsv.tcl` (line 752): a variable name typo leaves `po_P_*_hpo` empty.
4. `AnnotSV-vcf.tcl` (line 942) and `AnnotSV-write.tcl` (line 1267): `g_SVLEN` is stored before sorting and looked up after sorting, swapping `SV_length` on some tied insertion coordinates and clearing `SV_length` on `CIPOS`-shifted insertions.
5. `AnnotSV-write.tcl` (line 1117): `set max ""` runs inside the per-gene ClinGen loop, clearing full-row `HI`/`TS` unless a gene scores `3` or the last gene is `1`/`2`.
6. `AnnotSV-ranking.tcl` (line 161): missing closing parenthesis in `2B` (loss) ranking explanation (fixed upstream in post-3.5.10 Issue #341).
7. `AnnotSV-write.tcl` (lines 50–51 and 1486): `SV_type` containing `_` (e.g. `DEL_ALU`) truncates `_1` from `AnnotSV_ID` and skips Sections 2–5 ACMG ranking.
8. `AnnotSV-genes.tcl` (lines 354–367): input files with zero gene-overlapped SVs skip `RE_gene` annotation.
9. `AnnotSV-vcf.tcl` (lines 501–504 and 800): symbolic `<DEL>`/`<DUP>`/`<INV>` with `SVLEN` and no `END` stay 1 bp, and square-bracketed `DEL` bypasses `-bracketedAltMaxSize`.

Pass `--fix-upstream-bugs` to use the corrected behaviour for these cases (and to treat haploid `0`/`.` genotypes on sex chromosomes as reference/missing).

**Fail-fast unsupported features** (rejected with a non-zero exit status rather than silently ignored): `-hpo` (Exomiser and PhenoGenius phenotype scoring), `-snvIndelFiles` (hom/htz deletion SNV filtering), `-candidateSnvIndelFiles` (compound-het SNV mode), fractional `-overlap` (`!= 100`), custom `Users/` BED/gene tracks and `-reciprocal`/`-breakpointProximity`, `configfile` overrides, `-txFile`, `-candidateGenesFile`/`-candidateGenesFiltering`, `-REreport`, `-vcf 1` (`variantconvert`), `-metrics fr`, and mouse genome builds (`mm9`/`mm10`/`mm39`).

## Docker & Nextflow

The included `Dockerfile` builds a minimal non-root Debian slim image with `procps` (for Nextflow tracing) and both `annotsv-rs` and an `AnnotSV` symlink in `/usr/local/bin`.

GitHub Actions (`.github/workflows/docker.yml`) runs multi-OS/MSRV tests and publishes multi-arch (`linux/amd64` + `linux/arm64`) images to GitHub Container Registry:

```bash
# Pull the prebuilt multi-arch image from GHCR (or pin by @sha256:... digest):
docker pull ghcr.io/nathanguokl/annotsv-rs:3.5.10

# Or build locally for your host architecture:
docker build -t annotsv-rs:3.5.10 .

# Run in default AnnotSV 3.5.10 byte-parity mode (add --fix-upstream-bugs to opt in to fixes):
docker run --rm \
  -v /path/to/Annotations_Human:/opt/annotsv/share/AnnotSV/Annotations_Human:ro \
  -v "$(pwd)":/work -w /work \
  ghcr.io/nathanguokl/annotsv-rs:3.5.10 \
  AnnotSV -SVinputFile input.vcf.gz \
  -outputFile output.annotated.tsv.gz \
  -genomeBuild GRCh38
```

### Nextflow

`annotsv-rs` streams sorted output in bounded-memory parallel chunks, writes parallel multi-member `.tsv.gz`, uses positional `pread` for the FASTA (no 3.1 GB `mmap` VMEM/RSS bloat), and auto-filters DB tracks to chromosomes present in inputs `<= 32 MiB`.

```groovy
process ANNOTSV_RS {
    tag "$meta.id"
    container 'ghcr.io/nathanguokl/annotsv-rs:3.5.10'

    input:
    tuple val(meta), path(vcf)
    path annotations_dir

    output:
    tuple val(meta), path("${prefix}.annotated.tsv.gz"), emit: tsv
    tuple val(meta), path("${prefix}.unannotated.tsv") , optional: true, emit: unannotated
    path "versions.yml"                                , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ''
    """
    AnnotSV \\
        -SVinputFile ${vcf} \\
        -outputFile ${prefix}.annotated.tsv.gz \\
        -annotationsDir ${annotations_dir} \\
        --threads ${task.cpus} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        annotsv-rs: \$(annotsv-rs --version | awk '{print \$2}')
    END_VERSIONS
    """
}
```

## Updating annotations

Replace the `Annotations_Human` folder when a new schema-compatible AnnotSV database release is published. `Gene-based/*/*.tsv(.gz)` files are discovered dynamically at startup without hardcoded dates, and any `.sorted.bed` file with out-of-order coordinates is sorted automatically on load.

When syncing with a new upstream AnnotSV release, compare upstream `AnnotSV-vcf.tcl`, `AnnotSV-write.tcl`, and `AnnotSV-ranking.tcl` against `src/vcf.rs`, `src/annotate.rs`, and `src/ranking.rs`, then run `cargo test --locked`.

## Authors

- Joanna Tan (Genome Institute of Singapore, A*STAR), ORCID: [0000-0002-2391-9453](https://orcid.org/0000-0002-2391-9453)
- Nathan Guo (Precision Health Research, Singapore (PRECISE)), ORCID: [0009-0006-1872-6530](https://orcid.org/0009-0006-1872-6530)
- Max Lam (Genome Institute of Singapore, A*STAR; Precision Health Research, Singapore (PRECISE); Lee Kong Chian School of Medicine, NTU), ORCID: [0000-0002-4256-7844](https://orcid.org/0000-0002-4256-7844)

## License

GPL-3.0-or-later
