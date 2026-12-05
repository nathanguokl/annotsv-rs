# annotsv-rs

Native Rust implementation of AnnotSV 3.5.10. It reads the standard `Annotations_Human` database directly without Tcl or `bedtools`, runs across multiple CPU cores, and produces identical TSV output.

## Benchmark

Measured on HGSVC 2024 v1.0 GRCh38 (176,231 SVs across 65 samples, full 19.8 GB `Annotations_Human_3.5` database, 277,036 output rows x 185 columns, 909 MiB TSV) on an Apple M5 Max (18 cores, 128 GB RAM):

| Tool | Runtime | Peak RSS | Output parity |
|---|---:|---:|---|
| AnnotSV 3.5.10 (Tcl + bedtools) | 9m 34s | 15.5 GB | Reference |
| annotsv-rs | 2.0s | 4.7 GB | Exact SHA-256 match |

SHA-256 of both 953,078,129-byte output files:

```text
8c46d9cf15762f00f770cfd63e2f940fcc5fda2902c46526fb37d431e7cd4a3a
```

With the streaming output, compacted `u32`/interned DB, positional `pread` FASTA reader, parallel `.tsv.gz` writer, and automatic chromosome-filtered loading (`<= 32 MiB` inputs), memory usage drops further on both whole-genome and Nextflow scatter-gather workloads (synthetic 50,000-SV / 65-sample GRCh38 benchmark, 101,309 rows, full `Annotations_Human_3.5`):

| Workload | Runtime | Peak RSS | Output parity |
|---|---:|---:|---|
| 50k SVs -> `.tsv` (all cores) | 0.63s | 588 MB | Exact SHA-256 match |
| 50k SVs -> `.tsv.gz` (all cores, parallel gzip) | 0.64s | 570 MB | Exact SHA-256 match |
| 50k SVs -> `.tsv.gz` (4 threads) | 0.91s | 507 MB | Exact SHA-256 match |
| `chr22` shard (2,013 SVs, 4 threads) | 0.17s | 106 MB | Exact SHA-256 match |

## Build

Requires Rust 1.80+.

```bash
cargo build --release
```

The release binary is written to `target/release/annotsv-rs` (~1.2 MB). To use it wherever `AnnotSV` is called on your `PATH`:

```bash
ln -sf "$(pwd)/target/release/annotsv-rs" /usr/local/bin/AnnotSV
```

## Usage

Both standard AnnotSV flags (`-SVinputFile`) and POSIX flags (`--input`) are accepted.

AnnotSV style:

```bash
annotsv-rs \
  -SVinputFile variants.vcf.gz \
  -outputFile variants.annotated.tsv \
  -annotationsDir /opt/homebrew/share/AnnotSV \
  -genomeBuild GRCh38 \
  -annotationMode both
```

POSIX style with gzipped output and a thread limit:

```bash
annotsv-rs \
  --input variants.vcf.gz \
  --output variants.annotated.tsv.gz \
  --annotations-dir /opt/homebrew/share/AnnotSV \
  --genome-build GRCh38 \
  --threads 8
```

If `-annotationsDir` is omitted, `annotsv-rs` looks for `Annotations_Human` in:

1. `$ANNOTSV_ANNOTATIONS_DIR`
2. `$ANNOTSV/share/AnnotSV` and `$ANNOTSV`
3. `/opt/homebrew/share/AnnotSV`
4. `/usr/local/share/AnnotSV`
5. `/opt/annotsv/share/AnnotSV`
6. `/precise/references`

## Options

| AnnotSV flag | POSIX flag | Default | Description |
|---|---|---|---|
| `-SVinputFile` | `--input`, `-i` | required | Input `.vcf`, `.vcf.gz`, `.vcf.bgz`, `.bed`, `.bed.gz`, or `.bed.bgz` (gzip detected by magic bytes) |
| `-outputFile` | `--output`, `-o` | `<input>.annotated.tsv` | Output `.tsv` or `.tsv.gz` (`.tsv` appended automatically if omitted) |
| `-outputDir` | `--output-dir` | input directory | Base directory for relative `-outputFile` |
| `-annotationsDir` | `--annotations-dir` | auto | Directory containing `Annotations_Human/` |
| `-genomeBuild` | `--genome-build` | `GRCh38` | `GRCh38`/`hg38`, `GRCh37`/`hg19`, or `CHM13` |
| `-tx` | `--tx` | `RefSeq` | `RefSeq` or `ENSEMBL` |
| `-annotationMode` | `--annotation-mode` | `both` | `both`, `full`, or `split` (alias: `-typeOfAnnotation`) |
| `-svtBEDcol` | `--svt-bed-col` | none | 1-based SV type column for BED input (e.g. `4`) |
| `-samplesidBEDcol` | `--samplesid-bed-col` | none | 1-based `Samples_ID` column for BED input (e.g. `5`) |
| `-SVminSize` | `--sv-min-size` | `50` | Minimum SV length in bp |
| `-benignAF` | `--benign-af` | `0.01` | Benign population SV allele frequency cutoff |
| `-overlap` | `--overlap` | `100` | Overlap percentage (`1..100`, recorded in logs) |
| `-promoterSize` | `--promoter-size` | `500` | Promoter track size in bp (generated dynamically from genes if not prebuilt) |
| `-missingGTinSamplesid` | `--missing-gt-in-samplesid` | `1` | Include `./.` and `.|.` genotypes in `Samples_ID` |
| `-REselect1` | `--re-select1` | `1` | Keep only morbid, HI=3, or TS=3 genes in `RE_gene` |
| `-REselect2` | `--re-select2` | `1` | Exclude SV overlapped genes from `RE_gene` |
| `-includeCI` | `--include-ci` | `1` | Expand SV coordinates using `CIPOS` and `CIEND` |
| `-SVinputInfo` | `--sv-input-info` | `1` | Include VCF `ID`, `QUAL`, `FILTER`, `INFO` (and BED extra columns) |
| `-rankFiltering` | `--rank-filtering` | `1-5,NA` | Keep only SVs matching the specified ACMG classes (e.g. `3-5`, `1,2,NA`) |
| `-bracketedAltMaxSize` | `--bracketed-alt-max-size` | `10` | Max size in Mb for square-bracketed SVs before falling back to `BND` |
| `-bracketedAltMode` | `--bracketed-alt-mode` | `ALL` | Allowed square-bracketed SV types (`ALL` or comma-separated `DEL,DUP,INS,INV`) |
| | `--threads`, `-t` | auto | Worker threads (respects `RAYON_NUM_THREADS`, `SLURM_CPUS_PER_TASK`, `OMP_NUM_THREADS`, and container CPU quotas) |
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

Pass `--fix-upstream-bugs` to use the corrected behavior for these cases.

Not implemented: `-hpo` (Exomiser and PhenoGenius phenotype scoring), `-snvIndelFiles` (hom/htz deletion SNV filtering), `-candidateSnvIndelFiles` (compound-het SNV mode), custom `Users/` BED/gene files and `-reciprocal`/`-breakpointProximity`, `configfile` overrides, `-txFile`, `-candidateGenesFile`/`-candidateGenesFiltering`, `-REreport`, `-vcf 1` (`variantconvert`), `-metrics fr`, and Mouse genome builds (`mm9`/`mm10`/`mm39`).

## Docker & Nextflow

The included `Dockerfile` builds a minimal Debian slim image with `procps` (for Nextflow tracing) and both `annotsv-rs` and an `AnnotSV` symlink in `/usr/local/bin`.

GitHub Actions (`.github/workflows/docker.yml`) publishes multi-arch (`linux/amd64` + `linux/arm64`) images to GitHub Container Registry on every push to `main` and every `v*` tag:

```bash
# Pull the prebuilt multi-arch image from GHCR (or pin by @sha256:... digest):
docker pull ghcr.io/nathanguokl/annotsv-rs:3.5.10

# Or build locally for your host architecture:
docker build -t annotsv-rs:3.5.10 .

# Or build multi-arch manually for x86_64 EC2/Batch and ARM64 (Apple Silicon / AWS Graviton):
docker buildx build --platform linux/amd64,linux/arm64 -t ghcr.io/nathanguokl/annotsv-rs:3.5.10 --push .

docker run --rm \
  -v /path/to/Annotations_Human:/opt/annotsv/share/AnnotSV/Annotations_Human:ro \
  -v "$(pwd)":/work -w /work \
  ghcr.io/nathanguokl/annotsv-rs:3.5.10 \
  AnnotSV -SVinputFile input.vcf.gz \
  -outputFile output.annotated.tsv.gz \
  -genomeBuild GRCh38 \
  --fix-upstream-bugs
```

### Nextflow

`annotsv-rs` streams sorted output in bounded-memory parallel chunks, writes parallel multi-member `.tsv.gz`, uses positional `pread` for the FASTA (no 3.1 GB `mmap` VMEM/RSS bloat), and auto-filters DB tracks to chromosomes present in inputs `<= 32 MiB`. Typical single-chromosome shards use ~100–200 MB RAM and whole-genome runs use ~0.6–1.5 GB RAM.

```groovy
process ANNOTSV_RS {
    tag "$meta.id"
    container 'your-registry/annotsv-rs:3.5.10'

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
        annotsv: \$(AnnotSV --version | sed 's/AnnotSV //')
    END_VERSIONS
    """
}
```

Example `nextflow.config` spanning local PCs up to 512 GB AWS instances with exponential OOM retry (`4 GB -> 8 GB -> 16 GB -> 32 GB -> 64 GB`, capped by profile):

```groovy
process {
    withName: 'ANNOTSV_RS' {
        cpus          = { Math.min(4, params.max_cpus as int) }
        memory        = { Math.min(4 * (1 << (task.attempt - 1)), params.max_memory_gb as int) * 1.GB }
        errorStrategy = { task.exitStatus in [137, 140, 143] ? 'retry' : 'finish' }
        maxRetries    = 4
    }
}

profiles {
    local {
        params.max_cpus      = 4
        params.max_memory_gb = 16
        docker.enabled       = true
    }
    aws {
        params.max_cpus      = 16
        params.max_memory_gb = 512
        process.executor     = 'awsbatch' // or 'local' on an EC2 instance
    }
}
```

## Updating annotations

Replace the `Annotations_Human` folder when a new AnnotSV database release is published. `Gene-based/*/*.tsv(.gz)` files are discovered dynamically at startup without hardcoded dates, and any `.sorted.bed` file with out of order coordinates is sorted automatically on load.

When syncing with a new upstream AnnotSV release, compare upstream `AnnotSV-vcf.tcl`, `AnnotSV-write.tcl`, and `AnnotSV-ranking.tcl` against `src/vcf.rs`, `src/annotate.rs`, and `src/ranking.rs`, then run `cargo test`.

## Authors

- Nathan Guo, ORCID: [0009-0006-1872-6530](https://orcid.org/0009-0006-1872-6530), [LinkedIn](https://www.linkedin.com/in/nathan-guo-kl/)
- Max Lam (Precision Health Research, Singapore (PRECISE)), ORCID: [0000-0002-4256-7844](https://orcid.org/0000-0002-4256-7844)
- Joanna Tan (Genome Institute of Singapore, A*STAR), ORCID: [0000-0002-2391-9453](https://orcid.org/0000-0002-2391-9453)

## License

GPL-3.0
