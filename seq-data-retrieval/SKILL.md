---
name: seq-data-retrieval
description: Use when retrieving sequencing data from GEO, SRA, or other repositories, when given a GEO accession (GSE/GSM) or SRA accession (SRP/SRR), when downloading or loading scRNA-seq count matrices, when aligning scRNA-seq FASTQs with STARsolo (10x Chromium or Drop-seq), or when aligning bulk RNA-seq FASTQs with STAR standard mode
---

# Sequencing Data Retrieval

## Configuration

This skill uses placeholder paths that you must set for your own environment:

| Placeholder | Meaning | Example |
|---|---|---|
| `{TOOLS_DIR}` | Directory holding third-party binaries (STAR, bamtofastq, etc.) | `/path/to/tools` |
| `{WHITELIST_DIR}` | Directory with CellRanger barcode whitelist files | `/path/to/cellranger_barcodes` |
| `{SCRATCH_BASE}` | Scratch root for raw/intermediate data; convention `{SCRATCH_BASE}/{project}/{accession}/` | `/scratch/$USER/scrna` |
| `{PROJECT_DIR}` | Persistent project directory for processed outputs; processed artifacts land in `{PROJECT_DIR}/data/` | `/projects/myproject` |
| `{GENOME_DIR}` | STAR genome index directory | `/path/to/star_index` |

Cluster/module specifics (SLURM partition names, module names like `sratoolkit/12Dec2024` or `samtools/1.21`) are **site-specific** — adjust to your cluster's scheduler and module system.

See the sibling file `case_studies.md` for worked failure-mode examples behind many of the rules below.

## Data Source Decision

```dot
digraph source {
  rankdir=TB;
  "Need BAMs, velocity,\nor SAM attributes?" [shape=diamond];
  "SRA FASTQ + alignment\n(preferred path)" [shape=box];
  "SRA path failed?" [shape=diamond];
  "ENA has FASTQs?" [shape=diamond];
  "ENA pre-split FASTQs" [shape=box];
  "ENA has BAMs?" [shape=diamond];
  "BAM extraction\n(samtools fastq)" [shape=box];
  "GEO supplementary files?" [shape=diamond];
  "Pre-processed matrices found\n(LAST RESORT — no velocity)" [shape=box];
  "Author/institutional server?" [shape=diamond];
  "Download from author server" [shape=box];

  "Need BAMs, velocity,\nor SAM attributes?" -> "SRA FASTQ + alignment\n(preferred path)" [label="yes"];
  "Need BAMs, velocity,\nor SAM attributes?" -> "GEO supplementary files?" [label="no, counts only"];
  "SRA FASTQ + alignment\n(preferred path)" -> "SRA path failed?" [label="download issues"];
  "SRA path failed?" -> "ENA has FASTQs?" [label="yes"];
  "ENA has FASTQs?" -> "ENA pre-split FASTQs" [label="yes — avoids\nfasterq-dump quirks"];
  "ENA has FASTQs?" -> "ENA has BAMs?" [label="no FASTQs"];
  "ENA has BAMs?" -> "BAM extraction\n(samtools fastq)" [label="yes — retains\nbarcode tags"];
  "ENA has BAMs?" -> "GEO supplementary files?" [label="no BAMs either"];
  "GEO supplementary files?" -> "Pre-processed matrices found\n(LAST RESORT — no velocity)" [label="10x matrices exist"];
  "GEO supplementary files?" -> "Author/institutional server?" [label="no matrices"];
  "Author/institutional server?" -> "Download from author server" [label="linked from\nGEO Relations\nor paper"];
}
```

**First decide what you need.** BAMs/velocity/SAM attributes -> FASTQ+alignment. Count matrices only -> GEO supplementary files first (100x less bandwidth). Always note GEO matrix availability as fallback.

## Storage Strategy

Raw downloads and intermediate files go to scratch; processed results go to your persistent project directory.

| What | Where | Why |
|------|-------|-----|
| FASTQs (.fastq.gz) | `{SCRATCH_BASE}/{project}/{accession}/fastqs/` | Large, re-downloadable |
| GEO supplementary files | `{SCRATCH_BASE}/{project}/{accession}/geo_suppl/` | Large, re-downloadable |
| .sra files | `{SCRATCH_BASE}/{project}/{accession}/` | Intermediate, delete after FASTQ extraction |
| STAR alignment output | `{SCRATCH_BASE}/{project}/{accession}/alignment/` | Large BAMs + Solo.out |
| SRA run tables, sample sheets | `{PROJECT_DIR}/data/metadata/` | Small, documents provenance |
| Job tracking files | `{PROJECT_DIR}/data/tracking/` | Needed across sessions |
| Processed h5ad files | `{PROJECT_DIR}/data/processed/` | Work product, not re-downloadable |
| QC reports | `{PROJECT_DIR}/data/processed/` | Work product |

**Before any download**, create the scratch directory structure:
```bash
SCRATCH_BASE="{SCRATCH_BASE}/{project_name}"
mkdir -p "${SCRATCH_BASE}/{accession}/fastqs"
mkdir -p "${SCRATCH_BASE}/{accession}/geo_suppl"
mkdir -p "${SCRATCH_BASE}/{accession}/alignment"
```

**The lifecycle:**
1. Download raw files to scratch
2. Process (align, load, QC)
3. Save processed h5ad + metadata to your project directory
4. Validate downstream (load h5ad, check shape, spot-check genes, verify metadata)
5. Delete scratch files only after validation pass confirms h5ads are correct

## SRA RunTable Triage

The critical gate before ANY SRA download:

1. **`DATASTORE filetype`**: "TenX" present = strong scRNA-seq signal. But **absence of "TenX" is NOT conclusive** -- older submissions often lack it. Treat as one signal among several.
2. **GSM count**: cross-reference against paper's stated scRNA-seq sample count. Extra runs = bulk.
3. **`AvgSpotLen`**: typical 10x is ~98-150bp, but **some facilities sequence full 150+150bp reads** giving AvgSpotLen ~300bp even for 10x. High AvgSpotLen alone does not rule out scRNA-seq.
4. **Parsing**: use `csv.DictReader` -- quoted commas in DATASTORE fields break naive `split(',')`.
5. **Definitive check -- peek at R1 reads**: `zcat *_1.fastq.gz | head -8`. 10x R1 shows ~28bp barcode+UMI followed by polyT (`TTTTTTTTTTTTTTTTT...`). This pattern is unmistakable and overrides metadata signals.

### Mixed Datasets

- **Mixed datasets are common**: a single BioProject may contain both bulk and scRNA-seq runs.
- **Best discriminator**: `LibraryStrategy` + `LibrarySource` + `LibrarySelection`. RNA-Seq + TRANSCRIPTOMIC + cDNA = could be either. Need R1 peek for definitive answer.
- **File size heuristic**: scRNA-seq 10x runs are typically 5-20GB per sample. Bulk can range 500MB-50GB.

## Split-SRR Detection (Mandatory Pre-Flight Check)

Some submitters upload R1 and R2 as **separate SRR accessions** rather than interleaved spots. This means each SRR contains only one read type (e.g., one SRR is 26bp barcode-only, another is 100bp cDNA-only). Standard download of a single SRR produces a single file that looks like bulk RNA-seq.

### How to Detect

Before batch downloads, query full runinfo:
```bash
esearch -db sra -query "PRJNAXXXXXX" | efetch -format runinfo > runinfo.csv
```

**Red flags for split-SRR:**
- `LibraryLayout=SINGLE` for known paired-end 10x data
- Multiple SRR accessions per Sample/Experiment (SRS/SRX)
- AvgSpotLen values that are HALF of expected (e.g., 100bp instead of ~126bp for 10x v2)
- Gaps in SRR numbering that suggest missing partner accessions

### Barcode Reads Omitted (Different from Split-SRR)

Some submitters upload only cDNA reads to SRA, omitting the barcode+UMI reads entirely. This is a DIFFERENT failure mode from split-SRR.

**How to detect:**
- `LibraryLayout=PAIRED` in metadata BUT `fasterq-dump` produces only 1 file
- `reads read = spots` (not 2x spots as expected for paired)
- AvgSpotLen = single read length (e.g., 90-100bp) rather than R1+R2 sum (~126bp for 10x)
- `--include-technical` does NOT help (barcode reads are not in the archive at all)

**Fix:** Cannot reconstruct from SRA. Use fallback hierarchy:
1. ENA FASTQs (if ENA independently generated them — check)
2. ENA submitted BAMs + `bamtofastq` tool to reconstruct FASTQs
3. GEO count matrices (no velocity)

**Tool:** `bamtofastq` at `{TOOLS_DIR}/bamtofastq/bamtofastq`

See `case_studies.md` for known affected datasets.

### Fix (true split-SRR)

1. Group SRR accessions by Experiment (SRX) or Sample (SRS)
2. Download BOTH SRRs per sample
3. Identify barcode vs cDNA by read length
4. Rename to canonical convention: barcode SRR → `{sample}_S1_L001_R1_001.fastq.gz`, cDNA SRR → `{sample}_S1_L001_R2_001.fastq.gz`

## Data Source Fallback Hierarchy

When the primary SRA FASTQ path fails, use this priority order:

| Priority | Source | Method | When to Use |
|----------|--------|--------|-------------|
| 1 | SRA FASTQs | `fasterq-dump --split-files --include-technical` | Default path |
| 2 | ENA FASTQs | `fastq-dl --provider ENA` or direct FTP | ENA has pre-split FASTQs (avoids all fasterq-dump quirks) |
| 3 | BAM extraction | `samtools fastq` or `bamtofastq` from ENA-hosted BAMs | When ENA has BAMs but no FASTQs; BAMs retain barcode tags |
| 4 | GEO count matrices | `wget` from GEO supplementary | **Last resort** — no velocity, no custom genome alignment |

**For velocity-requiring projects**: GEO matrices are NOT acceptable — they lack spliced/unspliced layers. The hierarchy MUST be followed through BAM extraction before falling back.

**Check ENA availability first:** Visit `https://www.ebi.ac.uk/ena/browser/view/PRJNAXXXXXX` and look for FASTQ links in the "Generated FASTQ files" column. ENA pre-split FASTQs are already in R1/R2 format with no fasterq-dump quirks.

## SRA Data Exploration Phase (Mandatory Gate)

**This is a MANDATORY step before any bulk FASTQ download.** Do NOT proceed to batch downloads until the probe passes. This gate exists because multiple datasets in the past have wasted 100-250 GB of scratch downloading unusable data before discovering 3-read-per-spot issues (see `case_studies.md`).

### Purpose

Download ONE representative sample, inspect it, confirm the full pipeline is viable. Catch 3-read-per-spot issues, wrong chemistry, missing barcodes, etc. before committing to the full batch.

### Procedure

1. **Pick one representative SRR** (smallest file size from the dataset, or first accession)

2. **Check AvgSpotLen** against expected values:
   - Standard 2-read 10x v3: ~119-126 (28 + 91-98)
   - Standard 2-read 10x v2: ~124-126 (26 + 98)
   - 3-read-per-spot: ~130-140 (8 + 28 + 96) — **triggers mandatory `--include-technical`**
   - Bulk paired-end: ~200-400
   - If AvgSpotLen doesn't match expected 2-read sum, **STOP and investigate before any download**

3. **Prefetch + fasterq-dump the probe sample** using `--include-technical --split-files` (always safe):
   ```bash
   prefetch --max-size 100G -O ${OUTDIR} ${SRR_PROBE}
   fasterq-dump --split-files --include-technical --threads 8 --outdir ${OUTDIR} ${OUTDIR}/${SRR_PROBE}/${SRR_PROBE}.sra
   ```

4. **Inventory output files** — count how many `.fastq` files were produced and measure read lengths:
   ```bash
   for f in ${OUTDIR}/${SRR_PROBE}*.fastq; do
     n_reads=$(awk 'END {print NR/4}' "$f")
     avg_len=$(head -400 "$f" | awk 'NR%4==2 {sum+=length($0); n++} END {print int(sum/n)}')
     echo "$(basename $f): ${n_reads} reads, avg_len=${avg_len}bp"
   done
   ```

5. **Classify read files** based on length:
   - 8bp → I1 index (discard, not needed for alignment)
   - 26bp → 10x v2 barcode+UMI
   - 28bp → 10x v3 barcode+UMI
   - 20bp → Drop-seq barcode+UMI
   - 90-150bp → cDNA read
   - If only ONE file exists → `--include-technical` was missing or data is single-end. **STOP.**

6. **Validate barcode file** with whitelist matching:
   ```bash
   BARCODE_FILE=<identified barcode file>
   head -40000 "$BARCODE_FILE" | awk 'NR%4==2 {print substr($0,1,16)}' > /tmp/probe_bc.txt
   echo "v2: $(grep -c -F -f /tmp/probe_bc.txt {WHITELIST_DIR}/737K-august-2016.txt) / 10000"
   echo "v3: $(grep -c -F -f /tmp/probe_bc.txt {WHITELIST_DIR}/3M-february-2018.txt) / 10000"
   ```
   Expect ~80% match for the correct whitelist. If both <5%, this is NOT 10x or uses a different chemistry.

7. **Record the mapping** — document which `_N.fastq` file corresponds to which read type:
   ```
   # Probe result for GSExxxxxx:
   # _1.fastq = I1 index (8bp) — DISCARD
   # _2.fastq = R1 barcode+UMI (28bp) — BARCODE
   # _3.fastq = R2 cDNA (96bp) — cDNA
   # Chemistry: 10x v3
   # Whitelist: 3M-february-2018.txt
   ```

8. **Only after probe passes**: proceed to full batch download with the confirmed parameters

### Decision Tree

```
Probe produces 1 file → FAIL: --include-technical needed, or data is single-end/bulk
Probe produces 2 files → Standard 2-read: identify barcode vs cDNA by length
Probe produces 3 files → 3-read-per-spot: identify index/barcode/cDNA by length
Barcode whitelist match <5% → FAIL: wrong chemistry or not 10x
Barcode whitelist match >50% → PASS: confirmed chemistry, proceed to batch
```

## GEO FTP Download

- Per-sample URL: `ftp.ncbi.nlm.nih.gov/geo/samples/GSMnnnNNN/GSMxxxxxxx/suppl/`
- Prefer individual GSM downloads over the series RAW tarball (tarball often larger, redundant)
- Download target: `--directory-prefix` should point to scratch: `{SCRATCH_BASE}/{project}/{accession}/geo_suppl/`
- Symlink convention for scanpy: directory per sample with `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`

## CellRanger v2 vs v3

| | v2 (legacy) | v3 |
|---|---|---|
| Gene file | `genes.tsv` (2-col) | `features.tsv.gz` (3-col) |
| Columns | gene_id, gene_name | gene_id, gene_name, feature_type |

**Gzipped v2 pitfall**: scanpy `read_10x_mtx` checks for uncompressed `genes.tsv` to detect legacy. Gzipped v2 files get misread as 3-col. Fix: custom reader or decompress. Do NOT symlink `genes.tsv.gz` as `features.tsv.gz`.

## Validation Checklist

**Pre-download:**
- [ ] Sample count matches paper's stated N
- [ ] Platform confirmed (10x Chromium, Drop-seq, Smart-seq2)
- [ ] Expected cell count from paper abstract
- [ ] Supplementary files listed on GEO page

**Post-download (matrices):**
- [ ] File sizes reasonable (~50-200MB per sample for 10x)
- [ ] Gene count ~33K (human GRCh38) or ~32K (mouse mm10)
- [ ] Barcode length 16bp (10x v2/v3)
- [ ] Matrix is sparse integer counts

**Post-download (FASTQs):**
- [ ] Read files identified by length (not assumed from numbering) — measure avg read length per file
- [ ] Barcode file validated against whitelist (>50% match rate)
- [ ] Files renamed to canonical `_1.fastq.gz` (barcode) / `_2.fastq.gz` (cDNA) per probe mapping
- [ ] If 3-read-per-spot: index read (`_1` original) deleted, barcode/cDNA correctly identified and renamed
- [ ] Spot count matches expected sequencing depth (~50-400M reads per 10x sample)
- [ ] No orphan `.sra` directories or fasterq temp dirs remaining
- [ ] Rename for CellRanger (if needed): `SRRxxxxxxx_1.fastq.gz` -> `[Sample]_S1_L001_R1_001.fastq.gz`

## Special Cases

- **Demultiplexed samples**: one GSM may contain multiple biological samples (e.g., hashtag demultiplexing). Check paper methods for sample count per GSM.
- **R object annotations**: use base R `attr()` and `slot()` to extract metadata -- no need for Seurat/iCellR package installation.

## Platform Stubs

- **Smart-seq2**: per-cell FASTQ or pre-built count matrix; no UMIs, full-length transcripts

## STAR Alignment (10x STARsolo)

### Platform Detection (do this FIRST)

```dot
digraph platform {
  rankdir=TB;
  "Determine sequencing\nplatform" [shape=diamond];
  "10x Chromium\n(STARsolo)" [shape=box, style=bold];
  "Drop-seq\n(STARsolo)" [shape=box, style=bold];
  "Bulk RNA-seq\n(STAR standard)" [shape=box, style=bold];
  "Smart-seq2\n(stub -- bulk-like alignment)" [shape=box, style=dashed];
  "Other/Unknown\n(manual specification)" [shape=box, style=dashed];

  "Determine sequencing\nplatform" -> "10x Chromium\n(STARsolo)" [label="10x library\nconstruction"];
  "Determine sequencing\nplatform" -> "Drop-seq\n(STARsolo)" [label="Drop-seq\nDGE protocol"];
  "Determine sequencing\nplatform" -> "Bulk RNA-seq\n(STAR standard)" [label="standard\nRNA-seq"];
  "Determine sequencing\nplatform" -> "Smart-seq2\n(stub -- bulk-like alignment)" [label="Smart-seq2\nfull-length"];
  "Determine sequencing\nplatform" -> "Other/Unknown\n(manual specification)" [label="unclear"];
}
```

Signals for platform: SraRunTable `LibraryStrategy`/`Library Construction` fields, GEO "Overall design" text, publication methods section. **Do not assume 10x.** If the platform cannot be determined, ask the user.

### Chemistry Detection (10x path)

Determine the 10x chemistry version through this hierarchy -- do NOT skip to auto-detect:

1. **SraRunTable metadata** -- look for chemistry version in any field (library construction, description)
2. **GEO/SRA record** -- fetch the GSE/GSM page, read library construction protocol
3. **Publication methods** -- search for "10x Chromium v2", "Single Cell 3' v3", "Chromium Next GEM", etc.
4. **Auto-detect fallback (last resort)** -- use the programmatic procedure below

### Auto-Detect Chemistry (when metadata/publication fails)

**Do NOT eyeball R1 sequences.** Human counting of bases from raw FASTQ is error-prone. Use this programmatic procedure:

**Step 1 -- Measure barcode+UMI length from polyT boundary:**

```bash
# Sample 1000 R1 reads, find polyT start position (median)
zcat *_1.fastq.gz | awk 'NR%4==2 && NR<=4000 {
  match($0, /T{10,}/);
  if (RSTART > 0) print RSTART-1
}' | sort -n | awk '{a[NR]=$1} END {print a[int(NR/2)]}'
```

- Result 26 -> v2 (16bp CB + 10bp UMI)
- Result 28 -> v3 (16bp CB + 12bp UMI)
- Other values -> unusual chemistry, investigate manually

**Step 2 -- Validate with barcode whitelist matching:**

Before committing to a whitelist, test a small sample of barcodes against BOTH v2 and v3 whitelists:

```bash
# Extract first 16bp (barcode) from 10000 R1 reads, check hit rate against each whitelist
zcat *_1.fastq.gz | awk 'NR%4==2 && NR<=40000 {print substr($0,1,16)}' > /tmp/test_barcodes.txt
echo "v2 hits: $(grep -c -F -f /tmp/test_barcodes.txt {WHITELIST_DIR}/737K-august-2016.txt)"
echo "v3 hits: $(grep -c -F -f /tmp/test_barcodes.txt {WHITELIST_DIR}/3M-february-2018.txt)"
```

The correct whitelist will have dramatically more hits (typically 80%+ vs <5%). If both are low, the data may not be 10x or may use a different chemistry (ARC, Fixed RNA, LT).

**Step 3 -- Confirm before submitting.** Report the detected chemistry and match rates to the user before generating alignment scripts. A wrong whitelist wastes hours of compute and produces silently bad results (the BAM aligns fine, but Solo.out barcodes are garbage).

### Whitelist Selection

Chemistry determines which whitelist and UMI length to use. All whitelists live in `{WHITELIST_DIR}/`.

| Chemistry | Whitelist File | Barcodes | UMI len | Notes |
|---|---|---|---|---|
| v1 | `737K-april-2014.txt` | 737K | 10 | Early 10x datasets |
| v1 (reverse complement) | `737K-april-2014_rc.txt` | 737K | 10 | Some v1 libraries |
| v2 (3' GEX) | `737K-august-2016.txt` | 737K | 10 | Most common legacy |
| v3 / v3.1 (3' GEX) | `3M-february-2018.txt` | 6.8M | 12 | Most common current |
| Multiome ARC | `737K-arc-v1.txt` | 736K | 12 | 10x Multiome |
| Fixed RNA Profiling | `737K-fixed-rna-profiling.txt` | 737K | 12 | FFPE workflows |
| LT | `9K-LT-march-2021.txt` | 18K | 12 | Low-throughput kit |

**Mismatched whitelist = silent failure.** Wrong whitelist produces near-zero "Reads With Valid Barcodes" in Summary.csv. Always confirm chemistry before aligning.

### Resource Sizing

**Compute resources are determined by inspecting the genome index, not by hardcoding.**

1. Read `genomeParameters.txt` in the genome index directory -> `genomeFileSizes` field (two numbers: genome + SA index sizes in bytes)
2. Sum them -> that is the minimum RAM STAR needs to load the index
3. RAM = max(index_size + 16GB buffer, 128GB)
4. CPUs: default 32
5. Time: default 8 hours
6. Partition: general compute (no GPU -- STAR is CPU-bound)

For reference: human hg38 index ~ 30GB, mouse mm10 ~ 28GB, axolotl ~ 256GB+. The axolotl-class genomes need 256GB+ RAM and will contend for node availability.

### STAR Binary

STAR is expected at `{TOOLS_DIR}/STAR/bin/<platform>/STAR`. The generated script must add this to PATH and verify with `command -v STAR`.

### Pre-Flight Validation (before generating scripts)

Before generating any alignment scripts, run these checks:

1. **Confirm whitelist match rate** -- even when chemistry was determined from metadata/publication, run the barcode matching test above on one sample to verify. This takes <30 seconds and prevents hours of wasted compute.
2. **Verify R1/R2 orientation** -- confirm R1 (`_1.fastq.gz`) contains short barcode+UMI reads and R2 (`_2.fastq.gz`) contains longer cDNA reads. If both are 150bp, that's fine (10x with long R1 sequencing), but the polyT boundary in R1 must be present.
3. **Check genome index accessibility** -- verify `genomeParameters.txt` is readable and the index version matches the STAR binary version.
4. **Verify module/tool versions** — `module avail sratoolkit` (or your cluster's equivalent) matches versions in download scripts.
5. **For pooled samples**: confirm number of expected genotypes and demux tool availability.
6. **For mixed BioProjects**: triage ALL runs before downloading (separate sc from bulk).
7. **After download with `--include-technical`**: ALWAYS verify read file identity by checking read lengths and content. Do NOT assume `_1`=R1 and `_2`=R2 — for 3-read-per-spot data, numbering follows SRA schema position, not 10x convention. Check with: `zcat *_1.fastq.gz | awk 'NR%4==2 && NR<=400 {print length($0)}' | sort | uniq -c`

### Script Generation (10x STARsolo)

Generate one self-contained sbatch script per sample. SLURM partitions are site-specific — adjust for your scheduler. The script must:

1. Set `#SBATCH` headers with computed resources (CPUs, RAM, time, log dirs)
2. Add STAR to PATH and verify
3. Run STAR with these parameters:

```bash
STAR \
  --genomeDir "${GENOME_DIR}" \
  --runThreadN "${SLURM_CPUS_PER_TASK:-32}" \
  --readFilesIn "${R2_FASTQ}" "${R1_FASTQ}" \
  --outFileNamePrefix "{SCRATCH_BASE}/{project}/{accession}/alignment/${SAMPLE}/" \
  --outSAMtype BAM SortedByCoordinate \
  --twopassMode Basic \
  --readFilesCommand zcat \
  --outSAMattributes NH HI nM AS CR UR CB UB GX GN sM sS sQ \
  --soloType CB_UMI_Simple \
  --soloMultiMappers Uniform \
  --soloCBwhitelist "${WHITELIST}" \
  --soloUMIlen ${UMI_LEN} \
  --soloFeatures Gene Velocyto \
  --soloBarcodeReadLength 0
```

**Critical read order:** `--readFilesIn` takes cDNA read (R2, `_2.fastq.gz`) FIRST, then barcode read (R1, `_1.fastq.gz`) SECOND. Swapping them produces near-zero alignment. This is the most common STARsolo user error.

**Note on 3-read-per-spot data:** The `_1`/`_2` convention above assumes standard 2-read download. If `--include-technical` was used (required for 3-read-per-spot SRA data), file numbers may be shifted (e.g., `_1`=index, `_2`=barcode, `_3`=cDNA). Always verify read identity by length before generating alignment scripts. See "3-Read-Per-Spot 10x Data" section below.

4. After STAR completes, index the BAM (load samtools via your cluster's module system, or use a conda env):

```bash
samtools index -@ 8 "${OUTPUT_DIR}/${SAMPLE}/Aligned.sortedByCoord.out.bam"
```

## Bulk RNA-seq Alignment

### STAR Standard Mode Parameters

Bulk RNA-seq uses STAR in standard (non-solo) mode:

```bash
STAR --genomeDir ${GENOME} --runThreadN ${CPUS} \
  --readFilesIn ${R1} ${R2} \
  --outSAMtype BAM SortedByCoordinate \
  --twopassMode Basic --readFilesCommand zcat \
  --quantMode GeneCounts \
  --outSAMattributes NH HI nM AS
```

**Note the read order difference:** Bulk uses `R1 R2` (standard forward-reverse), STARsolo uses `R2 R1` (cDNA first, barcode second). Mixing these up is a common error when switching between pipelines.

### Resource Scaling by Read Length

Short reads produce disproportionately more secondary alignments, causing BAM coordinate sorting to bottleneck on memory and time (see `case_studies.md` for a worked example).

| AvgSpotLen | Wall Time | RAM | CPUs | Notes |
|---|---|---|---|---|
| <= 150bp | `--time=08:00:00` | `--mem=128G` | 16 | Short reads cause BAM sorting bottleneck |
| > 150bp | `--time=04:00:00` | `--mem=64G` | 16 | Standard |

Always 16 CPUs for bulk (vs 32 for scRNA-seq).

### Output Validation

- Check `ReadsPerGene.out.tab` exists and has expected gene count (~33K human, ~32K mouse)
- `ReadsPerGene.out.tab` has 4 columns: gene_id, unstranded, sense, antisense. Use column 2 (unstranded) for most library preps; use column 3 or 4 if library is stranded.

### Post-Alignment

```bash
samtools index -@ 4 Aligned.sortedByCoord.out.bam
```

## Drop-seq Alignment (STARsolo)

### Key Differences from 10x

Drop-seq uses custom bead barcodes (no fixed whitelist). R1 = 20bp (12bp barcode + 8bp UMI), R2 = cDNA. The barcode set is not pre-defined like 10x, so whitelist handling differs substantially.

### Chemistry Auto-Detect for Drop-seq

R1 should show 12bp barcode + 8bp UMI = 20bp total before polyT. Verify with:

```bash
zcat *_1.fastq.gz | awk 'NR%4==2 && NR<=4000 {print length($0)}' | sort | uniq -c
```

Should show consistent 20bp R1. If R1 is longer, it may be padded or a different protocol variant.

### STARsolo Drop-seq Parameters

```bash
STAR --soloType CB_UMI_Simple \
  --readFilesIn ${R2} ${R1} \
  --soloCBstart 1 --soloCBlen 12 --soloUMIstart 13 --soloUMIlen 8 \
  --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
  --soloCellFilter EmptyDrops_CR \
  --soloFeatures Gene Velocyto \
  --outSAMtype BAM SortedByCoordinate \
  --outSAMattributes NH HI nM AS CR UR CB UB GX GN sM sS sQ \
  --twopassMode Basic
```

### Whitelist Handling

No fixed whitelist -- use `--soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts` for whitelist-free mode, OR pre-generate a whitelist from top N barcodes by read count:

```bash
# Pre-generate whitelist from top barcodes
zcat *_1.fastq.gz | awk 'NR%4==2 {print substr($0,1,12)}' | sort | uniq -c | sort -rn | head -50000 | awk '{print $2}' > dropseq_whitelist.txt
```

Then pass `--soloCBwhitelist dropseq_whitelist.txt` instead of relying on whitelist-free mode.

### DGE Validation Note

DGE (Digital Gene Expression) matrices from GEO can be used as a validation reference but are NOT sufficient for full re-analysis requiring BAMs -- you need the BAM/Solo.out for consensus reconstruction, velocity, etc.

### Drop-seq Alignment Dispatch (Worked Example)

**Pre-alignment chemistry confirmation** (REQUIRED before alignment dispatch):
1. Download at least one FASTQ pair
2. Run polyT boundary detection on R1 → expect median 20
3. If confirmed, generate whitelist from top 50K barcodes by read count
4. Proceed with STARsolo Drop-seq parameters

**Whitelist generation** (run BEFORE alignment, needs all R1 FASTQs):
```bash
zcat *_1.fastq.gz | awk 'NR%4==2 {print substr($0,1,12)}' | sort | uniq -c | sort -rn | head -50000 | awk '{print $2}' > dropseq_whitelist.txt
```

**Alignment script template** (`align_dropseq.sh`) — partition name is site-specific:
```bash
#!/bin/bash
#SBATCH --job-name=star_dropseq
#SBATCH --partition=<your_partition>
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --output=star_dropseq_%j.out

STAR={TOOLS_DIR}/STAR/bin/Linux_x86_64/STAR
GENOME={GENOME_DIR}
WHITELIST=/path/to/dropseq_whitelist.txt
R1=$1  # barcode+UMI read
R2=$2  # cDNA read
OUTDIR=$3

$STAR --soloType CB_UMI_Simple \
  --readFilesIn ${R2} ${R1} \
  --readFilesCommand zcat \
  --soloCBstart 1 --soloCBlen 12 --soloUMIstart 13 --soloUMIlen 8 \
  --soloCBwhitelist ${WHITELIST} \
  --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
  --soloCellFilter EmptyDrops_CR \
  --soloFeatures Gene Velocyto \
  --genomeDir ${GENOME} \
  --outSAMtype BAM SortedByCoordinate \
  --outSAMattributes NH HI nM AS CR UR CB UB GX GN sS sQ sM \
  --runThreadN 32 \
  --outFileNamePrefix ${OUTDIR}/
```

**Key differences from 10x dispatch**:
- No fixed whitelist file — generate per-experiment from R1 barcodes
- soloCBlen=12 + soloUMIlen=8 (not 16+10 for v2 or 16+12 for v3)
- Must specify soloCBstart=1, soloUMIstart=13 explicitly
- Use 1MM_multi_Nbase_pseudocounts for whitelist matching (more permissive for synthetic barcodes)
- NextSeq 500 is common platform for Drop-seq (shorter reads than NovaSeq)

## 3-Read-Per-Spot 10x Data

Some 10x datasets in SRA store 3 reads per spot instead of 2: an I1 index read (typically 8bp), R1 barcode+UMI (28bp for v3), and R2 cDNA (variable, often 91-98bp). SRA classifies I1 and R1 as "technical reads," which causes standard download approaches to fail.

### How to Detect

- **AvgSpotLen** in SRA Run Browser = sum of all read components (e.g., 8+28+96=132 for 3-read v3 data). Standard 2-read 10x has AvgSpotLen ~119-126 (28+91-98).
- **LibraryLayout** in SraRunTable may show "SINGLE" despite paired-end sequencing (because SRA counts only the "biological" R2 read).
- If AvgSpotLen doesn't match expected 2-read sum, suspect 3-read data.

### Download

Standard `fasterq-dump --split-3` or `--split-files` **silently drops** the barcode read (classified as "technical"). You MUST use:

```bash
fasterq-dump --split-files --include-technical --threads 8 \
    --temp "${TMPDIR}" --outdir "${OUTDIR}" "${SRA_FILE}"
```

**This is now the default for ALL fasterq-dump calls**, not just 3-read data. For standard 2-read data, `--include-technical` produces identical output to `--split-files` alone. For 3-read data, it prevents the silent barcode-dropping failure. There is no downside to always including it.

Note: `--split-3 --include-technical` triggers a warning and silently falls back to `--split-files` behavior. Prefer `--split-files --include-technical` to avoid the warning.

### Read Identification

The 3 output files are numbered by SRA schema position, NOT by 10x convention:
- `_1.fastq` = I1 (index, typically 8bp)
- `_2.fastq` = R1 (barcode+UMI, typically 28bp)
- `_3.fastq` = R2 (cDNA, typically 91-98bp)

**ALWAYS verify by checking read lengths:**

```bash
for f in ${SRR}_*.fastq.gz; do
  echo "$f: $(zcat $f | awk 'NR%4==2 && NR<=400 {print length($0)}' | sort | uniq -c)"
done
```

Then confirm barcode file identity with whitelist matching:

```bash
# Should show ~70-80% match for the correct barcode file
zcat ${SRR}_2.fastq.gz | awk 'NR%4==2 && NR<=40000 {print substr($0,1,16)}' | \
  grep -F -f /path/to/whitelist.txt | wc -l
```

### Alignment

Use the verified cDNA and barcode files — do NOT default to `_1`/`_2`:

```bash
--readFilesIn "${SRR}_3.fastq.gz" "${SRR}_2.fastq.gz"  # cDNA first, barcode second
```

The I1 index file (`_1`) is not needed for alignment and can be ignored.

## Pooled / Multiplexed Samples (SNP Demultiplexing)

### When Needed

Multiple cell lines or donors pooled in one 10x run. Common in drug screen designs (e.g., cell line pools). The alignment step is standard; demultiplexing happens post-alignment on the BAM.

### Tools

- **cellSNP-lite + vireo** (preferred, conda-installable): genotype-free demultiplexing, works without reference VCFs
- **souporcell**: genotype-free, Rust-based, fast but requires compilation
- **demuxlet**: requires known genotype VCFs, most accurate when available

### Workflow

1. Align normally with STARsolo (produces BAM with cell barcode tags)
2. Run demux tool on BAM -> per-barcode identity assignment
3. Filter barcodes by assignment confidence (typically doublet probability < 0.1)
4. Split AnnData by assigned identity for per-line downstream analysis

### Validation

- Check marker genes per cluster -- assigned identities should correlate with known cell line markers
- Cross-reference expected cell line composition from the experimental design
- Verify doublet rate is reasonable (typically 5-15% for 10x)

### Known Genotype Shortcut

If cell lines have CCLE genotype data, use demuxlet with known VCFs (faster, more accurate than genotype-free methods). Download CCLE VCFs from DepMap portal.

## Job Dispatch

- Submit each script via `sbatch`, capture job ID from stdout
- Write a tracking file (`alignment_jobs.json`) to `{PROJECT_DIR}/data/tracking/` with:
  - Job IDs, sample accessions, expected output paths (pointing to scratch locations), submission timestamps
  - Script paths for reference
- **Do NOT poll in a blocking loop.** The session can end after submission.
- **Job patience:** NEVER cancel or consider a job failed if it has been PENDING for less than 90 minutes. Cluster queue times regularly exceed 60 minutes.
- To check status later: `sacct -j <job_id> --format=JobID,State,Elapsed,ExitCode --noheader`

### Returning to Check Jobs

When resuming a session where alignment was dispatched:

1. Look for `alignment_jobs.json` in the project data directory
2. Check each job's status via `sacct`
3. For COMPLETED jobs -> run post-alignment validation
4. For RUNNING jobs -> report status, do not interrupt
5. For FAILED jobs -> check error logs, diagnose, optionally resubmit

### Post-Alignment Validation

**Output file checks (10x STARsolo):**
- [ ] `Aligned.sortedByCoord.out.bam` exists and size > 1GB (typical for 10x)
- [ ] `Aligned.sortedByCoord.out.bam.bai` exists (BAM index)
- [ ] `Solo.out/Gene/filtered/barcodes.tsv` -- cell count reasonable
- [ ] `Solo.out/Gene/filtered/features.tsv` -- gene count ~33K (human) or ~32K (mouse)
- [ ] `Solo.out/Gene/filtered/matrix.mtx` exists
- [ ] `Solo.out/Velocyto/filtered/spliced.mtx` exists
- [ ] `Solo.out/Velocyto/filtered/unspliced.mtx` exists
- [ ] `Solo.out/Velocyto/filtered/ambiguous.mtx` exists

**Quality checks (from `Solo.out/Gene/Summary.csv`):**
- [ ] "Reads With Valid Barcodes" > 50% (if < 50%, likely wrong whitelist/chemistry)
- [ ] "Sequencing Saturation" -- note for downstream reference
- [ ] "Reads Mapped to Genome: Unique" -- reasonable mapping rate for species

**Output file checks (bulk RNA-seq):**
- [ ] `Aligned.sortedByCoord.out.bam` exists
- [ ] `Aligned.sortedByCoord.out.bam.bai` exists (BAM index)
- [ ] `ReadsPerGene.out.tab` exists and has expected gene count
- [ ] `Log.final.out` shows reasonable mapping rate (>70% uniquely mapped for clean data)

### Cleanup (Scratch Lifecycle)

Scratch deletion happens in stages, NOT all at once:

**Stage 1 -- After FASTQ extraction (if using SRA path):**
- [ ] Delete `.sra` files (FASTQ extraction is complete)

**Stage 2 -- After alignment validation:**
- [ ] Load Solo.out matrices into AnnData (use your own loader; adapt to your pipeline module)
- [ ] Save unintegrated h5ad to `{PROJECT_DIR}/data/processed/`
- [ ] Validate: load the saved h5ad, check cell counts match Solo.out Summary.csv, check gene counts

**Stage 3 -- After downstream validation pass:**
- [ ] Load processed h5ad from the project directory
- [ ] Spot-check: expected number of cells, genes, metadata columns present
- [ ] If h5ad is usable: delete alignment directory from scratch (BAMs, Solo.out)
- [ ] If keeping FASTQs for re-alignment: note in tracking file; otherwise delete fastqs/

**Stage 4 -- After project no longer needs raw data:**
- [ ] Delete remaining scratch directory for this accession
- [ ] Update tracking file to note cleanup complete

**Never delete scratch data if:**
- Any alignment job is still RUNNING or PENDING
- h5ad has not been saved to the project directory yet
- No downstream validation has been performed

## Downstream scVI Requirements

Alignment and data retrieval outputs must satisfy these for downstream scVI integration:

- **Batch column**: Preserve whatever column you use as `batch_key` in `scvi.model.SCVI.setup_anndata()` (we use `"Experiment"` by convention — adapt to your metadata schema). This is the primary batch correction variable — must be passed as `batch_key`, NOT as `categorical_covariate_keys`.
- **Raw integer counts**: scVI requires raw counts in `.X`. Do not normalize before passing to scVI. Store raw counts in `.layers["counts"]` if normalization is needed for visualization.
- **QC metadata columns**: Compute and retain `pct_counts_mt`, `pct_counts_ribo`, `log1p_n_genes_by_counts`, `pct_counts_hb` for use as `continuous_covariate_keys`.

## Pre-Flight Checklist (All Platforms)

Before generating any alignment or download scripts:

- [ ] **Probe sample completed**: one representative SRR downloaded, read structure verified, chemistry confirmed (see "SRA Data Exploration Phase")
- [ ] **AvgSpotLen checked**: matches expected read count (2-read vs 3-read-per-spot)
- [ ] **Barcode whitelist validated**: >50% match rate on probe sample
- [ ] **Read-to-file mapping documented**: which `_N.fastq` = barcode vs cDNA
- [ ] Confirm whitelist match rate (10x) or R1 length (Drop-seq)
- [ ] Verify R1/R2 orientation
- [ ] Check genome index accessibility
- [ ] Verify module/tool versions match those hardcoded in download scripts
- [ ] For bulk alignment: check AvgSpotLen and set wall time accordingly (<=150bp -> 8hr)
- [ ] For pooled samples: confirm number of expected genotypes and demux tool availability
- [ ] For mixed BioProjects: triage ALL runs before downloading (separate sc from bulk)
- [ ] **Split-SRR check**: query runinfo, verify `LibraryLayout` matches expected (PAIRED for 10x). If SINGLE for known paired-end data, check for multiple SRRs per sample (see "Split-SRR Detection" section)

## Case Studies

See the sibling file `case_studies.md` for worked failure-mode examples (3-read-per-spot cascades, barcode-omission from SRA, whitelist misidentification, BAM-sorting timeouts, etc.). Each case leads with the lesson and is cross-referenced from the relevant section above.

## Cross-Project Data Sharing

When data is shared across projects, use symlinks not copies to avoid data duplication. Scratch FASTQs and alignment outputs can be symlinked from multiple project trees to a single physical location.
