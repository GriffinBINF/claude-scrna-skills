# Case Studies: Sequencing Data Retrieval Failure Modes

Worked examples from real public datasets. Each case leads with the lesson; the narrative follows. GSE/SRR accessions are preserved because they are public and reproducible. These cases are cross-referenced from `SKILL.md`.

---

## Case: GSE156246 — SRA metadata mislabels most runs as scRNA-seq

**Lesson:** `LibraryStrategy="RNA-Seq"` is not a scRNA-seq signal. Triage with `DATASTORE filetype` and GSM count against the paper before any download. GEO count matrices can be ~1000x smaller than FASTQs when only counts are needed.

39 SRA runs labeled "RNA-Seq" in this breast cancer BioProject — 32 were actually bulk. Downloaded 275GB before catching it. Fix: `DATASTORE filetype` triage (`TenX` present vs. absent) plus a cross-check against GSM count gave the right scRNA-seq subset; for downstream counts-only work, the GEO matrices (~300MB) were sufficient.

---

## Case: GSE134836 — high AvgSpotLen despite valid 10x

**Lesson:** Metadata signals produce false positives on both sides. High AvgSpotLen (~300bp) does NOT rule out 10x — some facilities sequence full 150+150bp reads on 10x libraries. The R1 peek (barcode+UMI+polyT pattern) is the only definitive test.

No "TenX" in DATASTORE, AvgSpotLen=300bp — metadata flagged as bulk. But the library was actually valid 10x v3 sequenced deeply (150+150bp). The R1 read-peek showing `~28bp of barcode+UMI followed by a polyT run` confirmed scRNA-seq.

---

## Case: GSE134836 — whitelist misidentification by eyeballing

**Lesson:** NEVER eyeball R1 sequences to determine chemistry. Always use the programmatic polyT-boundary auto-detect and validate with whitelist matching before submitting alignment jobs. A wrong whitelist produces `Reads With Valid Barcodes ≈ 1-2%` while the BAM still looks fine — a silent failure.

Neither GEO, SRA metadata, nor the PubMed abstract specified chemistry version. A first attempt miscounted the polyT boundary as position 27 (v2) instead of position 29 (v3). The first alignment produced `Reads With Valid Barcodes = 1.6%` — classic wrong-whitelist signal. Programmatic awk-based polyT boundary detection correctly identified 28bp barcode+UMI = v3.

---

## Case: BAM sorting timeout on short-read bulk (SRR17867676/77)

**Lesson:** Scale wall time and RAM *inversely* with read length for bulk RNA-seq. `AvgSpotLen <= 150` → 8hr / 128GB. Short reads produce disproportionately more secondary alignments, and BAM coordinate sorting becomes the bottleneck.

A 4hr wall time was insufficient for `AvgSpotLen=124` bulk data with 16 CPU / 64GB. STAR 2nd-pass mapping speed collapsed from 407 M/hr → 2.6 M/hr during coordinate sorting. Larger samples (`AvgSpotLen=202`) on the same pipeline completed faster — because they produced fewer secondary alignments.

---

## Case: Module-version drift in download scripts

**Lesson:** Always check `module avail <tool>` before hardcoding a version in scripts. Add to the pre-flight checklist whenever switching clusters or revisiting an old script.

A download script hardcoded `module load sratoolkit/3.1.1`, which didn't exist on the cluster. The job failed in 3 seconds with exit code 1 — easy to miss in a batch of successful-looking submissions.

---

## Case: SRR14810497-99 — 3-read-per-spot full failure cascade

**Lesson:** For 3-read-per-spot SRA data:
1. MUST use `--include-technical` (with `--split-files`, not `--split-3`);
2. MUST verify read identity by length + whitelist matching after download — file numbering does NOT follow 10x convention;
3. `--split-3` alone silently drops barcode reads classified as "technical";
4. STARsolo with `--soloBarcodeReadLength 0` silently accepts an 8bp "barcode" and exits 0 with zero cells.

This dataset stores 3 reads per spot (I1 index 8bp + R1 barcode+UMI 28bp + R2 cDNA 96bp). SRA classifies I1 and R1 as "technical reads."

- **Attempts 1–2:** `fasterq-dump --split-3` without `--include-technical` → dropped 186M/280M reads as "technical," writing only cDNA to a single file. Compression failed on missing `_1.fastq`/`_2.fastq`.
- **Attempt 3:** `--split-3 --include-technical` → fasterq-dump warned "split-3-mode cannot be combined with include-technical" and silently switched to `--split-files`. Now all 3 files were written but numbering followed SRA schema position: `_1`=I1 (8bp), `_2`=R1 (28bp barcode+UMI), `_3`=R2 (96bp cDNA). NOT the standard `_1`=R1, `_2`=R2 convention.
- **Alignment failure:** Scripts assumed `_1`=barcode, `_2`=cDNA → passed 8bp index as "barcode" and 28bp barcode as "cDNA". STAR tried to extract 16bp CB + 12bp UMI from 8bp reads → zero valid barcodes. `--soloBarcodeReadLength 0` silently allowed this. Solo counting completed in 2 seconds (vs minutes for real data). STAR exited 0 despite zero cells.
- **Fix:** Verified read identity by length + whitelist matching (80% match on `_2` non-N reads). Corrected to `--readFilesIn _3.fastq.gz _2.fastq.gz`.
- **Detection rule:** `AvgSpotLen` = sum of 3 components (e.g., 8+28+96=132) signals 3-read data.

---

## Case: GSE165901 — repeat of the 3-read-per-spot failure

**Lesson:** Exact repetition of the previous failure pattern is what motivated the mandatory probe phase in this skill. After this case, ALL `fasterq-dump` calls default to `--include-technical --split-files`, and download scripts identify reads by length rather than assuming file numbering.

3-read-per-spot 10x data (axolotl/xenopus regeneration). `fasterq-dump --split-3` without `--include-technical` dropped barcode reads, producing single unsplit files. A download script that assumed `_1.fastq`/`_2.fastq` output → pigz on non-existent files → `set -euo pipefail` killed the script after the first sample. 253 GB of useless cDNA-only data ended up on scratch.

---

## Case: GSE165901 — barcode reads never uploaded to SRA (second root cause)

**Lesson:** When `fasterq-dump` produces single files despite `PAIRED` metadata, check `reads read` vs `2 * spots`. If `reads == spots`, barcode reads were never uploaded to the archive — no SRA-side fix is possible. Fall back through ENA FASTQs → ENA BAMs + `bamtofastq` → GEO count matrices.

On re-investigation, the true root cause for this dataset was not `--include-technical` and not split-SRRs. The submitter simply did not upload barcode reads to SRA — only cDNA reads were stored. SRA metadata says `PAIRED` but fasterq-dump produces 1 read per spot (`reads=spots`, not `2*spots`). ENA also has only single FASTQ files. ENA has submitted BAMs for 11/17 runs (CellRanger output with `CB:Z` tags). GEO has a RAW.tar (1.8 GB) with processed count matrices.

- If velocity isn't needed → use GEO matrices.
- If velocity is needed → extract FASTQs from the ENA BAMs with `bamtofastq` and re-align with STARsolo.

---

## Case: GSE195467 (somitogenesis) — same barcode-omission issue

**Lesson:** Once you've seen the barcode-omission pattern once, screen new datasets for it early: `reads == spots` despite `PAIRED`, single-file fasterq output, AvgSpotLen = single read length.

Same root cause as the previous case: barcode reads not in SRA, fasterq-dump produces single 90bp files. ENA has NO FASTQs but has submitted BAMs for all 9 runs. Fix: download BAMs from ENA → extract with `bamtofastq` → re-align with STARsolo. Fallback: GEO RAW.tar (331.7 MB) but no velocity.

---

## Case: Drop-seq whitelist mis-assumption

**Lesson:** Drop-seq barcodes are NOT in the CellRanger whitelist directories — those are 10x-only. For Drop-seq, always generate a per-experiment whitelist from R1 barcode frequencies (or use `--soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts`). Don't attempt to map Drop-seq barcodes against a 10x whitelist — you'll get ~0% match and conclude the data is broken when it isn't.
