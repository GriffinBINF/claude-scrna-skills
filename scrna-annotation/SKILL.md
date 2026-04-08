---
name: scrna-annotation
description: Use when performing hierarchical cell type annotation on scRNA-seq data, when examining DE genes for cluster identity, when subsetting and re-integrating cell populations with scVI, when building annotation dicts mapping Leiden clusters to cell types, or when working on Level 1, Level 2, or Level 3 annotations
---

# Hierarchical scRNA-seq Cell Type Annotation

## About This Skill

This skill assumes you have a helper Python module with functions like `subset_and_integrate`, `apply_annotation`, `transfer_labels`, `dispatch_subset_integrate`, `analyze_cluster`, `query_genes`, and an ortholog-mapping loader. In the original codebase these live in a local `pipeline/` package; you will need to either build equivalents or inline the logic into your own scripts. All code blocks in this document are illustrative — adapt imports and function calls to your own pipeline module. The scientific workflow (dual evidence, hierarchical subsetting, fragmentation diagnosis, stability scan, coherence pass) is the reusable core.

## Configuration

Set these placeholders for your environment:

| Placeholder | Meaning |
|---|---|
| `{ORTHOMAP_DIR}` | Directory containing cross-species ortholog mapping JSONs |
| `{PROJECT_DIR}` | Your project root; results land in `{PROJECT_DIR}/results/annotations_v2/...` |
| `{CONDA_ENVS}` | Root of your conda envs directory |

Additional per-project settings:

- **Batch column**: set `batch_key` to whatever column in `.obs` identifies your sequencing batches (e.g., `"Experiment"`, `"Sample"`, `"Donor"`). Adapt to your metadata schema.
- **SLURM partitions** for GPU dispatch are site-specific — adjust for your scheduler.
- **Module loads** (samtools, sratoolkit, etc.) use your cluster's module system.

## 1. Overview

Three-level hierarchical annotation: broad types (L1) -> subtypes (L2) -> fine subtypes (L3). Claude proposes annotations; user approves. This is a scientific collaboration, not rubber-stamping.

```dot
digraph workflow {
  rankdir=TB;
  node [shape=box];

  "Have integrated.h5ad?" [shape=diamond];
  "Run preprocessing pipeline\n(Steps 00-02)" [style=dashed];
  "Which level?" [shape=diamond];

  "L1: Annotate existing\nclusters (CPU only)" [shape=box];
  "L2: Subset by L1 type\nre-integrate (GPU)\ncluster + DE" [shape=box];
  "L3: Subset by L2 type\nre-integrate (GPU)\ncluster + DE" [shape=box];
  "Stability scan\n(automated)" [shape=box, style=filled, fillcolor="#E8F5E9"];
  "Annotate subtypes\n(human-in-loop)" [shape=box];
  "Coherence pass\n+ transfer labels" [shape=box];
  "Final assembly\n+ subset splitting" [shape=box];

  "Have integrated.h5ad?" -> "Run preprocessing pipeline\n(Steps 00-02)" [label="no"];
  "Run preprocessing pipeline\n(Steps 00-02)" -> "Which level?" [label="done"];
  "Have integrated.h5ad?" -> "Which level?" [label="yes"];

  "Which level?" -> "L1: Annotate existing\nclusters (CPU only)" [label="L1"];
  "Which level?" -> "L2: Subset by L1 type\nre-integrate (GPU)\ncluster + DE" [label="L2"];
  "Which level?" -> "L3: Subset by L2 type\nre-integrate (GPU)\ncluster + DE" [label="L3"];

  "L1: Annotate existing\nclusters (CPU only)" -> "Coherence pass\n+ transfer labels";
  "L2: Subset by L1 type\nre-integrate (GPU)\ncluster + DE" -> "Stability scan\n(automated)";
  "L3: Subset by L2 type\nre-integrate (GPU)\ncluster + DE" -> "Stability scan\n(automated)";
  "Stability scan\n(automated)" -> "Annotate subtypes\n(human-in-loop)";
  "Annotate subtypes\n(human-in-loop)" -> "Coherence pass\n+ transfer labels";

  "Coherence pass\n+ transfer labels" -> "Which level?" [label="next level"];
  "Coherence pass\n+ transfer labels" -> "Final assembly\n+ subset splitting" [label="all done"];
}
```

### Helper Module Functions Assumed

The code examples below call into a helper module (shown as `pipeline.*`). Adapt these names to your own module layout. The assumed signatures:

| Function | Purpose |
|------|-----------|
| `subset_and_integrate()` | Subset an AnnData by parent label, re-integrate with scVI on CPU/local |
| `dispatch_subset_integrate()` | Same, dispatched to GPU via sbatch |
| `apply_annotation()` | Map cluster dict → cell type column and persist outputs |
| `transfer_labels()` | Copy labels from a sub-AnnData back to the full AnnData |
| `analyze_cluster()` | Cluster DE + marker + gene query helper |
| `query_genes()` | Rank clusters by expression of a gene list (with ortholog mapping) |
| `annotate_from_dict()` | Apply a {cluster: label} dict to `.obs` |
| `load_mapping()` / `build_mapping_from_orthofinder()` | Ortholog mapping utilities |

---

## 2. Species Configuration

Mouse and human are canonical. For non-model organisms, see the Appendix.

| Setting | Mouse | Human | New Species |
|---------|-------|-------|-------------|
| `batch_key` | `"Experiment"` (adapt to your schema) | `"Experiment"` | Check metadata |
| `organism_name` | `"MusMusculus"` | `"HomoSapiens"` | OrthoFinder name |
| Gene nomenclature | Mouse case (`Ctsk`, `Acp5`) | Upper case (`CTSK`) | Varies |
| Ortholog mapping | N/A (human markers → mouse by case) | N/A | Build via OrthoFinder |
| `n_neighbors` | 15–30 default; for datasets with batch imbalance >10× consider k≥50 (see fragmentation section) | 15–30 | 15–30 |

For non-mouse/human species, place ortholog mapping JSONs in `{ORTHOMAP_DIR}/` (e.g. `human_to_<species>.json`). Query canonical human marker genes and map through the JSON to the target species' gene IDs.

For mouse: human markers map to mouse orthologs by case convention (e.g., human `CTSK` → mouse `Ctsk`). Verify exceptions case by case.

---

## 2b. Troubleshooting Pathological Clustering (Fragmentation)

### Symptom Recognition

Fragmentation presents as an absurd number of clusters at standard parameters:
- >100 clusters at k=15-50 with resolution=1.0
- Needing resolution <0.1 (e.g., 0.01-0.02) to get reasonable cluster counts
- Most clusters are tiny (<10 cells) and single-batch
- PCA embedding shows the same fragmentation pattern (not scVI-specific)

### Root Cause: Batch Size Imbalance

The underlying problem is extreme batch size imbalance causing small batches to form isolated kNN islands.

**Diagnosis checklist:**
1. Calculate max/min batch size ratio: `adata.obs[batch_key].value_counts().max() / adata.obs[batch_key].value_counts().min()`
2. Calculate coefficient of variation across batches
3. Compare to a balanced reference (a well-balanced dataset with ~2× ratio should show zero fragmentation even at k=15)
4. Check whether small batches form isolated kNN neighborhoods — if a batch has fewer cells than k, its cells cannot connect to other batches

**Evidence example:** a dataset with 25.6× batch imbalance at L2 (Mesenchymal partition) produced 1,133 clusters at k=50 / res=1.0. A balanced dataset with ~1.8× imbalance showed zero fragmentation at the same parameters.

### Solution: Increase n_neighbors (when fragmentation is diagnosed)

**Default k = 15-30** for most datasets. Only increase when fragmentation is diagnosed (batch imbalance confirmed).

When fragmentation occurs, increase k until the kNN graph bridges all batches:

- Rule of thumb: if `max_batch / min_batch > 10×`, consider increasing k. Start at 50, go higher only if fragmentation persists.
- In one documented case, k=200 resolved a 1,133-cluster fragmentation down to 27 clean clusters on a Mesenchymal partition with 25.6× batch imbalance. Treat that as an upper bound, not a default.
- For datasets without severe batch imbalance, standard k=15-30 works fine.

### What Does NOT Help

- **Reducing n_latent**: n_latent=60 works fine on balanced data. The latent space is not the problem.
- **Reducing Leiden resolution**: Forces absurd res=0.01-0.02, which hides real biological structure. You want resolution in 0.3-2.0.
- **Switching embedding**: PCA fragments identically to scVI — the problem is in the kNN graph, not the embedding.
- **Batch correction strength**: scVI already handles batch correction in the latent space. The issue is downstream in neighbor graph construction.

### Sanity Checks for Healthy Clustering

After adjusting k, verify:
- No single cluster contains >50% of cells
- Total clusters ≤ n_cells / 50
- Leiden resolution is in the 0.3-2.0 range (not forced below 0.1)
- Median cluster size >50 cells
- Clusters are not single-batch (unless biologically expected)

---

## 3. The Annotation Loop

### Per-Level Checklist

#### Step 1: Load or Subset + Re-integrate

**Level 1 (CPU only):** Load the existing `integrated.h5ad`. Clusters are already computed.

```python
# Adapt imports to your pipeline module
import scanpy as sc
adata = sc.read_h5ad("{PROJECT_DIR}/results/preprocessing_v2/integrated.h5ad")
print(f"{adata.n_obs} cells, {adata.obs['leiden'].nunique()} clusters")
```

**Level 2+ (GPU):** Subset by parent annotation, re-integrate with scVI.

> **MANDATORY: Filter Low Quality cells before reintegration**
>
> Before subsetting for any L2+ integration, ALWAYS filter out cells labeled "Low Quality" from the parent level's annotations. Low Quality cells contaminate the new embedding and waste compute on cells that will be discarded. This applies at every level transition:
> - L1 → L2: Filter L1 Low Quality (if any)
> - L2 → L3: Filter L2 Low Quality
> - L2 → L2.5: Filter L2 Low Quality
> - L2.5 → L3: Filter L2.5/reconciled Low Quality
>
> Implementation: use explicit KEEP or EXCLUDE label lists, never assume LQ was already removed.

```python
# Adapt imports to your pipeline module
from pipeline.gpu import dispatch_subset_integrate
from pipeline.config import ProjectConfig

# HPO decision: >10k cells -> run HPO; <=10k -> reuse parent params
n_cells = adata_full.obs[adata_full.obs["l1_cell_type"].isin(["Immune"])].shape[0]
run_hpo = n_cells > 10_000

adata_sub, model = dispatch_subset_integrate(
    adata_full, config,
    parent_col="l1_cell_type",
    parent_values=["Immune"],
    leiden_res=1.0,
    n_neighbors=config.n_neighbors,
    scvi_params=None if run_hpo else parent_scvi_params,  # reuse if small
    run_hpo=run_hpo,
)
```

For local (non-GPU) runs on small subsets:
```python
# Adapt imports to your pipeline module
from pipeline.annotation import subset_and_integrate

adata_sub, model = subset_and_integrate(
    adata_full, config,
    parent_col="l1_cell_type",
    parent_values=["Immune"],
    leiden_res=1.0,
    n_neighbors=config.n_neighbors,
    scvi_params=parent_scvi_params,
    run_hpo=False,
)
```

> **Note (L2/L3 only):** After ALL partitions complete initial integration and DE computation, the Partition Stability Scan (Step 3½) runs as a global preprocessing step before any annotation begins. See Step 3½ for details.

#### Step 2: Verify Clustering

Target: 20-30 Leiden clusters. Adjust `leiden_res` if needed.

```python
n_clusters = adata.obs["leiden"].nunique()
print(f"{n_clusters} clusters")
# If too few (<15): increase leiden_res (try 1.5, 2.0)
# If too many (>40): decrease leiden_res (try 0.5, 0.3)
```

#### Step 3: Run DE Genes

```python
sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon", use_raw=False)
```

#### Step 3½: Partition Stability Scan (Automated, L2/L3 Only)

This step runs automatically after ALL partitions complete initial integration + DE — before any annotation begins. It scans all clusters across all partitions in one pass, detects clusters whose DE signature matches a foreign lineage, repartitions cells, and re-dispatches GPU integration.

**Skip this step at L1** (no parent partitions to check against).

**You'll need to implement:**

1. **A scan script** that iterates all clusters across all partitions. For each cluster, read the top 20 DE genes, filter out MT/ribo/stress/predicted genes, and count matches against the expanded lineage marker sets (Section 8b). Write results (mispartitioned / ambiguous / clean / low_quality classifications) to a JSON file such as `stability_scan_results.json`.

2. **A repartitioning script** that reads the scan results, extracts barcodes for clusters flagged as mispartitioned, and writes a barcode-level correction file (e.g., `l2_corrections.json`) plus updates a master log tracking cross-partition movements.

3. **Integration scripts** that read the corrections file at the start of subsetting and apply barcode-level overrides before calling scVI. After corrections are applied, re-dispatch all affected partitions.

**Classification algorithm:**

- ≥3 foreign markers AND more than parent markers → **mispartitioned** (move)
- ≥2 foreign markers AND 0 parent markers → **mispartitioned** (move)
- No lineage markers in informative genes → **low_quality** (defer to annotation)
- Mixed or weak signal → **ambiguous** (defer to annotation)

**Workflow:**

1. Run the scan after all partitions have `integration_status: complete`.
2. Claude presents the scan results table to the user. User approves which clusters to move (all mispartitioned by default, with option to include/exclude borderline cases).
3. Apply repartitioning (with a `--dry-run` preview option).
4. Re-dispatch GPU integration for all affected partitions. The integration script automatically reads the corrections file and applies barcode overrides before subsetting.
5. **Single stability iteration**: After re-integration, run the scan again. If new mispartitioned clusters appear, handle them. **Max 2 rounds** — if still unstable, log and proceed to annotation.
6. **Anti-ping-pong**: If same cells (by barcode) were already moved in a previous round, don't move them again. Keep in current partition, note in log.

**After Step 3½ completes**, all partitions are clean and Steps 4-9 proceed as normal on stable clusters.

#### Step 4: Systematic Cluster Examination

Two complementary analyses are **BOTH REQUIRED** before annotation begins:

**4a. DE gene analysis** — Read DE tables per cluster (already computed by the integration script). Filter out MT/ribo/stress genes and identify discriminating markers at ranks 5-15.

**4b. Targeted marker gene panel analysis** — Query known lineage marker panels (Section 8) across ALL clusters simultaneously. This is essential at L2+ where DE genes become less discriminating as cell types share overlapping expression profiles. The marker panel analysis reveals which clusters express canonical markers regardless of DE rank.

**How to run the marker panel analysis:**

Before the annotation session, compute mean expression of relevant marker gene sets across all clusters and present a summary heatmap or table. For myeloid annotation, query macrophage, neutrophil, DC, osteoclast, and T cell/NK panels. For mesenchymal, query fibroblast, osteoblast, tenocyte, chondrocyte panels. Etc.

```python
import scanpy as sc
import pandas as pd

# Define marker panels relevant to the partition
marker_panels = {
    'Macrophage': ['Cd68', 'Adgre1', 'Csf1r', 'C1qa', 'C1qb', 'Mrc1', 'Marco'],
    'Neutrophil': ['S100a8', 'S100a9', 'Cxcr2', 'Csf3r', 'Retnlg', 'Mmp8'],
    'DC': ['Flt3', 'Xcr1', 'Batf3', 'Cd83', 'Ccr7', 'Zbtb46'],
    'Osteoclast': ['Ctsk', 'Acp5', 'Mmp9', 'Dcstamp', 'Oscar', 'Nfatc1'],
}

for panel_name, genes in marker_panels.items():
    present = [g for g in genes if g in adata.var_names]
    if present:
        means = adata.obs.groupby('leiden').apply(
            lambda x: adata[x.index, present].X.mean(axis=0)
        )
        # Present as table or dotplot
```

Alternatively, use `sc.pl.dotplot` or `sc.pl.matrixplot` to visualize marker expression across clusters — save and present to the user.

**The marker panel analysis is NOT optional.** DE genes tell you what's *different* about a cluster; marker panels tell you what *identity* it carries. Both are needed. At L2+ where lineages overlap heavily (e.g., macrophages and neutrophils sharing inflammatory genes), the marker panel is often more informative than the DE list.

```python
# Adapt imports to your pipeline module
from pipeline.viz import analyze_cluster

# For mouse (no cross-species mapping needed):
analyze_cluster(
    adata, cluster="0",
    gene_name="Ctsk",
    current_species="mouse",
    query_species="human",
    mapping_dir="{ORTHOMAP_DIR}",
    batch_col="<your_batch_or_condition_col>",  # e.g. "Timepoint", "Condition", "Donor"
)
```

For targeted gene queries across all clusters:
```python
# Adapt imports to your pipeline module
from pipeline.viz import query_genes

ranked = query_genes(
    adata,
    query_genes_list=["CTSK", "ACP5", "MMP9"],
    cluster_name="leiden",
    use_map="{ORTHOMAP_DIR}/human_to_<species>.json",
)
```

#### Step 5: Collaborative Annotation Session

**SEE SECTION 3b BELOW** — this is the critical step.

#### Step 6: Apply Annotations (ONLY after user approval)

```python
# Adapt imports to your pipeline module
from pipeline.annotation import apply_annotation

cluster_annotation = {
    '0': 'Macrophage',
    '1': 'Fibroblast',
    '2': 'Epithelial',
    # ... all clusters must be assigned
}

adata = apply_annotation(
    adata, cluster_annotation,
    ct_col="l1_cell_type",
    name="Full",
    annot_dir="{PROJECT_DIR}/results/annotations",
    level="level_1",
    model=model,
)
```

#### Step 7: Identify Low-Quality Clusters

Mark clusters as `"Low Quality"` when:
- Mixed lineage markers from unrelated cell types (phagocytosis artifact)
- Stress/apoptosis genes dominate (no clear cell identity)
- Very high MT% + low gene count
- Single-batch enrichment with no biological identity

Document the reason for every LQ call.

#### Step 8: Save

`apply_annotation()` handles saving when `annot_dir` and `level` are provided. Outputs:
- `{name}_Reintegrated.h5ad`
- `{name}_Reintegrated.csv` (barcodes + UMAP + cell types)
- `{name}_scvi_model/` directory (if model provided)

#### Step 9: Transfer Labels Back

```python
# Adapt imports to your pipeline module
from pipeline.annotation import transfer_labels

transfer_labels(adata_full, adata_sub, source_col="l2_cell_type")
```

#### Step 10: Log Learning Moments

After each annotation session, note:
- Corrections (Claude was wrong, user was wrong, or both learned something)
- Surprising gene-cell type associations
- New marker combinations discovered
- Species-specific findings (especially for non-model organisms)

---

## 3b. The Collaborative Annotation Session (CRITICAL)

This is the heart of the skill. It follows a structured two-phase workflow: first a broad overview, then one-at-a-time cluster review with persistent logging.

### Phase 1: Landscape Summary

Before examining individual clusters, Claude presents a **high-level overview** of the dataset:

- Total cells, number of clusters, general observations about cluster size distribution
- Proposed L1 categories with approximate cluster assignments (table form)
- Clusters flagged for discussion (ambiguous identity, unusually small, single-timepoint, etc.)
- Any notable patterns (e.g., "13 of 29 clusters appear mesenchymal, consistent with the tissue context")

This summary does NOT include per-cluster DE details. Its purpose is to orient the user and set expectations before the per-cluster deep dives.

**Cluster UMAP:** At the start of each annotation session, Claude generates a large, high-resolution UMAP figure colored by Leiden cluster number with `legend_loc="on data"` so the user can see where clusters sit relative to each other. This figure is saved to the annotation output directory and Claude tells the user the path so they can open it.

```python
import matplotlib
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
import matplotlib.pyplot as plt
import scanpy as sc

fig, ax = plt.subplots(figsize=(14, 10))
sc.pl.umap(adata, color="leiden", ax=ax, show=False,
           legend_loc="on data", legend_fontsize=9, legend_fontoutline=2,
           title=f"All clusters — {adata.n_obs} cells, {adata.obs['leiden'].nunique()} clusters")
for child in ax.get_children():
    if hasattr(child, "set_rasterized"):
        child.set_rasterized(True)
fig.savefig("{PROJECT_DIR}/results/annotations_v2/level_1/cluster_umap.pdf", dpi=300, bbox_inches="tight")
plt.close(fig)
```

### UMAP Visualization Commands

The user can request UMAP figures at any time during the annotation session:

**Progress UMAP** — Shows clusters annotated so far colored by their assigned cell type label, with unannotated clusters in grey. Useful as a spatial sanity check. Claude generates this on request or when it would be helpful for an ambiguous cluster.

**Final cell type UMAP** — Generated after all clusters are annotated. Colors by final L1 cell type with `legend_loc="on data"`. This is the publication-quality reference figure.

Claude tells the user the output path for every figure so they can view it externally.

### Phase 2: Per-Cluster Annotation — ONE AT A TIME, SEQUENTIAL ORDER

> **MANDATORY — NON-NEGOTIABLE**
>
> **EVERY cluster gets its own prompt/response cycle. NO BATCHING. NO GROUPING. NO EXCEPTIONS. NO SHORTCUTS.**
>
> Even if 10 clusters share an obvious fibroblast signature, each one is presented individually with its own full narrative explanation. There is no "batch obvious clusters" optimization — it leads to abbreviated reasoning and rubber-stamping. The user must accept or push back on each cluster before Claude moves to the next. This ensures every annotation gets deliberate, documented attention.
>
> **Violation examples (NEVER do these):**
> - Presenting multiple clusters in a single message
> - "Clusters 5, 8, and 12 are all Endothelial" with shared reasoning
> - Abbreviated bullet-point summaries for "obvious" clusters
> - Any format that skips the full narrative paragraph for any cluster

**Ordering:** Present clusters sequentially starting from cluster 0, proceeding in numerical order (0, 1, 2, ..., N). Do not skip ahead to "interesting" clusters or reorder by confidence. This gives the user a predictable, systematic walkthrough. On the first pass, any cluster can be deferred or held. After the first pass through all clusters, Claude returns to held/deferred clusters with the benefit of context from surrounding annotations.

#### Claude's Presentation Format

Presentation scales by annotation level:

**L1 and L2** — Full narrative format. The parent identity is being established or refined, so Claude must explain gene roles, address ambiguities, and teach as it goes.

```
## Cluster N — Proposed Label (confidence)
N cells | Timepoint distribution summary

[Full narrative paragraph explaining the reasoning — see Narrative Style Requirements below]

**Accept this annotation?**
```

**L3** — Concise format. The overarching cell type is already established from L2. Labels should drop the parent type and describe only the subtype or functional state (e.g., "Collagen-Producing" not "Collagen-Producing Fibroblast"). Reasoning should be tighter.

#### Narrative Style Requirements

These apply fully at L1/L2. At L3, follow the spirit (explain discriminating biology, not just list genes) but keep it concise.

> **DUAL-EVIDENCE REQUIREMENT — NON-NEGOTIABLE**
>
> Every cluster annotation MUST integrate BOTH evidence layers:
> 1. **DE genes** — what makes this cluster *different* from its neighbors
> 2. **Marker panel expression** — what *identity* the cluster carries based on canonical markers
>
> The narrative must explicitly reference both. A proposal based on only DE genes or only marker panels is incomplete. DE genes alone miss identity (a cluster's top DE might be stress genes while its marker panel reveals clear macrophage identity underneath). Marker panels alone miss functional state (two clusters can both express Cd68 but differ in whether they're inflammatory or tissue-resident by DE).
>
> **How to integrate**: Lead with the identity established by marker panels, then use DE genes to characterize the functional state or subtype. Address discrepancies between the two.

The narrative paragraph must:

- **Integrate DE and marker panel evidence.** Both must appear in the reasoning. Name specific genes from each source and explain how they converge or diverge.
- **Explain in scientific prose, not bullet points.** Write as you would explain to a colleague at a whiteboard.
- **Assume an intelligent biologist** who may lack specific domain expertise. Explain key genes.
- **Go beyond listing DE ranks.** The top-ranked genes are often housekeeping, MT, or ribosomal. Identify the *discriminating* genes even at ranks 5-15.
- **Explain gene roles and known expression patterns** for the key markers.
- **Address confounders or ambiguities.** If a gene could point in two directions, say so.
- **Note batch/timepoint distribution** when informative.
- **State confidence and why.** High confidence = multiple canonical markers converge AND DE supports the identity.

#### Example Narrative (Good — L1/L2, dual-evidence)

```
## Cluster 8 — Tissue-Resident Macrophage (high confidence)
213 cells | 31% at 10d, 30% at 14d

Marker panels establish macrophage identity: Cd68 1.7(79%), Csf1r 1.1(64%),
Lyz2 3.7(80%), with strong tissue-resident signature — C1qa 0.9(28%),
C1qb 1.3(45%), Trem2 1.5(65%), Apoe 2.0(57%), Selenop 0.7(36%). Osteoclast
markers Ctsk 2.0(52%) and Acp5 1.5(50%) are present but subdominant. Neutrophil
markers are absent (S100a8 <0.5). DE genes refine the functional state: Selenop
(4.8) encodes selenoprotein P, a selenium transporter characteristic of
anti-inflammatory tissue-resident macrophages. C1qb (4.2) and C1qa (4.2) —
complement components produced by tissue macrophages for debris opsonization —
appear in both DE and marker panels, reinforcing the tissue-resident identity.
Ms4a7 (3.2) marks a Trem2-high lipid-associated macrophage subtype. The 10d-14d
enrichment is consistent with peak macrophage infiltration during wound repair.

**Accept this annotation?**
```

#### User Response Options

After each cluster presentation, the user can:

1. **Accept** — The annotation is logged as-is.
2. **Disagree with explanation** — The user provides an alternative. Claude should engage scientifically: push back with evidence if warranted, or update if the argument is compelling.
3. **Ask for more** — "what about gene X?", "search for Y markers". Claude investigates.
4. **Defer** — logged as pending.
5. **Hold** — wait until more surrounding clusters are annotated. Returned to after the first pass.

#### Second Pass: Resolving Held/Deferred Clusters

After completing the first sequential pass, Claude returns to any clusters with status "held" or "pending":

- **Restate the original ambiguity**
- **Apply new context** — reference how neighboring clusters were annotated
- **Present a revised proposal** with updated confidence

### Claude Should

- Engage web search and ortholog lookups when uncertain
- **Push back** on the user when evidence supports it
- Update assessment when presented with compelling evidence
- Flag uncertainty explicitly
- Look beyond rank 1-3 DE genes
- Check multiple marker combinations
- Consider the biological context
- **Teach as you go**

---

## 3c. The Annotation Log (Session Persistence)

The annotation log is a JSON file that tracks every decision, enabling clean resumption across sessions.

### Log Location

```
{PROJECT_DIR}/results/annotations_v2/{level}/annotation_log.json                    # L1
{PROJECT_DIR}/results/annotations_v2/level_2/{Partition}/annotation_log.json        # L2
{PROJECT_DIR}/results/annotations_v2/level_2/l2_master_log.json                     # L2 master
```

### Log Structure

```json
{
  "project": "<your_project_name>",
  "level": "level_1",
  "partition": "All",
  "total_clusters": 29,
  "status": "in_progress",
  "started": "2026-03-05T14:30:00",
  "last_updated": "2026-03-05T15:45:00",
  "next_cluster": "14",
  "stability_scan": null,
  "annotations": {
    "0": {
      "label": "Endothelial",
      "confidence": "high",
      "status": "accepted",
      "reasoning": "Pecam1, Cdh5, Flt1 — classic vascular endothelial...",
      "discussion": null,
      "timestamp": "2026-03-05T14:32:00"
    }
  }
}
```

### Log Operations

**Starting a session:** Check for an existing log at the expected path. Resume if found.

**After each cluster decision:** Update the log file immediately. Not optional.

**Completing a level:** When all clusters have status "accepted", set top-level `status` to `"complete"`.

**Resuming after context compression:** Read the log, identify `next_cluster`, resume.

### Building the Dict from the Log

```python
import json

with open("{PROJECT_DIR}/results/annotations_v2/level_1/annotation_log.json") as f:
    log = json.load(f)

cluster_annotation = {
    k: v["label"] for k, v in log["annotations"].items()
    if v["status"] == "accepted"
}
```

### Stability Scan Log (L2/L3 Only)

At L2/L3, the per-partition `annotation_log.json` includes a `stability_scan` object (null at L1) tracking per-round mispartitioned, ambiguous, and clean clusters, plus a master log tracking cross-partition movements.

---

## 3d. Multi-Partition L2 Workflow

L2 annotation involves multiple independent partitions (e.g., Mesenchymal, Immune, Endothelial, Mural, Epithelial, Neural), each with its own `integrated.h5ad`, DE CSVs, and annotation log.

### Session Start: L2 Dashboard

At the start of every L2 annotation session, Claude reads `l2_master_log.json` and prints a dashboard showing cell counts, cluster counts, integration/stability/annotation status, and corrections (cells moved between partitions).

Stability column values: `pending` (not yet scanned), `stable` (scan complete, no issues), `needs_reint` (received cells from another partition — will re-integrate when selected).

### Per-Partition Flow

1. User selects a partition
2. Claude checks `l2_master_log.json` for `reintegration_needed` flag; if true, re-dispatch GPU integration first
3. Claude loads partition's `integrated.h5ad` and `annotation_log.json`
4. Claude reads DE CSVs
5. Normal per-cluster annotation proceeds
6. On session end: save partition's log and update master log

### Stopping Criteria: Should a Partition Go to L3?

| Check | Threshold | Fail Action |
|-------|-----------|-------------|
| Cell count | < 200 | Stop: too few for reliable DE |
| Cluster count at res=1.0 | < 3 | Stop: population is homogeneous |
| Viable clusters (>= 50 cells) | < 2 | Stop: one dominant + noise |
| Avg sig DE genes between clusters | < 10 | Stop: clusters not distinct |
| All clusters get same label | Yes | Stop: no meaningful subtypes |

### Cross-Level Consistency Protocol (Post-ALL-L2)

After ALL L2 partitions are annotated:

1. **Verify completeness**: Every cell has non-null L1 + L2 labels.
2. **Spot-check consistency**: L2 labels are consistent with L1 using the Partition Lineage Map (Section 8b).
3. **No pending reintegrations**: No partitions still marked `reintegration_needed`.
4. **Label propagation**: Run `transfer_labels` for each partition.
5. **Cell count audit**: Compare pre- vs. post-correction cell counts per partition.

---

## 4. Annotation Philosophy (Guardrails)

These are non-negotiable rules:

### Labels
- **SHORT and human-readable.** Not bespoke per-cluster.
- Many clusters **MUST** share the same label. Expected unique labels:
  - L1: 5-8 (Immune, Mesenchymal, Epithelial, Endothelial, Neural, Erythrocyte, Low Quality)
  - L2: 3-8 per partition
  - L3: 3-10 per partition

### Low Quality
- `"Low Quality"` is a legitimate annotation. Use it.
- Applies to: mixed lineage markers, phagocytosis artifacts, stress-only signatures, ambient RNA clusters
- Always document the reason

### Hedging for Non-Model Organisms
- Non-model organisms: consider `"-like"` suffixes for mammalian-defined phenotypes whose definitions may not transfer (see Appendix).
- Mouse/human: standard labels.

### Ortholog Handling
- Check ALL orthologs, not just the top hit
- Don't assume mammalian gene function applies to non-model species
- When multiple orthologs exist, check expression of each
- Document which ortholog(s) informed the annotation

### Lumping vs. Splitting
- **Err on lumping over splitting.** Two clusters with similar DE profiles -> same label.
- Splitting justified only when DE genes clearly distinguish different cell states/types
- Can always split more at the next level

### Human-in-the-Loop Gate
- **NEVER apply annotations without explicit user approval**
- Present the full annotation dict, get a "yes" or revision
- But DO push back with evidence when you disagree

---

## 5. Cluster Examination Decision Tree

```dot
digraph examine {
  rankdir=TB;
  node [shape=box];

  "Examine top 20 DE genes" -> "Known lineage markers\nin top 20?" [shape=diamond];
  "Known lineage markers\nin top 20?" -> "Check marker panels\n(Section 8)" [label="yes"];
  "Known lineage markers\nin top 20?" -> "Unfamiliar genes\ndominate?" [label="no", shape=diamond];

  "Check marker panels\n(Section 8)" -> "Multiple lineages\nrepresented?" [shape=diamond];
  "Multiple lineages\nrepresented?" -> "Low Quality\n(phagocytosis/mixed)" [label="yes"];
  "Multiple lineages\nrepresented?" -> "Assign label\n(with confidence)" [label="no, single lineage"];

  "Unfamiliar genes\ndominate?" -> "Check orthologs\n+ web search" [label="yes"];
  "Unfamiliar genes\ndominate?" -> "Stress/MT/ribo only?" [label="no — housekeeping", shape=diamond];

  "Check orthologs\n+ web search" -> "Assign label\nwith hedging (-like)" [label="found identity"];
  "Check orthologs\n+ web search" -> "Low Quality\nor Unknown" [label="no identity found"];

  "Stress/MT/ribo only?" -> "Low Quality\n(stress/dying cells)" [label="yes"];
  "Stress/MT/ribo only?" -> "Re-examine:\nlook deeper in DE list" [label="no"];
}
```

---

## 6. Coherence Pass

After completing annotation at each level, run these checks:

### 1. Label Value Counts
```python
print(adata.obs[ct_col].value_counts())
```

### 2. UMAP Spatial Coherence
```python
sc.pl.umap(adata, color=ct_col, legend_loc="on data")
```

### 3. Biological Consistency
- Do the markers match the label?

### 4. Cross-Level Consistency
- L2 subtypes must be children of their L1 parent
- Check: `adata_sub.obs["l1_cell_type"].value_counts()` should be 100% the parent type

### 5. Batch/Timepoint Distribution
```python
pd.crosstab(adata.obs[ct_col], adata.obs["<batch_or_condition_col>"], normalize="index")
```

---

## 7. GPU Dispatch & HPO Strategy

### When to Use GPU

| Level | GPU needed? | Rationale |
|-------|-------------|-----------|
| L1 | NO | Annotate existing integrated clusters |
| L2 | YES | Subset + re-integrate each L1 partition |
| L3 | YES | Subset + re-integrate each L2 partition |

### HPO Decision Rule

| Subset size | Strategy | Rationale |
|-------------|----------|-----------|
| > 10,000 cells | Re-run HPO (100 trials x 20 epochs) | Large enough to benefit from tuning |
| <= 10,000 cells | Reuse parent scVI params | Faster, usually adequate |

### GPU Rules
- Never run GPU ops in interactive sessions — dispatch as batch jobs via your cluster's job submission workflow
- Use the best available GPU; scVI/SOLO run fine on any modern NVIDIA GPU (V100 or newer is comfortable; T4/A10 work for annotation-scale subsets)
- Be mindful of GPU idle time on shared clusters — keep the GPU busy or release it so you don't trip watchdogs or waste allocation

### scVI Setup Best Practices

1. **Always use `batch_key`** for the primary batch variable. Never rely on `categorical_covariate_keys` alone for batch correction — it only concatenates a one-hot hint to encoder/decoder input, with no per-batch library size normalization or batch-specific decoder parameters.
2. **Validate `_scvi_batch`** after setup — `adata.obs["_scvi_batch"].nunique()` must match expected batch count. If it's 1, batch correction is not happening.
3. **NaN check** all covariates before setup — continuous NaN → NaN loss, categorical NaN → ghost category.
4. **Raw counts in .X** — verify before `setup_anndata`. scVI requires raw integer counts.
5. **`categorical_covariate_keys`** is for ADDITIONAL categoricals beyond batch (e.g., sex, condition) — NOT the batch variable itself.
6. **`n_neighbors` scaling** — consider k≥50 for datasets with >10× batch size imbalance.

### Common Silent Failures
- `_scvi_batch` = 1 unique value → batch_key not set, no correction happening
- NaN in continuous covariates → training loss becomes NaN
- Too many batch levels (>50) with small samples → overcorrection

---

## 8. Marker Gene Reference Panels

All markers in **human nomenclature**. For mouse: convert to mouse case. For non-model organisms: use ortholog mapping JSON.

### Immune — Pan-Immune
`PTPRC` (CD45), `SPI1` (PU.1), `ITGAM` (CD11b), `CD68`

### Immune — Macrophage
`LYZ`, `CD68`, `CSF1R`, `ADGRE1` (F4/80), `C1QA`, `C1QB`, `C1QC`, `MRC1` (CD206), `MSR1` (CD204), `MARCO`

### Immune — M1-like (Pro-inflammatory)
`TNF`, `IL1B`, `IL6`, `NOS2` (iNOS), `CCL2`, `CXCL10`, `CD80`, `CD86`

### Immune — M2-like (Anti-inflammatory/Reparative)
`ARG1`, `MRC1`, `CD163`, `RETNLA`, `CHI3L3`, `IL10`, `TGFB1`, `CLEC10A`

### Immune — Osteoclast
`CTSK`, `ACP5` (TRAP), `MMP9`, `DCSTAMP`, `OSCAR`, `NFATC1`, `ATP6V0D2`, `CALCR`

### Immune — Neutrophil
`S100A8`, `S100A9`, `LY6G` (mouse), `CXCR2`, `CSF3R`, `MMP8`, `ELANE`, `MPO`

### Immune — T Cell
`CD3E`, `CD3D`, `CD3G`, `TRAC`, `CD2`

### Immune — CD4 T Cell
`CD4`, `IL7R`, `TCF7`, `LEF1`

### Immune — CD8 T Cell
`CD8A`, `CD8B`, `GZMB`, `PRF1`, `GZMA`

### Immune — Treg
`FOXP3`, `IL2RA` (CD25), `CTLA4`, `IKZF2` (Helios)

### Immune — NK Cell
`NCR1` (NKp46), `KLRB1`, `KLRD1`, `NKG7`, `GNLY`

### Immune — B Cell
`CD19`, `MS4A1` (CD20), `CD79A`, `CD79B`, `PAX5`

### Immune — Dendritic Cell
`ITGAX` (CD11c), `FLT3`, `BATF3`, `IRF8`, `ZBTB46`
- cDC1: `XCR1`, `CLEC9A`, `BATF3`
- cDC2: `CD1C`, `ITGAM`, `IRF4`
- pDC: `SIGLECH`, `BST2`, `IRF7`

### Mesenchymal — Fibroblast
`COL1A1`, `COL3A1`, `DCN`, `LUM`, `PDGFRA`, `VIM`, `FAP`

### Mesenchymal — Osteoblast
`BGLAP` (Osteocalcin), `SPP1` (Osteopontin), `RUNX2`, `SP7` (Osterix), `ALPL`, `COL1A1`, `IBSP`

### Mesenchymal — Tenocyte
`SCX`, `TNMD`, `MKX`, `COL1A1`, `THBS4`

### Mesenchymal — Chondrocyte
`SOX9`, `COL2A1`, `ACAN`, `COL9A1`, `COMP`

### Epithelial
`EPCAM`, `KRT8`, `KRT18`, `CDH1` (E-cadherin)
- Basal: `KRT5`, `KRT14`, `TP63`
- Suprabasal: `KRT10`, `KRT1`, `IVL`
- Urothelial: `UPK1A`, `UPK2`, `UPK3A`

### Endothelial
`PECAM1` (CD31), `CDH5` (VE-cadherin), `VWF`, `FLT1` (VEGFR1), `KDR` (VEGFR2), `ERG`
- Lymphatic: `LYVE1`, `PROX1`, `FLT4`, `PDPN`

### Neural / Schwann
`SOX10`, `MPZ`, `PLP1`, `MBP`, `S100B`, `NEFM`, `TUBB3`, `SNAP25`

### Mural / Pericyte
`ACTA2` (SMA), `PDGFRB`, `RGS5`, `DES`, `MCAM`

### Erythrocyte
`HBA1`, `HBA2`, `HBB`, `GYPA`, `SLC4A1`, `ALAS2`

### Proliferating (any type)
`MKI67`, `TOP2A`, `CDK1`, `PCNA`, `STMN1`

---

## 8b. Partition Lineage Map (for Stability Scan)

Reference table mapping L1 partitions to expected L2 cell type keywords and canonical marker shortlists. Used by the automated Partition Stability Scan (Step 3½) for fast lineage classification from DE genes.

### L1 → Expected L2 Keywords

| L1 Partition | Expected L2 Cell Types |
|---|---|
| Immune | Macrophage, Monocyte, Neutrophil, T Cell, B Cell, NK, DC, Osteoclast, Mast Cell, Plasma Cell |
| Mesenchymal | Fibroblast, Osteoblast, Chondrocyte, Tenocyte, Adipocyte, MSC, Myofibroblast |
| Endothelial | Blood Vascular, Lymphatic, Angiogenic, Capillary, Arterial, Venous |
| Epithelial | Keratinocyte, Urothelial, Hair Follicle, Sebaceous |
| Neural | Schwann, Neuron, Glial, Perineurial |
| Mural | Pericyte, Smooth Muscle, VSMC |
| Erythrocyte | Erythrocyte, Erythroblast |

### Expanded Lineage Markers (for the stability scan script)

Listed in mouse nomenclature. For full annotation, use the complete panels in Section 8.

| Lineage | Markers (mouse) |
|---|---|
| Immune | `Ptprc`, `Spi1`, `Tyrobp`, `Fcer1g`, `Cd68`, `Lyz2`, `Irf8`, `Mpeg1`, `Coro1a`, `H2-DMa`, `Lsp1`, `Sell`, `Alox5ap`, `Rac2` |
| Mesenchymal | `Col1a1`, `Col3a1`, `Dcn`, `Lum`, `Pdgfra`, `Vim`, `Bgn`, `Aspn`, `Prrx1`, `Thy1`, `Omd`, `Mfap5`, `Fgf7`, `Serpinf1` |
| Endothelial | `Pecam1`, `Cdh5`, `Vwf`, `Flt1`, `Kdr`, `Erg`, `Emcn`, `Tie1` |
| Epithelial | `Epcam`, `Krt8`, `Krt18`, `Cdh1`, `Krt5`, `Krt14`, `Krt19` |
| Neural | `Sox10`, `Mpz`, `Plp1`, `Mbp`, `S100b`, `Nefm`, `Ncmap`, `Cnp`, `Pmp22` |
| Mural | `Acta2`, `Pdgfrb`, `Rgs5`, `Des`, `Mcam`, `Tagln`, `Myh11` |
| Erythrocyte | `Hba-a1`, `Hba-a2`, `Hbb-bs`, `Alas2` |

**Skip prefixes**: `mt-`, `Rps`, `Rpl`, `Gm\d`, `Rn\d`, numeric-start genes.
**Stress genes**: `Fos`, `Jun`, `Junb`, `Jund`, `Egr1`, `Atf3`, `Hspa1a`, `Hsp90aa1`, `Hspa1b`, `Hsp90ab1`.

For other species, convert marker names using ortholog mappings.

**At L3**, the lineage map is built dynamically from L2 annotations — there is no static table.

---

## 9. Web Search Guidance

### When to Search
- Unfamiliar gene in top 5 DE genes
- No ortholog match found
- Uncertain cell type identity
- Gene with unexpected expression pattern
- Species-specific genes with no clear ortholog

### How to Search
- Query: `"[GENE] cell type marker"`, `"[GENE] single cell expression"`
- Databases: PanglaoDB, CellMarker 2.0, Human Protein Atlas
- For non-model organisms: search the human ortholog, then verify the mapping

### Cautions
- Literature biased toward human/mouse — don't let it override data in non-model organisms
- Publication bias toward well-known markers; novel markers may be real
- PanglaoDB sensitivity scores are useful but not gospel
- Document all web search findings in annotation rationale

---

## 10. Documentation & Supplementals

### UMAPs at Each Level
```python
import matplotlib
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]

fig, ax = plt.subplots(figsize=(8, 6))
sc.pl.umap(adata, color=ct_col, ax=ax, show=False, legend_loc="on data",
           legend_fontsize=8, legend_fontoutline=2)
for child in ax.get_children():
    if hasattr(child, "set_rasterized"):
        child.set_rasterized(True)
fig.savefig(f"{PROJECT_DIR}/output_figures/{level}_{name}_umap.pdf", dpi=300, bbox_inches="tight")
```

### DE Gene Tables
```python
result = adata.uns["rank_genes_groups"]
for cluster in adata.obs["leiden"].cat.categories:
    de_df = pd.DataFrame({
        "gene": result["names"][cluster],
        "score": result["scores"][cluster],
        "logfoldchange": result["logfoldchanges"][cluster],
        "pval_adj": result["pvals_adj"][cluster],
    })
    de_df.to_csv(f"{PROJECT_DIR}/results/annotations/{level}/DE_cluster_{cluster}.csv", index=False)
```

### Supplemental Excel Workbook

One workbook per species, one sheet per cell type, with UMAP highlights, top DE genes, marker expression, and timepoint distribution per sheet. Use `openpyxl` for embedded images + tables.

---

## 11. Final Assembly

After all 3 levels are complete:

### 1. Transfer All Annotations to Full Dataset

```python
# Adapt imports to your pipeline module
from pipeline.annotation import transfer_labels

for sub_adata, col in level_2_results:
    transfer_labels(adata_full, sub_adata, source_col=col)

for sub_adata, col in level_3_results:
    transfer_labels(adata_full, sub_adata, source_col=col)
```

### 2. Filter Low Quality and Unassigned

```python
mask = (
    (adata_full.obs.get("l1_cell_type", "Unassigned") != "Low Quality") &
    (adata_full.obs.get("l1_cell_type", "Unassigned") != "Unassigned")
)
adata_clean = adata_full[mask].copy()
```

### 3. Save Final Annotated Dataset

```python
adata_clean.write("{PROJECT_DIR}/results/annotations/Final_Annotated.h5ad")
```

### 4. Split Coherent Subsets, Re-integrate, Verify

Split by L1, re-integrate each subset (with HPO if >10k cells), verify every cell has an L1 annotation and all major L1 types have L2 coverage.

---

## Appendix: Non-Model Organism Considerations (Worked Example: Axolotl)

Lessons learned from annotating axolotl (Ambystoma mexicanum) datasets, kept as a worked example for working with non-model organisms that retain ancestral vertebrate features (salamanders, fish, possibly anolis/xenopus). Use these as patterns to adapt, not as hard rules for other species.

### Hedging Policy (Refined)

Use `"-like"` suffixes **only** for mammalian-defined phenotypes whose molecular definitions become ambiguous in non-model organisms — e.g., "M1-like", "M2-like" macrophage polarization states that are contentious even within mammalian immunology. Do **not** hedge functional programs that are directly observable from gene expression regardless of species: "Inflammatory", "Migratory", "IFN-Antiviral", "Lyso-Phago", "Stress-Resolution", etc. These describe what the cell is *doing*, not what mammalian category it fits into.

### MPEG1 Paralogs

Axolotl has **three copies of MPEG1** (macrophage-expressed gene 1), only one of which is macrophage-specific. The other two are expressed more broadly, including in neutrophils. Do not treat MPEG1 expression as a macrophage contamination marker in axolotl without verifying which paralog is detected. Check the specific LOC ID against the ortholog mapping to determine which copy is involved. This is a general warning: in non-model organisms, always check for paralog expansions before using a "single" marker gene.

### Keratin Expression in Non-Epithelial Cells

Keratin genes appearing in axolotl neutrophil or other non-epithelial clusters are **not automatically contamination**. The evolutionary context:

- **Ancestral broad expression**: In early vertebrates, the boundary between epithelial keratins and mesenchymal intermediate filaments was less sharp. Mammals restricted keratin expression to epithelial cells; fish and amphibians retain broader ancestral expression patterns.
- **Fish precedent**: In zebrafish, KRT8 and KRT18 are expressed in macrophages and neutrophils — this is well-documented and functional. Some fish keratins have antimicrobial properties.
- **Regeneration context**: Digit tip/limb regeneration involves blastema formation under wound epidermis with extensive epithelial-mesenchymal cross-talk. Neutrophils in this niche may legitimately express keratins.

**Which keratins matter for interpretation:**

| Keratin class | Examples | If found in non-epithelial cells |
|---|---|---|
| Simple epithelial | KRT8, KRT18 | Most likely real — documented in fish/amphibian immune cells |
| Basal epithelial | KRT5, KRT14 | More surprising — lean toward contamination unless other evidence |
| Suprabasal/differentiation | KRT10, KRT9, KRT1 | Intermediate — could be phagocytosed debris or ancestral expression |
| Hair/nail keratins | Hard keratins | Almost certainly contamination or mapping artifact |

**Decision rule**: Is keratin the *dominant* cluster identity (→ likely contamination) or a secondary feature alongside a real neutrophil/immune program (→ possibly real biology)? If secondary, annotate based on the primary program and note the keratin expression in the discussion field.

### Hemoglobin Expression

HBA and HBB orthologs appearing in axolotl non-erythroid clusters may reflect genuine biology rather than erythrocyte contamination. Amphibian nucleated erythrocytes are phagocytosed by immune cells during tissue remodeling, and hemoglobin genes have documented non-erythroid expression in some vertebrate contexts. As with keratins, check whether hemoglobin is the dominant signal (→ erythrocyte contamination) or a minor component of an otherwise coherent immune signature.

### General Principle

When working with a non-model organism, expect: (1) paralog expansions that dilute single-marker specificity, (2) retained ancestral expression patterns that look like contamination in mammalian-trained intuitions, and (3) biased literature. Lead with data (DE + marker panels), use phylogenetic context to interpret surprises, and hedge mammalian-defined polarization labels but not directly observable functional programs.
