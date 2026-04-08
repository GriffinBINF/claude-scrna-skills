# Shared Claude Code Skills: scRNA-seq Workflows

A small collection of Claude Code skills for single-cell and bulk sequencing data work. Each skill encodes a workflow (data retrieval, alignment, hierarchical cell type annotation) plus the failure modes and guardrails that make it robust in practice.

## What's Here

| Skill | Purpose |
|---|---|
| `seq-data-retrieval/` | Retrieving sequencing data from GEO/SRA/ENA, detecting 10x chemistry, running STARsolo (10x + Drop-seq) and STAR standard-mode (bulk). Includes a `case_studies.md` of real failure modes. |
| `scrna-annotation/` | Hierarchical (L1/L2/L3) cell type annotation with dual-evidence (DE + marker panels), scVI re-integration, partition stability scan, and collaborative human-in-the-loop annotation sessions. |

## Installation

Drop the skill directories into your Claude Code skills folder:

```bash
cp -r seq-data-retrieval ~/.claude/skills/
cp -r scrna-annotation  ~/.claude/skills/
```

Claude Code will pick them up automatically based on the `description` fields in each `SKILL.md`.

## Configuration — You MUST Fill These In

Both skills use `{PLACEHOLDER}` tokens that you need to replace (or set as environment variables and reference) for your own environment before the workflows will run:

### `seq-data-retrieval`

| Placeholder | Meaning |
|---|---|
| `{TOOLS_DIR}` | Where STAR, bamtofastq, etc. live |
| `{WHITELIST_DIR}` | Directory of CellRanger barcode whitelist files (`737K-august-2016.txt`, `3M-february-2018.txt`, etc.) |
| `{SCRATCH_BASE}` | Scratch root for raw/intermediate data |
| `{PROJECT_DIR}` | Persistent project directory for processed outputs |
| `{GENOME_DIR}` | STAR genome index directory |

### `scrna-annotation`

| Placeholder | Meaning |
|---|---|
| `{PROJECT_DIR}` | Your project root |
| `{ORTHOMAP_DIR}` | Directory of cross-species ortholog mapping JSONs |
| `{CONDA_ENVS}` | Root of your conda envs directory |

You'll also want to set the `batch_key` column to whatever your metadata actually uses.

## Cluster / Scheduler Assumptions

Both skills assume a SLURM cluster with a module system (`module load sratoolkit`, etc.). Partition names, module names, and specific tool versions are **site-specific** — adjust for your cluster. Module version strings in the skills are examples, not requirements.

GPU dispatch instructions in `scrna-annotation` are generic ("dispatch as sbatch job"). Adapt the exact flags to your scheduler and GPU availability. scVI/SOLO run comfortably on any modern NVIDIA GPU (V100 or newer).

## Pipeline Module References

`scrna-annotation/SKILL.md` contains code examples that import from a helper module shown as `pipeline.*` (e.g., `pipeline.annotation.apply_annotation`, `pipeline.gpu.dispatch_subset_integrate`, `pipeline.viz.query_genes`). These are **not** shipped here. You will need to either:

1. Build equivalents in your own codebase, or
2. Inline the logic into your scripts.

The scientific workflow (dual evidence, hierarchical subsetting, fragmentation diagnosis, stability scan, coherence pass, collaborative per-cluster annotation) is the reusable core. The function names are illustrative scaffolding.

## Scope & Caveats

- These skills were developed and hardened against a specific set of projects; the failure modes called out (3-read-per-spot 10x, barcode-omission from SRA, batch-imbalance fragmentation, whitelist mismatch, etc.) are all real and worth heeding.
- The non-model organism appendix in `scrna-annotation` uses axolotl as a worked example. The general principles (paralog expansions, ancestral expression patterns, literature bias) apply to other non-model vertebrates.
- Human-in-the-loop is non-negotiable for annotation. The skill is designed for collaborative sessions, not autonomous labeling.

## License / Attribution

Use freely. No warranty. If you improve the skills, consider sharing back.
