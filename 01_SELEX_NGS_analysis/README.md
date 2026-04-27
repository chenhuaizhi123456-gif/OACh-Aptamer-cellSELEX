# 01 — SELEX NGS analysis

This module contains scripts for analysing demultiplexed paired-end Illumina reads from the cell-SELEX library across rounds 1, 4, 6, 8, 10, 12 and 14 (Fig. 2 of the manuscript).

## Pipeline overview

```
Raw paired-end FASTQ files (after Galaxy demultiplexing & primer trimming)
    ↓
Length filtering (40 ± 4 nt, retains the random N40 region)
    ↓
Collapse to unique sequences with read counts (FASTA: >rank-count)
    ↓
shannon_gc_analysis.py        →  Shannon H + GC%  (Fig. 2A)
per_position_base_composition.py →  R1 vs R14 base composition (Fig. 2D, E)
```

## Scripts

### `shannon_gc_analysis.py`

Computes per-round:
- **Shannon diversity (H)** — entropy of read counts across unique sequences.
- **GC%** — read-count weighted G+C base fraction.

Input: FASTA files of collapsed unique sequences with header `>rank-count` (e.g., `>1-748026`). Expected naming `Round{N}_R1_36_44nt_collapse.fasta` for rounds 1, 4, 6, 8, 10, 12 and 14.

Run:
```bash
python shannon_gc_analysis.py
```

Output: a CSV-style table to stdout with columns `Round, H, GC%`.

### `per_position_base_composition.py`

Computes, for each of the first 40 positions of each unique sequence, the percent A / C / G / T (unweighted by read count, i.e., per unique sequence).

Input: FASTA files of unique sequences ≥ 40 nt for round 1 (initial random library) and round 14 (enriched library).

Run:
```bash
python per_position_base_composition.py
```

Output: `R1_base_comp.csv` and `R14_base_comp.csv`, each with columns `Position, A, C, G, T`. These were plotted as stacked bar charts in Fig. 2D and 2E.

## Notes

- Galaxy / Cutadapt steps for demultiplexing and primer trimming are not included as they use standard public tools; parameters are described in the manuscript Methods.
- Per-round read fractions used to construct the enrichment trajectory (Fig. 2F) were derived from the same collapsed-FASTA files using simple `count / total_reads_in_round` calculations and plotted in spreadsheet software.
- Predicted secondary structures and minimum free energy values (Fig. 2G) were obtained from the RNAfold web server (Vienna RNA package) using DNA mode.
