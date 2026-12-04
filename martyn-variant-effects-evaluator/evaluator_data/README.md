# `evaluator_data/` — inputs and sequence generation

This directory holds everything the Martyn Variant Effects Evaluator reads at **runtime**, as well as the raw data + scripts to recreate the input data. At run time it is bind-mounted into the container
at `/evaluator_data`. See the [top-level README](../../README.md) for how the container consumes these
files; this document covers **how they are made**.

---

## Contents

```
evaluator_data/
├── parse_Engreitz_data.py         Script to create Evaluator input data (included as a reference)
├── gene_reference_sequences.csv   [download] Reference gene sequences (TSS ± 1 Mb), one row per gene
├── File Specification_...png       Upstream Variant-EFFECTS column spec (reference)
├── THP1/
│   ├── *_VariantEffectsFile.tsv    Raw per-assay measurement tables (PPIF only)
│   ├── all_THP1.tsv                Merged measurements (Evaluator input)
│   └── variant_sequences.csv       [download] Per-variant sequences + prediction ranges (Evaluator input)
└── Jurkat/
    ├── *_VariantEffectsFile.tsv    Raw per-assay tables (PPIF + IL2RA)
    ├── all_Jurkat.tsv              Merged measurements (Evaluator input)
    └── variant_sequences.csv       [download] Per-variant sequences + prediction ranges (Evaluator input)
```

Files marked `[download]` are too large for GitHub (excluded by `.gitignore`) and come from Hugging Face.

---


### `gene_reference_sequences.csv` — comma-separated
| Column | Type | Notes |
|--------|------|-------|
| `gene` | str | `PPIF` or `IL2RA`; used as the sequence key in the request |
| `gene_length` | int | Width of the prediction range — the whole gene (`PPIF 7866`, `IL2RA 51679`) |
| `strand` | str | `positive` / `negative` (documentary; not read by the container) |
| `sequence` | str | 2,000,001 bp reference sequence: the TSS ± 1 Mb (IL2RA stored reverse-complemented, so the gene runs forward from the centre) |

### `{cell}/variant_sequences.csv` — **tab-separated** 
This is the merged measurement table (`all_{cell}.tsv`) with `variant_sequence` and `prediction_range` columns appended,
so it carries every measurement column plus two leading unnamed index columns (read by pandas as `Unnamed: 0.1` and `Unnamed: 0`) and **both** coordinate
systems (GRCh38 `variant`/`chr`/`pos` from the source spec, and the added hg19 `VariantID_h19`).
`data_loader.create_json_from_tsv()` reads it with `sep='\t'` but consumes only four columns:
| Column | Notes |
|--------|-------|
| `VariantID_h19` | `chrom:pos:REF>ALT` (hg19), e.g. `chr10:81107165:G>GAACGGAGC` (insertions supported); request key and merge key |
| `gene_symbol` | `PPIF` / `IL2RA`; selects which reference sequences are sent in the request |
| `variant_sequence` | 2,000,001 bp sequence (up to 2,000,011 bp for insertions) with the variant spliced in (reverse-complemented if negative strand) |
| `prediction_range` | JSON `[start, end]` for this variant: `[1000000, 1000000 + gene_length]`, shifted by the insertion length for insertions |

### `{cell}/all_{cell}.tsv` — tab-separated
Read at the metrics step for the **measured** effect sizes. Required columns:
`VariantID_h19`, `gene_symbol`, `log2_fold_change` (the measured log2 fold-change; corresponds to
the upstream spec's `log2fc`).

---

## The Variant-EFFECTS source files

Each `*_VariantEffectsFile.tsv` is one screen (element × cell type). The upstream column spec
(`File Specification_VariantEffectsFiles.png`) defines, per the paper: a SPDI `variant`, `chr`,
`pos` (GRCh38), `ref`, `alt`, `effect_allele`, `other_allele`, `gene` (Ensembl ID), `gene_symbol`,
optional `transcript`, `effect_size` (fractional change, range `[−1, ∞)`), `log2fc`,
`p_nominal_nlog10`, `fdr_nlog10`, `fdr_method`, and `power` `[0,1]`.

**This evaluator keys off `VariantID_h19` (hg19), not the GRCh38 SPDI `variant`.** Using the hg19 ID
keeps variant coordinates consistent with the hg19 gene coordinates (TSS and gene end, from GeneCards) and the `hg19.fa` used to build the sequences.

Screens present:
- **THP1/** — PPIF only: promoter tiling, enhancer tiling, 5′ splice pool, promoter 8-mer insertion,
  promoter Enformer edits.
- **Jurkat/** — PPIF (promoter Enformer edits, 8-mer insertion ± stimulation) **and** IL2RA
  (promoter tiling, stimulation).

---

## `parse_Engreitz_data.py` — data generation steps

Run **once**, outside the container (needs `pysam`, `biopython`, `pandas`, `numpy`, and a local `hg19.fa`).
Absolute paths are hard-coded — edit them for your environment first.

**Step 1 — merge (currently commented out).** `merge_variants_from_tsv()` concatenates the per-assay
`*_VariantEffectsFile.tsv` files in a cell-type folder into `all_{cell}.tsv`. It was run once and
left commented; uncomment to regenerate the merged tables.

**Step 2 — reference sequences.** For each gene, fetch the TSS ± 1 Mb from `hg19.fa`
(`[tss − 1 − 1e6, tss − 1 + 1e6 + 1)` 0-based, a 2,000,001 bp window, so the TSS is the centre base).
Write `gene_reference_sequences.csv` with `PPIF` on the forward strand and `IL2RA`
reverse-complemented (see strand handling below), plus each gene's `gene_length`.

Gene anchors (hg19, 1-based; gene coordinates from GeneCards):
- **PPIF** — TSS `chr10:81,107,225`, gene end 81,115,090, positive strand, 7,866 bp.
- **IL2RA** — TSS `chr10:6,104,330`, gene end 6,052,652, negative strand, 51,679 bp.

**Step 3 — variant sequences.** For each row of `all_{cell}.tsv`:
1. Parse `VariantID_h19` into `chrom, pos, ref, alt`.
2. Select the gene's forward-strand backbone; locate the variant at index `pos − (tss − 1 − 1e6)`.
3. Insert `alt` (replacing `ref`); raise an error if the backbone bases ≠ `ref`.
4. If the gene is on the negative strand, reverse-complement the whole sequence.
5. Set `prediction_range = [1e6 + delta, 1e6 + gene_length + delta]`, where `delta = len(alt) − len(ref)`
   (all indels in the data are insertions upstream of the gene, so the whole range shifts).
6. Append `variant_sequence` and `prediction_range` and write `{cell}/variant_sequences.csv`.

The script ends with sanity checks: it reports the number of SNVs/insertions/deletions per cell type and
asserts that every range is exactly `gene_length` wide and fits inside its sequence.

---

## Strand handling (intended design)

| Gene | Strand | Backbone for variant insertion | After insertion | Reference stored |
|------|--------|-------------------------------|-----------------|------------------|
| PPIF | + | forward 2,000,001 bp | (unchanged) | forward |
| IL2RA | − | **forward** 2,000,001 bp | reverse-complement whole sequence | reverse-complement |

For IL2RA the variant is inserted using forward-strand coordinates (so the REF-allele check runs
against the forward reference), and only then is the whole sequence reverse-complemented — so the
stored reference and every variant sequence share the same (gene-sense) orientation. Prediction
ranges need **no flipping**: because the window is centred on the TSS, the TSS stays at the centre
(position 1,000,000) after the reverse complement and the gene runs forward from there, so
`[1000000, 1000000 + gene_length]` covers the whole gene for both PPIF and IL2RA (shifted by the
insertion length for insertions).

---


## Regenerating the inputs

```bash
# 1. edit the hard-coded paths and hg19.fa location in parse_Engreitz_data.py
# 2. (optional) uncomment merge_variants_from_tsv() calls to rebuild all_{cell}.tsv
conda activate <env-with-pysam-biopython-pandas>
python3 parse_Engreitz_data.py
# -> writes gene_reference_sequences.csv and {THP1,Jurkat}/variant_sequences.csv
```
