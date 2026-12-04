import json
import pandas as pd
from collections import Counter
# import pyfaidx
# import kipoiseq
# from kipoiseq import Interval
import pandas as pd
import numpy as np
import random
#from tqdm import tqdm
import math
import pysam
import glob
import os
import pysam
from Bio.Seq import Seq
# def merge_variants_from_tsv(path_to_dataFolder, cell_type):
    
#     # Find all .tsv files in the folder
#     tsv_files = glob.glob(os.path.join(path_to_dataFolder, "*.tsv"))

#     # Make sure there are files to read
#     if not tsv_files:
#         raise ValueError("No .tsv files found in the specified folder.")

#     # Read the first file to get the column names and initialize the main DataFrame
#     snp_dataFrame = pd.read_csv(tsv_files[0], sep='\t')
#     # Read the rest and append
#     for file in tsv_files[1:]:
#         df = pd.read_csv(file, sep='\t')
#         snp_dataFrame = pd.concat([snp_dataFrame, df], ignore_index=True)

#     snp_dataFrame.to_csv(path_to_dataFolder + '/all_' + cell_type + '.tsv', sep='\t')

  
# #step 1: create a merged TSV for the variant files for each of the cell types
# merge_variants_from_tsv('/scratch/st-cdeboer-1/iluthra/game_apis/RestAPI/new_v1_dev/evaluators/martyn-variant-effects-evaluator/evaluator_data/Jurkat/', "Jurkat")
# merge_variants_from_tsv('/scratch/st-cdeboer-1/iluthra/game_apis/RestAPI/new_v1_dev/evaluators/martyn-variant-effects-evaluator/evaluator_data/THP1/', "THP1")

###Center the reference sequence at PPIF/ILR2A TSS/gene start and pull 1MB up/downstream of the TSS
###Variants will be inserted into the sequences
###Prediction_ranges will span across the whole gene

#Gene locations are pulled from Genecards
#PPIF gene target region is chr10: 81,107,225-81,115,090 (hg19) 7,866bp - 1based
#IL2R2 gene target region is chr10:6,052,652 - 6,104,330 (hg19)  51,679bp - 1Based
PPIF_chrom = "chr10"
PPIF_tss = 81107225
PPIF_gene_end = 81115090
PPIF_strand = "positive"
IL2RA_chrom = "chr10"
IL2RA_tss = 6104330
IL2RA_gene_end = 6052652
IL2RA_strand = "negative"
FLANK = 1_000_000
fasta_path = "/home/iluthra/scratch/genomes/hg19.fa"
genome = pysam.FastaFile(fasta_path)

#Center at the tss so that when we take the RC for IL2RA the location stays the same
#Pysam is 0 based and gene card is 1 based so we have to subtract 1
PPIF_reference_seq = genome.fetch(PPIF_chrom, PPIF_tss-1-FLANK,  PPIF_tss-1+FLANK+1)
PPIF_reference_seq  = PPIF_reference_seq.upper()
print(len(PPIF_reference_seq))
IL2RA_reference_seq = genome.fetch(IL2RA_chrom, IL2RA_tss-1-FLANK,  IL2RA_tss-1+FLANK+1)
###Need to take the reverse complement of the IL2RA reference sequence
IL2RA_reference_seq_negative_strand = Seq(IL2RA_reference_seq).reverse_complement()
IL2RA_reference_seq  = IL2RA_reference_seq.upper()
IL2RA_reference_seq_negative_strand = IL2RA_reference_seq_negative_strand.upper()
print(len(IL2RA_reference_seq))


# Build a dictionary where keys are gene names and values are sequences
seq_dict = {
    "PPIF": PPIF_reference_seq,
    "IL2RA": IL2RA_reference_seq_negative_strand
}

# Convert to DataFrame
df = pd.DataFrame.from_dict(seq_dict, orient="index", columns=["sequence"])
df['gene_length'] = [PPIF_gene_end - PPIF_tss + 1, IL2RA_tss - IL2RA_gene_end + 1]
df['strand'] = ["positive", "negative"]
# Optional: reset index to have 'gene' as a column instead of index
df.index.name = "gene"
df.reset_index(inplace=True)
df = df[["gene", "gene_length", "strand", "sequence"]]
# Write to CSV
df.to_csv("/home/iluthra/scratch/new_v1_dev/Evaluators/copied_fromSockeye/martyn-variant-effects-evaluator/evaluator_data/gene_reference_sequences.csv", index=False)

gene_lengths = {
    "PPIF":  PPIF_gene_end - PPIF_tss + 1,
    "IL2RA": IL2RA_tss - IL2RA_gene_end + 1,
}

def parse_variant_id(v):
    chrom, pos, alleles = v.split(":")
    ref, alt = alleles.split(">")
    return chrom, int(pos), ref, alt

def insert_variant(seq, backbone_start, pos, ref, alt, strand):
    idx = pos - backbone_start
    seq = list(seq)

    # Safety check
    if seq[idx:idx+len(ref)] != list(ref):
        raise ValueError(
            f"REF mismatch at {pos}: "
            f"expected {ref}, found {''.join(seq[idx:idx+len(ref)])}"
        )
    seq[idx:idx+len(ref)] = list(alt)
    seq_pulled = "".join(seq)
    #If the gene is on the negative strand you need to take the reverse complement after you put the mutation in
    if strand == "negative":
        seq_pulled = Seq(seq_pulled).reverse_complement()
    return seq_pulled

all_THP1 = pd.read_csv("/home/iluthra/scratch/new_v1_dev/Evaluators/copied_fromSockeye/martyn-variant-effects-evaluator/evaluator_data/THP1/all_THP1.tsv", sep = '\t')
all_Jurkat = pd.read_csv("/home/iluthra/scratch/new_v1_dev/Evaluators/copied_fromSockeye/martyn-variant-effects-evaluator/evaluator_data/Jurkat/all_Jurkat.tsv", sep = '\t')

variant_sequences = []
prediction_ranges = []
for i, row in all_THP1.iterrows():

    chrom, pos, ref, alt = parse_variant_id(row["VariantID_h19"])
    gene = row["gene_symbol"]

    if gene == "PPIF":
        backbone = PPIF_reference_seq
        backbone_start = PPIF_tss - 1 - FLANK
        expected_chrom = PPIF_chrom
        strand = PPIF_strand
    if gene == "IL2RA":
        backbone = IL2RA_reference_seq 
        backbone_start = IL2RA_tss -1 -FLANK
        expected_chrom = IL2RA_chrom
        strand = IL2RA_strand
    if chrom != expected_chrom:
        raise ValueError(f"Chrom mismatch for {gene}: {chrom}")

    seq_with_variant = insert_variant(
        backbone,
        backbone_start,
        pos,
        ref,
        alt,
        strand
    )

    variant_sequences.append(seq_with_variant)
    # all observed indels are insertions upstream of the gene, so both
    # ends of the range shift by the same amount
    delta = len(alt) - len(ref)
    prediction_ranges.append([FLANK + delta, FLANK + gene_lengths[gene] + delta])

all_THP1["variant_sequence"]  = variant_sequences
all_THP1["prediction_range"]  = [json.dumps(r) for r in prediction_ranges]
print(all_THP1)
all_THP1.to_csv("/home/iluthra/scratch/new_v1_dev/Evaluators/copied_fromSockeye/martyn-variant-effects-evaluator/evaluator_data/THP1/variant_sequences.csv" , sep = '\t')

#Do the same for Jurkat
variant_sequences = []
prediction_ranges = []
for i, row in all_Jurkat.iterrows():

    chrom, pos, ref, alt = parse_variant_id(row["VariantID_h19"])
    gene = row["gene_symbol"]

    if gene == "PPIF":
        backbone = PPIF_reference_seq
        backbone_start = PPIF_tss -1 - FLANK
        expected_chrom = PPIF_chrom
        strand = PPIF_strand
    if gene == "IL2RA":
        backbone = IL2RA_reference_seq 
        backbone_start = IL2RA_tss -1 - FLANK
        expected_chrom = IL2RA_chrom
        strand = IL2RA_strand

    if chrom != expected_chrom:
        raise ValueError(f"Chrom mismatch for {gene}: {chrom}")

    seq_with_variant = insert_variant(
        backbone,
        backbone_start,
        pos,
        ref,
        alt,
        strand
    )

    variant_sequences.append(seq_with_variant)
    # all observed indels are insertions upstream of the gene, so both
    # ends of the range shift by the same amount
    delta = len(alt) - len(ref)
    prediction_ranges.append([FLANK + delta, FLANK + gene_lengths[gene] + delta])

all_Jurkat["prediction_range"]  = [json.dumps(r) for r in prediction_ranges]
all_Jurkat["variant_sequence"] = variant_sequences
print(all_Jurkat)

all_Jurkat.to_csv("/home/iluthra/scratch/new_v1_dev/Evaluators/copied_fromSockeye/martyn-variant-effects-evaluator/evaluator_data/Jurkat/variant_sequences.csv" , sep = '\t')


# --- sanity checks -------------------------------------------------
#There are no deletions in the dataset, only insertions/SNPs
for name, d in [("THP1", all_THP1), ("Jurkat", all_Jurkat)]:

    n_ins = 0
    n_del = 0
    counts = Counter()

    for _, row in d.iterrows():
        chrom, pos, ref, alt = parse_variant_id(row["VariantID_h19"])
        delta = len(alt) - len(ref)

        if delta == 0:
            continue
        elif delta > 0:
            n_ins += 1
        else:
            n_del += 1

        gene = row["gene_symbol"]
        origin = (PPIF_tss if gene == "PPIF" else IL2RA_tss) - 1 - FLANK
        gs0 = PPIF_tss - 1 if gene == "PPIF" else IL2RA_gene_end - 1
        ge0 = PPIF_gene_end if gene == "PPIF" else IL2RA_tss
        i, a, b = pos - origin, gs0 - origin, ge0 - origin
        counts[(gene, "before" if i < a else "inside" if i < b else "after")] += 1

    n_sub = len(d) - n_ins - n_del

    print(f"\n{name}: {len(d)} variants")
    print(f"    {n_sub} SNV/MNV, {n_ins} insertions, {n_del} deletions")
    print(f"    unique variant IDs: {d['VariantID_h19'].nunique()}")
    print(f"    genes: {dict(d['gene_symbol'].value_counts())}")

    if counts:
        print("    indel position relative to gene:")
        for k, v in sorted(counts.items()):
            print("       ", k, v)

    for _, row in d.iterrows():
        a, b = json.loads(row["prediction_range"])
        assert b - a == gene_lengths[row["gene_symbol"]], row["VariantID_h19"]
        assert b <= len(row["variant_sequence"]), row["VariantID_h19"]
    print("    all ranges consistent")