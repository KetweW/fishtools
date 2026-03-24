"""Quick test: map gene names to transcript IDs and run pipeline on 2 genes."""
import json
import re
import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import polars as pl
from loguru import logger

DATASET_PATH = Path("/mnt/c/Users/jiuxi/OneDrive/Desktop/mouse_dataset")
FASTA_PATH = DATASET_PATH / "gencode.vM35.transcripts.fa"
OUTPUT_PATH = Path("/mnt/c/Users/jiuxi/OneDrive/Desktop/probe_output_test")
OUTPUT_PATH.mkdir(parents=True, exist_ok=True)

# ============================================================================
# Step 1: Build gene -> transcript ID mapping from FASTA headers
# ============================================================================
print("Building gene -> transcript mapping from FASTA headers...")

# GENCODE FASTA header format:
# >ENSMUST00000230532.2|ENSMUSG00000033006.11|OTTMUSG...|OTTMUST...|Sox10-203|Sox10|2780|protein_coding|
# Fields: transcript_id | gene_id | havana_gene | havana_transcript | transcript_name | gene_name | length | type

gene_to_transcripts = {}  # gene_name -> [(transcript_id, length, type)]

with open(FASTA_PATH) as f:
    for line in f:
        if line.startswith(">"):
            parts = line.strip().lstrip(">").split("|")
            if len(parts) >= 8:
                transcript_id = parts[0]   # e.g. ENSMUST00000230532.2
                gene_name = parts[5]       # e.g. Sox10
                length = int(parts[6])     # e.g. 2780
                biotype = parts[7]         # e.g. protein_coding

                if gene_name not in gene_to_transcripts:
                    gene_to_transcripts[gene_name] = []
                gene_to_transcripts[gene_name].append((transcript_id, length, biotype))

print(f"Mapped {len(gene_to_transcripts)} genes from FASTA headers")

# For each gene, pick the longest protein_coding transcript
def pick_best_transcript(gene_name: str) -> str | None:
    if gene_name not in gene_to_transcripts:
        return None
    transcripts = gene_to_transcripts[gene_name]
    # Prefer protein_coding, then longest
    protein_coding = [t for t in transcripts if t[2] == "protein_coding"]
    candidates = protein_coding if protein_coding else transcripts
    candidates.sort(key=lambda x: x[1], reverse=True)  # sort by length desc
    return candidates[0][0]  # return transcript_id

# Test
for g in ["Sox10", "Mki67", "Top2a", "Phox2b"]:
    tid = pick_best_transcript(g)
    info = gene_to_transcripts.get(g, [])
    print(f"  {g} -> {tid} (from {len(info)} transcripts)")

# ============================================================================
# Step 2: Test probe design with transcript IDs
# ============================================================================
from fishtools.mkprobes.candidates import get_candidates
from fishtools.mkprobes.ext.dataset import Dataset
from fishtools.mkprobes.screen import run_screen

ds = Dataset.from_folder(DATASET_PATH)
print(f"\nDataset loaded: {ds.species}, {len(ds.kmerset)} kmers")

test_genes = ["Sox10", "Mki67"]

for gene_name in test_genes:
    tid = pick_best_transcript(gene_name)
    if not tid:
        print(f"\n{gene_name}: NOT FOUND in FASTA")
        continue

    print(f"\n{'='*50}")
    print(f"Testing: {gene_name} -> {tid}")
    print(f"{'='*50}")

    try:
        # Verify we can get the sequence
        seq = ds.data.get_seq(tid, convert=False)
        print(f"  Sequence length: {len(seq)} bp")

        # Run candidates using transcript ID
        print(f"  Running get_candidates...")
        get_candidates(ds, transcript=tid, output=OUTPUT_PATH, ignore_revcomp=False, overwrite=True)

        crawled = pl.read_parquet(OUTPUT_PATH / f"{tid}_crawled.parquet")
        print(f"  Crawled probes: {len(crawled)}")

        print(f"  Running screen...")
        run_screen(OUTPUT_PATH, tid, minimum=30, restriction=["BamHI", "KpnI"], maxoverlap=0, overwrite=True)

        screened_files = list(OUTPUT_PATH.glob(f"{tid}_screened*.parquet"))
        if screened_files:
            screened = pl.read_parquet(screened_files[0])
            print(f"  Screened probes: {len(screened)}")

        print(f"  SUCCESS!")
    except Exception as e:
        print(f"  FAILED: {e}")
        import traceback
        traceback.print_exc()
