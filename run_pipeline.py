"""
Full pipeline: Extract genes from E14.csv -> Map to transcripts -> Run probe design
Runs inside WSL with fishprobes conda environment.
SEQUENTIAL version — avoids multiprocessing issues on WSL/NTFS.
Uses Linux-native /tmp for fast I/O, copies results back at the end.
"""
import json
import shutil
import sys
import time
import traceback
import warnings
from pathlib import Path

import numpy as np
import polars as pl
from loguru import logger

warnings.filterwarnings("ignore")

# ============================================================================
# Configuration
# ============================================================================
DATASET_PATH = Path("/home/xinrui/mouse_dataset")  # Linux-native FS for speed
FASTA_PATH = DATASET_PATH / "gencode.vM35.transcripts.fa"
CSV_PATH = Path("/mnt/c/Users/jiuxi/Downloads/E14.csv")
FINAL_OUTPUT = Path("/mnt/c/Users/jiuxi/OneDrive/Desktop/probe_output")
# Use Linux-native tmpfs for fast I/O during processing
WORK_DIR = Path("/tmp/probe_work")
FISHTOOLS_ROOT = Path("/mnt/c/Users/jiuxi/OneDrive/Desktop/fishtools-main")
STATIC_PATH = FISHTOOLS_ROOT / "static"

MIN_PROBES = 30
TARGET_PROBES = 48

# ============================================================================
# Step 1: Extract gene names from CSV
# ============================================================================
def extract_genes(csv_path: Path) -> list[str]:
    raw = csv_path.read_bytes().decode("latin-1")
    df = pl.read_csv(raw.encode("utf-8"), has_header=True, infer_schema_length=0)
    first_col = df.columns[0]
    genes = (
        df[first_col]
        .cast(pl.Utf8)
        .str.strip_chars()
        .drop_nulls()
        .unique()
        .sort()
        .to_list()
    )
    return [g for g in genes if g and len(g) > 0]

# ============================================================================
# Step 2: Build gene name -> transcript ID mapping from FASTA headers
# ============================================================================
def build_gene_transcript_map(fasta_path: Path) -> dict[str, str]:
    gene_to_transcripts: dict[str, list[tuple[str, int, str]]] = {}
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                parts = line.strip().lstrip(">").split("|")
                if len(parts) >= 8:
                    transcript_id = parts[0]
                    gene_name = parts[5]
                    length = int(parts[6])
                    biotype = parts[7]
                    if gene_name not in gene_to_transcripts:
                        gene_to_transcripts[gene_name] = []
                    gene_to_transcripts[gene_name].append((transcript_id, length, biotype))

    result = {}
    for gene, transcripts in gene_to_transcripts.items():
        protein_coding = [t for t in transcripts if t[2] == "protein_coding"]
        candidates = protein_coding if protein_coding else transcripts
        candidates.sort(key=lambda x: x[1], reverse=True)
        result[gene] = candidates[0][0]
    return result

# ============================================================================
# Step 3: Generate codebook
# ============================================================================
def generate_codebook(genes: list[str], static_path: Path) -> dict[str, list[int]]:
    from itertools import chain
    from fishtools.mkprobes.codebook.codebook import CodebookPicker, n_to_bit, bit_count
    import re

    def gen_mhd(n, on=3, min_dist=2, seed=0):
        rand = np.random.default_rng(seed)
        while (s := rand.integers(0, 2**n - 1)).bit_count() != on:
            pass
        out = np.zeros((2 ** (n - 1)), dtype=np.uint32)
        out[0] = s
        cnt = 1
        for i in range(2**n):
            if not (i.bit_count() == on):
                continue
            if np.any(bit_count(out[:cnt] ^ np.uint32(i)) < min_dist):
                continue
            out[cnt] = i
            cnt += 1
        return out[:cnt]

    paths = list(static_path.glob("*bit_on3_dist2.csv"))
    ns = {}
    for p in sorted(paths):
        m = re.search(r"(\d+)", p.stem)
        if m:
            ns[int(m.group(1))] = len(p.read_text().splitlines())

    for n_bits in range(10, 31):
        if n_bits not in ns:
            x = gen_mhd(n_bits, 3, seed=0, min_dist=2)
            mat = n_to_bit(x, n_bits, 3)
            np.savetxt(static_path / f"{n_bits}bit_on3_dist2.csv", mat, fmt="%d", delimiter=",")
            ns[n_bits] = len(mat)

    chosen_bits = None
    for bits, capacity in sorted(ns.items()):
        if len(genes) * 1.05 < capacity:
            chosen_bits = bits
            break

    if chosen_bits is None:
        raise ValueError(f"No codebook large enough for {len(genes)} genes.")

    print(f"  Using {chosen_bits}-bit codebook (capacity={ns[chosen_bits]}) for {len(genes)} genes.")
    sys.stdout.flush()

    cb = CodebookPicker(static_path / f"{chosen_bits}bit_on3_dist2.csv", genes=genes)
    c = cb.export_codebook(seed=0, offset=0)

    order = list(chain.from_iterable([[i, i + 8, i + 16] for i in range(1, 9)])) + list(range(25, 50))
    out = {k: sorted(order[x] for x in v) for k, v in c.items()}
    return out

# ============================================================================
# Step 4: Run probe design for a single gene (sequential, no multiprocessing)
# ============================================================================
def run_single_gene(dataset_path, output_path, transcript_id, gene_name, codebook,
                    min_probes=30, target_probes=48):
    from fishtools.mkprobes.candidates import get_candidates
    from fishtools.mkprobes.codebook.finalconstruct import construct
    from fishtools.mkprobes.ext.dataset import Dataset
    from fishtools.mkprobes.screen import run_screen

    restriction = ["BamHI", "KpnI"]
    ds = Dataset.from_folder(dataset_path)

    # Phase 1: Candidates
    crawled = output_path / f"{transcript_id}_crawled.parquet"
    if not crawled.exists():
        get_candidates(ds, transcript=transcript_id, output=output_path, ignore_revcomp=False)

    if not crawled.exists():
        return gene_name, transcript_id, "failed: no crawled file produced"

    # Phase 2: Screen
    run_screen(output_path, transcript_id, minimum=min_probes,
               restriction=restriction, maxoverlap=0, overwrite=False)

    # Phase 3: Construct (only if gene in codebook)
    if transcript_id in codebook:
        construct(ds, output_path, transcript=transcript_id, codebook=codebook,
                  restriction=restriction, target_probes=target_probes, overwrite=False)

    return gene_name, transcript_id, "success"


# ============================================================================
# Main
# ============================================================================
def main():
    FINAL_OUTPUT.mkdir(parents=True, exist_ok=True)
    WORK_DIR.mkdir(parents=True, exist_ok=True)

    # Step 1: Extract genes
    print("=" * 60)
    print("STEP 1: Extracting gene names")
    print("=" * 60)
    sys.stdout.flush()
    genes = extract_genes(CSV_PATH)
    print(f"  Found {len(genes)} unique genes")
    sys.stdout.flush()

    # Step 2: Map gene names to transcript IDs
    print("\n" + "=" * 60)
    print("STEP 2: Mapping genes to transcript IDs")
    print("=" * 60)
    sys.stdout.flush()
    gene_map = build_gene_transcript_map(FASTA_PATH)
    print(f"  Total genes in FASTA: {len(gene_map)}")

    mapped = {g: gene_map[g] for g in genes if g in gene_map}
    unmapped = [g for g in genes if g not in gene_map]

    print(f"  Mapped: {len(mapped)}")
    if unmapped:
        print(f"  NOT FOUND in FASTA ({len(unmapped)}): {unmapped[:20]}")
        Path(FINAL_OUTPUT / "_unmapped_genes.txt").write_text("\n".join(unmapped))
    sys.stdout.flush()

    # Step 3: Generate codebook
    print("\n" + "=" * 60)
    print("STEP 3: Generating codebook")
    print("=" * 60)
    sys.stdout.flush()
    transcript_ids = list(mapped.values())
    codebook = generate_codebook(transcript_ids, STATIC_PATH)
    codebook_path = FINAL_OUTPUT / "codebook.json"
    codebook_path.write_text(json.dumps(codebook, indent=2))
    print(f"  Codebook saved: {codebook_path}")

    mapping_path = FINAL_OUTPUT / "gene_to_transcript.json"
    mapping_path.write_text(json.dumps(mapped, indent=2))
    print(f"  Gene mapping saved: {mapping_path}")
    sys.stdout.flush()

    # Step 4: Run probe design SEQUENTIALLY
    print("\n" + "=" * 60)
    print(f"STEP 4: Running probe design ({len(mapped)} genes, SEQUENTIAL)")
    print("=" * 60)
    sys.stdout.flush()

    results = {"success": [], "failed": []}
    failed_path = FINAL_OUTPUT / "_failed_genes.txt"
    failed_path.unlink(missing_ok=True)

    total = len(mapped)
    t_start = time.time()

    for i, (gene_name, tid) in enumerate(mapped.items(), 1):
        t0 = time.time()
        try:
            gname, tid_out, status = run_single_gene(
                DATASET_PATH, WORK_DIR, tid, gene_name, codebook,
                MIN_PROBES, TARGET_PROBES,
            )
            elapsed = time.time() - t0
            if "failed" in status:
                results["failed"].append((gname, tid_out, status))
                with failed_path.open("a") as f:
                    f.write(f"{gname}\t{tid_out}\t{status}\n")
                print(f"  [{i}/{total}] FAIL {gname} ({elapsed:.1f}s): {status[:80]}")
            else:
                results["success"].append((gname, tid_out))
                print(f"  [{i}/{total}] OK   {gname} ({elapsed:.1f}s)")
        except Exception as e:
            elapsed = time.time() - t0
            results["failed"].append((gene_name, tid, str(e)))
            with failed_path.open("a") as f:
                f.write(f"{gene_name}\t{tid}\tEXCEPTION: {e}\n")
            print(f"  [{i}/{total}] ERR  {gene_name} ({elapsed:.1f}s): {e}")
            traceback.print_exc()
        sys.stdout.flush()

    total_time = time.time() - t_start
    print(f"\n  Total time: {total_time/60:.1f} minutes")
    sys.stdout.flush()

    # Copy work files to final output
    print("\n  Copying results to final output directory...")
    sys.stdout.flush()
    for f in WORK_DIR.glob("*.parquet"):
        shutil.copy2(f, FINAL_OUTPUT / f.name)

    # Build transcript -> gene name reverse mapping
    t2g = {v: k for k, v in mapped.items()}

    # Summary
    print("\n" + "=" * 60)
    print("RESULTS")
    print("=" * 60)
    print(f"  Success: {len(results['success'])}")
    print(f"  Failed:  {len(results['failed'])}")
    if unmapped:
        print(f"  Unmapped (not in FASTA): {len(unmapped)}")
    sys.stdout.flush()

    # ----------------------------------------------------------------
    # Collect final probes with gene names
    # ----------------------------------------------------------------
    print("\n  Collecting final probes...")
    sys.stdout.flush()
    probe_rows = []
    for gname, tid in results["success"]:
        matches = list(WORK_DIR.glob(f"{tid}_final_*.parquet"))
        if matches:
            try:
                df = pl.read_parquet(matches[0])
                # Keep only non-list (scalar) columns for CSV export
                scalar_cols = [c for c in df.columns
                               if not isinstance(df[c].dtype, pl.List)]
                probe_rows.append(df.select(scalar_cols))
            except Exception:
                pass

    if probe_rows:
        combined = pl.concat(probe_rows)
        # Add gene_name from transcript ID (extract from 'name' column)
        combined = combined.with_columns(
            pl.col("name").str.split("_").list.first().alias("transcript_id")
        ).with_columns(
            pl.col("transcript_id").replace(t2g).alias("gene_name")
        )
        # Reorder: gene_name and transcript_id first
        other_cols = [c for c in combined.columns
                      if c not in ("gene_name", "transcript_id")]
        combined = combined.select(["gene_name", "transcript_id"] + other_cols)
        combined.write_csv(FINAL_OUTPUT / "_all_probes.csv")
        print(f"  Saved _all_probes.csv: {len(combined)} probes across {combined['gene_name'].n_unique()} genes")
    else:
        print("  No final probe files generated.")

    # ----------------------------------------------------------------
    # Gene stats with gene names
    # ----------------------------------------------------------------
    print("  Generating gene stats...")
    sys.stdout.flush()
    stat_rows = []
    for f in FINAL_OUTPUT.glob("*_final_*.parquet"):
        tid = f.name.split("_final_")[0]
        try:
            n = len(pl.read_parquet(f))
            stat_rows.append({"gene_name": t2g.get(tid, tid),
                              "transcript_id": tid, "n_probes": n})
        except Exception:
            pass
    if stat_rows:
        stats_df = pl.DataFrame(stat_rows).sort("gene_name")
        stats_df.write_csv(FINAL_OUTPUT / "_gene_stats.csv")
        print(f"  Saved _gene_stats.csv: {len(stats_df)} genes")
        print(f"    Probes/gene: min={stats_df['n_probes'].min()}, "
              f"median={int(stats_df['n_probes'].median())}, "
              f"max={stats_df['n_probes'].max()}")
        low = len(stats_df.filter(pl.col("n_probes") < 10))
        if low:
            print(f"    Genes with <10 probes: {low}")

    # ----------------------------------------------------------------
    # Codebook with gene names (JSON + CSV)
    # ----------------------------------------------------------------
    print("  Generating codebook with gene names...")
    sys.stdout.flush()
    cb_with_names = {}
    for tid, bits in codebook.items():
        cb_with_names[tid] = {"gene_name": t2g.get(tid, "blank"), "bits": bits}
    (FINAL_OUTPUT / "codebook.json").write_text(json.dumps(cb_with_names, indent=2))

    cb_rows = [{"gene_name": info["gene_name"], "transcript_id": tid,
                "bit1": info["bits"][0], "bit2": info["bits"][1], "bit3": info["bits"][2]}
               for tid, info in cb_with_names.items()]
    pl.DataFrame(cb_rows).sort("gene_name").write_csv(FINAL_OUTPUT / "codebook.csv")
    print(f"  Saved codebook.json + codebook.csv")

    # ----------------------------------------------------------------
    # Failed genes list
    # ----------------------------------------------------------------
    if results["failed"]:
        failed_genes = [f"{gname}\t{tid}\t{reason}"
                        for gname, tid, reason in results["failed"]]
        failed_path.write_text("\n".join(failed_genes))
        print(f"\n  Failed genes log: {failed_path} ({len(results['failed'])} genes)")

    print("\n" + "=" * 60)
    print("DONE — all output in: " + str(FINAL_OUTPUT))
    print("=" * 60)
    sys.stdout.flush()


if __name__ == "__main__":
    main()
