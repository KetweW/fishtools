"""Create the fishtools dataset from the GENCODE mouse transcriptome.
Bypasses interactive prompts by calling bowtie2-build and jellyfish directly."""
import json
import warnings
warnings.filterwarnings("ignore")

import subprocess
from pathlib import Path
from fishtools.mkprobes.ext.external_data import ExternalData, ExternalDataDefinition
from fishtools.mkprobes.ext.dataset import Dataset, DatasetDefinition

dataset_path = Path("/mnt/c/Users/jiuxi/OneDrive/Desktop/mouse_dataset")
fasta_path = dataset_path / "gencode.vM35.transcripts.fa"
fasta_stem = fasta_path.stem  # "gencode.vM35.transcripts"

print(f"FASTA: {fasta_path}")
print(f"Size: {fasta_path.stat().st_size / 1e6:.1f} MB")

# Step 1: Build Bowtie2 index
bt2_check = fasta_path.with_suffix(".1.bt2")
if not bt2_check.exists():
    print("\n=== Building Bowtie2 index (this takes ~5-10 min) ===")
    cmd = f"bowtie2-build --threads 4 {fasta_path} {fasta_path.parent / fasta_stem}"
    print(f"Running: {cmd}")
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if result.returncode != 0:
        print("STDERR:", result.stderr[-500:])
        raise RuntimeError("Bowtie2 build failed")
    print("Bowtie2 index built successfully!")
else:
    print("Bowtie2 index already exists, skipping.")

# Step 2: Run Jellyfish k-mer counting
jf_path = fasta_path.with_suffix(".jf")
if not jf_path.exists():
    print("\n=== Running Jellyfish 18-mer counting ===")
    # Count
    cmd_count = f"jellyfish count -m 18 -s 100M -t 4 -C {fasta_path} -o /tmp/mer_counts.jf"
    print(f"Running: {cmd_count}")
    subprocess.run(cmd_count, shell=True, check=True)

    # Dump
    cmd_dump = f"jellyfish dump -ct /tmp/mer_counts.jf > {jf_path}"
    print(f"Running: {cmd_dump}")
    subprocess.run(cmd_dump, shell=True, check=True)
    print(f"Jellyfish output: {jf_path}")
else:
    print("Jellyfish output already exists, skipping.")

# Step 3: Create ExternalData and dataset.json
print("\n=== Creating dataset.json ===")
external_data = ExternalData(
    cache=dataset_path / fasta_path.with_suffix(".parquet").name,
    fasta=fasta_path,
    regen_cache=True,
)

Path(dataset_path / "dataset.json").write_text(
    DatasetDefinition(
        external_data={
            "default": ExternalDataDefinition(
                fasta_name=fasta_path.name,
                bowtie2_index_name=f"{fasta_stem}.1.bt2",
                kmer18_name=jf_path.name,
            )
        },
        species="mouse",
    ).model_dump_json()
)

# Step 4: Verify
ds = Dataset.from_folder(dataset_path)
print(f"\nDataset created successfully!")
print(f"  Species: {ds.species}")
print(f"  K-mer set size: {len(ds.kmerset)}")
print(f"  Bowtie2 index: {ds.data.bowtie2_index}")
print(f"  FASTA sequences available: {bool(ds.data.fasta)}")
