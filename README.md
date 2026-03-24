# fishtools - Automated MERFISH/STARmap Probe Design Pipeline

Automated pipeline for designing FISH (Fluorescence In Situ Hybridization) probes for multiplexed spatial transcriptomics experiments (MERFISH, STARmap).

Based on [fishtools](https://github.com/chaichontat/fishtools) by Chaichontat Sriworarat. Adapted with an automated batch pipeline (`run_pipeline.py`) for designing probes from gene lists.

---

## What It Does

Given a CSV file with gene names (e.g., scRNA-seq marker genes), this pipeline:

- Automatically designs FISH probes (splint + padlock) for hundreds of genes in batch
- Generates an error-correcting codebook (MHD4) for multiplexed imaging
- Outputs ready-to-order probe sequences with barcoded readout tags

## Pipeline Overview

The pipeline runs in four phases:

### Phase 1: Database Preparation

Download the mouse or human transcriptome (GENCODE), then build a Bowtie2 alignment index and a Jellyfish 18-mer frequency database. These reference databases are used in later phases for off-target screening.

### Phase 2: Candidate Generation

For each gene, scan the transcript sequence with sliding windows (43-55 bp) to generate candidate probes. Each candidate is filtered by melting temperature (Tm 54-68 C), GC content (30-70%), and hairpin stability. Surviving candidates are aligned against the full transcriptome using Bowtie2 to identify off-target binding sites.

### Phase 3: Screening and Tiling

Candidates are scored across six boolean quality flags and assigned to one of seven priority tiers (strict to relaxed). A priority-based weighted activity selection algorithm (dynamic programming) tiles non-overlapping probes across the transcript to maximize coverage.

### Phase 4: Final Construction

Readout barcode sequences are stitched onto padlock probes. Each probe is split into splint and padlock oligonucleotides following the STARmap design. Final probes are checked for restriction enzyme sites and homopolymer runs.

```
Input CSV (gene list)
    |
    v
[1. Gene Extraction] --> unique gene names
    |
    v
[2. Transcript Mapping] --> gene -> ENSMUST transcript ID
    |                        (longest protein-coding isoform)
    v
[3. Codebook Generation] --> MHD4 error-correcting barcodes
    |                         (auto-selects N bits for gene count)
    v
[4. Probe Design] --> For each gene:
    |
    |   [4a. K-mer Crawling]
    |     - Scan transcript (43-55 bp windows)
    |     - Filter: GC 30-70%, Tm 54-68C, hairpin <50C
    |     - Remove homopolymers (A6+, T6+, C5+, G5+)
    |
    |   [4b. Off-target Screening]
    |     - Bowtie2 local alignment (-k 200, seed=12bp)
    |     - Calculate off-target Tm from pairwise alignments
    |     - Flag pseudogene bindings
    |
    |   [4c. Quality Scoring and Tiling]
    |     - 6 boolean quality flags -> "oks" score
    |     - Multi-tier priority filtering (7 levels)
    |     - Weighted activity selection (DP) for optimal spacing
    |
    |   [4d. Construction]
    |     - Split into splint + padlock (STARmap)
    |     - Stitch readout tags onto padlock probes
    |     - Verify no restriction sites or homopolymers
    |
    v
Output: _all_probes.csv, codebook.csv, _gene_stats.csv
```

## Installation

### Prerequisites

- **macOS** (recommended, native) or **Linux**. Windows users must use **WSL2** (Windows Subsystem for Linux).
- **Conda/Mamba** (via [Miniforge](https://github.com/conda-forge/miniforge))
- Approximately 5 GB disk space for the transcriptome database

### macOS (Recommended, Native)

```bash
# Create conda environment with bioinformatics tools
conda create -n fishprobes python=3.12 bowtie2 kmer-jellyfish samtools \
    -c conda-forge -c bioconda -y

conda activate fishprobes

# Install Python dependencies
pip install biopython click loguru polars primer3-py pyfastx rich-click \
    pyarrow pydantic "numpy<2" mygene tqdm

# Install fishtools
cd fishtools-main
pip install -e . --no-deps
```

### Windows (WSL Required)

Bowtie2 and Jellyfish are not available natively on Windows. You must use WSL2 (Windows Subsystem for Linux).

```bash
# Step 1: Install WSL Ubuntu (run in PowerShell as Administrator)
wsl --install -d Ubuntu

# Step 2: Inside WSL, install Miniforge
# Download from https://github.com/conda-forge/miniforge and follow Linux instructions

# Step 3: Create the conda environment (same as macOS)
conda create -n fishprobes python=3.12 bowtie2 kmer-jellyfish samtools \
    -c conda-forge -c bioconda -y

conda activate fishprobes

# Step 4: Install Python dependencies and fishtools (same as macOS)
pip install biopython click loguru polars primer3-py pyfastx rich-click \
    pyarrow pydantic "numpy<2" mygene tqdm

cd /mnt/c/path/to/fishtools-main
pip install -e . --no-deps
```

### Prepare Transcriptome Database

Download the GENCODE transcriptome and build Bowtie2 + Jellyfish indices:

```bash
mkdir -p ~/mouse_dataset && cd ~/mouse_dataset

# Download mouse transcriptome FASTA (GENCODE vM35)
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M35/gencode.vM35.transcripts.fa.gz
gunzip -k gencode.vM35.transcripts.fa.gz

# Build Bowtie2 index
bowtie2-build gencode.vM35.transcripts.fa gencode.vM35.transcripts

# Build Jellyfish 18-mer database
jellyfish count -m 18 -s 500M -t 8 -C gencode.vM35.transcripts.fa \
    -o gencode.vM35.transcripts.jf

# Create dataset.json
cat > dataset.json << 'EOF'
{
    "species": "mouse",
    "external_data": {
        "fasta": "gencode.vM35.transcripts.fa",
        "bowtie": "gencode.vM35.transcripts",
        "kmer18": "gencode.vM35.transcripts.jf"
    }
}
EOF
```

For **human** data, replace with the GENCODE human release (e.g., `gencode.v46.transcripts.fa.gz` from the GENCODE human FTP).

## Usage

### 1. Prepare Your Input CSV

Create a CSV file with gene names in the first column. Other columns are ignored.

```csv
gene,cluster,category
Sox10,0,Neural crest
Ngfr,1,Peripheral glia
Cdh1,2,Epithelial
```

### 2. Configure Paths

Edit the configuration section at the top of `run_pipeline.py`:

```python
DATASET_PATH = Path("/path/to/mouse_dataset")       # Your transcriptome DB
FASTA_PATH = DATASET_PATH / "gencode.vM35.transcripts.fa"
CSV_PATH = Path("/path/to/your_gene_list.csv")       # Your input gene list
FINAL_OUTPUT = Path("/path/to/output_directory")      # Where results go
```

### 3. Run the Pipeline

```bash
conda activate fishprobes
python run_pipeline.py
```

## Output Files

All output is written to the `FINAL_OUTPUT` directory:

| File | Description |
|------|-------------|
| `_all_probes.csv` | All designed probes with gene names, sequences, codebook bits, splint/padlock |
| `_gene_stats.csv` | Probe count per gene (gene_name, transcript_id, n_probes) |
| `codebook.csv` | Barcode assignments: gene name, transcript ID, bit1, bit2, bit3 |
| `codebook.json` | Same codebook in JSON format (for downstream analysis) |
| `gene_to_transcript.json` | Gene name to Ensembl transcript ID mapping |
| `_unmapped_genes.txt` | Genes not found in the GENCODE FASTA |
| `_failed_genes.txt` | Genes where probe design failed (with reason) |
| `*_final_*.parquet` | Per-gene final probe Parquet files |
| `*_crawled.parquet` | Per-gene candidate probes (intermediate) |
| `*_screened_*.parquet` | Per-gene screened probes (intermediate) |

### Key Output Columns (_all_probes.csv)

| Column | Description |
|--------|-------------|
| `gene_name` | Gene symbol (e.g., Sox10) |
| `transcript_id` | GENCODE Ensembl transcript ID |
| `seq` | Final stitched probe sequence (readouts + padlock) |
| `splint` | Splint oligonucleotide sequence |
| `padlock` | Padlock oligonucleotide sequence |
| `code1`, `code2`, `code3` | Assigned codebook bit indices |

## Key Parameters

Parameters configured in `run_pipeline.py`:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `MIN_PROBES` | 30 | Minimum probes per gene (screening target) |
| `TARGET_PROBES` | 48 | Target probes per gene (construction target) |
| Restriction enzymes | BamHI, KpnI | Sites excluded from probe sequences |

Probe design parameters (hardcoded in the fishtools pipeline):

| Parameter | Value | Source File |
|-----------|-------|-------------|
| Probe length | 43-55 bp | `_crawler.py` |
| GC content | 30-70% | `_crawler.py` |
| Melting temperature (Tm) | 54-68 C | `_crawler.py` |
| Hairpin Tm limit | 50 C | `_crawler.py` |
| Formamide concentration | 40-50% | `candidates.py` |
| Bowtie2 seed length | 12 bp | `candidates.py` |
| Off-target Tm cutoff | 20 C | `_filtration.py` |
| Max hairpin (screening) | 32 C | `_filtration.py` |
| Overlap allowed | 2 bp | `_filtration.py` |

## Performance

| Platform | 766 Genes (8 workers) | 766 Genes (sequential) |
|----------|-----------------------|------------------------|
| macOS M4 Max | ~30-45 minutes | ~3-4 hours |
| Windows WSL2 | Not recommended (I/O bottleneck) | ~10-11 hours |

Some genes will fail probe design (~15-20% is typical). This is normal and usually caused by high off-target binding, short transcripts, or repetitive sequences. Failed genes are logged to `_failed_genes.txt` with the reason for failure.

**Tip for Windows/WSL users**: Copy the transcriptome database to the Linux-native filesystem (`/home/user/`) rather than using `/mnt/c/`. This avoids the WSL-to-NTFS I/O overhead and provides a 2-3x speedup.

## Key Source Files

| File | Purpose |
|------|---------|
| `run_pipeline.py` | End-to-end automation script |
| `fishtools/mkprobes/candidates.py` | Candidate generation + Bowtie2 alignment |
| `fishtools/mkprobes/screen.py` | Screening and tiling orchestration |
| `fishtools/mkprobes/utils/_crawler.py` | K-mer crawling algorithm |
| `fishtools/mkprobes/utils/_filtration.py` | Priority-based probe selection (DP) |
| `fishtools/mkprobes/utils/_alignment.py` | Bowtie2 / Jellyfish interface |
| `fishtools/mkprobes/utils/seqcalc.py` | Tm / hairpin thermodynamic calculations |
| `fishtools/mkprobes/codebook/finalconstruct.py` | Readout stitching + STARmap assembly |
| `fishtools/mkprobes/codebook/codebook.py` | Codebook generation (MHD codes) |

## Acknowledgments

- Original fishtools by [Chaichontat Sriworarat](https://github.com/chaichontat/fishtools) (Johns Hopkins University)
- Probe design methodology based on MERFISH / STARmap protocols
- Thermodynamic models: SantaLucia (1998), primer3

## License

GPL-3.0 (same as original fishtools)
