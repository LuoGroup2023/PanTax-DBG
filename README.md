# PanTax-DBG: species- and strain-level profiling for paired-end short-read metagenomes

[![BioConda Install](https://img.shields.io/conda/dn/bioconda/pantax-dbg.svg?style=flag&label=BioConda%20install)](https://anaconda.org/bioconda/pantax-dbg)
[![Bioconda](https://img.shields.io/conda/vn/bioconda/pantax-dbg.svg)](https://anaconda.org/bioconda/pantax-dbg)
[![GitHub release (latest by date)](https://img.shields.io/github/v/release/LuoGroup2023/PanTax-DBG)](https://github.com/LuoGroup2023/PanTax-DBG/releases/)
[![GitHub Downloads](https://img.shields.io/github/downloads/LuoGroup2023/PanTax-DBG/total.svg?style=social&logo=github&label=Download)](https://github.com/LuoGroup2023/PanTax-DBG/releases)
[![License](https://img.shields.io/github/license/LuoGroup2023/PanTax-DBG)](https://www.gnu.org/)
[![GitHub stars](https://img.shields.io/github/stars/LuoGroup2023/PanTax-DBG?color=yellow)](https://github.com/LuoGroup2023/PanTax-DBG/stargazers)
[![GitHub forks](https://img.shields.io/github/forks/LuoGroup2023/PanTax-DBG?color=lightblue&label=fork)](https://github.com/LuoGroup2023/PanTax-DBG/network/members) 

**PanTax-DBG** is a metagenomic profiler for estimating **species-level** and **strain-level** relative abundance from **paired-end short-read sequencing data**. It combines high-recall taxonomic candidate screening with colored compacted de Bruijn graph (ccDBG) refinement, enabling profiling across low- to high-abundance microbial signals.



---

## Contents

- [Installation](#installation)
  - [Install with Conda](#install-with-conda)
  - [Install the current GitHub revision](#install-the-current-github-revision)
- [Commands](#commands)
- [Included example data](#included-example-data)
- [Quick start with the included example](#quick-start-with-the-included-example)
  - [1. Build a reference database](#1-build-a-reference-database)
  - [2. Profile paired-end reads](#2-profile-paired-end-reads)
- [Input file formats](#input-file-formats)
  - [`exampleDB_input_genomes.txt`](#exampledb_input_genomestxt)
  - [`example_profile_genome_info.txt`](#example_profile_genome_infotxt)
  - [`HRGM2_example.nodes.dmp` and `HRGM2_example.names.dmp`](#hrgm2_examplenodesdmp-and-hrgm2_examplenamesdmp)
  - [`my_genome_sizes.ncbi.tsv.gz`](#my_genome_sizesncbitsvgz)
- [Output files](#output-files)
  - [`species_abundance.txt`](#species_abundancetxt)
  - [`strain_abundance.txt`](#strain_abundancetxt)
  - [`tax_profile_strain.tre`](#tax_profile_straintre)
- [Temporary files and local scratch space](#temporary-files-and-local-scratch-space)
- [License](#license)

---

## Installation

### Install with Conda

PanTax-DBG is available from Bioconda for Linux. Install it with `conda-forge` ahead of `bioconda` under strict channel priority:

```bash
conda create -n pantaxdbg_env pantax-dbg \
    --channel conda-forge \
    --channel bioconda \
    --strict-channel-priority

conda activate pantaxdbg_env

pantax-dbg -h
```

The Conda package provides the PanTax-DBG command-line interface and its runtime dependencies. After activating the environment, run `pantax-dbg -h` to check the installation. `pantax-dbg build-custom` locates its bundled database builder automatically.

### Install the current GitHub revision

Use this route when you want the latest repository code rather than only the released Conda package. First complete the Conda installation above and keep the environment activated. Then run:

```bash
git clone https://github.com/LuoGroup2023/PanTax-DBG.git
cd PanTax-DBG
python -m pip install --no-deps .
pantax-dbg -h
```

This keeps the runtime components supplied by the Conda environment and updates the PanTax-DBG Python interface and workflow code from the repository checkout.

---

## Commands

PanTax-DBG provides two public commands:

```text
usage: pantax-dbg [-h] <command> ...

PanTax-DBG: a robust and accurate species-level metagenomic profiler.

positional arguments:
  <command>
    build-custom  Build custom PanTax-DBG databases.
    profile       Profile reads against custom databases.
```

```bash
pantax-dbg build-custom -h
pantax-dbg profile -h
```

| Command | Purpose |
| --- | --- |
| `pantax-dbg build-custom` | Build a custom taxonomic reference database from genome sequences and taxonomy files. |
| `pantax-dbg profile` | Estimate species- and strain-level relative abundance from paired-end short reads. |

---

## Included example data

The repository contains a compact runnable example under `example/`. The example is intentionally small (approximately 3 MB) and is meant for installation checks and command-line familiarization rather than biological benchmarking.

```text
example/
├── exampleDB_input_genomes.txt
├── example_profile_genome_info.txt
├── genome/
├── HRGM2_example.names.dmp
├── HRGM2_example.nodes.dmp
├── my_genome_sizes.ncbi.tsv.gz
├── README.md
├── read1.fq
└── read2.fq
```

| File or directory | Description |
| --- | --- |
| `genome/` | Four genome FASTA files used to build the toy example database. |
| `exampleDB_input_genomes.txt` | Headerless input manifest for `pantax-dbg build-custom`. |
| `HRGM2_example.nodes.dmp`, `HRGM2_example.names.dmp` | Taxonomy files used during database construction. |
| `my_genome_sizes.ncbi.tsv.gz` | Species genome-size information used for abundance calculation. |
| `read1.fq`, `read2.fq` | Small paired-end toy reads generated from the included genomes. |
| `example_profile_genome_info.txt` | Reference-genome information table used in profiling. |
| `README.md` | Step-by-step description of the included example. |
| `pantaxdbg_DB/` | Database directory created by the build command below. It is not required to be present before running the example. |
| `profile_res/` | Output directory created by the profiling command below. It is ignored by Git. |

---

## Quick start with the included example

Run the commands from the repository root:

```bash
cd PanTax-DBG
```

### 1. Build a reference database

```bash
mkdir -p example/pantaxdbg_DB

pantax-dbg build-custom \
    -k 31 \
    -w 51 \
    --verbose \
    --input-file example/exampleDB_input_genomes.txt \
    --taxonomy-files example/HRGM2_example.nodes.dmp example/HRGM2_example.names.dmp \
    --db-prefix example/pantaxdbg_DB/pantaxdbg_db \
    --level strain \
    --genome-size-files example/my_genome_sizes.ncbi.tsv.gz \
    -t 16 
```

Key options in this example:

| Option | Example value | Meaning |
| --- | --- | --- |
| `-k`, `--kmer-size` | `31` | k-mer size used to split reference sequences during database construction. |
| `-w`, `--window-size` | `51` | Window size used for minimizer-based database construction. |
| `--input-file` | `example/exampleDB_input_genomes.txt` | Headerless genome manifest with genome path, strain name and strain taxid. |
| `--taxonomy-files` | `nodes.dmp names.dmp` | Taxonomy structure and name files used to define the database hierarchy. |
| `--db-prefix` | `example/pantaxdbg_DB/pantaxdbg_db` | Output prefix for all database files generated by this command. |
| `--level` | `strain` | Maximum taxonomic level included in the database. |
| `--genome-size-files` | `example/my_genome_sizes.ncbi.tsv.gz` | Species genome-size table used for abundance normalization. |
| `-t`, `--threads` | `16` | Number of worker threads. |
| `--verbose` | enabled | Print more detailed progress information during database construction. |

The database prefix in this example is:

```text
example/pantaxdbg_DB/pantaxdbg_db
```

PanTax-DBG will generate database files associated with that prefix, including the files required for later profiling, such as:

```text
example/pantaxdbg_DB/pantaxdbg_db.hibf
example/pantaxdbg_DB/pantaxdbg_db.tax
```

For a large reference collection, database construction may require substantially more time and computational resources than this small tutorial.

### 2. Profile paired-end reads
> **Current public input type:** paired-end short reads (`-r read1.fq[.gz] -r read2.fq[.gz]`).

Materialize the example genome paths for the current checkout:

```bash
awk -v root="$(pwd)" 'BEGIN {FS=OFS="\t"} NR==1 {print; next} {$5=root "/" $5; print}' \
    example/example_profile_genome_info.txt \
    > example/example_profile_genome_info.local.txt
```

```bash
mkdir -p example/profile_res

pantax-dbg profile \
    -r example/read1.fq \
    -r example/read2.fq \
    --db-prefix example/pantaxdbg_DB/pantaxdbg_db \
    --strain-min-reads 5.0 \
    --strain-topk 5 \
    --strain-div 5.0 \
    --r1-large-n 100 \
    --r1-topk-large 10 \
    --r1-min-abundance 1e-7 \
    --ref-info example/example_profile_genome_info.local.txt \
    --output example/profile_res \
    --threads 16 \
    -k 31 
```

Key options in this example:

| Option | Example value | Meaning |
| --- | --- | --- |
| `-r`, `--reads` | `example/read1.fq`, `example/read2.fq` | Input paired-end reads. Provide the two mates consecutively in R1/R2 order. |
| `--db-prefix` | `example/pantaxdbg_DB/pantaxdbg_db` | Prefix of the database generated by `pantax-dbg build-custom`. |
| `--ref-info` | `example/example_profile_genome_info.local.txt` | Headered strain-to-species reference table with genome paths used for graph refinement. |
| `--output` | `example/profile_res` | Output directory for abundance profiles and intermediate reports. |
| `--threads` | `16` | Number of worker threads. |
| `-k`, `--kmer-size` | `31` | k-mer size used in the ccDBG-based profiling step. |
| `--species-min-reads` | `0.0` | Retain species with a read count above this threshold. |
| `--strain-min-reads` | `5.0` | Minimum assigned-read support required before strain-group ranking. |
| `--strain-topk` | `5` | Maximum number of retained strain groups per species after ranking. |
| `--strain-div` | `5.0` | Divisor used in the secondary strain-support filtering step. |
| `--r1-large-n` | `100` | Candidate-set size above which large-set candidate filtering is applied. |
| `--r1-topk-large` | `10` | Number of strain candidates retained per species in large-set mode. |
| `--r1-min-abundance` | `1e-7` | Minimum first-stage species relative abundance retained for graph refinement. |

The principal abundance outputs are:

```text
example/profile_res/species_abundance.txt
example/profile_res/strain_abundance.txt
example/profile_res/tax_profile_strain.tre
```

For a production run with more threads:

```bash
/usr/bin/time -v -o sample.time.log \
pantax-dbg profile \
    -r read1.fq.gz \
    -r read2.fq.gz \
    --db-prefix /path/to/pantaxdbg_db \
    --strain-min-reads 5.0 \
    --strain-topk 5 \
    --strain-div 5.0 \
    --r1-large-n 100 \
    --r1-topk-large 10 \
    --r1-min-abundance 1e-7 \
    --ref-info /path/to/example_profile_genome_info.txt \
    --output /path/to/sample_profile_res \
    --species-min-reads 0.0 \
    --species-min-abundance 0.0 \
    --threads 64 \
    -k 31 \
    2>&1 | tee sample.profile.log
```

---

## Input file formats

### `exampleDB_input_genomes.txt`

This file is used by:

```bash
pantax-dbg build-custom --input-file exampleDB_input_genomes.txt
```

It is a **headerless, tab-delimited** file with three columns:

| Column | Name | Description |
| --- | --- | --- |
| 1 | `genome_path` | Path to a reference genome FASTA file. Files may be gzip compressed (`.fna.gz`). |
| 2 | `strain_name` | Unique name/identifier assigned to the genome or strain. |
| 3 | `strain_taxid` | Strain-level taxonomy identifier used in the database. |

Example:

```text
example/genome/GENOME000067.fna.gz	GENOME000067	9000000060
example/genome/GENOME000081.fna.gz	GENOME000081	9000000074
example/genome/GENOME000090.fna.gz	GENOME000090	9000000083
```

Requirements:

- One genome per line.
- `strain_name` should be unique.
- `strain_taxid` should be unique and consistent with the supplied taxonomy files.
- Genome paths must be accessible during database construction.

### `example_profile_genome_info.txt`

This file is used by:

```bash
pantax-dbg profile --ref-info example_profile_genome_info.txt
```

It is a **headered, tab-delimited** reference information table. The example file uses the following columns:

| Column | Required | Description |
| --- | --- | --- |
| `strain_name` | Yes | Name of the strain/genome. |
| `strain_taxid` | Yes | Strain-level taxonomic identifier; must match candidate strain identifiers in the database. |
| `species_taxid` | Yes | Species-level taxonomic identifier. |
| `species_name` | Recommended | Human-readable species name. |
| `genome_path` | Yes | Path to the FASTA sequence for the corresponding strain/genome. |

Example format:

```text
strain_name	strain_taxid	species_taxid	species_name	genome_path
GENOME000067	9000000060	42335	Species_A	example/genome/GENOME000067.fna.gz
GENOME000081	9000000074	43549	Species_B	example/genome/GENOME000081.fna.gz
```

The `--ref-info` table must correspond to the same genome collection and taxonomy used when building the database. Absolute genome paths are recommended for production analyses. The quick-start command above creates a local copy with absolute paths while leaving the distributed example table unchanged.

### `HRGM2_example.nodes.dmp` and `HRGM2_example.names.dmp`

These are taxonomy files supplied to:

```bash
--taxonomy-files HRGM2_example.nodes.dmp HRGM2_example.names.dmp
```

They provide the taxonomic structure and names for the database identifiers. The taxonomy files must contain entries compatible with the strain and species taxonomic identifiers used in the genome manifest and profiling reference table.

### `my_genome_sizes.ncbi.tsv.gz`

This gzip-compressed, tab-delimited file provides species-level genome-size statistics for abundance estimation and is supplied through:

```bash
--genome-size-files my_genome_sizes.ncbi.tsv.gz
```

Columns:

| Column | Description |
| --- | --- |
| `#species_taxid` | Species-level taxonomic identifier. |
| `min_ungapped_length` | Minimum ungapped genome length represented for that species. |
| `max_ungapped_length` | Maximum ungapped genome length represented for that species. |
| `expected_ungapped_length` | Expected ungapped genome length used for abundance normalization. |
| `number_of_genomes` | Number of genomes represented for that species. |
| `method_determined` | Method or source used to determine the genome-size record. |

Example:

```text
#species_taxid	min_ungapped_length	max_ungapped_length	expected_ungapped_length	number_of_genomes	method_determined
19703	1745244	1762272	1753758	2	custom_example
21691	1717340	2019581	1868460	2	custom_example
```

---

## Output files

The species and strain abundance tables report relative-abundance proportions on a 0-1 scale. The final column of the optional strain-resolved tree uses the same scale.

PanTax-DBG reports a possible negative sample when the dynamic read-count threshold is below `1e-4` or the final strain profile has no reportable rows. Such runs write `species_abundance.txt` and `strain_abundance.txt` with their standard headers and zero data rows. The strain-level taxonomic tree file is empty.

### `species_abundance.txt`

A tab-delimited species-level abundance table with a header.

| Column | Description |
| --- | --- |
| `speciesID` | Species-level taxonomic identifier. |
| `abundance` | Estimated relative abundance of the species. |

Example:

```text
speciesID	abundance
19703	0.5158330999999999
21691	0.4841669
```

This is the recommended file for downstream species-level abundance analysis.

### `strain_abundance.txt`

A tab-delimited strain-level abundance table with a header.

| Column | Description |
| --- | --- |
| `strain_taxid` | Strain-level taxonomic identifier. |
| `strain_name` | Genome/strain name in the reference information table. |
| `abundance` | Estimated relative abundance of the strain. |

Example:

```text
strain_taxid	strain_name	abundance
9000023784	GENOME029482	0.2612231743
9000091645	GENOME127908	0.2546099257
9000024881	GENOME030794	0.2464849677
9000135004	GENOME204591	0.2376819323
```

This is the recommended file for downstream strain-level abundance analysis.

### `tax_profile_strain.tre`

An optional, headerless, tab-delimited hierarchical profile after strain-level abundance refinement. This file includes strain-resolved branches and uses a nine-column tree format.

| Column | Description |
| --- | --- |
| 1 | Taxonomic rank, including `strain` where applicable. |
| 2 | Taxonomic identifier. |
| 3 | Taxonomic lineage represented as taxonomic identifiers separated by pipe characters. |
| 4 | Taxon name. |
| 5 | Number of reads assigned uniquely to the taxon in the underlying taxonomic report. |
| 6 | Number of shared or redistributed reads assigned directly to the taxon. |
| 7 | Number of assignments contributed by descendant taxa. |
| 8 | Cumulative read support for the taxon and its descendants. |
| 9 | Final cumulative relative abundance after strain-level refinement, reported on a 0-1 scale. |

Example:

```text
root	1	1	root	0	0	240	240	1
no rank	4	1|4	cellular organisms	0	0	240	240	1
superkingdom	5	1|4|5	Archaea	0	0	120	120	0.5158331
phylum	24	1|4|5|24	Thermoplasmatota	0	0	120	120	0.5158331
class	217	1|4|5|24|217	Thermoplasmata	0	0	120	120	0.5158331
```

For downstream abundance analyses, use `species_abundance.txt` or `strain_abundance.txt`. Use `tax_profile_strain.tre` only when a hierarchical strain-resolved representation is required. Values may differ from exactly 1 at the root by negligible floating-point rounding.

---

## Temporary files and local scratch space

During graph refinement, PanTax-DBG may create temporary intermediate files. Use `--temp-dir` to direct temporary graph-building files to local scratch storage:

```bash
pantax-dbg profile \
    -r read1.fq.gz \
    -r read2.fq.gz \
    --db-prefix /path/to/pantaxdbg_db \
    --ref-info /path/to/example_profile_genome_info.txt \
    --output /path/to/profile_res \
    --temp-dir /tmp/pantax_dbg_${USER}_$$ \
    --threads 64 \
    -k 31
```

Using a local scratch filesystem such as `/tmp` can reduce I/O overhead on network-mounted storage. Make sure the selected location has sufficient available space for your sample and reference database.

---




## License

PanTax-DBG is distributed under the GNU General Public License v3.0 or later. See [`LICENSE`](LICENSE) for details.
