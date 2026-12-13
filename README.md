# tb-run

Snakemake workflow that downloads public *Mycobacterium tuberculosis* sequencing runs
from ENA/SRA and profiles each one for drug resistance and lineage with
[TB-Profiler](https://github.com/jodyphelan/TBProfiler), at the scale of tens of
thousands of genomes on an HPC cluster.

It produced the genotype calls behind
[neural-tbprof](https://github.com/Nabil-Islam/neural-tbprof): about 45,700 Illumina
runs with phenotypic drug-susceptibility data (44,710 passing QC) plus Nanopore runs
from paired head-to-head studies.

The workflow is adapted from an earlier pipeline by Dr. Michael Hall, extended for
this project's sample sets, download fallbacks and run-level QC.

## What it does

For every run in the sample sheets, one Snakemake job:

1. downloads the FASTQs with [fastq-dl](https://github.com/rpetit3/fastq-dl), trying ENA
   first and falling back to SRA, and drops any corrupt `.fastq.gz`;
2. validates the run's layout (paired, single-end, or paired with an orphan file)
   against the ENA run metadata;
3. runs `tb-profiler profile` (Illumina or Nanopore mode);
4. writes the JSON report and run info, and cleans up the reads, so disk use stays flat
   however many runs are queued.

Per-technology reports are then combined into one `summary.csv`.

```
sample sheets ──► download_verify_predict (one job per run) ──► combine_tbprofiler_reports
                   fastq-dl ─► validate ─► tb-profiler            results/amr_predictions/
                                                                  tbprofiler/{tech}/summary.csv
```

## Layout

```
Snakefile                     Workflow definition
config/config.yaml            Sample sheet paths, coverage threshold, containers
config/*.samplesheet*.csv     Run / sample / BioProject sheets with phenotypes
config/samplesheets/          Per-study source tables the sheets were built from
config/fq-dl-tbprof.def       Apptainer/Singularity definition (fastq-dl + TB-Profiler)
workflow/envs/                Conda environment for TB-Profiler
workflow/scripts/             Report combining, run validation, SLURM submit scripts
workflow/scripts/qc/          Helpers to flag odd ENA layouts, low depth and orphan reads
resources/                    H37Rv reference (NC_000962.3), WHO catalogue, expert rules
```

## Running it

```bash
mamba env create -f environment.yaml && mamba activate tb-run

# dry run: list the jobs that would be submitted
snakemake -n

# on a SLURM cluster (adjust partition, account and bind path first)
sbatch workflow/scripts/snake_submit.sh
```

`snake_submit.sh` runs the Snakemake controller as a SLURM job with up to 200 jobs in
flight. It expects a Snakemake SLURM profile; the cluster-specific values (partition, account,
bind path) are at the top of the script.

## Data sources

Run accessions and phenotypes come from published studies and public collections
(WHO, CRyPTIC, GenTB, and individual studies listed in `config/samplesheets/`).
All sequencing data is public on ENA/SRA.
