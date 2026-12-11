# NET-seq analysis workflow

This pipeline will process NET-seq data and identify pause sites.

<br>

## Getting started

1. Create a new repository using this template
2. Clone and navigate to the project directory
3. Specify sample names and modify pipeline parameters using the SAMPLES.yaml
   config file
4. Download the reference files and set `REF_DIR` in the genome config (see
   below)
5. Run the pipeline using the run.sh script, run `./run.sh -h` to view
   various options for running the pipeline, the first time use `./run.sh -i`
   to install snakemake

<br>

## Running on another cluster

The cluster and container settings are in `src/configs/site.yaml`, the
defaults are for Bodhi. Edit it, or pass a copy with `./run.sh -s FILE`.

* `__default__`: Slurm `account`, `partition` and `qos` for every pipeline
  job, all three must be set, the time limit for each rule is in
  `src/profiles/slurm/cluster.yaml`
* `controller`: `partition`, `qos`, `time` and `mem` for the job that runs
  snakemake, blank settings are left out, `-t` overrides `time`
* `singularity`: `cache` is the directory for the container image, `bind`
  is a comma-separated list of paths to mount in the container, this must
  include RAW_DATA, RESULTS, REF_DIR, any absolute reference paths outside
  REF_DIR and the targets of any symlinks in them

Reference files are set in the genome config (`src/configs/GRCh38.yaml`,
`src/configs/GRCm38.yaml`). A pipeline path that does not start with `/` is
relative to `REF_DIR`, an absolute path is used as-is. The report's
`ref_dir` defaults to `REF_DIR`, its other paths stay relative to `ref_dir`
or `list_dir`. The pipeline checks that every reference file and
the bowtie2 index exist before it starts.

The reference files for GRCh38 and GRCm38 can be downloaded from Zenodo
(https://doi.org/10.5281/zenodo.25107680). Extract the archives into one
directory and set `REF_DIR` to that directory. The code used to build them
is in the find-pauses-refs repository
(https://github.com/sheridar/find-pauses-refs/releases/tag/v1.0.0).

<br>

## Workflow

### Process reads

1. Run FastQC
1. Trim adapters
2. Align reads with bowtie2
3. Remove PCR duplicates based on UMI
4. Summarize read mapping with featureCounts
4. Subsample reads so samples within the same group have the same total
   number of aligned reads
5. Subsample reads so libraries within the same group have the same
   per-gene number of aligned reads for each provided subsampling region
6. Generate bigwigs
6. Generate bed files for metaplots
7. Check subsampling output files

### Identify pauses

1. Find pauses using bedgraph files
2. Filter for strong pauses
3. Identify reads that align to pauses
4. Generate bed files for metaplots
5. Create summary plots

<br>

## Output

* Summary plots (results/{PROJ}_analysis.html)
* URLs for bigwigs, subsampled so libraries that
  are being compared have the same number of reads (results/urls/{PROJ}_urls.tsv)
* URLs for bigwigs without read subsampling (results/urls/{PROJ}_nosub_urls.tsv)
* URLs for bigwigs without filtering for
  reads near protein coding genes and without subsampling
  (results/urls/{PROJ}_nofilt_urls.tsv)
* URLs for matrix files that can be used to
  generate metaplots (results/urls/{PROJ}_matrix_urls.tsv)

