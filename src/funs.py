# ===== Functions for pipeline =================================================


import glob
import os
import re
import sys


# Remove duplicated items from list while maintaining order of list
def _get_uniq_list(list_in):
    seen = set()
    out = []
    
    for item in list_in:
        if item not in seen:
            seen.add(item)
            out.append(item)

    return(out)


# Find all fastqs matching sample name in provided directories
# * the fastq name must start with the sample name, only the file name is
#   checked so directory names are not matched
# * the sample name must be followed by "_" so a sample name that is the start
#   of another sample name (e.g. S1 and S10) does not match the other sample
def _sample_re(sample):
    sep = "" if sample.endswith("_") else "(?=_)"

    return "^" + re.escape(sample) + sep


# * fastqs that also match a longer sample name (e.g. KO and KO_R1) are left
#   for the longer sample
def _find_fqs(sample, dirs, samples = []):
    fq_pat   = _sample_re(sample) + r".+\.(fastq|fq)\.gz$"
    fq_paths = []
    longer   = [_sample_re(x) + r".*_(R[12]_001\.fastq|[12]\.fq)\.gz$" for x in samples if x not in [sample, sample + "_"] and x.startswith(sample)]
    
    for dir in dirs:
        all_files = glob.glob(os.path.abspath(os.path.join(dir, "*.gz")))
        paths     = [f for f in all_files if re.match(fq_pat, os.path.basename(f))]
        paths     = [f for f in paths if not any(re.match(x, os.path.basename(f)) for x in longer)]
    
        for path in paths:
            fq_paths.append(path)

    if not fq_paths:
        sys.exit("ERROR: no fastqs found for " + fq_pat + ".")

    return fq_paths


# Determine the suffix (e.g. fastq.gz) for a list of fastqs matching a single
# sample name the expectation is that all fastqs in the list will have the
# same suffix
def _get_fq_sfx(fqs):
    sfx = []
    
    for fq in fqs:
        if re.search(r"\.fastq\.gz$", fq):
            sf = ".fastq.gz"
    
        if re.search(r"\.fq\.gz$", fq):
            sf = ".fq.gz"
    
        sfx.append(sf)
    
    sfx = set(sfx)
    
    if len(sfx) > 1:
        sys.exit("ERROR: fastqs have different suffixes: " + ", ".join(fqs) + ".")
    
    sfx = list(sfx)[0]

    return sfx


# For the fastq suffix (e.g. fastq.gz) get the complete suffix for both reads
# (e.g. _R1_001.fastq.gz)
def _get_full_fq_sfxs(sfx):
    if sfx == ".fastq.gz":
        fq_sfx = ["_" + x + "_001" + sfx for x in ["R1", "R2"]]

    elif sfx == ".fq.gz":
        fq_sfx = ["_" + x + sfx for x in ["1", "2"]]

    else:
        fq_sfx = sfx

    return fq_sfx


# Get the fastq file for both reads for the provided sample name
def _get_fqs(sample, dirs, link_dir, full_name = False, samples = []):

    fq_paths = _find_fqs(sample, dirs, samples)
    
    sfx = _get_fq_sfx(fq_paths)

    sfxs = _get_full_fq_sfxs(sfx)

    # Find matching fastqs and create symlinks 
    fastqs = []
    
    for full_sfx in sfxs:
        fq_pat = _sample_re(sample) + ".*" + re.escape(full_sfx) + "$"
    
        fq = [f for f in fq_paths if re.match(fq_pat, os.path.basename(f))]
    
        # Check for duplicate paths
        if not fq:
            sys.exit("ERROR: no fastqs found for " + fq_pat + ".")
    
        if len(fq) > 1:
            sys.exit("ERROR: Multiple fastqs found for " + fq_pat + ".")
    
        fq = fq[0]
    
        fastq = os.path.basename(fq)

        # Create symlinks
        # * replace existing links that point to a different file, e.g. if
        #   RAW_DATA was changed or the original file was removed
        # * the new link is created with a temporary name and then renamed, so
        #   the link is always present for other jobs reading the fastq
        fq_lnk = os.path.join(link_dir, fastq)

        if not os.path.lexists(fq_lnk) or os.path.realpath(fq_lnk) != os.path.realpath(fq):
            tmp_lnk = fq_lnk + "." + str(os.getpid()) + ".tmp"

            os.symlink(fq, tmp_lnk)
            os.replace(tmp_lnk, fq_lnk)
    
        # Return fastq path or just the fastq name
        if full_name:
            fastqs.append(fq_lnk)
    
        else:
            fastqs.append(fastq)
    
    return fastqs


# Function to retrieve fastq paths
def _get_fq_paths(wildcards):
    fqs = _get_fqs(wildcards.sample, RAW_DATA, FASTQ_DIR, full_name = True, samples = SAMS_UNIQ)

    return fqs




# Genome config keys that hold reference file paths
# * Values can be a path, a list of paths, or a dict of paths
# * ref_dir and pause_regions are only used by the report, which resolves
#   them the same way (src/Rmds/analysis.Rmd)
REF_KEYS = [
    "INDEX", "CHROMS", "GTF", "GENES", "MASK", "GENE_SUBSAMPLE_BEDS",
    "META_BEDS", "META_MATRIX_BED", "TEST_GENES", "PAUSE_GENES", "PAUSE_MASK",
    "PAUSE_META_BEDS", "ref_dir", "pause_regions"
]


# Resolve reference paths in the genome config
# * Paths that do not start with "/" are relative to REF_DIR, absolute paths
#   are used as-is
# * The report's ref_dir defaults to REF_DIR
def _resolve_ref_paths(config):
    ref_dir = config.get("REF_DIR") or ""

    def _resolve(x):
        if isinstance(x, dict):
            return {k: _resolve(v) for k, v in x.items()}

        if isinstance(x, list):
            return [_resolve(v) for v in x]

        if isinstance(x, str) and ref_dir and not os.path.isabs(x):
            return os.path.join(ref_dir, x)

        return x

    for key in REF_KEYS:
        if config.get(key) is not None:
            config[key] = _resolve(config[key])

    # Set the default after resolving so REF_DIR is not added twice
    if not config.get("ref_dir") and ref_dir:
        config["ref_dir"] = ref_dir


# Check that the reference files exist, run after _resolve_ref_paths
# * Includes the report files, with paths built the same way as
#   src/Rmds/setup.Rmd and src/Rmds/analysis.Rmd
# * The bowtie2 index needs all .bt2 or all .bt2l files
def _check_ref_files(config, genome_config):
    files = []

    def _collect(x):
        if isinstance(x, dict):
            for v in x.values():
                _collect(v)

        elif isinstance(x, list):
            for v in x:
                _collect(v)

        elif x:
            files.append(str(x))

    for key in REF_KEYS:
        if key not in ("INDEX", "ref_dir"):
            _collect(config.get(key))

    ref_dir = config.get("ref_dir")

    if ref_dir:
        list_dir = ref_dir + "/" + config.get("list_dir", "")

        for key in ["chrom_sizes", "fasta"]:
            if config.get(key):
                files.append(ref_dir + "/" + config[key])

        for key in ["genes_5", "genes_3", "genes_zone", "genes_pause", "trxn_info"]:
            if config.get(key):
                files.append(list_dir + "/" + config[key])

        if config.get("exons"):
            files.append(list_dir + config["exons"])

    missing = [f for f in _get_uniq_list(files) if not os.path.isfile(f)]

    index   = config["INDEX"]
    bt2_sfx = [".1", ".2", ".3", ".4", ".rev.1", ".rev.2"]

    if not any(
        all(os.path.isfile(index + sfx + ext) for sfx in bt2_sfx)
        for ext in [".bt2", ".bt2l"]
    ):
        missing.append(index + ".*.bt2 (bowtie2 index)")

    if missing:
        sys.exit(
            "ERROR: reference files not found, check REF_DIR and the paths in "
            + genome_config + ":\n  " + "\n  ".join(missing)
        )
