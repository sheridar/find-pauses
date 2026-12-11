# ===== Functions to execute python rules ======================================

# Rules using the 'run' directive will not get executed in the provided
# docker container. As a workaround, these rules are written as functions
# that get passed to python using the 'shell' directive.


import gzip
import re
import os
import random


def _cutadapt_summary(input, output):
    with open(output, "w") as out:
        for file in input:
            name = os.path.basename(file)
            name = re.sub("_cutadapt_stats.txt", "", name)
    
            for line in open(file, "r"):
                match = re.search("Pairs | pairs |with adapter", line)
    
                if match:
                    num = re.search("(?<=: |[ ]{2})[0-9,]+", line)
                    num = re.sub(",", "", num.group(0))
                    met = re.search("[\w\(\) ]+:", line).group(0)
                    met = re.sub(":", "", met)
                    met = met.strip()
    
                    out.write("%s\t%s\t%s\n" % (name, met, num))


def _bowtie_summary(input, output):
    with open(output, "w") as out:
        for file in input:
            name = os.path.basename(file)
            name = re.sub("_bowtie_stats.txt", "", name)
    
            for line in open(file, "r"):
                line  = re.sub("; of these:", "", line.strip())
                line  = re.sub(" \([0-9\.%]+\)", "", line)
                words = line.split(" ")
                num   = words[0]
                met   = words[1:]
                met   = " ".join(met)
    
                out.write("%s\t%s\t%s\n" % (name, met, num))


def _dedup_summary(input, output):
    with open(output, "w") as out:
        metrics = [
            "Input Reads: [0-9]+",
            "Number of reads out: [0-9]+",
            "Total number of positions deduplicated: [0-9]+",
            "Mean number of unique UMIs per position: [0-9\.]+",
            "Max. number of unique UMIs per position: [0-9]+"
        ]
    
        for file in input:
            name  = os.path.basename(file)
            name  = re.sub("_dedup_stats.txt", "", name)
    
            for line in open(file, "r"):
                for metric in metrics:
                    met = re.search(metric, line)
    
                    if met:
                        met = met.group(0)
                        num = re.search("[0-9\.]+$", met).group(0)
                        met = re.sub(": [0-9\.]+$", "", met)
    
                        out.write("%s\t%s\t%s\n" % (name, met, num))


def _subsample_1(input, output, group):
    d = dict()
    
    # Identify file with smallest number of reads
    for file in input:
        f  = gzip.open(file)
        c  = 0
        nm = os.path.basename(file)
        nm = re.sub("_shift.bed.gz", "", nm)
    
        for l in f:
            c += 1
    
        if nm not in d:
            d[nm] = c
    
    min_reads = min(d.values())
    
    with open(output, "w") as out:
        for k in d.keys():
            out.write("%s\t%s\tFiltered reads\t%s\n" % (group, k, d[k]))
            out.write("%s\t%s\tSampled reads\t%s\n" % (group, k, min_reads))


# Read sampled read counts from summary file
# returns dictionary with the count for each sample (or gene)
def _get_sampled_reads(summary):
    d = dict()

    with open(summary, "r") as f:
        for l in f:
            l = l.rstrip("\n").split("\t")

            if l[2] == "Sampled reads":
                d[l[1]] = int(l[3])

    return d


def _subsample_2(summary):
    MIN_READS = min(_get_sampled_reads(summary).values())
    
    print(MIN_READS)


def _gene_subsample_1(input, output, group):
    # Get list of genes present in the first input file
    # could use any file in the group
    with gzip.open(input[0], "rt") as f:
        genes = [l.strip().split("\t")[3] for l in f]
    
    # Create set with counts for each gene and sample file
    for gene in genes:
        gene_set = set()
    
        for file in input:
            f = gzip.open(file, "rt")
    
            found = False
    
            for l in f:
                l = l.strip().split("\t")
                g = l[3]
                c = int(l[6])
    
                if g == gene:
                    gene_set.add(c)
    
                    found = True
    
                    break
    
            if not found:
                gene_set.add(0)  # report 0 counts if gene not found
    
        min_reads = min(gene_set)
    
        # Save minimum counts in summary file
        with open(output, "a") as out:
            out.write("%s\t%s\tSampled reads\t%s\n" % (group, gene, min_reads))


def _gene_subsample_2(reads, tmp, summary, read_file):
    # Minimum number of reads aligning to each gene for the subsampling group
    GENE_SUB_DICT = _get_sampled_reads(summary)
    
    # Create dictionary containing reads to use for subsampling
    reads = gzip.open(reads, "rt")
    
    READS_DICT = dict()
    
    # Each line contains the read fields followed by the region fields
    # * the number of read fields is the number of columns in the original
    #   reads file (read_file), the region name is the 4th region field
    # * only the read fields are written to the output file
    with gzip.open(read_file, "rt") as f:
        n_read_cols = len(f.readline().rstrip("\n").split("\t"))

    for l in reads:
        l    = l.strip().split("\t")
        gene = l[n_read_cols + 3]
        l    = "\t".join(l[:n_read_cols])
    
        if gene not in READS_DICT:
            READS_DICT[gene] = [l]
    
        else:
            READS_DICT[gene].append(l)
    
    # Subsample reads in READS_DICT and write bed file
    # pull minimum read count for the gene from GENE_SUB_DICT
    # * set the seed once so reads are sampled independently for each gene,
    #   setting the seed for each gene results in the same positions being
    #   sampled for every gene with the same number of reads
    random.seed(42)

    with open(tmp, "a") as out:
        for gene in READS_DICT.keys():
    
            MIN_READS = GENE_SUB_DICT[gene]
    
            if len(READS_DICT[gene]) > MIN_READS:
                READS_DICT[gene] = random.sample(READS_DICT[gene], MIN_READS)
    
            for l in READS_DICT[gene]:
                out.write("%s\n" % l)


