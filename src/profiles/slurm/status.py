#! /usr/bin/env python3

# Snakemake --cluster-status script for Slurm
# Usage: status.py JOBID
# Prints "success", "failed" or "running" for the job. Snakemake stops the
# workflow if this exits non-zero, so errors and missing records are reported
# as "running" and the job is checked again later.

import subprocess
import sys

# Slurm states, any other state is treated as still running
SUCCESS = {"COMPLETED"}

FAILED = {
    "BOOT_FAIL", "CANCELLED", "DEADLINE", "FAILED", "NODE_FAIL",
    "OUT_OF_MEMORY", "PREEMPTED", "REVOKED", "SPECIAL_EXIT", "TIMEOUT"
}


def run(cmd):
    """Return stdout of cmd, or None if it fails"""
    try:
        res = subprocess.run(
            cmd, stdout = subprocess.PIPE, stderr = subprocess.PIPE,
            universal_newlines = True, timeout = 20
        )
    except (OSError, subprocess.SubprocessError):
        return None

    if res.returncode != 0:
        return None

    return res.stdout


def get_state(jobid):
    """Return Slurm state from sacct, or from squeue if sacct has no record"""

    # -X only reports the job allocation, not the individual steps
    sacct = run(["sacct", "-j", jobid, "-X", "-n", "-P", "-o", "State"])
    lines = [l.strip() for l in (sacct or "").splitlines() if l.strip()]

    # Jobs can take a moment to appear in sacct
    if not lines:
        squeue = run(["squeue", "-h", "-j", jobid, "-o", "%T"])
        lines  = [l.strip() for l in (squeue or "").splitlines() if l.strip()]

        # Snakemake only reads stdout
        if sacct is None and squeue is None:
            print(
                "WARNING: sacct and squeue failed for job " + jobid +
                ", reporting it as running", file = sys.stderr
            )

    if not lines:
        return None

    # e.g. "CANCELLED by 1234"
    return lines[-1].split()[0]


def status(state):
    if state in SUCCESS:
        return "success"

    if state in FAILED:
        return "failed"

    return "running"


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: status.py JOBID")

    # sbatch --parsable can print "jobid;cluster"
    jobid = sys.argv[1].split(";")[0].strip()

    print(status(get_state(jobid)))
