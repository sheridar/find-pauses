#! /usr/bin/env bash

set -o pipefail -o errexit

mkdir -p logs rule_logs


# Set default inputs
install=0
dry_run=0
time=''

# Cluster and container settings, see src/configs/site.yaml
site='src/configs/site.yaml'


# Parse arguments
usage() {
    echo """
This will submit the pipeline to the SLURM job manager, before submitting
update the SAMPLES.yaml config file with the correct sample names and
paths. It is also helpful to first run this script using the '-d' option
to check for any potential issues with the input files.

USAGE
$0 [-h] [-d] [-i] [-t TIME] [-s SITE]

OPTIONS
-h, display this help message
-d, execute dry-run to test pipeline and print summary of jobs
-i, install python and snakemake dependencies in micromamba environment,
    this will result in the creation of a 'micromamba' folder in your
    home directory, this option only needs to be included for the first
    run
-t, time limit for the job that runs snakemake (format D-HH:MM:SS,
    default: controller time in the site config), the individual pipeline
    jobs use the limits in src/profiles/slurm/cluster.yaml
-s, site config with the Slurm and Singularity settings for your cluster
    (default: $site)

To stop the pipeline and cancel the jobs it submitted, use
'scancel --full --signal=INT JOBID' for the NET-seq job
    """
}

while getopts ":hdit:s:" args
do
    case "$args" in
        h)
            usage
            exit 0
            ;;
        d) dry_run=1 ;;
        i) install=1 ;;
        t) time="$OPTARG" ;;
        s) site="$OPTARG" ;;
        :)
            echo -e "\nERROR: -$OPTARG requires an argument"
            usage
            exit 1
            ;;
        *)
            usage
            exit 1
            ;;
    esac
done


# Read site config
# * Plain awk so this works on a login node without python or yq, it only
#   handles the simple 'section:' / '    key: value' layout of site.yaml
# * ${USER} and ${HOME} are expanded
if [ ! -f "$site" ]
then
    echo "ERROR: site config '$site' not found." >&2
    exit 1
fi

site_get() {
    local val

    val=$(awk -v sec="$1" -v key="$2" '
        /^[^[:space:]#]/ { s = $0; sub(/[[:space:]]*:.*/, "", s); next }

        s == sec && $0 ~ "^[[:space:]]+" key "[[:space:]]*:" {
            v = $0
            sub(/^[^:]*:[[:space:]]*/, "", v)
            sub(/[[:space:]]+#.*$/, "", v)
            sub(/[[:space:]]+$/, "", v)

            if (v ~ /^".*"$/ || v ~ /^\047.*\047$/) {
                v = substr(v, 2, length(v) - 2)
            }

            print v
            exit
        }' "$site")

    val="${val//'${USER}'/$USER}"
    val="${val//'${HOME}'/$HOME}"

    printf '%s' "$val"
}

ctrl_partition=$(site_get controller partition)
ctrl_qos=$(site_get controller qos)
ctrl_mem=$(site_get controller mem)
sing_cache=$(site_get singularity cache)
sing_bind=$(site_get singularity bind)

if [ -z "$time" ]
then
    time=$(site_get controller time)
fi

if [ -z "$sing_cache" ]
then
    echo "ERROR: singularity cache is not set in '$site'." >&2
    exit 1
fi

sing_args=''

if [ -n "$sing_bind" ]
then
    sing_args="--bind $sing_bind"
fi

# sbatch flags for the snakemake job, blank settings are left out
ctrl_args=()

[ -n "$ctrl_mem" ]       && ctrl_args+=("--mem=$ctrl_mem")
ctrl_args+=(--nodes=1 --ntasks=1)
[ -n "$ctrl_partition" ] && ctrl_args+=("--partition=$ctrl_partition")
[ -n "$ctrl_qos" ]       && ctrl_args+=("--qos=$ctrl_qos")
[ -n "$time" ]           && ctrl_args+=("--time=$time")


# Function to run snakemake
run_snakemake() {
    local install="$1"
    local dry_run="$2"
    local env_name="$3"
    local env_file="$4"
    local ssh_key_dir="$5"
    local site="$6"
    local sing_cache="$7"
    local sing_args="$8"

    # Build snakemake args
    local snake_args=''

    if [ "$dry_run" -eq 1 ]
    then
        local snake_args="--dry-run --quiet"
    fi

    # Install micromamba environment
    if [ "$install" -eq 1 ]
    then
        if ! command -v micromamba &> /dev/null
        then
            # yes exits with SIGPIPE when the installer finishes
            { yes "" || true; } \
                | bash <(curl -L micro.mamba.pm/install.sh) > /dev/null

            export PATH="$HOME/.local/bin:$PATH"
        fi

        export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:=$HOME/micromamba}"
        eval "$(micromamba shell hook --shell bash)"
        micromamba create -y -n "$env_name" -f "$env_file"
    fi

    # Activate micromamba environment if available
    if command -v micromamba &> /dev/null
    then
        export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:=$HOME/micromamba}"
        eval "$(micromamba shell hook --shell bash)"

        if [ -d "$MAMBA_ROOT_PREFIX/envs/$env_name" ]
        then
            micromamba activate "$env_name"
        fi
    fi

    # Check snakemake version
    local snake_ver=$(snakemake --version 2> /dev/null || true)

    if [[ ! "$snake_ver" =~ ^7\. ]]
    then
        echo "ERROR: snakemake 7.x is required, found '${snake_ver:-none}'. Run './run.sh -i' to install the '$env_name' micromamba environment." >&2
        exit 1
    fi

    snakemake $snake_args \
        --profile 'src/profiles/slurm' \
        --cluster-config 'src/profiles/slurm/cluster.yaml' \
        --cluster-config "$site" \
        --snakefile 'src/pipelines/net.snake' \
        --configfiles 'SAMPLES.yaml' 'src/configs/net.yaml' 'src/configs/pauses.yaml' \
        --singularity-prefix "$sing_cache" \
        --singularity-args "$sing_args" \
        --config SSH_KEY_DIR="$ssh_key_dir"
}


# Run the pipeline
function_def=$(declare -f run_snakemake)

export install
export dry_run
export function_def

sbatch \
    --job-name='NET-seq' \
    --output='logs/net_%j.out' \
    --error='logs/net_%j.err' \
    "${ctrl_args[@]}" <<EOF
#! /usr/bin/env bash

set -o nounset -o pipefail -o errexit -x

$function_def

run_snakemake \
    "$install" \
    "$dry_run" \
    'snakemake' \
    'env/snakemake.yml' \
    "$HOME/.ssh" \
    '$site' \
    '$sing_cache' \
    '$sing_args'
EOF