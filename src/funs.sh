#! /usr/bin/env bash

FUNS_DIR=$(dirname "$(realpath "${BASH_SOURCE[0]}")")


# Count reads and normalize
# * runs in a subshell so the EXIT trap does not replace the caller's trap
intersect_reads() (
    local reads="$1"
    local region="$2"
    local threads="$3"
    local out="$4"
    local out_N="$5"
    local flags=$6

    # Temporary files are written to the output directory and removed on exit
    local tmp_dir
    tmp_dir=$(mktemp -d -p "$(dirname "$out")" tmp_bed.XXXXX)
    local tmp_1="$tmp_dir/reads.bed"
    local tmp_2="$tmp_dir/counts.bed"

    trap "rm -rf '$tmp_dir'" EXIT

    zcat "$reads" \
        > "$tmp_1"

    cat "$tmp_1" \
        | bedtools intersect -sorted -a "$region" -b - $flags \
        | sort -S1G --parallel="$threads" -k1,1 -k2,2n \
        > "$tmp_2"

    # Counts are added as the last column, this is column 7 for 6 column bed
    # files
    local count_col=$(head -n 1 "$tmp_2" | awk -F '\t' '{print NF}')

    "$FUNS_DIR/norm_bed" "$tmp_1" "$tmp_2" ${count_col:-7} -len \
        | sort -S1G --parallel="$threads" -k1,1 -k2,2n \
        | pigz -p "$threads" \
        > "$out_N"

    cat "$tmp_2" \
        | pigz -p "$threads" \
        > "$out"
)


# Create bigwigs
# * runs in a subshell so the EXIT trap does not replace the caller's trap
create_bigwig() (
    local reads="$1"
    local strand="$2"
    local mtplyr="$3"
    local bg="$4"
    local bg_N="$5"
    local bw="$6"
    local chroms="$7"
    local threads="$8"

    # Temporary files are written to the output directory and removed on exit
    local tmp_dir
    tmp_dir=$(mktemp -d -p "$(dirname "$bw")" tmp_bw.XXXXX)
    local tmp_1="$tmp_dir/reads.bed"
    local tmp_2="$tmp_dir/counts.bedgraph"
    local tmp_3="$tmp_dir/norm.bedgraph"

    trap "rm -rf '$tmp_dir'" EXIT

    zcat -f "$reads" \
        > "$tmp_1"

    cat "$tmp_1" \
        | sort -S1G --parallel="$threads" -k1,1 -k2,2n \
        | bedtools genomecov -bg $strand -i - -g "$chroms" \
        > "$tmp_2"

    "$FUNS_DIR/norm_bed" "$tmp_1" "$tmp_2" 4 \
        | sort -S1G --parallel="$threads" -k1,1 -k2,2n \
        | awk -v mtplyr="$mtplyr" -v OFS="\t" '{$4 = $4 * mtplyr; print}' \
        > "$tmp_3"
    
    # bedGraphToBigWig fails for an empty bedGraph, so if there are no reads
    # for the strand write a bigwig with a single zero value
    # * computeMatrix --skipZeros still fails for an all-zero bigwig, so an
    #   empty strand still fails at metaplot_matrices
    local bw_in="$tmp_3"

    if [ ! -s "$tmp_3" ]
    then
        local bw_in="$tmp_dir/empty.bedgraph"

        head -n 1 "$chroms" \
            | awk -v OFS="\t" '{print $1, 0, 1, 0}' \
            > "$bw_in"
    fi

    bedGraphToBigWig \
        "$bw_in" \
        "$chroms" \
        "$bw"

    cat "$tmp_2" \
        | pigz -p "$threads" \
        > "$bg"

    cat "$tmp_3" \
        | pigz -p "$threads" \
        > "$bg_N"
)


# Write URLs
create_urls() {
    local paths=$1
    local ssh="$2"
    local ssh_key_dir="$3"
    local url="$4"
    local url_file="$5"
    local grp_re="${6:-}"

    local header="URL\tSAMPLE\tSTRAND"
    local cmd='echo -e $bw_url\\t$sam\\t$strand'

    # Upload mode
    # * remote: SSH is host:dir, transfer files with rsync
    # * local:  SSH is a directory, copy files there
    # * none:   SSH is blank, write local file paths
    local mode="remote"

    if [ -z "$ssh" ]
    then
        local mode="none"

    elif [[ ! "$ssh" =~ ^[^/:]+: ]]
    then
        local mode="local"
    fi

    # When running in docker container $HOME becomes workflow working directory
    # need to link .ssh folder to ensure ssh credentials are available within
    # container
    if [ "$mode" = "remote" ] && [ ! -d "$HOME/.ssh" ] && [ ! -L "$HOME/.ssh" ]
    then
        ln -s "$ssh_key_dir" "$HOME"
    fi

    if [ ! -z "$grp_re" ]
    then
        local header="${header/STRAND/GROUP\\\tSTRAND}"
        local cmd="${cmd/strand/grp\\\\t\$strand}"
    fi

    if [ ! -s "$url_file" ]
    then
        echo -e "$header" \
            > "$url_file"
    fi

    # Create remote directory if it does not exist
    # add trailing slash to ssh path to ensure symlink is not overwritten
    # by rsync
    local ssh="$ssh/"

    if [ "$mode" = "remote" ]
    then
        local hostname=$(echo "$ssh" | cut -d ':' -f 1)
        local hostdir=$(echo "$ssh" | cut -d ':' -f 2-)

        ssh -o StrictHostKeyChecking=no "$hostname" "
        if [ ! -d \"\$(readlink -f $hostdir)\" ];
        then
            mkdir -p -m 755 $hostdir;
        fi
        "

    elif [ "$mode" = "local" ]
    then
        mkdir -p -m 755 "$ssh"
    fi

    # Transfer bigwigs to amc-sandbox
    for path in $paths
    do
        local bw=$(basename "$path")
        local bw_url="$url/$bw"
        local strand=$(echo "$bw" | grep -oP "(?<=_)[a-zA-Z]+(?=.[a-z]+$)")
        local sffx="$strand"
        
        if [ ! -z "$grp_re" ]
        then
            local grp=$(echo "$bw" | grep -oP "(?<=-)""$grp_re""(?=_"$strand".[a-z]+$)")
            local sffx="$grp"
        fi
        
        local sam=$(echo "$bw" | grep -oP ".+(?<=[_-])""$sffx")

        if [ "$mode" = "remote" ]
        then
            rsync -e 'ssh -o StrictHostKeyChecking=no' --perms --chmod=ugo+r "$path" "$ssh"

        elif [ "$mode" = "local" ]
        then
            cp "$path" "$ssh"
            chmod ugo+r "$ssh$bw"

            # Use local path if no URL is provided
            if [ -z "$url" ]
            then
                local bw_url=$(realpath "$ssh$bw")
            fi

        else
            local bw_url=$(realpath "$path")
        fi

        eval "$cmd" \
            >> "$url_file"
    done
}


