#!/usr/bin/env bash

# MIT License
#
# Copyright 2026 Broad Institute
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

set -euo pipefail

progname=$(basename "$0")
thisdir=$(realpath "$(dirname "${BASH_SOURCE[0]}")")

# Must match apptainer_cache_dir in repull_nextflow_image.sh.
apptainer_cache_dir=/broad/mccarroll/software/nextflow/apptainer
# Apptainer caches downloaded layers under $APPTAINER_CACHEDIR/cache.
export APPTAINER_CACHEDIR=$apptainer_cache_dir

function log () {
    printf '%s %s: %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$progname" "$*" >&2
}

function error_exit () {
    log "ERROR: $*"
    exit 1
}

# Nextflow's file name for an image, e.g. quay.io-broadinstitute-drop-seq_java-current.img
# Mirrors https://github.com/nextflow-io/nextflow/blob/v26.10.9/modules/nextflow/src/main/groovy/nextflow/container/SingularityCache.groovy#L77-L88
# Must match nextflow_image_name in repull_nextflow_image.sh.
function nextflow_image_name () {
    local name=$1
    name=${name#*://}
    name=${name//:/-}
    name=${name//\//-}
    echo "$name.img"
}

pull_timeout_mins=""
keep_days=""
default_cache_days=30
cache_days=$default_cache_days

function usage () {
    cat >&2 <<EOF
$*

USAGE: $progname [-e] [-t timeout] [-k keep_days] [-c cache_days] [-h]

Runs repull_nextflow_image.sh on each :current, :latest, or untagged image in the Nextflow Apptainer cache.
Then cleans apptainer's layer cache.

OPTIONS:
    -e:            Dry run: echo the commands instead of running them.
    -t timeout:    Pull timeout in minutes.  Default: see repull_nextflow_image.sh
    -k keep_days:  Days to keep an image file after it stops being current.  Default: see repull_nextflow_image.sh
    -c cache_days: Days to keep cached layers.  Default: $default_cache_days
    -h:            Shows this help message.


EOF
}

echo=""

# shellcheck disable=SC2209
while getopts ":et:k:c:h" options; do
    case $options in
        e ) echo=echo;;
        t ) pull_timeout_mins=$OPTARG;;
        k ) keep_days=$OPTARG;;
        c ) cache_days=$OPTARG;;
        h ) usage
            exit 0;;
        \?) usage
            exit 1;;
        * ) usage
            exit 1;;
    esac
done
shift $((OPTIND - 1))

if [[ $# != 0 ]]; then
    usage "ERROR: Incorrect number of arguments."
    exit 1
fi

if [[ $(whoami) != 'dropseq' ]]; then
    error_exit "Only user dropseq can repull images"
fi

repull_command=("$thisdir/repull_nextflow_image.sh")
if [[ -n $pull_timeout_mins ]]; then
    repull_command+=(-t "$pull_timeout_mins")
fi
if [[ -n $keep_days ]]; then
    repull_command+=(-k "$keep_days")
fi
if [[ -n $echo ]]; then
    repull_command+=(-e)
fi

failed_images=""
for image_file in "$apptainer_cache_dir"/*.img; do
    name=$(basename "$image_file")
    # One image can have a symlink, digest files, and pulled-by-tag files.
    # Skip all but the symlink, e.g. quay.io-broadinstitute-drop-seq_java-current.img, so each image is checked once.
    # Also skip other files named by digest, which never changes, so there is nothing to repull.
    # e.g. quay.io-broadinstitute-drop-seq_java@sha256-0123...img
    # or community-cr-prod.seqera.io-docker-registry-v2-blobs-sha256-08-0861...-data.img
    if [[ $name == *sha256-*.img || $name == *.pulled-by-tag.*.img ]]; then
        continue
    fi
    # Skip the literal '*.img', which bash leaves as the loop's only value when no file matches.
    if [[ ! -e $image_file && ! -L $image_file ]]; then
        continue
    fi
    if [[ ! -e $image_file ]]; then
        log "ERROR: $image_file is a symlink to a missing file: $(readlink "$image_file")"
        failed_images+=$'\n'"    $image_file"
        continue
    fi

    if ! deffile=$(apptainer inspect --deffile "$image_file"); then
        log "ERROR: Could not inspect $image_file"
        failed_images+=$'\n'"    $image_file"
        continue
    fi
    # Retrieve the "from:" line apptainer records when it pulls, e.g. quay.io/broadinstitute/drop-seq_java:current
    from=$(sed -n 's/^from:[[:space:]]*//p' <<< "$deffile")
    if [[ -z $from ]]; then
        log "ERROR: $image_file does not record the image it was pulled from"
        failed_images+=$'\n'"    $image_file"
        continue
    fi

    # The image is the repository from "from:" plus the tag from the file name.
    # "from:" may have a digest, or another tag of the same digest, as apptainer reuses images it built before.
    # e.g. quay.io/broadinstitute/drop-seq_java@sha256:0123... or quay.io/broadinstitute/drop-seq_java:latest
    repository=${from%@*}
    if [[ ${repository##*/} == *:* ]]; then
        repository=${repository%:*}
    fi

    # Docker Hub has several aliases for one repository, e.g. alpine and docker.io/library/alpine.
    # The Nextflow container directives may use any of aliases.
    repositories=("$repository")
    dockerhub_repository=${repository#docker.io/}
    dockerhub_repository=${dockerhub_repository#index.docker.io/}
    dockerhub_repository=${dockerhub_repository#library/}
    # A Docker Hub repository has no registry, i.e. no first component with a dot.
    if [[ $dockerhub_repository != */* || ${dockerhub_repository%%/*} != *.* ]]; then
        dockerhub_aliases=()
        for prefix in "" docker.io/ index.docker.io/; do
            dockerhub_aliases+=("$prefix$dockerhub_repository")
            # Official images, e.g. alpine, are also under library/.
            if [[ $dockerhub_repository != */* ]]; then
                dockerhub_aliases+=("${prefix}library/$dockerhub_repository")
            fi
        done
        repositories=("${dockerhub_aliases[@]}")
    fi

    # The tag is the rest of the file name, e.g. "current" in quay.io-broadinstitute-drop-seq_java-current.img
    file_name=${name%.img}
    image=""
    for repository in "${repositories[@]}"; do
        repository_name=$(nextflow_image_name "$repository")
        repository_name=${repository_name%.img}
        if [[ $file_name == "$repository_name" ]]; then
            # No tag, which docker reads as :latest.
            image=$repository
            break
        fi
        if [[ $file_name == "$repository_name"-* ]]; then
            image=$repository:${file_name#"$repository_name"-}
            break
        fi
    done
    if [[ -z $image ]]; then
        log "ERROR: $image_file is not named for the image it was pulled from: $from"
        failed_images+=$'\n'"    $image_file"
        continue
    fi

    tag=""
    if [[ ${image##*/} == *:* ]]; then
        tag=${image##*:}
    fi
    if [[ $tag != current && $tag != latest && -n $tag ]]; then
        log "Skipping $image_file, which is not :current, :latest, or untagged"
        continue
    fi
    # repull_nextflow_image.sh fails unless this user owns or can write the file, so warn instead.
    if [[ ! -O $image_file && ! -w $image_file ]]; then
        log "WARNING: Skipping $image_file, which is owned by another user, so it cannot be replaced with a symlink."
        continue
    fi

    if ! $echo "${repull_command[@]}" "$image"; then
        failed_images+=$'\n'"    $image"
    fi
done

# Remove cached layers older than cache_days.
# Layers are only used while pulling, so running jobs are not affected.
cache_clean_failed=false
if ! $echo apptainer cache clean --force --days "$cache_days"; then
    log "ERROR: Failed to clean the apptainer cache in $APPTAINER_CACHEDIR"
    cache_clean_failed=true
fi

if [[ -n $failed_images ]]; then
    log "ERROR: Failed:$failed_images"
fi
if [[ -n $failed_images || $cache_clean_failed == true ]]; then
    exit 1
fi
