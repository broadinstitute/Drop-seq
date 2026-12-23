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

default_pull_timeout_mins=360
default_keep_days=30
pull_timeout_mins=$default_pull_timeout_mins
keep_days=$default_keep_days

function usage () {
    cat >&2 <<EOF
$*

USAGE: $progname [-e] [-t timeout] [-k keep_days] [-h] image

Pulls an image into the Nextflow Apptainer cache when its tag points to a new digest.

ARGUMENTS:
    image:         Image as written in the Nextflow config, e.g. quay.io/broadinstitute/drop-seq_java:current

OPTIONS:
    -e:            Dry run: echo the commands that would change the cache.
    -t timeout:    Pull timeout in minutes.  Default: $default_pull_timeout_mins
    -k keep_days:  Days to keep an image file after it stops being current.  Default: $default_keep_days
    -h:            Shows this help message.


EOF
}

echo=""

# shellcheck disable=SC2209
while getopts ":et:k:h" options; do
    case $options in
        e ) echo=echo;;
        t ) pull_timeout_mins=$OPTARG;;
        k ) keep_days=$OPTARG;;
        h ) usage
            exit 0;;
        \?) usage
            exit 1;;
        * ) usage
            exit 1;;
    esac
done
shift $((OPTIND - 1))

if [[ $# != 1 ]]; then
    usage "ERROR: Incorrect number of arguments."
    exit 1
fi

image=$1

local_tmp_dir=/broad/hptmp/dropseq/nextflow/tmp
# Must match apptainer_cache_dir in repull_nextflow_images.sh.
apptainer_cache_dir=/broad/mccarroll/software/nextflow/apptainer

function log () {
    printf '%s %s: %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$progname" "$*" >&2
}

function error_exit () {
    log "ERROR: $*"
    exit 1
}

if [[ $(whoami) != 'dropseq' ]]; then
    error_exit "Only user dropseq can repull images"
fi

# Nextflow's file name for an image, e.g. quay.io-broadinstitute-drop-seq_java-current.img
# Mirrors https://github.com/nextflow-io/nextflow/blob/v26.10.9/modules/nextflow/src/main/groovy/nextflow/container/SingularityCache.groovy#L77-L88
# Must match nextflow_image_name in repull_nextflow_images.sh.
function nextflow_image_name () {
    local name=$1
    name=${name#*://}
    name=${name//:/-}
    name=${name//\//-}
    echo "$name.img"
}

export APPTAINER_CACHEDIR=$apptainer_cache_dir
export APPTAINER_TMPDIR=$local_tmp_dir
export PROOT_TMP_DIR=$local_tmp_dir
export TMPDIR=$local_tmp_dir

# Removes the temporary image and symlink on exit.
function cleanup () {
    rm -f "$tmp_image"
    rm -f "$tmp_link"
}

# Pulls latest_image to image_file.
# Pulls to a temporary file first, so Nextflow never sees a partial image.
function pull_image () {
    local pull_uri=docker://$latest_image
    log "Pulling $pull_uri to $image_file"
    # --disable-cache builds the image from the registry.
    # Otherwise apptainer may copy an image it built for the same digest, whose "from:" names another tag or alias.
    if ! $echo timeout "${pull_timeout_mins}m" apptainer --silent pull --disable-cache "$tmp_image" "$pull_uri"; then
        error_exit "Failed to pull $pull_uri"
    fi

    # Use a hard link, not mv.
    # mv would replace a digest file another run just pulled and symlinked.
    # On NFS that breaks jobs using it on other hosts.
    # ln fails instead if the name exists, and is atomic, even over NFS.
    if [[ -n $echo ]]; then
        echo ln "$tmp_image" "$image_file"
        echo rm "$tmp_image"
        return 0
    fi
    # If another run already created the file, use it.
    if ! ln "$tmp_image" "$image_file" && [[ ! -f $image_file ]]; then
        error_exit "Could not create $image_file"
    fi
    rm "$tmp_image"
}

# Points image_link at image_file.
# The new symlink is renamed over the old one, so the name Nextflow uses always exists.
function link_image () {
    local pulled_by_tag_file
    if [[ -e $image_link ]]; then
        # Record when the old file stopped being current, for remove_old_files.
        # touch modifies the original file, not the symlink.
        $echo touch "$image_link"
        if [[ ! -L $image_link ]]; then
            # A regular file, e.g. pulled by Nextflow, by tag, so its digest is unknown.
            # A second name, a hard link, keeps it for jobs using it until remove_old_files deletes it.
            pulled_by_tag_file=$image_base.pulled-by-tag.$(date '+%Y%m%d%H%M%S').img
            log "Hard linking $pulled_by_tag_file to $image_link"
            $echo ln "$image_link" "$pulled_by_tag_file"
        fi
    fi
    log "Symlinking $image_link to $image_file_name"
    $echo ln -s "$image_file_name" "$tmp_link"
    $echo mv "$tmp_link" "$image_link"
}

# Deletes digest and pulled-by-tag files that have not been current for keep_days.
# Jobs that started before the image changed may still use them, and on NFS deleting a file in use breaks the job.
function remove_old_files () {
    local keep_minutes=$((keep_days * 24 * 60))
    local old_file
    for old_file in "$image_base".sha256-*.img "$image_base".pulled-by-tag.*.img; do
        # Skip the current digest file, and the one the symlink pointed to when this run started.
        # link_image touched the latter, but in a dry run the touch is only echoed.
        # -f also skips the literal pattern, which bash leaves when no file matches.
        if [[ ! -f $old_file || $old_file == "$image_file" ||
              $old_file == "$apptainer_cache_dir/$linked_file_name" ]]; then
            continue
        fi
        # find prints the file if it was modified, i.e. stopped being current, over keep_minutes ago.
        if [[ -n $(find "$old_file" -mmin "+$keep_minutes") ]]; then
            log "Removing $old_file, which has not been current for $keep_days days."
            $echo rm "$old_file"
        fi
    done

    # Partial pulls left by killed runs, e.g. on a crashed host.
    # Pulls time out long before keep_days.
    local tmp_file
    for tmp_file in "$apptainer_cache_dir/.$(basename "$image_base")".sha256-*.img.tmp.*; do
        if [[ -f $tmp_file && -n $(find "$tmp_file" -mmin "+$keep_minutes") ]]; then
            log "Removing $tmp_file, a partial pull left behind more than $keep_days days ago."
            $echo rm "$tmp_file"
        fi
    done
}

set +eu
source /broad/software/scripts/useuse
reuse -q /broad/mccarroll/software/google-cloud-sdk
reuse -q /broad/mccarroll/software/yq
set -eu

# Need gcloud for private GCR images.
if ! command -v gcloud > /dev/null; then
    error_exit "gcloud not found on PATH."
fi

# Need the docker config.json for private images.
docker_config_file=${DOCKER_CONFIG:-$HOME/.docker}/config.json
if [[ ! -f $docker_config_file ]]; then
    error_exit "$docker_config_file not found.  Required for private images."
fi

image_ref=${image#docker://}

if [[ ! -w $apptainer_cache_dir ]]; then
    error_exit "$(whoami) cannot write to $apptainer_cache_dir"
fi

$echo mkdir -p "$local_tmp_dir"

# Look up the digest with the first tool found.
# All report the top-level digest, the index for multi-arch images, so the file name is the same with any tool.
if command -v crane > /dev/null; then
    digest_command=(crane digest "$image_ref")
elif command -v regctl > /dev/null; then
    digest_command=(regctl image digest "$image_ref")
elif command -v skopeo > /dev/null; then
    # --no-tags skips the slow listing of every tag in the repository.
    digest_command=(skopeo inspect --no-tags --format '{{.Digest}}' "docker://$image_ref")
elif command -v oras > /dev/null; then
    digest_command=(oras resolve "$image_ref")
else
    digest_command=("$thisdir/curl_image_digest.sh" "$image_ref")
fi
log "Looking up the digest of $image_ref with $(basename "${digest_command[0]}")"
if ! latest_digest=$("${digest_command[@]}"); then
    error_exit "Could not look up the digest of $image_ref.  Not pulling it."
fi
if [[ ! $latest_digest =~ ^sha256:[0-9a-f]{64}$ ]]; then
    error_exit "Expected a sha256 digest for $image_ref but got: $latest_digest"
fi

# The image with the digest instead of the tag, e.g. quay.io/broadinstitute/drop-seq_java@sha256:0123...
repository=$image_ref
if [[ ${image_ref##*/} == *:* ]]; then
    repository=${image_ref%:*}
fi
latest_image=$repository@$latest_digest

# The name Nextflow looks for, a symlink to the current digest file.
image_link=$apptainer_cache_dir/$(nextflow_image_name "$image")
image_base=${image_link%.img}
# Each digest has its own file, e.g. quay.io-broadinstitute-drop-seq_java-current.sha256-0123...img
image_file_name=$(basename "$image_base").${latest_digest/:/-}.img
image_file=$apptainer_cache_dir/$image_file_name

# link_image touches the file and may hard link it.
# Both need this user to own it or be able to write to it, as Linux blocks other hard links (fs.protected_hardlinks).
# Checked even in a dry run.
if [[ -e $image_link && ! -O $image_link && ! -w $image_link ]]; then
    error_exit "$image_link is owned by another user, so $(whoami) cannot replace it with a symlink."
fi

# Host and pid keep runs on different hosts from using the same temporary names.
unique_suffix=$(hostname).$$
tmp_image=$apptainer_cache_dir/.$image_file_name.tmp.$unique_suffix
tmp_link=$apptainer_cache_dir/.$(basename "$image_link").tmp.$unique_suffix
trap cleanup EXIT

linked_file_name=""
if [[ -L $image_link ]]; then
    linked_file_name=$(readlink "$image_link")
fi

if [[ $linked_file_name == "$image_file_name" && -f $image_file ]]; then
    log "$image is up to date ($latest_digest): $image_file"
elif [[ -f $image_file ]]; then
    log "$image $latest_digest was already pulled: $image_file"
    link_image
else
    pull_image
    link_image
    if [[ -z $echo ]]; then
        log "Pulled $image ($latest_digest): $image_file"
    fi
fi

remove_old_files
