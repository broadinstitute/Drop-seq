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

function usage () {
    cat >&2 <<EOF
$*

USAGE: $progname [-h] image

Prints the digest an image's tag points to, like 'crane digest', using curl and ~/.docker/config.json.

ARGUMENTS:
    image:  Image with a tag, e.g. quay.io/broadinstitute/drop-seq_java:current

OPTIONS:
    -h:     Shows this help message.


EOF
}

while getopts ":h" options; do
    case $options in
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

image=${1#docker://}

# Accept every manifest type, so the digest is the tag's top-level one, the index for multi-arch images.
# Always send the same list, or the same tag may report different digests.
manifest_accept='application/vnd.oci.image.index.v1+json'
manifest_accept+=',application/vnd.docker.distribution.manifest.list.v2+json'
manifest_accept+=',application/vnd.oci.image.manifest.v1+json'
manifest_accept+=',application/vnd.docker.distribution.manifest.v2+json'

docker_config_file=${DOCKER_CONFIG:-$HOME/.docker}/config.json

function log () {
    printf '%s %s: %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$progname" "$*" >&2
}

function error_exit () {
    log "ERROR: $*"
    exit 1
}

# Splits the image into image_registry, image_repository, and image_tag, like docker.
# The first path component is the registry only if it has a dot.
function parse_image () {
    local ref=$1
    local first
    local last

    first=${ref%%/*}
    if [[ $ref == */* && $first == *.* ]]; then
        image_registry=$first
        ref=${ref#*/}
    else
        image_registry=docker.io
    fi

    last=${ref##*/}
    if [[ $last == *:* ]]; then
        image_tag=${last##*:}
        ref=${ref%:*}
    else
        image_tag=latest
    fi

    if [[ $image_registry == docker.io && $ref != */* ]]; then
        ref=library/$ref
    fi
    image_repository=$ref

    if [[ $image_registry == docker.io ]]; then
        registry_host=registry-1.docker.io
        # Docker stores Docker Hub credentials under its old index URL.
        docker_config_key=https://index.docker.io/v1/
    else
        registry_host=$image_registry
        docker_config_key=$image_registry
    fi
}

# Prints the value of header $1, ignoring case, from headers on stdin.
function header_value () {
    awk -v name="$1" '{
        i = index($0, ":")
        if (i > 0 && tolower(substr($0, 1, i - 1)) == name) {
            value = substr($0, i + 1)
            sub(/^[ \t]+/, "", value)
            print value
            exit
        }
    }'
}

# Prints parameter $2, e.g. realm, of the WWW-Authenticate challenge $1.
function auth_param () {
    sed -n "s/.*[ ,]$2=\"\([^\"]*\)\".*/\1/p" <<< "$1"
}

# Prints the HTTP status from headers on stdin.
function http_status () {
    sed -n '1s/^HTTP[^ ]* \([0-9]*\).*/\1/p'
}

# Runs the yq expression $1 on JSON in file $2, or stdin.
# Needs mikefarah's yq, not the python one.
# Pass values with environment variables, e.g. key=quay.io json_value '.a[strenv(key)]'
function json_value () {
    yq --input-format=json --output-format=yaml "$@"
}

# Sets registry_username and registry_password from the docker config, like docker: credHelpers, then auths.
# Empty if the registry has no credentials, which queries it anonymously.
function docker_credentials () {
    local helper
    local credentials
    local auth

    registry_username=""
    registry_password=""

    helper=$(key=$docker_config_key json_value '.credHelpers[strenv(key)] // ""' "$docker_config_file")
    if [[ -z $helper ]]; then
        # auth is "username:password", or empty.
        auth=$(key=$docker_config_key json_value '.auths[strenv(key)].auth // "" | @base64d' "$docker_config_file")
        registry_username=${auth%%:*}
        registry_password=${auth#*:}
        return 0
    fi

    # The helper reads the registry on stdin and prints JSON credentials.
    if ! credentials=$("docker-credential-$helper" get <<< "$docker_config_key"); then
        error_exit "docker-credential-$helper could not get credentials for $docker_config_key"
    fi
    registry_username=$(json_value '.Username // ""' <<< "$credentials")
    registry_password=$(json_value '.Secret // ""' <<< "$credentials")
}

# Prints the headers of a HEAD request for the manifest of image_tag.
# $1 is an optional Authorization header value.
function manifest_headers () {
    local authorization=${1:-}
    local config

    # curl config values with spaces need quotes.
    config="header = \"Accept: $manifest_accept\""
    if [[ -n $authorization ]]; then
        # $'\n' is a newline, one setting per line.
        config+=$'\n'"header = \"Authorization: $authorization\""
    fi
    # --config - reads the headers from stdin, keeping the token out of ps.
    curl --silent --show-error --head --max-time 60 --retry 2 \
        --config - "https://$registry_host/v2/$image_repository/manifests/$image_tag" <<< "$config" | tr -d '\r'
}

# Prints a bearer token for the WWW-Authenticate challenge $1.
# Uses registry_username and registry_password if set.
function bearer_token () {
    local challenge=$1
    local realm
    local service
    local scope
    local config
    local token_json

    realm=$(auth_param "$challenge" realm)
    service=$(auth_param "$challenge" service)
    scope=$(auth_param "$challenge" scope)

    config=""
    if [[ -n $registry_username ]]; then
        config="user = \"$registry_username:$registry_password\""
    fi

    # --config - reads the credentials from stdin, keeping them out of ps.
    if ! token_json=$(curl --silent --show-error --fail --max-time 60 --retry 2 --get \
        --data-urlencode "scope=$scope" --data-urlencode "service=$service" --config - "$realm" <<< "$config"); then
        error_exit "Could not get a token from $realm for $image"
    fi
    json_value '.token // .access_token // ""' <<< "$token_json"
}

if [[ ! -f $docker_config_file ]]; then
    error_exit "$docker_config_file not found.  It has the credentials for our private images."
fi

parse_image "$image"
docker_credentials

if ! headers=$(manifest_headers); then
    error_exit "Could not look up $image"
fi
status=$(http_status <<< "$headers")

# Only bearer tokens are supported, as used by Docker Hub, quay.io, and GCR.
if [[ $status == 401 ]]; then
    challenge=$(header_value www-authenticate <<< "$headers")
    if [[ $challenge != [Bb]earer* ]]; then
        error_exit "Unsupported authentication for $image_registry: $challenge"
    fi
    # bearer_token logs its own error.
    if ! token=$(bearer_token "$challenge"); then
        exit 1
    fi
    if ! headers=$(manifest_headers "Bearer $token"); then
        error_exit "Could not look up $image"
    fi
    status=$(http_status <<< "$headers")
fi

if [[ $status != 200 ]]; then
    error_exit "Looking up $image returned HTTP status ${status:-unknown}"
fi

digest=$(header_value docker-content-digest <<< "$headers")
if [[ -z $digest ]]; then
    error_exit "$image_registry returned no digest for $image"
fi
echo "$digest"
