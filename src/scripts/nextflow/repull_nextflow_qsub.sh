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

# Runs repull_nextflow_images.sh on a GridEngine node, which has the memory apptainer pull needs.
# Prints the job's log only if it fails, so cron emails only failures.

set -euo pipefail

thisdir=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
log=/broad/hptmp/dropseq/nextflow/repull_nextflow_images.log

set +eu
source /broad/software/scripts/useuse
# Silence UGER chargeback notice.
reuse -q UGER >/dev/null 2>&1
set -eu

# GridEngine appends to an existing log, so start a new one.
rm -f "$log"
if ! qsub -sync y -terse -V -w e -b y -shell n -notify -N repull_nextflow_images -wd "$thisdir" -j y -o "$log" \
    -R y -r y -l h_rt=24:00:00 -l 'operating_system=RedHat*' -pe smp 2 -binding linear:2 -l h_vmem=8g \
    "$thisdir/repull_nextflow_images.sh" "$@" > /dev/null; then
    cat "$log"
    exit 1
fi
