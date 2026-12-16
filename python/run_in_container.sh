#!/usr/bin/env bash
# Run a command in the pysam container of GET_READ_INFO with apptainer (development helper).
# Set DUPLEX_ERRORS_PYSAM_IMAGE to the image (a local .img/.sif or a docker:// URI).
set -euo pipefail
image=${DUPLEX_ERRORS_PYSAM_IMAGE:-docker://community.wave.seqera.io/library/python_numpy_pandas_pysam:d8e93dd4afe5255c}
exec apptainer exec --no-mount sys,tmp ${APPTAINER_EXTRA_ARGS:-} "$image" "$@"
