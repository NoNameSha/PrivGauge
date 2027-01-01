set -e
umask 077
export AREA=$PWD
export PRIOR=${PRIOR:-$(dirname "$(dirname "$AREA")")/nonjoin-epsilon/round-1}
source "$PRIOR/env.sh"
export PYTHONPATH=$PRIOR/code:${PYTHONPATH:-} TMPDIR=$AREA/tmp OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
