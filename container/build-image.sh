#!/bin/bash
# Build the eca-pp image the way eca-rsi builds its own (ops/build-images.sh there): extract the base image to a
# sandbox without privileges, add the packages, pack the sandbox by hand, then test the image.
#   base      images/base/python312-slim.sif (Debian 13, glibc 2.41, CPython 3.12; the venv eca-pp-ct runs in it too)
#   packages  container/requirements.lock (third-party, exact versions), eca-pca, eca-harmony, eca-neighbors from releases of our
#             repositories (sha256 checked), eca-pp, stangene and stancounts from commits (git archive, never a working tree), all in the
#             image's own Python under /usr/local. /opt/eca-pp/BUILD.json names the commits.
#   run       apptainer run eca-pp-<version>.sif run IN -o OUT    (the runscript is `python3.12 -I -m eca_pp`;
#             -I: no PYTHONPATH, no user site-packages of the host, not the current directory)
# Not in the image: the claude and deepseek harnesses (HARNESS=openai, the default, is in), the test extra.
#
#   bash container/build-image.sh v0.6.1     # eca-pp at that tag -> $OUT/eca-pp-0.6.1.sif
# A release: tag, build its image, then name the image in ~/.local/bin/eca-pp (IMAGE=), which is production.
# Settings: STANGENE, STANCOUNTS (commits; default HEAD of the checkouts in $SRC), OUT (images directory), WORK
# (build directory; default the job's local disk). Run inside a job: a 1.5 GB install, a pack and the test suite.
set -euo pipefail
export LC_ALL=C LANG=C
TAG=${1:?eca-pp tag or commit, e.g. v0.6.1}
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
SRC=${SRC:-/home/groups/lei/chensj16/eca/src}
BASE=${BASE:-/home/groups/lei/chensj16/eca/images/base/python312-slim.sif}
OUT=${OUT:-/home/groups/lei/chensj16/eca/images}
CACHE=${PIP_CACHE_DIR:-$SCRATCH/pip-cache}
# the probe's PCA (0.6.11; brisc before): the abi3 manylinux_2_34 wheel of eca-pca's release v0.1.5
ECA_PCA="https://github.com/chansigit/eca-pca/releases/download/v0.1.5/eca_pca-0.1.5-cp311-abi3-manylinux_2_34_x86_64.whl#sha256=f8c6f460ef43555a097c526465a3b173c97e7201fd1e0c750654b4e129a5e6a3"
# the probe's Harmony (0.6.4; v0.2.2 since 0.6.5, v0.2.4 since 0.6.10, v0.2.5 since 0.6.13): the cp312 wheel of its
# release, the one on PyPI
ECA_HARMONY="https://github.com/chansigit/eca-harmony/releases/download/v0.2.5/eca_harmony-0.2.5-cp312-cp312-manylinux_2_27_x86_64.manylinux_2_28_x86_64.whl#sha256=52f321ed97c4413a3d7c654f3bfd243c08c0794cb31fcfa66b91f6be1245ce08"
# the LISI's exact neighbours (0.6.13; scikit-learn's before): the cp312 wheel of eca-neighbors' release, the one on PyPI
ECA_NEIGHBORS="https://github.com/chansigit/eca-neighbors/releases/download/v0.0.2/eca_neighbors-0.0.2-cp312-cp312-manylinux2014_x86_64.manylinux_2_17_x86_64.manylinux_2_28_x86_64.whl#sha256=2e23b7dce1ee6ef95f65f06c1678b423947c980cd2d34219cdef46663a7aa30d"
STANGENE=$(git -C "$SRC/stangene" rev-parse "${STANGENE:-HEAD}")
STANCOUNTS=$(git -C "$SRC/stancounts" rev-parse "${STANCOUNTS:-HEAD}")
COMMIT=$(git -C "$REPO" rev-parse "$TAG^{commit}")
IMAGE=$OUT/eca-pp-${TAG#v}.sif
WORK=${WORK:-${L_SCRATCH_JOB:-/lscratch/$USER/${SLURM_JOB_ID:?run inside a job, or set WORK}}/eca-pp-image-${TAG#v}}
[ -e "$IMAGE" ] && { echo "image exists: $IMAGE"; exit 2; }
[ -e "$WORK" ] && { echo "work dir exists: $WORK"; exit 2; }
mkdir -p "$WORK"/src/{eca-pp,stangene,stancounts} "$WORK/tmp"; cd "$WORK"
cp "$REPO/container/requirements.lock" .
ctr() { apptainer exec --cleanenv --bind "$WORK,$CACHE" --env TMPDIR="$WORK/tmp" "$@"; }

echo "$(date +%T) sources: eca-pp $TAG ($COMMIT), stangene $STANGENE, stancounts $STANCOUNTS"
git -C "$REPO" archive "$COMMIT" | tar -C src/eca-pp -xf -
git -C "$SRC/stangene" archive "$STANGENE" | tar -C src/stangene -xf -
git -C "$SRC/stancounts" archive "$STANCOUNTS" | tar -C src/stancounts -xf -

echo "$(date +%T) extract $BASE"
apptainer build --sandbox sb "$BASE" 2>&1 | tail -n 1
echo "$(date +%T) install"
ctr "$BASE" python3.12 -m pip install -q --disable-pip-version-check --root "$WORK/sb" --no-deps \
    --no-warn-script-location --cache-dir "$CACHE" -r requirements.lock "$ECA_PCA" "$ECA_HARMONY" "$ECA_NEIGHBORS" src/stancounts src/stangene src/eca-pp
mkdir -p sb/opt/eca-pp; cp requirements.lock sb/opt/eca-pp/
printf '{"eca_pp": "%s", "eca_pp_commit": "%s", "stangene_commit": "%s", "stancounts_commit": "%s", "eca_pca_wheel": "%s", "eca_harmony_wheel": "%s", "eca_neighbors_wheel": "%s", "base_image_sha256": "%s", "built": "%s"}\n' \
    "$TAG" "$COMMIT" "$STANGENE" "$STANCOUNTS" "${ECA_PCA##*/}" "${ECA_HARMONY##*/}" "${ECA_NEIGHBORS##*/}" "$(sha256sum "$BASE" | cut -d' ' -f1)" "$(date -Iseconds)" \
    > sb/opt/eca-pp/BUILD.json
printf '#!/bin/sh\nexec /usr/local/bin/python3.12 -I -m eca_pp "$@"\n' > sb/.singularity.d/runscript
chmod 755 sb/.singularity.d/runscript

echo "$(date +%T) pack"
# as eca-rsi: apptainer build's own mksquashfs has died with SIGSEGV here; pack by hand and wrap as a SIF with the
# single primary-system partition apptainer writes
/usr/libexec/apptainer/bin/mksquashfs sb image.sqfs -noappend -all-root -processors 4 >/dev/null
apptainer sif new "$IMAGE.part"
apptainer sif add "$IMAGE.part" image.sqfs --datatype 4 --parttype 2 --partfs 1 --partarch 2 --groupid 1
mv "$IMAGE.part" "$IMAGE"
rm -rf sb image.sqfs

echo "$(date +%T) verify"
ctr "$IMAGE" python3.12 -m pip check --disable-pip-version-check
ctr "$IMAGE" python3.12 -I -c "
import json, eca_pp, stangene, stancounts, eca_pca, eca_harmony, eca_neighbors
from stangene.references import load_reference
mods = (eca_pp, stangene, stancounts, eca_pca, eca_harmony, eca_neighbors)
assert all(m.__file__.startswith('/usr/local/lib/python3.12/site-packages/') for m in mods), [m.__file__ for m in mods]
for sp in ('human', 'mouse'):
    assert load_reference(sp)['annotation_names'], sp + ': no annotation names'
print('eca-pp', eca_pp.__version__, 'stangene', stangene.__version__, json.load(open('/opt/eca-pp/BUILD.json')))"
apptainer run --cleanenv "$IMAGE" run --help | sed -n 1p
echo "$(date +%T) test suite of $TAG in the image"
ctr "$IMAGE" python3.12 -m pip install -q --disable-pip-version-check --target "$WORK/pytest" --cache-dir "$CACHE" pytest
rm -rf src/eca-pp/src   # the tests import the image's eca_pp, not the source
(cd src/eca-pp && ctr --env PYTHONPATH="$WORK/pytest" "$IMAGE" python3.12 -m pytest -p no:cacheprovider -q tests)
sha256sum "$IMAGE"
echo "$(date +%T) BUILD DONE"
