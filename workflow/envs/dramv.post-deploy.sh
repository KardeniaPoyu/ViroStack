#!/bin/sh
# Snakemake hashes this script together with dramv.yaml.
# Replace DRAM 1.4.6's GenBank exporter, which rescans the whole input for every scaffold, with
# the single-pass version from the ViroStack patch release (https://github.com/skitse/DRAM,
# tag v1.4.6-virostack.1, VIROSTACK.md there). Only make_gbk_from_gff_and_fasta changes; the
# package still reports __version__ 1.4.6 in database configs.
set -eu
export PYTHONNOUSERSITE=1 PIP_DISABLE_PIP_VERSION_CHECK=1 PIP_NO_CACHE_DIR=1
name='dram_bio-1.4.6+virostack.1.tar.gz'
sha256='295bc9bdd27f6ac9b5055d7db9969be348b7b32b48ecb40bafae785bf49a09e1'
url='https://github.com/skitse/DRAM/releases/download/v1.4.6-virostack.1/dram_bio-1.4.6%2Bvirostack.1.tar.gz'
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
# A host without GitHub access can point VIROSTACK_DRAM_SDIST at a copy of the same file.
if [ -n "${VIROSTACK_DRAM_SDIST:-}" ]; then
    cp "$VIROSTACK_DRAM_SDIST" "$work/$name"
else
    python -c 'import sys, urllib.request; urllib.request.urlretrieve(sys.argv[1], sys.argv[2])' "$url" "$work/$name"
fi
python - "$work/$name" "$sha256" <<'EOF'
import hashlib, sys
digest = hashlib.sha256(open(sys.argv[1], "rb").read()).hexdigest()
if digest != sys.argv[2]:
    sys.exit("DRAM patch release has SHA-256 %s, expected %s" % (digest, sys.argv[2]))
EOF
# Conda supplies every dependency; pip must not resolve or replace any of them.
python -m pip install --no-deps --no-build-isolation "$work/$name"
python - <<'EOF'
import inspect
from importlib.metadata import version

import mag_annotator
from mag_annotator.annotate_bins import make_gbk_from_gff_and_fasta

assert version("DRAM-bio") == "1.4.6+virostack.1", version("DRAM-bio")
assert mag_annotator.__version__ == "1.4.6", mag_annotator.__version__
assert "seq_num=1" in inspect.getsource(make_gbk_from_gff_and_fasta), "unpatched GenBank exporter"
EOF
DRAM-v.py --help >/dev/null
