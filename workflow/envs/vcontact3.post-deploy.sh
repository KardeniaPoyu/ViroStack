#!/bin/sh
# Snakemake hashes this script together with vcontact3.yaml.
set -eu
export PYTHONNOUSERSITE=1 PIP_DISABLE_PIP_VERSION_CHECK=1 PIP_NO_CACHE_DIR=1
# Restore the source-recorded pip package without resolving or upgrading other dependencies.
# If Conda installed tqdm transitively, this intentionally replaces only that distribution.
python -m pip install --no-deps --force-reinstall 'tqdm==4.66.3'
# Remaining runtime dependencies are supplied by Conda; pip must not replace them.
python -m pip install --no-deps 'vcontact3 @ git+https://bitbucket.org/MAVERICLab/vcontact3.git@d57ae81e0be5ab57a8a14692a4cb8ab255ce2d52'
python -m pip check
python -c 'from importlib.metadata import version; v = version("vcontact3"); assert v == "3.2.4", "Unexpected vConTACT3 distribution version: " + v'
vcontact3 version | grep -E '(^|[^0-9.])3\.2\.4([^0-9.]|$)'
