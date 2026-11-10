#!/usr/bin/env python3
"""Process-local fix for Snakemake 5.26.0 resumed checkpoint readiness.

5.26.0 workflow.execute calls update_checkpoint_dependencies() (which calls
postprocess/update_ready) BEFORE check_incomplete() changes the forcefiles set.
The final postprocess only ADDS to _ready_jobs, retaining consumers that are no
longer ready after their producers are forced. Clear that transient set after
check_incomplete; the unchanged final postprocess rebuilds it from the DAG.

No installed package edits, metadata deletion, new DAG, or science changes.
Unknown versions fail closed: they need their own tested compatibility policy.
"""

from __future__ import annotations

import sys

SUPPORTED_VERSION = "5.26.0"
PATCH_ID = "snakemake526-checkpoint-incomplete-ready-v1"


def install_fix(module=None, dag_class=None):
    if module is None:
        import snakemake as module
    if module.__version__ != SUPPORTED_VERSION:
        raise RuntimeError(
            f"Untested nested Snakemake {module.__version__}; "
            f"this compatibility entry supports only {SUPPORTED_VERSION}"
        )
    if dag_class is None:
        from snakemake.dag import DAG as dag_class
    previous = dag_class.check_incomplete
    if getattr(previous, "_virome_patch_id", None) == PATCH_ID:
        return

    def check_incomplete_and_reset(self):
        result = previous(self)
        # On exception keep the native failure; never ignore incomplete data.
        self._ready_jobs.clear()
        return result

    check_incomplete_and_reset._virome_patch_id = PATCH_ID
    dag_class.check_incomplete = check_incomplete_and_reset


def main():
    import snakemake

    install_fix(snakemake)
    # VirSorter2 supplies --nolock by default. Retain native directory locking
    # in the checked entry point; do not auto-unlock an unknown owner.
    argv = [arg for arg in sys.argv[1:] if arg != "--nolock"]
    print(f"[nested-snakemake] {PATCH_ID}; native locking enabled", file=sys.stderr)
    snakemake.main(argv)


if __name__ == "__main__":
    main()
