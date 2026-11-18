# Third-party notices

The repository's own licence does not cover the files below. Each keeps its own terms. The inventory
behind this page, with sources and open questions, is [docs/development/licensing.md](docs/development/licensing.md).

## CheckV ANI helpers

- Files: `workflow/scripts/vendor/checkv/anicalc.py`, `workflow/scripts/vendor/checkv/aniclust.py`
  (modified copies; see `workflow/scripts/vendor/checkv/README.md`). `aniclust.py` clusters every vOTU
  catalog; `anicalc.py` runs only with `viral_catalog.ani_method: checkv_anicalc`, the historical mode.
  The default pair ANI script, `workflow/scripts/catalogs/pair_ani.py`, is the repository's own code and
  not covered by this notice.
- Upstream: <https://github.com/berkeleylab/checkv>.
- Copyright: "CheckV Copyright (c) 2020, The Regents of the University of California, through Lawrence
  Berkeley National Laboratory" (as quoted in the licence inventory; the full notice is in the upstream
  `LICENSE`).
- Licence: CheckV's BSD-style licence (BSD-3-Clause-LBNL). **Release gate:** before a public release, paste
  the full text of `LICENSE` from the upstream repository here, verbatim (it was read on 2026-11-16 but
  not copied).

## FAPROTAX `collapse_table.py`

- Files: `workflow/scripts/vendor/faprotax/collapse_table.py`, `workflow/scripts/vendor/faprotax/README.txt`.
- Upstream: <http://www.zoology.ubc.ca/louca/FAPROTAX>.
- Copyright: Copyright (c) 2025, Stilianos Louca (script); Copyright (c) 2023, Stilianos Louca (README).
- Licence: the BSD-style licence agreement in the header of `collapse_table.py` (lines 21-45) and at the
  end of `README.txt`; both are kept unchanged in those files. If a modified FAPROTAX database or script
  is used, that must be stated in any redistribution and in publications using it.

## Slurm status script

- File: `profiles/slurm-generic/status-sacct.sh`, adapted from `jdblischak/smk-simple-slurm` at commit
  `50a22b09f2f9e701ea28850237499887c080fe3c` (`extras/status-sacct-robust.sh`).
- Licence: CC0 1.0 Universal; the legal code is `profiles/slurm-generic/STATUS-LICENSE`.

## Not distributed here

- DeepVirFinder protocol (`dvf.py`, models): USC-RL v1.0, academic or non-commercial use only. Not
  bundled; the user obtains it from <https://github.com/secdio/DeepVirFinder_protocol> at commit
  `6bc7895b9f0cb99c352ffa234caefd04b299dc61`. The workflow ships only checksums and a patch with the two
  replaced upstream lines (`workflow/scripts/vendor/deepvirfinder/`).
- Tools and databases installed by Conda or acquired by the user keep their own terms; the registry
  (`resources/databases/registry.yaml`) states the terms found for each.
