# Third-party notices

ViroStack itself is under the MIT licence ([LICENSE](LICENSE)). The files listed here keep their own licences. Tools, models
and databases that the workflow installs or that users obtain are not part of
ViroStack and keep their own terms.

The repository's own licence does not cover the files below. Each keeps its own terms. The inventory
behind this page, with sources and open questions, is [docs/development/licensing.md](docs/development/licensing.md).

## CheckV ANI helpers

- Files: `workflow/scripts/vendor/checkv/anicalc.py`, `workflow/scripts/vendor/checkv/aniclust.py`
  (modified copies; see `workflow/scripts/vendor/checkv/README.md`). `aniclust.py` clusters every vOTU
  catalog; `anicalc.py` runs only with `viral_catalog.ani_method: checkv_anicalc`, the historical mode.
  The default pair ANI script, `workflow/scripts/catalogs/pair_ani.py`, is the repository's own code and
  not covered by this notice.
- Upstream: <https://bitbucket.org/berkeleylab/checkv/>.
- Licence: CheckV's BSD-style licence (BSD-3-Clause-LBNL). The full text of `LICENSE` from the upstream
  `master` branch (downloaded 2026-12-03, SHA-256 `23a51ee2f6a5f95625a27f1ef2068de6c7e0f4e59e49e98387b15549bf2fb597`)
  follows, unchanged:

```text
*** License Agreement ***
CheckV Copyright (c) 2020, The Regents of the University of California, 
through Lawrence Berkeley National Laboratory (subject to receipt of
any required approvals from the U.S. Dept. of Energy). All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

(1) Redistributions of source code must retain the above copyright notice,
this list of conditions and the following disclaimer.

(2) Redistributions in binary form must reproduce the above copyright
notice, this list of conditions and the following disclaimer in the
documentation and/or other materials provided with the distribution.

(3) Neither the name of the University of California, Lawrence Berkeley
National Laboratory, U.S. Dept. of Energy nor the names of its contributors
may be used to endorse or promote products derived from this software
without specific prior written permission.


THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
POSSIBILITY OF SUCH DAMAGE.

You are under no obligation whatsoever to provide any bug fixes, patches,
or upgrades to the features, functionality or performance of the source
code ("Enhancements") to anyone; however, if you choose to make your
Enhancements available either publicly, or directly to Lawrence Berkeley
National Laboratory, without imposing a separate written license agreement
for such Enhancements, then you hereby grant the following license: a
non-exclusive, royalty-free perpetual license to install, use, modify,
prepare derivative works, incorporate into other computer software,
distribute, and sublicense such enhancements or derivative works thereof,
in binary and source code form.
```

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
