# CheckV ANI helpers

`anicalc.py` and `aniclust.py` were taken over from the migration source, which took them from CheckV
(`berkeleylab/checkv`, `scripts/`; the paths in the file headers no longer exist on `master`, which removed `scripts/` on 2026-05-19). They are
**modified copies**, not unchanged ones: compared with the newest upstream version of the scripts
(commit `37eb44ac33`, 2022-08-28) and with tag `v1.0.1` they are reformatted and differ in behaviour
(`anicalc.py` prunes alignments by length and e-value only and skips self-hits in a different place;
`aniclust.py` opens gzip files in text mode). Which upstream version the migration source started from,
and whether the differences were deliberate, is unconfirmed; the details are in the
[licence inventory](../../../../docs/development/licensing.md#the-checkv-helpers-are-not-unchanged-copies).
The differences can change which alignments are counted, so methods text must describe these scripts as
modified CheckV helpers.

How they are used (audit V03, owner decision B3-D1, 2026-11-19): `aniclust.py` clusters every catalog.
`anicalc.py` runs only with `viral_catalog.ani_method: checkv_anicalc`, the historical mode that reproduces
catalogs built before that setting existed. It weights each HSP's identity by its length and takes coverage
as the union of HSP intervals, so bases in duplicated or overlapping HSPs count more than once. New runs
default to `ani_method: unique_columns`, ViroStack's own `workflow/scripts/catalogs/pair_ani.py`, which is
not copied from these files (its audit table re-implements anicalc's two formulas, for comparison) and
counts every query and target base at most once. With either method the
BLAST table carries `btop` as an extra column; `anicalc.py` is given exactly the `std qlen slen` columns it
reads by position.

Licence: CheckV is under a BSD-style licence ("CheckV Copyright (c) 2020, The Regents of the University of
California, through Lawrence Berkeley National Laboratory"; BSD-3-Clause-LBNL on PyPI and Bioconda). It
allows modified copies if the copyright notice and conditions are kept; the notice is carried in
`THIRD_PARTY_NOTICES.md` at the repository root. Explicit configuration may select different scripts
(snapshotted separately).
