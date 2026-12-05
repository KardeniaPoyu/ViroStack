# Licence inventory (work package F1)

**Status.** Inventory read on 2026-11-16 for the owner's decisions D3 (what to fetch instead of
redistribute) and D8 (licence of our own code). This is a record of what the licence texts say, with
sources. It is not legal advice, and it does not decide anything. The root [`LICENSE`](../../LICENSE)
still says that public release clearance is pending; nothing here clears the repository for release.

## How to read this page

- **Held** means the file is in this repository. **Fetched** means the user obtains it from the
  upstream project; the repository holds no copy. Every registry resource is fetched.
- **Redistribution by this repository** answers one question: may this repository's public tree carry
  the material? "Allowed" always names the licence text that allows it. If no text grants the right,
  the answer is "not established", never "allowed". For fetched resources the answer says what would
  hold if the material were bundled; the repository has no plan to bundle any of them.
- **Users' conditions** are the conditions on someone who runs the workflow with the material
  (non-commercial, eligibility, attribution, share-alike).
- **Unconfirmed** means the text could not be read or says nothing on the point. It never means
  "allowed".
- **Method.** Licence texts and pages were read on 2026-11-16 from the upstream sources listed in
  [Sources read](#sources-read). No archive, database or model file was downloaded. Items marked
  *(direct)* were read from the raw text file in this review, or compared byte by byte with the vendored
  file. The remaining upstream pages were read through a page-reading helper and its summaries were not
  re-checked against the original pages; re-read them before the release decision (F4). Pages that
  could not be loaded are named in each row.
- Tools that the workflow installs through Conda (`workflow/envs/*.yaml`) are not copied into this
  repository and are not inventoried as files. Their code licences appear below only where they come
  with a registry resource and change what users may do.

## 1. Summary for the decisions

| Question | Answer |
|---|---|
| Third-party files held in the repository | Four groups: DeepVirFinder (`dvf.py` and its licence), CheckV ANI helpers (2 scripts; since 2026-11-19 `anicalc.py` runs only in the non-default historical mode, see [below](#the-checkv-helpers-are-not-unchanged-copies)), FAPROTAX (script and README), and one Slurm status script ([section 2](#2-held-in-the-repository)) |
| May we redistribute them? | FAPROTAX: allowed with the notice kept (BSD-style text in the files). CheckV helpers: allowed with the notice kept (BSD-style `LICENSE` of the CheckV repository), **but the files carry no notice and are not unchanged copies**. Slurm script: allowed (CC0 1.0). DeepVirFinder: **no grant found**; USC-RL v1.0 names no right to redistribute or modify |
| Models and databases | 29 registry resources, none held. Restrictions that matter to users: DeepVirFinder models (non-commercial), geNomAD (code licensed for academic non-commercial use only), KEGG-derived material (VIBRANT profiles, KOfam `ko_list`, DRAM's KEGG), plus a number of resources whose terms could not be confirmed, marked "unconfirmed" in the tables ([section 3](#3-models-and-databases-in-the-resource-registry)) |
| Does D3 hold? | For what is held: yes for CheckV, FAPROTAX and the Slurm script; DeepVirFinder is fetched (F2). Three points need the owner's attention ([section 4](#4-where-d3-needs-a-closer-look)) |
| What D8 needs | Journal software policy, ownership of migrated code, and a copyright holder name ([section 5](#5-what-the-owner-must-confirm-for-d8)) |

## 2. Held in the repository

Every third-party file under `workflow/scripts/vendor/` and elsewhere in the tree appears once.
Files that this repository wrote itself (the two `README.md` files in `vendor/checkv` and
`vendor/deepvirfinder`) are not third-party and are listed only for completeness.

| File | Upstream source and version | Licence and where the text is | Redistribution by this repository | Users' conditions | Proposed action |
|---|---|---|---|---|---|
| `vendor/deepvirfinder/dvf.py` (removed 2026-11-16, F2) | `secdio/DeepVirFinder_protocol`, `dvf.py` at commit `6bc7895b9f0cb99c352ffa234caefd04b299dc61` (protocol version 1.2). Compared with upstream at that commit *(direct)*: 14 changed lines, all inside the two blocks marked `ViroStack change` | USC-RL v1.0, "Copyright (C) 2019 University of Southern California" in the upstream README. Text: `licence.md`, byte-identical to upstream at the pinned commit *(direct)* | **Not established.** The text grants a licence "for academic or non-commercial purposes only" for a copy of the program. It names no right to redistribute or to make derivative works. `dvf.py` here is a modified copy | Academic or non-commercial use only; commercial use needs a paid licence from USC. "Academic" and "non-commercial" are not defined in the text | Fetch at the pinned commit (D3, F2); keep our two changes outside the upstream text; see [section 4](#4-where-d3-needs-a-closer-look) on the patch format. Done in F2 (2026-11-16): removed; the run builds the script from the user's upstream copy and a zero-context patch (`viro-stack.patch`, which carries only the two replaced upstream lines) |
| `vendor/deepvirfinder/licence.md` (removed 2026-11-16, F2) | Same upstream file | The licence text itself | A licence text is carried with the code it covers; it goes away with `dvf.py` once F2 lands | n/a | Removed with `dvf.py` in F2; the vendor README and the acquisition guide link to it in the pinned commit |
| [`vendor/deepvirfinder/models.sha256`](../../workflow/scripts/vendor/deepvirfinder/models.sha256) | Our record: SHA-256 digests and file names of the 12 upstream model files | None identified. Contains no upstream text, only names and digests | Repository's own provenance record | None | Keep |
| [`vendor/checkv/anicalc.py`](../../workflow/scripts/vendor/checkv/anicalc.py) | Header says "Code taken from" `berkeleylab/checkv`, `scripts/anicalc.py` on `master`. That path no longer exists on `master` (see below). Version actually copied: **unconfirmed** | CheckV `LICENSE`, "CheckV Copyright (c) 2020, The Regents of the University of California, through Lawrence Berkeley National Laboratory" *(direct, `master`, 2026-11-16)*. PyPI and Bioconda list it as BSD-3-Clause-LBNL. The file itself has no licence header | **Allowed with conditions** under that `LICENSE`: keep the copyright notice and disclaimer (conditions 1 and 2), no use of the Berkeley Lab, University of California or DOE names to endorse (condition 3). The text has an extra clause: enhancements you make available publicly or to Berkeley Lab are licensed to Berkeley Lab on non-exclusive royalty-free terms | None beyond the notice | Keep (D3). Add the CheckV notice and licence text to `THIRD_PARTY_NOTICES` (F4). Correct the vendor README: the scripts are not unchanged (see below) |
| [`vendor/checkv/aniclust.py`](../../workflow/scripts/vendor/checkv/aniclust.py) | As above, `scripts/aniclust.py` | As above | As above | As above | As above |
| [`vendor/faprotax/collapse_table.py`](../../workflow/scripts/vendor/faprotax/collapse_table.py) | FAPROTAX software, script version 1.3.7 (header), "Copyright (c) 2025, Stilianos Louca". The release zip it came from is **unconfirmed** | Licence agreement in the file header (lines 21-45): BSD-style, three conditions: keep the notice and disclaimer in source, reproduce it in binary distributions, no use of the author's name to endorse | **Allowed with conditions** under that header text. Keep the header intact. The upstream licence page could not be loaded, so this rests on the text inside the repository's copy | Notice only | Keep (D3). Add to `THIRD_PARTY_NOTICES` (F4). Compare with the official download to confirm the file is unmodified (needs the owner's go-ahead for a small download) |
| [`vendor/faprotax/README.txt`](../../workflow/scripts/vendor/faprotax/README.txt) | FAPROTAX README, "Copyright (c) 2023, Stilianos Louca" (the script header says 2025: the two files may come from different releases; unconfirmed) | "LICENSE AGREEMENT" at the end of the README. It covers "the FAPROTAX database, including any associated software". Conditions: keep the notice and disclaimer, including **in the database itself** when the database is redistributed; no endorsement use of the author's name; **a modified version must be clearly indicated in any redistribution and in any publication using it** | **Allowed with conditions** under that text. The repository holds no `FAPROTAX.txt` | Indicate modifications in publications that use a modified version | Keep with the script. If a module ever bundles `FAPROTAX.txt`, its own notice must stay inside the file |
| [`profiles/slurm-generic/status-sacct.sh`](../../profiles/slurm-generic/status-sacct.sh) | Header: adapted from `jdblischak/smk-simple-slurm@50a22b09f2f9e701ea28850237499887c080fe3c`, `extras/status-sacct-robust.sh`. The file exists at that commit; the upstream script has no licence header, and the upstream README says the repository is released under CC0 | CC0 1.0 Universal: upstream `LICENSE`, identical at that commit and on `main`; the legal code is also [`STATUS-LICENSE`](../../profiles/slurm-generic/STATUS-LICENSE) here | **Allowed**: CC0 1.0 waives copyright and related rights. Patent and trademark rights are not waived. The licence rests on the repository-wide statement, not on a notice in the file | None; the upstream README says no attribution is needed | Keep. Optionally list it in `THIRD_PARTY_NOTICES` for provenance |
| [`vendor/checkv/README.md`](../../workflow/scripts/vendor/checkv/README.md), [`vendor/deepvirfinder/README.md`](../../workflow/scripts/vendor/deepvirfinder/README.md) | Written for this repository | Own text, covered by the choice in D8 | n/a | n/a | Update the CheckV README (below); the DeepVirFinder README says the upstream "code and models are under USC-RL v1.0", but the upstream text names "the Software" only (see `dvf_models`) |

### The CheckV helpers are not unchanged copies

The vendor README says the two scripts "are retained unchanged from the migration source", and
`docs/development/migration-coverage.md` says they are "bundled unchanged". Neither statement matches
upstream, as far as it can be checked:

- Upstream `master` no longer has a `scripts/` directory. The commit "Add anicalc and aniclust CLI
  commands" (`3418ed097c`, 2026-05-19) is the newest commit that touched `scripts/anicalc.py`. The URLs in
  the two file headers are therefore dead on `master` *(direct)*.
- Compared with the newest upstream version of the scripts (commit `37eb44ac33`, 2022-08-28, "anicalc.py
  updates") and with the tag `v1.0.1` *(direct)*, the vendored files are reformatted (tabs to spaces,
  quote style), gain a shebang, a header comment and `import os`, and differ in behaviour:
  - `anicalc.py`: `prune_alns` is a simple length and e-value filter, where upstream also stops
    accumulating alignments once the query is covered; self-hits are skipped in a different place; a
    `No virus alignments using specified thresholds` line is written when there are no alignments.
  - `aniclust.py`: `gzip.open(path, 'rt')` instead of `gzip.open(path)` (text mode).
  Neither the 2022 version nor the `v1.0.1` tag matches the vendored text, so whichever version the
  migration source used is not one I could reach. Whether these differences were made on purpose is
  unconfirmed.
- Consequences for the owner's decisions: the BSD-style text allows modified copies, but the copy is a
  modified work and should say so; the differences are method-relevant (they change which alignments are
  counted), so they belong in the methods description rather than being called "unchanged".
- Since 2026-11-19 (audit V03, owner decision B3-D1) `anicalc.py` is the non-default historical mode
  `viral_catalog.ani_method: checkv_anicalc`, kept to reproduce catalogs built before; new runs compute
  pair ANI with `workflow/scripts/catalogs/pair_ani.py` (`ani_method: unique_columns`). That script is
  the repository's own code, written for this change and not copied from CheckV; it is covered by
  the repository's licence (D8), not by CheckV's. For comparison its audit table also reports what anicalc
  would give for each pair, re-implementing anicalc's two formulas (HSP-length-weighted mean identity,
  union of HSP intervals) in a few lines; no CheckV text is copied. `aniclust.py` still clusters in both
  modes, so the CheckV notice stays required.
- CheckV `1.1.1`, the version this repository pins, was released after the commit that adds the two
  commands. Whether the Conda package provides `anicalc` and `aniclust` is **unconfirmed**. If it does,
  the vendored copies could be dropped; that would change method (see above), so it is a decision for
  the owner, not a licence step.

### Checked, nothing third-party found

`docs/assets/*.svg` and `*.png` are generated from `docs/assets/src/` (the assets README says so), and
`logo.svg` is the project logo (`logo-placeholder.svg` is the earlier placeholder). `docs/references/references.bib` holds bibliographic records.
`tests/fingerprints/*.json` are generated by `scripts/plan_fingerprint.py`. A search of `workflow/`,
`scripts/`, `docs/assets/src/` and `examples/` for "taken from", "adapted from", "copied from",
"derived from", `SPDX`, `Copyright` and embedded web assets (CDN links, fonts) found only the files in
the table above. `tests/fixtures/snakemake9_*.log` (log excerpts) and the example data were not read
line by line.

## 3. Models and databases in the resource registry

[`resources/databases/registry.yaml`](../../resources/databases/registry.yaml) has 29 resources. In the
registry the `license:` field is only a pointer ("Check upstream terms…", "Check provider terms…",
"Check bundled README…") for every resource except `dvf_models`, which states USC-RL v1.0. Two
resources are `access: automatic` (`checkv`, `genomad`): `prepare` can download them into the user's
directory from the URL in the registry; the others are `manual`. None is held in this repository, so
redistribution by this repository does not arise today; the column says what would hold.

### Viral detection and quality

| Resource (registry id, version) | Licence, terms and where the text is | Redistribution if bundled; users' conditions | Proposed action |
|---|---|---|---|
| `checkv` v1.5, automatic from `portal.nersc.gov/CheckV/checkv-db-v1.5.tar.gz` | Tool: BSD-style `LICENSE`, Berkeley Lab 2020 *(direct)*; PyPI and Bioconda: BSD-3-Clause-LBNL for 1.1.1. Database: **no licence or terms statement** on the NERSC index or in its `README.txt`; the README lists genomes from INPHARED, an inovirus set, an RNA-virus set (RVMT) and a DJR-phage set, whose terms were not checked. The index also lists a v1.5.2 | Database: **unconfirmed**. Users: unconfirmed for the database; none for the tool beyond the notice | Do not bundle. Ask the CheckV maintainers (or find the data statement in the paper) before release |
| `genomad` v1.9, automatic from `portal.nersc.gov/genomad/__data__/genomad_db_v1.9.tar.gz` | Tool code: "academic, internal, research & development, non-commercial use only" licence, Berkeley Lab 2022 *(direct)*. Database: Zenodo record 14886553, "geNomad database" version 1.9, licence field CC BY 4.0 *(direct, record metadata)*; whether the CC BY grant covers third-party content in it (the annotation tables cite Pfam, TIGRFAM, COG and KEGG identifiers) was not checked | Database: allowed with attribution under the record's CC BY 4.0 field. Tool code: clause (4) limits use to internal non-commercial research and requires the **user to be an accredited academic institution**; a commercial licence is offered by Berkeley Lab (`IPO@lbl.gov`). The tool is installed from Conda, not held here | Do not bundle. State the academic-only condition for the tool in the module guide, as for DeepVirFinder (see [section 4](#4-where-d3-needs-a-closer-look)) |
| `virsorter2`, user-supplied, from the `db.tgz` linked in the VirSorter2 README | Tool: GPL-2.0 (`setup.py` says `GPL-2`; `LICENSE` is the GPL v2 text). Database: OSF page gave no readable metadata, no licence statement found | Database: **unconfirmed**. Tool: GPL-2.0 conditions apply to anyone distributing it | Do not bundle. Look for a data licence with the VirSorter2 authors |
| `vibrant` 1.0.1-reference, manual: KEGG profiles, Pfam-A v32, VOGDB94 phage HMMs | Tool: GPL-3.0-or-later, "Copyright (C) 2019 Kristopher Kieft". The databases are not shipped with the code: `databases/VIBRANT_setup.py` downloads them. **KEGG-derived profiles:** KEGG's legal page says KEGG is copyright of Kanehisa Laboratories, free for academic web use, academic service providers and non-academic users need licences; it grants no redistribution right. Pfam v32: no licence statement found (the Pfam site failed to load). VOGDB: vogdb.org says published data are CC BY 4.0 (current releases; release 94 not confirmed) | KEGG profiles: **no grant found: do not redistribute**. Pfam: unconfirmed. VOGDB: conditional on attribution if CC BY 4.0 applies to release 94. Users: non-academic use of KEGG data needs a KEGG commercial licence | Do not bundle. Say in the module guide that the profiles carry KEGG terms. The owner mentioned a VIBRANT database issue; this inventory does not cover it |
| `vibrant_models`, user-supplied (`*.sav`) | The README says `files/VIBRANT_machine_model.sav` comes with the GitHub clone (GPL-3.0-or-later repository). No separate licence for the model or statement of its training data | Model: **unconfirmed** whether the repository licence is meant to cover it. Users: none stated | Do not bundle. Ask the VIBRANT authors if the model is ever needed in the repository |
| `dvf_models`, DeepVirFinder protocol `models/` at commit `6bc7895…` | 12 files at that commit *(direct, repository listing)*: four `.pth` of 4,174,359 bytes each and eight `Y_pred`/`Y_true` text files, matching the names in `models.sha256`. Licence text: `licence.md` (USC-RL v1.0), also named by the upstream README ("This program is available under the terms of USC-RL v1.0"). The text says "the Software" and does not mention models or training data, so whether it covers the model files is **unconfirmed**. This repository treats it as covering them | **Not established** (no grant to redistribute). Users: academic or non-commercial use only | Fetched at the pinned commit; registry licence line already states the condition. Ask USC whether the models are covered if the answer matters |
| `faprotax`, user-supplied `FAPROTAX.txt` | README "LICENSE AGREEMENT", "Copyright (c) 2023, Stilianos Louca", read in the vendored [`README.txt`](../../workflow/scripts/vendor/faprotax/README.txt). The project site `loucalab.com` is a frames page and its licence and download sections could not be loaded | Allowed with conditions under that README text (see section 2); users: indicate modifications in publications that use a modified database | Not held. Keep as fetched; check the licence section of the project site when it can be read |
| `phabox`, user-supplied reference bundle | Tool: GPL-3.0 (`LICENSE.md`). Database: a release asset of the GitHub repository (`phabox_db_v2_2.zip` per its wiki); no licence or data terms stated; the README says it was updated with ICTV 2024 and NCBI taxonomy | Database: **unconfirmed**. Users: none stated | Do not bundle. Ask the PhaBOX authors |

### Annotation and functional references

| Resource (registry id, version) | Licence, terms and where the text is | Redistribution if bundled; users' conditions | Proposed action |
|---|---|---|---|
| `dramv`, 1.4.6-compatible, `CONFIG` and `description_db.sqlite` | Tool: GPL-3.0 (`LICENSE` on the `master` branch, DRAM 1; the default branch now holds DRAM 2 and the repository is named `BortonWrightonLabs/DRAM`). The wiki lists the databases it builds from: KEGG (user-supplied `kegg.pep`; it falls back to KOfam without KEGG), UniRef90, MEROPS, Pfam, dbCAN, VOGDB, NCBI RefSeq viral. The wiki gives no licence for any of them. KEGG: see KEGG row below | Built locally by the user. Contents derived from KEGG: **no grant found, do not redistribute**. The other components: **unconfirmed** from DRAM's pages. Users: need their own KEGG access for KEGG annotations; the wiki calls KEGG a paid subscription service | Do not bundle. The resource guide should tell users that KEGG access is theirs to obtain |
| `eggnog` 5.0.2, `eggnog.db`, `eggnog_proteins.dmnd` | Tool: AGPL-3.0 (`LICENSE.txt` on `main`; the text of the 2.1.9 tag could not be read). Data: the download index `eggnog5.embl.de/download/emapperdb-5.0.2/` lists `eggnog.db.gz` and `eggnog_proteins.dmnd.gz` *(direct)* with no licence file; the mapper wiki has no licence statement. The `main` README says eggNOG 5 is no longer supported by version 3 (the legacy path is `eggnog-mapper==2.1.15`; this repository pins 2.1.9) | Data: **unconfirmed**. Users: unconfirmed | Do not bundle. Look for the eggNOG data terms (EMBL) before release |
| `kofam_profiles`, `kofam_ko_list`, user-supplied; KOfam from GenomeNet | KOfam FTP `README`, "Third-Party Data" section *(direct, last update 2026/10/16)*: `ko_list.gz` is provided by KEGG and copyrighted by Kanehisa Laboratories, academic and non-academic use is subject to KEGG's licensing terms, commercial users need KEGG's authorisation. That section names the KO list only; whether the profiles carry the same terms is **unconfirmed**. `kofam_scan`: MIT, "Copyright (c) 2019 Takuya Aramaki". The KOfam tool page could not be loaded | KO list: **no grant found, do not redistribute**. Profiles: unconfirmed. Users: commercial users need KEGG authorisation | Do not bundle. State the KEGG condition in the module guide |
| `refseq_viral`, user-supplied | NCBI policy page: NCBI places no restrictions on use or distribution of its molecular data, but some submitters may claim rights that NCBI cannot assess | Allowed under NCBI's policy page, with that caveat. Users: none stated by NCBI | Not held; mention the caveat in the module guide |
| `functional_proteins`, user-selected DIAMOND reference | The registry homepage is NCBI Protein. The licence depends on the source the user picks. The NCBI Protein page could not be loaded (a CAPTCHA page) | **Unconfirmed**: nothing fixed. Users: depends on the source | Say in the guide that the user is responsible for the chosen source's terms |
| `phrogs`, user-supplied | The official PHROGs site (`phrogs.lmge.uca.fr`) could not be loaded (expired certificate). No licence statement read from any official source. Zenodo record 10372885, "PHROGs v4 BATH Format", by a third party (Conner Copeland), says it is a derivative copy "released under CC license based on communication with PHROGs authors" and carries the CC BY 4.0 field; that is second-hand | **Unconfirmed**. Users: unconfirmed | Do not bundle. Ask the PHROGs authors and record the answer |
| `vogdb`, user-supplied | vogdb.org help page: all published data are CC BY 4.0 *(page read 2026-11-16, current release 237)*. The site's imprint separately allows "non-commercial distribution" of unaltered website content with the source named, which is narrower; which text governs downloaded files is **unconfirmed** | Conditional: allowed with attribution if CC BY 4.0 governs the files. Users: cite VOGDB and the 2024 *Viruses* paper | Do not bundle. Ask the operators which text governs the files |
| `defensefinder` 3.1.0 models | Models repository `mdmparis/defense-finder-models`: GPL-3.0 (`LICENSE` on `master`, no copyright line). The tool (`defense-finder`): GPL-3.0. The tool README says its CRISPR-Cas models come from CasFinder; that licence was not read. Tag 3.1.0 not read | Models: allowed under GPL-3.0 (copies keep the licence, modified copies are marked and stay GPL-3.0). Users: none | Do not bundle (nothing is held). Read the CasFinder licence if models are ever bundled |
| `amrfinderplus`, user-supplied | `ncbi/amr` `LICENSE`: the software and database are a United States Government work, not copyrightable; the wiki Licenses page and the `LICENSE` ask for attribution (Feldgarden et al. 2021). Database version `2026-10-29.1` was current when read; the 4.2.7 tool version was not confirmed | Allowed under the `ncbi/amr` `LICENSE`. Caveat: submitter-claimed rights in underlying data (NCBI policy page). Users: attribution requested | Not held; fine |
| `crispropendb`, user-supplied | `edzuf/CrisprOpenDB` has **no `LICENSE` file** and no licence statement. The spacer database and SQLite file are downloaded from `crispr.genome.ulaval.ca` (that host was not read). The repository also holds `genbank_20200423.csv` and `refseq_20200423.csv` with no stated terms | Code and data: **no grant found**; a repository with no licence gives others no right to redistribute. Users: none stated; citation requested (Dion et al. 2021) | The registry guide already asks the user to supply a checkout. Never bundle. Ask the authors for a licence |

### Taxonomy, host, community profiling and reference sets

| Resource (registry id, version) | Licence, terms and where the text is | Redistribution if bundled; users' conditions | Proposed action |
|---|---|---|---|
| `gtdb` r232, GTDB-Tk reference data | GTDB downloads page: the data are licensed CC BY-SA 4.0 *(page read 2026-11-16)*. The GTDB-Tk reference package is linked from that page; no separate statement for the package was found. GTDB-Tk code: GPL-3.0 (`LICENSE` on `master`, no copyright line) | Allowed with attribution and share-alike under CC BY-SA 4.0 for GTDB data; the package is **unconfirmed**. Users: attribution; adapted versions stay CC BY-SA | Not held. If data derived from GTDB are ever bundled, check share-alike first |
| `imgvr` 7.1 | The portal pages (`img.jgi.doe.gov/vr/`) loaded with an empty body, so IMG/VR's own terms could not be read; the IMG home page says "IMG Virus v4 has now been released" and v7.1 was not seen. The JGI data policy and the IMG expert-review submission agreement were read; the agreement says submitted datasets are distributed through the portal and mentions no downloads, but it names IMG ER submissions, not IMG/VR | **Not established**, and the texts read point away from bulk redistribution. Users: access procedure and any login are **unconfirmed**; the IMG home page asks users to cite Chen et al. 2022 | Do not bundle. Ask JGI for the IMG/VR terms and whether v7.1 is still served |
| `checkm2`, user-supplied (database for version 1.1.0) | Tool: GPL-3.0 (`LICENSE` on `main`). Database: Zenodo record 14897628, "CM2 Reference Database Uniref100/KO", Zenodo version 3, licence field CC BY 4.0 *(direct, record metadata)* | Allowed with attribution under the record's CC BY 4.0 field. Users: attribution | Not held; fine |
| `gunc` progenomes2.1 | Tool: GPL-3.0-or-later (README; `LICENSE` is the GPL v3 text). The database terms: the documentation site could not be loaded (404 and refused connections), so source and licence of `gunc_db_progenomes2.1` are **unconfirmed** | Database: **unconfirmed**. Users: unconfirmed | Do not bundle. Find the GUNC database statement |
| `iphop` Jun_2025 | Tool: GPL v3 or later, "Copyright (c) 2022, The Regents of the University of California, through Lawrence Berkeley National Laboratory", with a US-government licence notice (README "License / Copyright" section *(direct)*; the repository has a `LICENSE.txt`). Database `iPHoP_db_Jun25_rw`: **no licence statement** in the README; it contains host genomes from GTDB r226, public IMG bins (as of April 2025) and MGnify MAG collections (as of April 2025), each with its own terms (GTDB r232 is CC BY-SA 4.0; r226, IMG and MGnify not read) | Database: **unconfirmed**; share-alike from the GTDB part may apply. Users: unconfirmed | Do not bundle. Ask the iPHoP authors for the database terms |
| `kraken2`, user-supplied | Tool: MIT, Derrick Wood 2017-2023. The user builds or downloads an index. The prebuilt-index host (`benlangmead.github.io/aws-indexes`) says it adds no restriction itself and that terms follow the source data: NCBI (no restrictions, submitter caveat), GTDB-derived indexes CC BY-SA 4.0, SILVA-derived indexes CC BY 4.0; other sources not checked | Depends on the index: conditional. Users: whatever the chosen index's sources require | Not held. The guide should say that index terms follow its sources |
| `metaphlan` vJun23-compatible | Tool: MIT, "Copyright 2015 Duy Tin Truong, Nicola Segata and Curtis Huttenhower" (`license.txt`; the file is not called `LICENSE`). Marker database: no licence statement on the README or the wiki pages read. `vJun23` appears only as a tree file name there; the 4.2 wiki describes `vJan25`, so whether vJun23 is still a download is **unconfirmed** | Database: **unconfirmed**. Users: none stated | Do not bundle. Ask the bioBakery authors; check whether the registry version should change |
| `humann_nucleotide` (ChocoPhlAn), `humann_protein` (UniRef), user-supplied | Tool: MIT, Harvard School of Public Health 2014. The README states no licence for ChocoPhlAn or the UniRef databases. UniProt's licence page could not be read in this review (it returned only a fallback message), so the UniRef terms are **unconfirmed** here | **Unconfirmed** for both. Users: none stated | Do not bundle. Read the UniProt licence page directly before release |
| `silva_ssu`, user-supplied | SILVA licence information page: all SILVA data, taxonomy and downloads are CC BY 4.0; the current release folder contains `LICENSE.txt` stating it. The terms of use mention possible benefit-sharing under the Convention on Biological Diversity for commercial users, and logo rules | Allowed with attribution and a link to the licence under CC BY 4.0. Users: credit; commercial users may have benefit-sharing duties | Not held; fine |

## 4. Where D3 needs a closer look

D3 says: fetch only what may not be redistributed (DeepVirFinder, USC-RL); keep permissive helpers with
their notices once this inventory confirms their licences. The inventory confirms the licences, with
these points:

1. **DeepVirFinder patch format (F2).** Our two changes are to be kept "as a patch file". A unified
   diff carries upstream lines as context, so the patch file itself reproduces some of the licensed
   code; USC-RL gives no explicit right to do that. Prefer a patch with zero context lines or a short
   script that edits the fetched file at marked anchors, and consider asking USC directly (the licence
   text and the upstream README name contacts). Whether even that is acceptable is **unconfirmed**.
2. **"Only DeepVirFinder has non-commercial terms" does not hold for users.** geNomAD's own code
   licence limits use to accredited academic institutions for non-commercial research (read directly).
   It is not held here, so D3 is unaffected, but the module guide and the registry `license:` line for
   `genomad` should state the condition the way `dvf_models` does. Separately, KEGG-derived material
   (VIBRANT's KEGG profiles, the KOfam `ko_list`, DRAM's KEGG data) has KEGG's terms: free for academic
   use, a licence for commercial use.
3. **"Keep permissive helpers" holds, but is not finished.** The CheckV helpers lack the required notice
   and are modified copies (section 2). FAPROTAX's `collapse_table.py` carries its notice, but its
   upstream licence page could not be loaded and its unmodified state is unconfirmed. Both need the
   notice in `THIRD_PARTY_NOTICES` (F4); CheckV also needs a corrected provenance note.

No other item in the repository is non-redistributable. Registry resources are not held, so D3's
"fetch" mechanism does not apply to them; their conditions belong in the guides.

## 5. What the owner must confirm for D8

D8 leans towards MIT for the repository's own code. Before that is final:

- **Journal software policy.** Which journal, and what it requires: a licence at all, an OSI-approved
  licence, a deposit in a code archive, a statement for software availability. Not looked up here, because
  the target journal is not named in the repository.
- **Ownership of migrated code.** Who holds the copyright in the code migrated from the earlier workflows
  and scripts (the owner, the institution or employer, a funder, co-authors or other contributors).
  `CHANGELOG.md` and `docs/development/migration-coverage.md` describe modules as ported from the source
  study's scripts and thesis analyses. The one case found where a source file was itself third-party code
  is the CheckV helpers; the other migrated scripts were not reviewed for that question. The root `LICENSE` names this as the open point. A copyright holder name is also needed for
  the licence file and for `CITATION.cff`, which says authors and repository details need confirmation.
- **Third-party notices.** A `THIRD_PARTY_NOTICES` file (F4) with at least: CheckV (copyright line and
  licence text), FAPROTAX (copyright line, licence text and the modified-version rule), and the Slurm
  script's CC0 origin. A DeepVirFinder notice is needed only while a copy is held.
- **Compatibility note.** MIT for our own code does not conflict with the BSD-style and CC0 files above.
  The GPL, AGPL and non-commercial tools (geNomAD, DRAM, eggNOG-mapper, VIBRANT, VirSorter2 and others) are
  installed from Conda and run as separate programs; they are not copied here. Whether that affects the
  choice of licence was not assessed; if in doubt, ask the institution's licensing office.
- **AI-assisted code.** Whether the institution or journal asks for disclosure or has rules on authorship
  of code written with AI assistance. I did not look up any policy; this is a question to confirm, not a
  finding.

## 6. Proposed next steps

| Step | Owner's input needed |
|---|---|
| Correct the CheckV vendor README and `migration-coverage.md` ("unchanged"), and record the real source | None (a docs edit) |
| Add `THIRD_PARTY_NOTICES` with the CheckV and FAPROTAX texts (F4) | After D8 |
| F2: fetch DeepVirFinder at the pinned commit; choose the patch format ([section 4](#4-where-d3-needs-a-closer-look)) | Whether to ask USC |
| Replace "Check upstream terms" in `registry.yaml` with short factual `license:` lines (for example `genomad`, KEGG-derived resources) | None; a change to the registry |
| Compare `collapse_table.py` with the official FAPROTAX download | A go-ahead for a small download |
| Ask upstream about: CheckV database, VirSorter2 database, PhaBOX database, PHROGs, eggNOG data, IMG/VR v7.1, GUNC database, iPHoP database, MetaPhlAn database, CrisprOpenDB | Owner decides which matter for the paper |
| Re-read pages marked as read through the helper before the release decision | None |

## Sources read

Read on 2026-11-16. "(direct)" marks raw files read in this review.

- DeepVirFinder: `github.com/secdio/DeepVirFinder_protocol` at `6bc7895b9f0cb99c352ffa234caefd04b299dc61`
  (`licence.md`, `dvf.py`, `README.md`, `models/` listing, all direct, via `raw.githubusercontent.com` and
  the GitHub contents API); `github.com/jessieren/DeepVirFinder` (`licence.md`, README).
- CheckV: `bitbucket.org/berkeleylab/checkv` `LICENSE`, `COPYRIGHT.txt` and `README.md` on `master`
  (direct); `scripts/anicalc.py` and `scripts/aniclust.py` at tag `v1.0.1` and commit `37eb44ac33`
  (direct); the commit and tag lists from the Bitbucket API; `pypi.org/project/checkv/`;
  `anaconda.org/bioconda/checkv`; `portal.nersc.gov/CheckV/` and its `README.txt`.
- geNomAD: `raw.githubusercontent.com/apcamargo/genomad/main/LICENSE` (direct), README;
  `portal.nersc.gov/genomad/quickstart.html`; `zenodo.org/api/records/14886553` (direct).
- VirSorter2: `jiarong/VirSorter2` `LICENSE`, `setup.py`, README. VIBRANT: `AnantharamanLab/VIBRANT`
  `LICENSE`, README, `databases/VIBRANT_setup.py`. KEGG: `www.kegg.jp/kegg/legal.html`,
  `www.kegg.jp/kegg/rest/`. VOGDB: `vogdb.org`, `vogdb.org/help`, `vogdb.org/imprint`.
  EBI terms of use: `www.ebi.ac.uk/about/terms-of-use/`.
- FAPROTAX: `pages.uoregon.edu/slouca/LoucaLab/archive/FAPROTAX/` (read); `loucalab.com` licence and
  download pages (could not be loaded); the licence texts quoted above are the files in this repository.
- DRAM: `github.com/WrightonLabCSU/DRAM` (served as `BortonWrightonLabs/DRAM`) `LICENSE` on `master`,
  wiki "How DRAM Works" and "How to Install and Set Up DRAM". eggNOG: `eggnogdb/eggnog-mapper`
  (`LICENSE.txt`, README, wiki, release 2.1.9); `eggnog5.embl.de/download/` listings (direct).
- GTDB: `gtdb.ecogenomic.org`, `/downloads`, `data.gtdb.ecogenomic.org/releases/release232/232.0/`;
  `ecogenomics.github.io/GTDBTk/installing/index.html`; GTDB-Tk `LICENSE`. IMG: `img.jgi.doe.gov`,
  `img.jgi.doe.gov/img-policy.html`, `jgi.doe.gov/data-policy-support/data-policy`.
- iPHoP: `bitbucket.org/srouxjgi/iphop` `README.md` (direct) and file listing. CheckM2:
  `chklovski/CheckM2` `LICENSE`; `zenodo.org/api/records/14897628` (direct). GUNC: `grp-bork/gunc`
  `README.rst` and `LICENSE`.
- KOfam and kofam_scan: `www.genome.jp/ftp/db/kofam/README` (direct), `takaram/kofam_scan`
  `LICENSE.txt`. PHROGs: `zenodo.org/api/records?q=phrogs` (direct). DefenseFinder:
  `mdmparis/defense-finder-models`, `mdmparis/defense-finder` (`LICENSE`, README). AMRFinderPlus:
  `ncbi/amr` (`LICENSE`, wiki "Licenses") and the NCBI FTP database index. CrisprOpenDB:
  `edzuf/CrisprOpenDB` README and file list.
- Kraken2: `DerrickWood/kraken2` `LICENSE`, wiki Manual; `benlangmead.github.io/aws-indexes/k2` and
  `/licensing`. MetaPhlAn: `biobakery/MetaPhlAn` `license.txt` and wiki pages "MetaPhlAn-4" and
  "MetaPhlAn-4.2". HUMAnN: `biobakery/humann` `LICENSE` and README. SILVA:
  `www.arb-silva.de/silva-license-information/` and the current release `LICENSE.txt` and `README.txt`.
  NCBI: `www.ncbi.nlm.nih.gov/home/about/policies/`, `www.nlm.nih.gov/web_policies.html`, the RefSeq
  viral directory. PhaBOX: `KennthShang/PhaBOX` (`LICENSE.md`, wiki Home).
- Slurm helper: `jdblischak/smk-simple-slurm` `LICENSE` and `extras/status-sacct-robust.sh` at commit
  `50a22b09f2f9e701ea28850237499887c080fe3c`, and the README on `main`.

Could not be loaded: the FAPROTAX licence and download pages, the PHROGs site (expired certificate),
the IMG/VR portal pages (empty), the GUNC documentation, the KOfam tool page, the Pfam site (certificate
error), the UniProt licence page (fallback text only), the NCBI Protein page (CAPTCHA), the INSDC
policy page (404) and the VirSorter2 OSF page. Anything that depends on them is marked unconfirmed above.
