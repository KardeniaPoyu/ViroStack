# Candidate reader adapter pilot

Base: a3b5d99 on the local-only plugin-refactor branch. Use synthetic input in
this pilot. Keep the workflow rule's current CLI and keep all three existing readers.
The fourth name (geNomad) consumes an explicitly supplied candidate FASTA whose
identifiers already refer to assembly contigs. This step does not wire geNomad into
the workflow, run a caller, or change a tool's criteria.

## Acceptance before implementation

| Input | Independent expectation | Comparison |
| --- | --- | --- |
| VIBRANT and VirSorter2 files contain the same full synthetic record. DeepVirFinder selects the same record from the assembly. | One candidate, exact count 3, overlap count 3, location 1 through the record length, sequence and digest from the assembly. | Legacy CLI and named inputs write byte-identical FASTA, sources.tsv and status.json. |
| VirSorter2 trims the first and last bases of a synthetic contig also selected by DeepVirFinder. Another VIBRANT fragment has a different parent. | Trim and full sequence remain distinct. Each has exact count 1 and overlap count 2. The separate fragment has exact and overlap counts 1. | Preserve record order, provenance order, IDs, coordinates, parent state and status. |
| All enabled callers give no candidate. | Zero sequences, header-only provenance, existing empty-candidate status, listed tools still visible. | All three output files remain byte-identical. |
| Named inputs given out of order for the existing callers. | Preserve the historic VIBRANT → VirSorter2 → DeepVirFinder precedence in IDs and provenance. | Compare the three files byte for byte. |
| An explicitly provided geNomad FASTA contains the same record as one of the three tools. | Exactly one candidate for that sequence and one additional tool in exact and overlap support. No tool runs. | Check the new input's contribution and preserve the sequence key and coordinate. |
| A repeated or unknown caller, a command mixing calling conventions, or a malformed input specification. | Refuse before creating results. | Check exit status and output directory contents. |

Only the opt-in geNomad file example changes counts (one additional supporting
tool). The existing DAG, flags, cutoff values and output meanings remain the
same. The reference tables and any outcome that depends on additional callers
are outside this pilot.

## Steps

- [x] Pin a local base and write independent expectations.
- [x] Exercise this fixture through the legacy entry and the named input entry.
- [x] Add file adapters and a named input entry to the existing consumer.
- [x] Run the relevant tests and the full repository check (1,835 passed, 9 skipped).
- [x] Review before any wider wiring. Leave result_summary, summary/, tables/,
  compare and export alone until Z5 is merged and main is merged into this branch.
  Review 2026-12-05, after main (6240604) was merged into this branch: Z5 and main are both merged, so
  the hold is over. Each row of the acceptance table has a test in `tests/test_candidate_adapters.py`
  (13 pass): same, trimmed and empty shapes write byte-identical FASTA, sources.tsv and status.json through
  the legacy CLI and through named inputs given in the opposite order (and the tool order in `status.json`
  stays VIBRANT, VirSorter2, DeepVirFinder); one explicit geNomad FASTA adds exactly one supporting tool to
  the same sequence; repeated, unknown, mixed or malformed inputs fail before anything is published. The
  geNomad file input is opt-in and runs no tool. Not covered by this review: any caller beyond these four
  and the reference tables, which the pilot excluded.

## Z5 synchronization

- [x] Verify the Z5 acceptance CLI at 9531048 before synchronizing.
- [x] Merge the reviewed main baseline into the independent plugin worktree.
- [x] Rerun the planned legacy command and named-input parity on shared and
  empty synthetic inputs. FASTA, source TSV, and status JSON are byte-identical.
- [x] Rerun the adapter and Z5 tests together (24 passed).
- [x] Run the full repository check (1,886 passed, 9 skipped; 46 planned
  scenarios and 9 bound evidence rows verified).
