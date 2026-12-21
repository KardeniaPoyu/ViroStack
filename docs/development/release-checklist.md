# Release checklist (package F4)

Prepared on 2026-11-16. The public release goes out with the research paper. Each item names who acts;
nothing here has been done unless it is ticked.

## Owner decisions and steps

- [x] Repository licence (D8): MIT, "Copyright (c) 2026 Shiqing Wang and the Boa Yang Lab" (owner, 2026-12-21; branch `release-prep`). Earlier text:
      Repository licence (D8, leaning MIT): confirm the journal's software policy, who owns the code
      migrated from the earlier workflows, and the copyright holder name; then replace `LICENSE` and fill
      `CITATION.cff` (authors, repository URL).
- [x] Paste the full CheckV `LICENSE` text into `THIRD_PARTY_NOTICES.md` (verbatim from the upstream
      repository).
- [ ] Optional: compare `workflow/scripts/vendor/faprotax/collapse_table.py` with the official FAPROTAX
      download (needs a small download).
- [ ] Decide whether to ask USC about the DeepVirFinder patch format (it carries two upstream lines).
- [ ] Ask upstream about databases whose terms are unconfirmed, as far as the paper needs them
      ([licence inventory](licensing.md), section 6).
- [ ] Disclose the AI-assisted development of the code in the paper's methods (decided 2026-12-02): the ICMJE
      recommendations ask authors not to list an AI tool as an author and to describe, in the methods, any AI
      use for analysis or code, naming the tool and its purpose; writing help goes in the acknowledgements.
      Check the target journal's own AI policy for the exact wording and where it goes. Draft, to be completed
      with the tools and versions actually used: "The workflow code was developed with the assistance of
      <tool, version> under the authors' direction; the authors reviewed and tested it and take responsibility
      for it. The test suite and the plan-fingerprint checks in the repository record what was verified."

## Before tagging

- [ ] `python scripts/check.py` passes on Linux (CI) with the pinned Snakemake.
- [ ] README wording checked against the [prior-art survey](roadmap/prior-art.md) "Claims we can make"
      and "Words to avoid"; the survey's "Before release" re-checks done.
- [ ] README Highlights list only features that are adopted and verified (roadmap rule); levels match
      [evidence](evidence.md).
- [ ] Release gates in [evidence](evidence.md#release-gates): licence clearance, citation ownership,
      supported environments and resources, a real scheduler pilot, checked documentation examples.
- [ ] Mock15 result (package B2) recorded in evidence, or the paper says it is not done.

## Tag and archive

- [ ] Tag the release; record the release id that `pipeline.py release` gives for the tag.
- [ ] Deposit the tagged source on Zenodo with `CITATION.cff`; put the DOI in README and the paper.
- [ ] Plugins: add author and icon to `plugins/virostack/.claude-plugin/plugin.json`, pin marketplace
      entries to the tag, add a Codex marketplace file once its `policy` fields are confirmed, and decide
      whether README mentions the plugin.
