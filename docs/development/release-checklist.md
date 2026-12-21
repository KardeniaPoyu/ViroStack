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

## Being found by people and AI search (after the repository is public)

Owner decision (2026-12-21): do not pile up text for search engines or per-agent instructions; it
does not help and makes the agent-facing files worse. What does help:

- [ ] Register where AI search and people look: bioconda, bio.tools, WorkflowHub (Workflow RO-Crate),
      the Snakemake workflow catalog.
- [ ] README's first paragraph says what ViroStack is and when to use it, in plain words.
- [ ] A citable DOI (Zenodo) and `CITATION.cff` kept current.
- [ ] Evidence over adjectives: numbers, sources and quotations that can be checked (the KDD 2024 GEO
      study found these raise visibility; keyword density does little). An `llms.txt` is cheap but has
      no shown effect; add it only as a short index.
- [ ] Agent harnesses: one source of truth (AGENTS.md and SKILL.md, both open standards). Install
      lines for other harnesses are fine; a harness is called tested only after the agent tasks ran
      on it.

## Supply chain (owner: treat as a strength)

Already in place: pinned conda environments (`workflow/envs/*.pin.txt`), sha256 database receipts,
frozen releases per run, evidence digests, `THIRD_PARTY_NOTICES.md`, CI.

- [ ] `SECURITY.md` with how to report a problem.
- [ ] Release provenance: GitHub artifact attestations for the release archive.
- [ ] A bill of materials for each frozen release (environments, databases, models, patched forks),
      generated from the pins and receipts in a standard format.
- [ ] Skills stay text plus calls to `scripts/pipeline.py`; no downloaded scripts; installed copies
      carry a version that `doctor` checks against the repository.
