# Snakemake rule conventions in this repository

Read this when: you write or edit any rule (`modules/NAME/rules.smk` or the shared `workflow/rules/*.smk`),
or you are unsure how Snakemake syntax is used here.

You need: the module's entry in the [module map](../../../docs/development/module-map.md), its
template (`config/modules/NAME.yaml` for a built-in module, `modules/NAME/config.yaml` for an added one),
and the CTX code in `workflow/scripts/control/config.py`. Features: [snakemake-features](snakemake-features.md).
Clean examples to copy from: `modules/viral_diversity/rules.smk`, `modules/sample_summary/rules.smk`,
`modules/crispr_host_prediction/rules.smk`. All rule files are formatted with `snakefmt workflow/ modules/`
(settings in `pyproject.toml`: 110 columns, shell commands left untouched); `scripts/check.py` checks both.

## How a rule file is loaded

1. `workflow/Snakefile` builds `CTX` from the one configuration file, sets `shell.prefix`, then
   includes the rule files named in `RULE_FILES` (from `workflow/rules/` or a built-in module's directory),
   then each added module's `rules.smk`. A new shared file must be listed there.
   `common.smk` comes first: it holds every helper function, so rule files contain only rules
   (Snakemake's linter flags files that mix `def` and `rule`).
2. `shell.prefix` runs before every `shell:` command: `set -euo pipefail`, thread caps
   (`OMP_NUM_THREADS=1` and others), `TMPDIR=RUN/work/tmp`, and release and snapshot verification.
   Do not repeat these in a rule. A `run:` block does not get the prefix.
3. After all includes, `rule all` asks for `CTX.targets`. A module's final files reach the DAG
   only by being appended to `CTX.targets`.

## Annotated example (shortened from `modules/viral_diversity/rules.smk`; read the real file too)

The helpers live in `workflow/rules/common.smk` under a `# viral_diversity` heading:

```python
def diversity_settings(settings):
    """Validated copy of the module settings; explicit values only, no defaults here."""
    policy = settings['policy']                   # settings[key]: a missing key is an error
    if policy not in ('breadth_filtered', 'primary', 'strict'):
        raise ValueError('viral_diversity.policy must be breadth_filtered, primary or strict')
    return policy
```

The rule file holds only the guarded rules:

```python
"""Design-free descriptive diversity of the viral catalog from one abundance matrix."""

if CTX.enabled('viral_diversity'):                # everything for the module lives under this guard
    DIVERSITY_SETTINGS = CTX.module('viral_diversity')   # merged template + project settings (a copy)
    DIVERSITY_POLICY = diversity_settings(DIVERSITY_SETTINGS)
    DIVERSITY_MATRIX = diversity_abundance(DIVERSITY_SETTINGS, DIVERSITY_POLICY)  # helper in common.smk

    rule viral_diversity:                         # rule name: module-related, unique in the workflow
        input:
            abundance=DIVERSITY_MATRIX            # from a CTX helper / CTX.result / CTX.data_path
        output:
            alpha=CTX.result('viral_diversity', 'alpha.tsv'),
            status=CTX.result('viral_diversity', 'status.json')   # every module writes status.json
        params:
            script=CTX.script('diversity/compute.py'),   # path under workflow/scripts/
            policy=DIVERSITY_POLICY,
            outdir=CTX.result('viral_diversity')
        threads: 1
        resources:
            mem_mb=8000,                          # MB; profiles may override per rule
            runtime=60,                           # minutes
            sample_slots=1                        # optional: counts against the global cap
        conda:
            CTX.env('core-python')                # workflow/envs/core-python.yaml
        log:
            CTX.log('viral_diversity', 'shared', 'diversity.log')
        shell:
            'python {params.script:q} '
            '--abundance {input.abundance:q} '
            '--policy {params.policy:q} '
            '--outdir {params.outdir:q} '
            '> {log:q} 2>&1'

    CTX.targets.extend(list(rules.viral_diversity.output))   # still inside the guard
```

## CTX API

| Call | Returns / does |
|---|---|
| `CTX.enabled('m')` | `True`/`False`; unknown name raises `CFG014` |
| `CTX.module('m')` | Deep copy of the module's effective settings |
| `CTX.result('m', *parts)` | `RUN/results/m/...` (formal products) |
| `CTX.work('m', *parts)` | `RUN/work/m/...` (intermediate files) |
| `CTX.log('m', *parts)` | `RUN/logs/m/...` |
| `CTX.script('dir/file.py')` | Absolute path under `workflow/scripts/` |
| `CTX.env('NAME')` | Path of `workflow/envs/NAME.yaml` or `modules/MODULE/envs/NAME.yaml`; records it as a requirement |
| `CTX.db('name')` | Database path from `databases.yaml`; missing entry raises `RES001` |
| `CTX.data_path(value)` | Resolves a user-supplied path and records it so `check` can report it missing |
| `CTX.reads(s)`, `CTX.contigs(s)`, `CTX.candidates(s)` | Per-sample input from the enabled producer, else from the sample table |
| `CTX.catalog()`, `CTX.mags()`, `CTX.proteins()` | Global input from the producer, else from `inputs.*` |
| `CTX.dramv_annotations()` | The only DRAM-v table downstream rules may read |
| `CTX.samples`, `CTX.sample_rows` | Sample IDs, and each sample's table row |
| `CTX.targets` | List that `rule all` requests; append final outputs |

## Directive rules

- One item per line inside `input:`, `output:`, `params:`, `resources:`; `snakefmt` enforces this.
- Name inputs and outputs (`abundance=...`) and use the names in `shell:`.
- Every rule needs `output`, an action, a `log` and a `conda` env. Only `localrule: True` rules may omit `log`, and with a `run:` block `conda` too. `tests/test_rule_structure.py` enforces this and lists rules that no fixture configuration reaches yet; a new rule must be reached by a fixture or be added there with the reason.
- Quote every path in `shell:` with `:q` (`{input.x:q}`, `{log:q}`). Plain numbers (`{threads}`) need no quote.
- Always set `threads:`, `resources:` (`mem_mb`, `runtime`), `conda:` and `log:`. Redirect the
  command's output to `{log:q}` or pass `--log {log:q}` to the script.
- Pass settings as explicit `params:` values or `json.dumps(CTX.module('m'))`. Scripts get
  settings as arguments; they never open the configuration files themselves.
- Databases come only from `CTX.db(...)`; most rules pass them in `params:`.
- Per-sample rules use the `{sample}` wildcard in outputs and `lambda wc: CTX.reads(wc.sample)[0]`
  style functions for inputs. Add `wildcard_constraints:` when a wildcard could match other files,
  for example `tool='|'.join(_tools)` built from the enabled list.
- `localrule: True` only for tiny bookkeeping rules that must run on the controller.
- Validate settings at parse time and raise `ValueError` (or `ConfigError`) with the module and
  field name in the message.

## Common small-model mistakes

1. Rule outside the guard. Wrong: `rule my_tool:` at indent 0. Right: indent it under
   `if CTX.enabled('my_module'):`, together with the `CTX.targets` line.
2. In-code default. Wrong: `CTX.module('m').get('cutoff', 0.5)`. Right: `CTX.module('m')['cutoff']`,
   with the default written once in `config/modules/NAME.yaml`.
3. Hard-coded path. Wrong: `'results/m/out.tsv'` or `config['run']['directory']`.
   Right: `CTX.result('m', 'out.tsv')`.
4. Unquoted path. Wrong: `'tool {input.fa} > {output.tsv}'`. Right: `'tool {input.fa:q} > {output.tsv:q}'`.
5. Enabling a producer. Wrong: using `CTX.result('assembly', ...)` while `assembly` is disabled.
   Right: use `CTX.contigs(sample)`, which picks the producer or the user's file and errors clearly.
6. Fake success. Wrong: `touch {output.status}` or writing an empty table when the tool failed.
   Right: let the job fail, or write a documented empty state with `lib.states.write_status`.
7. Second scheduler. Wrong: a script that loops over samples and starts tools in parallel, or a
   `run:` block that calls `subprocess` for many jobs. Right: one rule with a `{sample}` wildcard.
8. Thread exports. Wrong: `export OMP_NUM_THREADS=8` in the shell. Right: pass `{threads}` to the
   tool's own thread flag; the prefix caps library threads.
9. `temp()` outputs, `--touch` hints, or `ancient()` to dodge reruns. Not used here; do not add them.
10. A statement after a rule inside a nested `if`. Wrong: `CTX.targets.extend(list(rules.x.output))`
    under the rule inside `if option:`. Right: after the block,
    `CTX.targets.extend(selected_outputs({'x': option}))`. snakefmt 2.1 silently re-nests the first form.
11. Path built with `+`. Wrong: `CTX.result('m') + '/out.tsv'` or `sample + '.tsv'`. Right:
    `CTX.result('m', 'out.tsv')` or `f'{sample}.tsv'`.
12. `def` in a rule file. Wrong: a helper above or inside the guard. Right: put it in `common.smk`
    under the module's heading and pass block-local values as arguments.
13. Required-looking environment variable. Wrong: `os.environ['X']` in a `.smk` file. Right: a
    value from the configuration; an optional variable is read with `os.environ.get('X')`.

## After editing

Run `python scripts/module_map.py`, then the tests in [testing](testing.md). `tests/test_snakemake_lint.py`
runs `snakemake --lint` and fails on any finding outside its short, explained allowlist. New rule files and
scripts that are clean belong in the `CLEAN` list of `tests/test_style_ratchet.py`.
