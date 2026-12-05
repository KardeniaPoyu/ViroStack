# GPT 目标：ViroStack 完整解耦（2026-11-20）

范围是 11 月 19 日接口改造方案（研究进度文件 10 里「接口改造方案」一节）的五条。按阶段继续实现，遇到需 owner 决定的事项记在文末，接着做下一项。

## 当前执行目标：轻量验收收尾

本轮交付现有解耦实现，沿用已经通过的检查和小夹具，在进度文件 10 交接。完整解耦的剩余实现与长期验收单独留档。

## 起点

- 工作目录 `<plugin-refactor checkout>`，分支 `plugin-refactor`，起点 `b0d1969`（已含 `main` 的 `9531048`，以及 V56–V66 修复和适配器）。`<main checkout>` 停在 `main`，不在那里切分支。
- 第一个提交：把本文件复制为 `docs/development/roadmap/goal-decouple.md`，同时处理工作树里没提交的 `goal-next-10h.md`（提交或删掉，二选一，写明理由）。
- 检查用的 Python：`/tmp/virostack-venv-9271/bin` 或 `<alternate pinned controller>/bin`，放在 PATH 最前面。

## 现在哪里耦合（Claude 在 `b0d1969` 上实查）

| 位置 | 现状 |
| --- | --- |
| `modules/result_summary/rules.smk` | 逐个点名 7 个模块取文件：viral_annotation（按工具）、host_prediction、crispr_host_prediction、contamination_flags、catalog_quality、viral_catalog、viral_abundance。 |
| `workflow/scripts/summary/build.py` | `TOOLS` 写死 8 个工具；`ANNOTATION_FIELDS` 写死一百多列，列名带工具前缀；`TABLE_ADAPTERS` 写死两个读取函数。 |
| `workflow/scripts/lib/result_adapters.py` | 适配器是 6 个固定名字（genomad、phabox、iphop、imgvr、dramv、abundance），且默认关闭，`table_adapters: []`。默认配置和路线二配方走的是两条不同代码路线。 |
| `workflow/scripts/tables/source_functions.py`（911 行） | 所有工具的读取函数，加上科学判断：分类一致结果 `choose_consensus`、`phabox_family_check`、IMG/VR 阈值 `imgvr_passes`。 |
| `workflow/scripts/summary/source_branches.py`、`source_extensions.py`、`extensions.py` | 生活史、宿主连接、AMG 汇总、分类组成、新颖性；一个脚本靠 `--mode` 切换。 |
| `workflow/scripts/lib/feature_products.py` | 已有通用约定 `votu_features@1` 和 `module.yaml` 的 `provides`/`requires`，但 35 个内置模块一个都没用；`requires` 只认 `viral_catalog`、`sample_assembly` 两种。 |
| 其他汇总型模块 | `sample_summary` 读 5 个模块；`mag_virus_integration` 读 5 个模块，外加 result_summary；`functional_summary` 读 result_summary；`amg_evidence` 读 catalog_quality；`marker_tree` 读 catalog_quality；`reference_annotation` 读 microbial_profiles。 |
| `workflow/scripts/control/config.py` | `BUILTIN_MODULES` 写死；`Context` 里有只服务单个模块的方法：`dramv_native`、`dramv_annotations`、`viral_abundance*`、`summary_abundance*`、`summary_adapters`、`amg_abundance`、`amg_summary_abundance`、`crispr_array_imports`、`genomad_candidate_imports`、`drep_quality_filters`、`hmm_gathering_cutoff`、`mags`。 |
| `workflow/scripts/control/methods.py`（1,445 行） | `TOOLS` 表、`module_tools` 的模块→工具表，以及每个内置模块的方法段落。只有外来模块走 `contributed_methods`。 |
| `workflow/scripts/control/export.py` | `SUPPLEMENTARY` 写死各模块的结果路径。 |
| `config/reuse.yaml`（259 行） | `extend` 的复用绑定按模块名集中写。 |
| `control/layout_import.py`（1,141 行）、`control/adopt_products.py` | 导入、接管旧产物按模块名写。 |
| `scripts/verify_contracts.py`、`control/errors.py`、`control/audit.py`、`control/status_schema.py` | 按模块名写。 |
| 内置模块的目录布局 | 35 个内置模块的 `module.yaml` 只有 `name`。参数模板在 `config/modules/`，阶段在 `config/stages.yaml`，脚本在 `workflow/scripts/<目录>/`，证据等级在 `docs/development/evidence.md`。`workflow/rules/` 还有 6 个共享规则文件（510 行），`workflow/Snakefile` 的 `RULE_FILES` 按模块名列清单。外来模块可以用的完整布局，内置模块自己没用。 |
| `lib/states.py` | 多个模块的状态文件仍写旧状态词，靠这里翻译（`docs/development/roadmap/risks.md` 的 R28）。 |
| 论文 R 端 | `codex-ideal-implementation/launch-kit-source/r-entrypoints/数据分析/R/`（46 个文件）直接读 `annotation.tsv` 的 21 个带工具前缀的列名。路线二目录下有 11 个 `codex-*` 文件夹，哪份 R 是正式版不清楚。 |

## 完成后的样子

1. **核心不认识任何具体模块和工具。** `workflow/Snakefile`、`workflow/rules/common.smk`、`workflow/scripts/control/`、`workflow/scripts/lib/`、`scripts/` 里不出现内置模块名或工具名。模块清单、执行顺序、交付文件、复用绑定、方法文字都从各模块目录读出来。
2. **模块之间只通过数据约定连接。** 模块在 `module.yaml` 里声明 `provides`（产出哪种数据）和 `requires`（需要哪种数据），核心按数据种类接线，不按模块名。
3. **汇总只做按 ID 合并。** `result_summary` 读所有声明了 vOTU 特征的产品，按 `votu` 合并，不含任何科学判断，也不含任何工具专用代码。
4. **科学判断各归各的模块。** 分类一致结果、宿主连接、生活史、AMG 汇总、IMG/VR 阈值各自是一个模块（或模块里的一步），有自己的设置、方法段落和测试。
5. **加一个工具只加一个目录。** 在 `modules/` 或用户的外部模块目录里放一个文件夹：`module.yaml`、`rules.smk`、脚本、方法钩子、测试。核心不改一行，它的结果就进汇总表、方法段落、导出和 `extend`。
6. **只有一条代码路线。** 删掉"旧读法 / 适配器读法"二选一，`table_adapters` 选项去掉。
7. **科学正确，结果可追溯。** 以研究问题和软件长期可维护、可扩展的目标验收。用历史结果检查同方法、同输入下的回归。查实的旧错误按正确行为修复，并记录受影响的结果。
8. **R 读约定，不读列名。** 论文 R 通过一个读取函数拿特征表，正式版 R 只有一个位置。

## 规矩

- V63、V59、r226 保留为用户可选的开关。已复现的旧错误单独修复，提交和 CHANGELOG 写明依据及受影响产物，使用已有复现或定点测试验证修复。
- CHANGELOG 新开一节「Refactor: decoupling（no method change）」，和方法变化分开。
- 实现完成后更新对应清单并提交。全量 `python scripts/check.py` 放到集中验收。
- 规划指纹会因为命令和脚本路径变化而大面积改变，这是预期的。每次更新指纹，在提交信息里写明是哪类变化（脚本搬家、参数改名、新增特征产物）。工具参数变化按科学问题核对原因并单独记录。
- 不做：往 `main` 提交或推送 `main`；强制推送；删除结果；改论文稿件（R 分析代码可以改）；下载大型数据库。

## 时间和服务器规则（重要）

owner 现在没有几个小时可以等。顺序是：先在代码层面把 D0–D10 全部做完、把问题全部找出来，最后才做长时间验收（D11）。

- 各阶段提交后常规推送 `origin/plugin-refactor`。
- **可以登服务器和集群。** 用途限于短检查：查环境和工具版本、`conda`/模块是否可用、数据库路径和收据是否存在、`pipeline.py check`、`plan`、Snakemake dry-run、单个小夹具的 smoke test、几分钟内结束的单条规则试跑。可以提交这类短测试作业，也可以取消自己提交的作业。
- **单条命令或单个作业不超过 15 分钟。** 本机和服务器都一样。每条可能超过 1 分钟的命令都用 `timeout 15m` 包起来，Slurm 作业设 `--time=00:15:00`。到时被杀，就说明它不属于这个阶段：记下来，挪到 D11，不要换个方式再跑一次。
- **不要猜运行时间。** 你对运行时间的估计一直偏短：几个小时的验收被当成几十分钟。D11 之前不跑任何真实数据规模的作业，包括 75 个样本、11,300 个 vOTU 的完整工具运行、整套路线二运行、完整的 BWA/CoverM 定量。本机的归档回放（读已有表、不调用生物信息工具）可以跑，同样受 15 分钟上限约束；超过就拆小，或者挪到 D11。
- 长时间验收脚本可以在 D0–D10 期间写好，但只写不跑。

## 任务（按顺序做）

### D0 基线和验收表

- [x] 在 `b0d1969` 上生成「改造前金标准」，存到 `<research workspace>/work/decouple-20261120/baseline/`（不要放 `/tmp`）：
  - 46 个规划场景的全部 shell 命令（`tests/planned_shell.py` 的做法）；
  - 每个场景用合成夹具实跑汇总类规则，得到全部产物：`result_summary/` 全部文件与 `extensions/`、`sample_summary/`、`functional_summary/`、`amg_evidence/`、`mag_virus_integration/`、`viral_diversity/`、方法草稿、导出清单。每个文件记 SHA-256；
  - 已有的归档回放（GPT 做过的）：75 样本 × 11,300 vOTU 的四张丰度矩阵、iPHoP 582 个代表、PhaBOX 与 DRAM-v 各 11,300、MAG 功能 228 个。重新跑一遍，记录每份产物的哈希；
  - 论文 R 主分析 42 步在历史 75 样本副本上的全部输出哈希；
  - 空目录、缺文件、部分导入三类夹具的产物哈希。
- [x] 写 `scripts/compare_baseline.py`：给一个新提交，重跑上面全部内容，逐文件比哈希，输出一张差异表，有差异时退出码非零。集中验收时使用。
- [x] 写 `tests/test_core_names.py`：扫描「完成后的样子」第 1 条列的核心目录，列出出现的内置模块名和工具名。现在的命中写进一个允许清单文件，测试要求命中不能超出清单。之后每个阶段都要缩短清单，D9 结束时清单为空。

D0 验收记录。初始代码的 46 个 dry run 保留 587 条 shell 命令。10 个适用场景执行 36 条纯汇总规则并校验 200 个产物，另有 65 个夹具和 529 个产物，46 份场景方法及导出。历史 R 42/42 步完成，两次回放的 176 张科学表及 176 条产物记录均一致。

`b0d1969` 的已有组装的样本汇总缺一个可选参数值，退出时还没产生科学文件。原始失败与 46 份原始计划保留。单独修复 `12284dd` 后，样本汇总新增两份此前未产生的文件，老版已存在的 41 份独立场景产品保持一致。后续计划基线只接受已记录的三个参数写法差异。

研究工作目录 `work/decouple-20261120/baseline/` 保存原始文件、哈希和复放清单。用 `scripts/compare_baseline.py --baseline BASELINE --revision COMMIT --output NEW_DIR` 从已提交版本回放，D0–D10 以 15 分钟进程组时限执行。

D0 的分组对照完成。七个快速分组的 890 项和独立 R 回放的 352 项均零差异。`check.py` 有 2,097 项通过、11 项跳过。另一次八组一体回放的原超时包装未按主机墙钟触发，首次查到墙钟 19 分 48 秒后已终止自己的进程组。该次一体回放的半成品留档，按原时间规则移到 D11，D0–D10 不重跑这项。后续本机包装同时监控墙钟和单调时钟。

### D1 数据约定

- [x] 新建 `schemas/`，每种数据一份 schema，写明列、类型、单位、主键、外键、允许的空值和状态词。数据种类：
  - `sequence_identity@1`：序列 ID、parent、区段起止（1-based，闭区间）、大写序列 SHA-256；
  - `votu_catalog@1`：代表、成员、簇、样本来源；
  - `abundance_set@1`：counts/tpm/rpkm/mean_depth 四张矩阵，加策略标签、样本轴和每张表的校验和；
  - `votu_features@1`：已有，扩展为允许一个产品带多列和每列的含义说明（`description`），并允许声明「这一列在兼容表里叫什么名字」；
  - `gene_annotations@1`：每基因一行，vOTU、基因 ID、坐标、KO（多值）、来源工具、旗标；
  - `host_links@1`：vOTU–宿主边，来源、分类层级、分数、方法；
  - `sample_features@1`：每样本一行的处理指标（QC、组装、候选支持）；
  - `mag_set@1`、`mag_features@1`：MAG 集合与每 MAG 的注释和状态；
  - `status@1`：沿用 `lib/states.py` 的 8 个公共状态词，加 `origin`（this_run / imported）。
- [x] 一个校验器 `lib/contracts.py`，按 schema 校验一个产品（表头、类型、主键唯一、外键能在目录里找到、状态合法）。`scripts/verify_contracts.py` 改成调用它，不再按模块名写检查。
- [x] `docs/usage/data-dictionary.md` 改为由 schema 和各模块的 `provides` 生成，`tests/test_data_dictionary.py` 跟着改。
- [x] `feature_products.py` 的 `INPUT_PRODUCTS` 扩展为上面全部种类；`module.yaml` 的 `provides`/`requires` 可以写任一种类，可以写「可选」，也可以写「需要其中之一」。

D1 验收记录。十种数据约定进入冻结发布，显式声明的产品按列、键、关系、来源及文件哈希校验。原有未声明格式的验收仍由兼容读取保留，旧版文本、JSON 和带产物回执的 JSON 均逐字节一致。生成式数据字典保留了旧表说明。核心名允许项从 1,754 降到 1,649，六个规划指纹只更新三份读取辅助文件的内容摘要。终端回执确认全量 2,147 项通过、11 跳过。七个短分组 890 项对照零差异，一体 R 回放仍按 D0 记录移动至 D11。

### D2 核心按数据种类接线

- [x] `control/config.py`：去掉 `BUILTIN_MODULES`，模块清单由 `modules/*/module.yaml` 发现，顺序来自 `config/stages.yaml` 或模块声明的依赖。新增 `CTX.product(kind, ...)`：按种类找到本次运行里产出这个种类的模块和文件，或者用户导入的同种类文件；`CTX.products(kind)` 返回全部。
- [x] 把 `Context` 里只服务单个模块的方法（上表列出的那些）搬进对应模块。办法是模块目录下的 `hooks.py`，由核心按名字加载。核心里不留这些方法。
- [x] 导入优先级（导入优先于本次产出）、`origin` 记录、CFG021/CFG022 这类检查，改成按种类的通用规则，测试覆盖原来每条规则的正反例。
- [x] `layout_import.py`、`adopt_products.py` 按种类绑定。

D2 验收记录。内置模块由阶段与目录声明发现，保留 35 个原有展示顺序。18 个 Context 方法迁入 8 个模块，旧版本与迁移后的复用条件等价。显式导入优先，选用产物的来源记录在运行身份中。四组旧布局的配置、样本表和前言逐字节一致。七个短基线分组共 890 项零差异，规划命令保持一致，核心名允许项由 1,649 降至 1,483。全量检查 2,165 项通过、11 项跳过。

### D3 产出模块各自输出约定产品

每个模块：在 `module.yaml` 声明 `provides`；读原始工具输出的函数从 `tables/source_functions.py` 搬进模块自己的脚本；输出约定格式的表和状态文件；`compare_baseline.py` 全部一致。

- [x] `viral_annotation`：geNomad、PhaBOX、eggNOG、DRAM-v 各出一个 `votu_features` 或 `gene_annotations` 产品。PhaBOX 的生活史、宿主也在这里出列。geNomad 前病毒子区段沿用 V02 的 `parent_id`/`region_*`。
- [x] `host_prediction`（iPHoP）：出 `host_links`，同时出它在兼容表里那几列的 `votu_features`。原生记录和收据绑定保持现状。
- [x] `crispr_host_prediction`（CrisprOpenDB）：出 `host_links` 和对应特征列。
- [x] `catalog_quality`（CheckV）：出 `votu_features`。
- [x] `contamination_flags`：出 `votu_features`（旗标列保持在兼容表最后）。
- [x] `reference_comparison` 或 IMG/VR 所在模块：出 IMG/VR 命中特征；`imgvr_passes`、BTOP 列覆盖、HSP 并集这些判定搬进这里，阈值仍是这个模块的设置。
- [x] `viral_catalog`：出 `votu_catalog` 和 `sequence_identity`。
- [x] `viral_abundance`：出 `abundance_set`（每个策略一套），默认策略由设置决定。原来 `summary_abundance` 里的「一套丰度、不许混」规则（V48、V61）变成 `abundance_set` 的通用校验。
- [x] `viral_detection`：候选和来源表符合 `sequence_identity`；识别工具适配器（已做）保持。
- [x] 把 R28 列出的仍写旧状态词的生产者（`docs/development/roadmap/risks.md` 的 R28）改为直接写公共状态词。`lib/states.py` 的翻译只留给读旧运行目录用，新运行不再经过它。

D3 验收记录。各生产模块从已有记录发布新类型产物，原有工具调用、阈值及结果路径保留。46 个规划原有科学任务保持一致，新增 76 个模块内投影任务。原报告的变化仅是新增产物依赖。844 项短分组旧产物对照零差异。核心名允许项已降到 1,482。全量检查 2,202 项通过、11 跳过。R28 原路径是否换公共状态留在文末，当前使用已验证的公共状态副本保护老产物的字节。

### D4 科学判断搬出汇总

- [x] 新模块 `taxonomy_consensus`：读所有带分类列的特征产品，按设置 `policy: legacy | phabox_without_genomad_class` 计算一致结果，以及 `consensus_*` 列、`phabox_family_check`。代码从 `choose_consensus`、`consensus_family_evidence`、`consensus_rank_evidence`、`genomad_taxonomy`、`phabox_family_check` 原样搬来。`result_summary.taxonomy_policy` 迁移到这里，旧配置给出 CFG 错误码和 NEXT 提示。
- [x] 新模块 `lifestyle_summary`：读生活史特征和 `abundance_set`，出 `lifestyle_by_sample.tsv`、`lifestyle_summary.tsv`（V65 的 TPM > 0 规则保留）。
- [x] 新模块 `host_summary`：读所有 `host_links` 和 `abundance_set`，出 `host_coupling.tsv`、`host_coupling_aggregates.tsv`。
- [ ] AMG 汇总、AMG 上下文、AMG 宿主：并入 `amg_evidence`，或单独做 `amg_summary`，二选一，写明理由。读 `gene_annotations`、CheckV 特征和 `abundance_set`，不再读 result_summary。
- [x] 分类组成、IMG/VR 新颖性：各自一个模块或一个模块里的独立规则。`summary/extensions.py` 的 `--mode` 拆掉。
- [ ] 旧的输出路径（`results/result_summary/lifestyle_by_sample.tsv` 等）在一个版本内保留为兼容副本，内容和新模块产物逐字节相同。兼容副本写进 CHANGELOG 和 `docs/usage/outputs.md`，注明哪个版本移除。

D4 验证记录。46 个旧场景保留原参数和输入，报告入口迁移 14 处，新增 6 个模块的独立场景。844 份旧产物逐字节一致。核心名允许项降到 1,456。全量检查 2,233 项通过、11 项跳过。

AMG 报告采用单独模块，复用已经保存的证据表。类型化丰度已接入，基因注释和质量特征的类型绑定随 D5–D6 接入。并行测试中的 idxstats 替身现在读完管道再退出。现有规则已改用各模块自己的报告脚本。历史回放还在用原来的多模式入口。旧输出已标注兼容版本，仍需把保留路径改成同一批输入的产物副本并逐项对照。

历史生活史与宿主报表调用各自模块声明的写表入口。旧路径由同一写表逻辑产出，确认报表写完后再发布状态。

旧 AMG 报表和主汇总兼容报表共用暂存发布。先生成整组文件，再发布原路径的表，状态文件最后替换；写表没有完成时保留已有报告。

分类组成、新颖性、生活史证据和宿主证据用同一份已保存输入对照。独立入口写出的 13 份文件与旧结果逐字节一致。记录见 `work/decouple-20261120/d4-standalone-report-parity-2378e12/parity.json`。

### D5 result_summary 变成通用合并

- [ ] `build.py` 只做三件事：读目录；读所有 `votu_features` 产品（内置的、外来模块的、导入的一视同仁）按 `votu` 合并；写 `sources.tsv` 和 `status.json`。不 import 任何工具专用函数。
- [x] 新的主产物 `features.tsv`：列名是 `产品名.列名`，同时出一份列说明 `features.columns.tsv`（列、类型、单位、来源模块、含义）。
- [ ] `annotation.tsv` 保留为兼容视图：列名和顺序由一份映射文件定义（放在 `result_summary` 模块目录里），从 `features.tsv` 生成，原列名和顺序继续兼容，已确认的结果修复按验收标准记录。这份映射是兼容列名的来源。
- [x] 删掉 `TOOLS`、`ANNOTATION_FIELDS`、`TABLE_ADAPTERS`、`lib/result_adapters.py`、`--sources`/`--table`/`--adapter` 三套参数、`table_adapters` 设置。旧配置写了 `table_adapters` 时报 CFG 错误码，NEXT 提示删掉这一行。路线二配方的 overlay 同步删掉这一行。
- [x] `abundance.tsv`（长表）由 `abundance_set` 通用生成。

D5 验证记录。全量 2,327 项通过、11 项跳过。52 个规划保留原科学任务和参数，新增 10 条类型产物与汇总的净任务。529 份冻结夹具产物、两份配方的 102 份产物，以及 46 个场景的方法草稿和导出清单均无字节差异。核心名允许项从 1,456 降到 1,432。

普通入口已移除旧读法选项和旧命令参数。路线二两份叠加配置已移除该选项，另三份文件迁移了 V59 设置位置。归档命令还可通过旧脚本回放；旧输入保留来源校验和所属模块的已有记录处理。旧组合夹具的早期预测记录缺新收据要求的配套文件，这组集中留到 D10 一并对照。

旧汇总从模块声明调用读表代码。规划指纹跟随这些读表脚本和声明，继续使用原有规划检查。

旧输入的列要求、配套文件、两种预测记录入口和丰度收据由生产模块声明。现有绑定格式沿用。

旧四矩阵的文件检查、策略和来源判定由丰度模块持有；主汇总使用同一长表投影，保留输入值的原始文本。

兼容表的源表叠加顺序、派生列位置和末尾状态由列映射文件声明。汇总入口调用统一行构造，读表和派生函数继续由各生产模块提供。

类型化与历史输入共用 sources.tsv 的写入逻辑。旧来源顺序、路径别名、未启用行及丰度来源仍按原格式记录。 汇总状态也共用同一写法，旧报告是否生成由列映射文件声明。

### D6 其他汇总型模块

- [x] `sample_summary`：各模块出 `sample_features`，它按样本 ID 合并，不点名模块。
- [x] `mag_virus_integration`：读 `host_links`、`mag_set`、`mag_features`、MAG 丰度，不再读 result_summary。
- [ ] `functional_summary`：读 `gene_annotations` 和 `abundance_set`。
- [x] `amg_evidence`、`marker_tree`：读 CheckV 特征产品，不点名 catalog_quality。`reference_annotation` 读微生物谱产品，不点名 microbial_profiles。
- [x] `viral_diversity`：读 `abundance_set`。

D6 验证记录。52 份规划完成。全量检查 2,368 项通过、11 项跳过。质控、组装、候选支持和质量汇总从已有文件发布样本特征，兼容视图在小夹具上对齐旧表。质量和微生物组成的消费者使用已绑定的收据。保存数据的功能和 MAG 汇总支持类型输入，MAG 的保存输入流程已脱离 result_summary。这些历史输入的发布者和有些原生默认路由还需下放。

类型化丰度集合、直接导入的旧四矩阵和空长表现由同一独立规则发布。MAG 与汇总共用长表，保留原数值文本、样本顺序和来源记录中的文件路径。旧四矩阵的目录、轴与方法收据检查由丰度模块持有。

原生 MAG 目录发布 `mag_set@1`，从交付的基因组和质量表核对代表身份，已记录的样本来源直接沿用。MAG 报告从声明的代表集选取原分类表，并在读取前验证收据与文件哈希。已保存和显式导入的输入沿用原优先级。

原生 MAG 注释从既有功能表生成 `mag_features@1`，保留每个代表的评估状态和计数。MAG 报告按产物声明验证分类、功能注释和宿主原表的哈希，并继续读取相同的证据文件。功能与宿主收据只约束联表阶段。

MAG 每样本丰度由生产端发布有序文件收据。报告按声明绑定原文件，校验状态、顺序和哈希，也可重用已归档的同一收据。相关规划保留原丰度与联表命令。

功能汇总的 MGE 分支能通过 `gene_annotations@1` 选取并校验原生注释表。新产物校对已有基因 ID 与代表目录，区分空目录和未检出，保留归档输入路径和原表内容。KEGG 主表来自独立的注释投影，可在停用汇总报告时按同一配方生成。旧报告另按交接记录发布。定点回放确认主表、原状态和旧报告的字节，相关规划保留原有 KEGG 命令和正式产物路径。

样本汇总按生产模块声明选择兼容视图，并按样本 ID 合并。目录总表读取已发布的类型化簇与状态。显式提供的组装序列仍可生成原样本表，旧命令入口保留。定点检查覆盖旧报表数值和两份改变输入的规划。

兼容报告规则放入各自模块，沿用现有配置、命令和结果路径。参考注释按声明选择微生物谱；质量消费者使用 CheckV 特征收据。用覆盖旧报告最多的路线二规划确认命令一致。

功能汇总按丰度生产模块的声明选取默认策略对应的产物。显式导入继续优先；旧报表沿用原策略目录中的矩阵。

### D7 中央清单下放

- [x] 方法段落：每个模块目录一个 `methods.py`，提供 `tools(settings)`、`paragraph(settings, run)`、`references()`。`control/methods.py` 只负责收集和排序，内置模块和外来模块走同一条路，`contributed_methods` 并进去。方法草稿和基线逐字节相同。
- [x] 复用：`config/reuse.yaml` 的每个模块条目搬进该模块的 `module.yaml` 的 `reuse:`，格式不变。核心读取所有模块的 `reuse:`。`extend` 的全部测试照旧通过。
- [x] 导出：`export.py` 的 `SUPPLEMENTARY` 改为每个模块在 `module.yaml` 声明 `deliver:`。导出清单和基线一致。
- [x] 错误码：模块专用错误码由模块声明，`errors.py` 汇总；`docs/usage/errors.md` 照旧生成。
- [x] `audit.py`、`status_schema.py`、`verify_contracts.py` 里的模块名清理掉，改为读模块声明。
- [x] `plan_fingerprint.py` 的场景清单可以保留模块名（它是测试），但从模块发现生成的部分改为自动。
- [ ] 内置模块按外来模块的同一布局搬家（布局见 `skills/virome-maintain/references/adding-a-module.md`）。现在内置模块只有 `module.yaml` 的 `name`，其余都放在中央。逐个模块搬：
  - 参数模板 `config/modules/NAME.yaml` → `modules/NAME/config.yaml`；
  - 阶段（`config/stages.yaml`）、方法句、证据等级（`docs/development/evidence.md` 的表）→ `modules/NAME/module.yaml` 的 `stage`、`methods`、`evidence`；
  - 脚本 `workflow/scripts/<目录>/` → `modules/NAME/scripts/`。几个模块共用的脚本放 `workflow/scripts/lib/`，前提是它不认识任何模块或工具；
  - 环境 → `modules/NAME/envs/`；数据库配方 → `modules/NAME/databases.yaml`；测试 → `modules/NAME/tests/`；
  - `workflow/rules/` 的共享规则文件（`annotation.smk`、`genes.smk`、`mag.smk`、`extensions.smk`、`databases.smk`）拆进各自所属的模块。`genes.smk` 是共用的蛋白预测，做成一个产出 `proteins` 产品的模块；`annotation.smk` 的 DRAM-v 旗标校正归 `viral_annotation`；`mag.smk` 归 MAG 链，MAG 链各模块之间用 `mag_set`/`mag_features` 产品连接，不再读共享的 `CTX.result("mag", ...)` 目录；
  - `workflow/Snakefile` 的 `RULE_FILES` 清单删掉，全部规则由模块发现加载。
- [x] `compare`、`export`、`extend`、`status`、`init` 的模板生成，都改为通过数据约定读产品，不点名模块文件路径。

D7 验证记录。53 份规划，2,403 项通过、11 项跳过。核心名允许项降到 517。阶段顺序、环境、数据库配方、工具说明、审计和检查清单都有模块侧声明。通用规则发现取代固定表。独立蛋白模块复制既有 FASTA 并记录哈希。已有路径的归档兼容入口、跨模块遗留逻辑以及剩余中央引用仍需收尾。

方法草稿使用统一的模块钩子入口。内置模块的方法位于各自目录，带方法钩子的外部模块从其已安装发布版生成草稿；跨发布版读取归档时使用原发布中的方法文字和文献声明。外部模块夹具覆盖两条入口和复用。

旧验收按模块声明发现检查、结果路径与必需收据。检查仍保持原来的名称和顺序，验收入口及报告格式沿用。用空目录夹具和缺失收据夹具核对行为。

旧项目导入沿用原命令行和文件角色。导入丰度后需要停用的生产者、接收矩阵的模块和保留其他导入项的汇总入口，都由各模块声明。 样本输入接收方由模块声明，`--no-mags` 根据模块阶段识别要跳过的模块，并兼容旧的命名约定。

五个扩展模块各自绑定共享的命令入口，移除了共享规则文件。模块目录里的源码会出现在模块地图和快速检查中；复用比较沿用规则实际引用的依赖。

43 个模块目录均提供方法钩子。固定方法句仍以模块清单为准。方法草稿、软件表和参考文献与保存的基线逐字节相同。

状态查询与复用检查共用模块状态读取。已有状态文件沿用原优先级；没有旧文件时，从运行记录的冻结模块声明读取可用的状态产物。

运行对照从记录的发布版读取代表序列、多样性表和默认丰度策略的产物声明，共同样本比较也使用同一路径。旧发布版沿用历史相对路径，对照使用原产物收据。

导出从运行记录的冻结发布版读取交付声明。当前 checkout 未安装的外部插件也可按原收据交付文件；外部模块夹具核对了两种导出的同一份文件和清单。

### D8 外部模块和"加一个工具"的证明

- [x] 把一个现有工具完整搬成"只有一个目录"的样子，作为证明。用 PhaBOX：从 viral_annotation 拆成独立模块 `phabox`，所有代码、方法、复用、导出、测试都在 `modules/phabox/`。把这个目录移出仓库、放进外部模块目录后，`release --module-dir` 冻结，规划和产物与在仓库内完全相同；目录拿掉后，核心不报错，PhaBOX 的列从汇总表消失，生活史模块报「缺少需要的产品」并给出 NEXT。
  核对 2026-12-05：三项各有测试。目录移出、`release --module-dir` 冻结后规划和产物与仓库内逐字节相同、拿掉后汇总表没有 PhaBOX 列：`modules/phabox/tests/test_phabox_external_release.py`（合并 main 后重跑通过）。生活史模块缺少产品时报 CFG015、点名 `votu_features@1` 并给 NEXT：`modules/lifestyle_summary/tests/test_lifestyle_summary_module.py` 末尾（删掉 lifestyle 产品后的计划）。生活史检查与 PhaBOX 外部发布没有放进同一个夹具，两条路径走同一个 `ConfigError`。
- [x] 更新已有的 `skills/virome-maintain/references/adding-a-module.md`（不要另起一份）：内置模块和外来模块同一布局，从零加一个工具要放哪些文件、每个文件写什么、`provides`/`requires` 怎么写、方法钩子怎么写、怎么测。按这份文档新写一个玩具模块（读一个假工具的输出，出一个 `votu_features` 产品），放进测试。
- [x] 文档按新结构改：`docs/development/module-map.md`、`architecture.md`；`docs/usage/` 里的 `outputs.md`、`results.md`、`data-dictionary.md`、`import-layouts.md`、`recovery.md`、`quickstart.zh.md`；`config/README.md`、`config/config.yaml`、`config/recipes/*.yaml`；`skills/virome-use/`、`skills/virome-maintain/` 里提到旧路径、旧选项（`table_adapters`、`result_summary.taxonomy_policy`、`config/modules/`）的地方。`skills status` 和 `skills install` 照常工作。

D8 验证记录。54 份短规划。全量测试有 2,405 项通过、11 项跳过，修正唯一风格项后快速检查通过。PhaBOX 的保存表模块完成目录加入、移除和外部冻结的对照。玩具模块贯通特征列、方法、导出和续用。原生计算依旧使用同一条历史共享规则，完整原生规则归属留在本节未完成项。

本机全量检查已覆盖 PhaBOX 的内置、移除和外部冻结三种情况。保存表发布结果一致，原生规则的规划命令一致，缺少所需产品时有 CFG015 和 NEXT。原生工具的实际产物对照留在集群验收。

### D9 论文 R 端

- [x] 定下正式 R 的唯一位置（建议 `<research workspace>/work/mp75-route2-rerun-20261120/r/`）。11 个 `codex-*` 文件夹不删，写一份 `README.md` 说明每个文件夹是什么、正式版在哪里。
- [ ] `00_common.R` 加一个读取函数：给运行目录和「产品名.列名」，返回表，并按 `features.columns.tsv` 检查类型。其余 R 脚本里的 21 个工具前缀列名全部改为通过它读取。
- [x] R 主分析 42 步在历史 75 样本副本上重跑，输出和 D0 记录的哈希一致。

D9 验证记录。正式 R 放在研究工作区路线二目录下的 `r/`，原有 11 个归档目录保留。已有 13 处直接读表改走共享读取器。历史输入继续按原有参数读取，绑定了特征表和列说明的发布输入会先校验类型和原有单元格。历史回放 352 份产物哈希与冻结基线一致。这里的仓库提交只增加回放记录，上阶段通过的代码检查继续适用。

D9 读表迁移补记。正式 R 的 13 个脚本文件使用产品限定字段名。CheckV 的质量和完整度从同一带收据的特征表对照，合成夹具核对了重排后的代表序列、原报告列名与类型，并拒绝不同的数值。补充表 S2 的既有分数和计数已绑定产品字段，并在小夹具上核对了数值、顺序和 R 类型。巨型病毒核对仍有原始输入字段未迁移。

### D10 收尾

- [x] `tests/test_core_names.py` 的允许清单为空。
- [ ] 用 `scripts/compare_baseline.py` 查找回归。逐项说明新增产物、兼容格式变化和已确认的修复差异。其他差异继续查因。
- [x] `python scripts/check.py` 全量通过，规划指纹和证据摘要更新，原因写清。
- [x] 路线二配方和旧目录对照两个试跑项目重新锁定、规划，任务数变化写明原因。
- [x] 推送 `plugin-refactor`。
- [x] 在研究进度文件 10 写本轮验收交接及后续事项。

D10 冻结对照覆盖 1,196 份已有数据和收据，全部 SHA-256 相同，另有 31 份已登记的新产物。已有 46 个规划场景中的 545 条科学命令按记录的脚本迁移位置核对，科学参数一致。原始规划反映了新增产物和脚本位置。保留五个可逐字节核对的历史入口，发布时从模块拥有的源文件写入原路径，保持存量来源记录可复核。正式 R 导出器现已记录特征表及列字典的成对收据。

两份合成试跑项目以 `64473d9` 重新锁定并完成 dry-run。路线二为 93 个任务（最初 71，上次 89），本次新增 MAG 输入核验、丰度长表投影、归档基因注释发布和独立旧报表各 1 个。旧目录对照为 20 个任务（最初 15，上次 19），本次新增 MAG 样本丰度收据 1 个。锁文件与任务差异记录见 `work/decouple-20261120/d10-relocked-64473d9/`。

已确认的修复差异可用 `--approved-changes` 随对照登记。JSON 以差异表中的完整产物路径为键，填写原摘要 `baseline_sha256`、修复后的 `current_sha256` 和原因 `reason`。对照记录会保存原因；产物缺失、回退到旧值或出现第三种值时仍报告失败。

方法和导出分组以 `3f89aac` 对照，46 份产物逐字节一致。单独回放分组时只核验所选分组的适配器，共用的准备脚本仍按原清单核验。

`2378e12` 的本机 `scripts/check.py --jobs 8` 通过。2,443 项测试通过、11 项跳过，54 个规划与 9 条已绑定证据一致。分支远端已核对。记录见 `work/decouple-20261120/stage-logs/d10-current-check-2378e12.log`。

当前分支 `e3e1c55` 上，两份小夹具重新锁定后均完成 dry-run。路线二 93 个作业，旧目录对照 20 个作业，各规则的任务数与上次一致。

用已通过全量检查的规划记录复核 `9517fdb`。46 个旧场景中的 545 条科学命令对照一致，记录见 `work/decouple-20261120/d10-native-plan-audit-9517fdb.json`。

### D11 长时间验收（D0–D10 全部完成并推送之后才开始）

- [ ] 执行 D0 移交的八组一体基线回放。D0 的独立分组已核对，超限运行的证据保存在 D0 日志。

- [ ] 开跑之前，先用小规模实测推算时间：在服务器上用 1 个样本跑完要验的那段流程，记下实际用时，按样本数和 vOTU 数推算全量用时，把推算写进 10，然后再开跑。不能只凭感觉估。
- [ ] 按 D0–D10 期间写好的脚本运行：两样本试跑（BWA + CoverM primary，和旧目录对照）、停一次控制器再 `resume`、路线二整套在集群上的真实工具运行。
- [ ] 结果和金标准对照，差异写进交接。

### 2026-12-05 对未勾选项的逐项核对（只读审查，未改代码，没有勾选任何一项）

合并 `origin/main`（6240604）之后逐项读代码核对。结论：下面 13 项都不是"忘了打勾"，而是确有未做的部分。

- **R28 旧状态词**：`workflow/scripts/annotation/genes.py`、`viral_quality/scripts/quality.py`、`catalog_quality/scripts/catalog_quality.py`、`viral_detection/scripts/{call_viruses,merge_candidates}.py`、`phabox/scripts/native_operation.py`、`gene_sharing/scripts/vcontact3_products.py`、`workflow/scripts/mag/collection.py`、`comparison/public_catalog.py` 仍经 `common.status()` 写旧词。改写会改变这些 `status.json` 的字节，与上面"做完后一起问 owner"里的选项 A 冲突。等 owner 选 A 或 B，不动。
- **AMG 汇总**：已选单独模块 `amg_summary`，理由：它的输入是已保存的证据表、可以不开 `amg_evidence` 单独用，而且三个旧报表（context、tiers、host）要保持原字节。没做完的是 `legacy_reports.smk` 仍以 `result_summary` 的 `annotation.tsv`、`abundance.tsv` 为输入，也没有 `gene_annotations` 类型绑定。
- **旧输出路径兼容副本**：现在是旧写入器重算，不是新产物的逐字节副本；`docs/usage/outputs.md` 和 CHANGELOG 已写明 0.2.0 移除，但没写"逐字节相同"。需要加复制规则和逐对字节测试。
- **`build.py`**：通用合并 `merge_features.py` 已不 import 工具代码，但旧保留路径 `retained_build.py`（`policies`、`common`、`sys.path`）、`annotation_view.smk`（按工具名分支）、`acceptance.py` 的 iPHoP 检查仍点名工具。
- **`annotation.tsv` 兼容视图**：映射文件 `legacy-columns.json` 已在模块目录，通用路径由 `features.tsv` 生成；旧保留路径 `build_retained_rows` 的行是否来自 `features.tsv` 还没追完。
- **`functional_summary`**：`hooks.py` 已选 `gene_annotations@1`/`abundance_set@1`，但 `module.yaml` 没有 `requires:`，`rules.smk` 仍回落到 `result_summary` 的 `annotation.tsv`，`hooks.py` 还读 `result_summary` 的设置，并有重复的旧脚本留在 `workflow/scripts/{evidence,functional_summary}/`。
- **内置模块搬家**：`config/modules/`、`RULE_FILES` 已去掉；仍在中央的有 `workflow/rules/{abundance_projection,common,databases}.smk`、`modules/mag_catalog/mag.smk` 与共享的 `CTX.work("mag")` 目录，以及 `workflow/scripts/` 下 `mag/ integration/ host/ extensions/ comparison/ annotation/ catalogs/ abundance/ …` 等按模块分的目录。
- **PhaBOX 单目录证明**：`modules/phabox/tests/test_phabox_external_release.py` 已证明目录移出、`release --module-dir` 冻结后计划和产物与仓库内相同，移除后汇总表没有 PhaBOX 列（本次合并后重跑 2 项通过）。没证明的是"生活史模块报缺少需要的产品并给 NEXT"：`lifestyle_summary` 的 `requires` 全是可选的。
- **`00_common.R` 读取函数**：在研究工作目录，不在仓库内，本次未动。
- **`compare_baseline.py` 找回归、八组一体回放、1 样本实测推算、两样本试跑、停控制器再 `resume`、集群真实工具运行、金标准对照**：见本次交接。

R28 完成记录（2026-12-05）。生产者脚本的 `status.json` 改写公共状态词：`succeeded`→`completed`，`no_candidates`→`empty_candidates`，`all_filtered`→`filtered_all`。涉及 genes、viral_detection、viral_quality、viral_catalog、catalog_quality、phabox、viral_annotation、viral_abundance、qc、mag_catalog。`lib/states.py` 的翻译只留给读旧运行目录，直接比较词的读取方在同一处同时接受新旧词。不是 `status.json` 的文件（公共目录检索回执、vConTACT3 清单、MAG 池来源记录、defense `tables.json`、MAG 选择状态）保持原词，不改它们的字节。测试：`tests/test_public_status_words.py` 去掉改动就失败，另有 14 处原测试断言改为公共词。规划指纹 54 份只因被改脚本的内容哈希变化而更新，没有命令变化；9 条证据行换了新哈希并写明原因。基线对照：在 `d85e896` 与前一提交 `48f4259` 上用同一套适配器各回放 synthetic、solo、combined、methods 四组，两份差异表只有一项不同，即 `all_modules/results/result_summary/feature_status.json`（基线里没有的新产物），基线已有的任何 `status.json` 哈希都没有因此改变，所以没有加批准例外。archives、r、recipe-plan-gold 未重放（旧适配器清单摘要不符或耗时），不影响这个结论之外的范围。完整 `check.py`：2606 通过，11 跳过，54 份规划指纹、10 条绑定证据全部一致。

### 2026-12-05 本地可做的几项：停下的理由

下面四项没有动代码，各自要么超过几小时，要么需要 owner 先选口径。没有勾选。

- **旧输出路径改成兼容副本**。旧表由 `publish_summary_legacy_reports` 在只开 `result_summary` 时就重算。要变成"新模块产物的逐字节副本"，旧路径就得依赖 `lifestyle_summary`、`host_summary`、`taxonomy_composition`、`reference_novelty` 已启用；这些模块没开时，旧路径是继续用旧写入器，还是报错，要 owner 选。无论怎么选，所有含 `result_summary` 的配方的 DAG 和 54 份规划指纹都会变，加逐对字节测试和证据行更新，估计一天以上。
- **AMG 旧报表读类型化产物**。`modules/amg_summary/legacy_reports.smk` 的三条规则以 `result_summary` 的 `annotation.tsv`、`abundance.tsv`、`status.json`、`sources.tsv` 为输入，并写进 `result_summary/extensions/`。改读 `gene_annotations`、CheckV 特征和 `abundance_set`，需要 `amg_evidence` 先声明基因证据表的产品类型和字节对照夹具，再改三条规则；估计一天以上。
- **`build.py` 保留路径、`annotation_view.smk`、`acceptance.py` 的工具名**。`retained_build.py`（`policies`、`common`、`sys.path`）、`annotation_view.smk`（按 genomad、dramv、iphop、crispropendb、checkv 分支）、`acceptance.py` 的 iPHoP 检查，都要换成各模块的声明，并让保留路径的行也由 `features.tsv` 生成；每一步都要旧表逐字节对照。估计一天以上。
**2026-12-05 owner 选了 A（报错带 NEXT），实施时发现前提不成立，已停。** KEGG 的主表（`kegg_master`）是 `result_summary` 合并出的每 vOTU 宽表 `annotation.tsv`（含 ko 列和污染标记）。没有任何模块声明 `kegg_master` 这个保留输入，`viral_annotation` 只提供 DRAM-v 的基因表（`gene_annotations@1`，格式不同）。所以去掉回落后，一次新跑里 KEGG 汇总**只能**靠 `kegg.master` 指向外部表，"启用 viral_annotation"这条 NEXT 是错的。已受影响：11 个测试（`test_extend_kegg_abundance`、`test_functional_input_products`、`test_bacterial_carrier_selection`、`test_abundance_default_policy`、`test_evidence`、`test_dramv_disabled_feature_imports`），不在指纹场景里。草稿补丁存在共享笔记目录 `item4-option-a-draft.patch`，工作树已还原。需要 owner 重新选（见给上级会话的问题）。

- **`functional_summary` 去掉 `result_summary` 回落**。`rules.smk` 在没有 `gene_annotations` 产品时用 `result_summary` 的 `annotation.tsv` 当 KEGG 主表；去掉它要决定"没有基因注释产品时是报错，还是自动要求 `viral_annotation` 先出这个产品"（owner 选）。另外，`workflow/scripts/evidence/` 和 `workflow/scripts/functional_summary/` 里的文件是有意保留的、可逐字节核对的历史入口（D10），不是重复脚本：`tests/test_evidence.py` 等十几处测试在用，不能删。上一份审查说它们是重复，这里更正。

## 完成的定义

本轮交付基于现有实现和已通过的本机验收。各阶段仍开放的条目留作后续任务。

1. 核心名允许清单为空。
2. 小夹具规划、历史科学命令和已选报表与基线对照。确认的旧错误单独记录。
3. PhaBOX 的保存表覆盖内置、移除和外部冻结，原生入口覆盖规划。
4. 玩具模块通过汇总、方法、导出和复用检查。
5. 当前主汇总入口移除旧适配器开关及旧 CLI。
6. 本轮实现通过一次完整 `check.py`，保留跳过记录。
7. 本轮交付的模块声明、方法钩子和数据接线有可核对的位置，兼容入口和剩余迁移项有交接记录。
8. 分支推送，轻量验收和后续事项写入进度文件 10。

全量归档回放、原生工具产物对照和 D11 集群实跑后续单独安排。

## 停止条件

- 某一步让 `compare_baseline.py` 出现非预期差异，而且一小时内找不到原因：把差异记进交接，这一步回退到上一个通过的提交，跳到下一个不依赖它的任务继续做。
- 可复现的旧错误按研究目标修复。仍需选择科学口径的事项记在文末，继续处理独立任务。

## 启动记录

- 这里记录全部阶段、验证和完成门槛。本机工作树路径及研究交接位置以原始研究文件为准。
- 原 `goal-next-10h.md` 已移出工作树并原样保存在本机验收工作目录。它的工作范围已由本目标接续，保留副本便于核对早期记录。

## 做完后一起问 owner

（GPT 在这里追加，一条一行，每条写清两个选项各会带来什么影响。）

- **已决定（2026-12-05，owner：选 B，"换呗，反正不太影响了"）。** D3/R28。选 A 时旧状态路径保持字节一致，新类型产物使用公共状态及来源。选 B 时替换原路径状态词，需要允许旧状态 JSON 的哈希变化。当前按 A 保住基线。
