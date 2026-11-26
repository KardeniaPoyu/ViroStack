# 目标：修完 Claude 对 2775f66 的验收问题（2026-11-21）

owner 2026-11-21 说「直接帮我把这些问题修了」。问题清单和位置见验收记录
`/Users/skitse/macrovirus-process/毕设/风险项/16_Claude验收_plugin-refactor_20261121.md`（本机研究文件，不进仓库）。
每项做完勾上，写上提交号。

## 已经定下的

- 修复在 `plugin-refactor` 上做，先把 main（到 `e718fd5`）并进来，再修。
- 导入丰度（验收第 2 项）：一次运行只解析一次「用哪套丰度」，viral_diversity、functional_summary、
  amg_evidence 都用这个结果。既有导入又有本次运行的丰度、配置又没写明用哪套时，规划阶段报错并给出 NEXT。
- 提交信息里不写 AI 署名。

## 任务

- [x] F0 并入 main：解决冲突；main 的 iPHoP base_hosts 审计搬进
  `modules/host_prediction/scripts/iphop.py`；VirSorter2 的文件模式搬进对应模块的 `databases.yaml`；
  CHANGELOG 和 evidence 两边都保留；重新生成规划指纹；逐个核对自动合并的文件落在生效的代码上。
  验收：合并提交上 main 新增的测试都在并且通过。
  完成：合并提交 `eabff4b`；main 新增的 15 个测试都在并且通过，全量 `scripts/check.py` 通过（2463 passed，11 skipped，指纹 54/54 一致）。
- [x] F1 已选的来源没有读取器时报错（验收第 1 项）。验收：删掉 `modules/phabox` 后汇总失败的测试，
  修复前不通过，修复后通过。`15a2896`：新错误码 CFG024（集成时由 CFG023 改号，CFG023 归丰度来源选择；规划阶段和汇总脚本都报），
  `tests/test_summary_missing_reader.py`。
- [x] F2 导入丰度不再混用（验收第 2 项）。验收：正例（显式选择，所有消费者用同一套）和反例（含糊时报错）测试。提交 `9c11919`：`Context.abundance_source()` 统一解析，`inputs.abundance_set` 指定来源，含糊时 `CFG023`；测试 `tests/test_abundance_set_choice.py`（在 eabff4b 上 15/16 失败，修复后全过）。
- [x] F3 默认配置改走读取器这件事记进 CHANGELOG；汇总单元测试改走读取器路径（验收第 3 项）。
  `852e1f6`：`tests/test_summary_reader_defaults.py` 覆盖三类边缘输入。
- [x] F4 更新回放读取器清单，重跑 solo、recipe-plan-gold、archives 三组（验收第 4 项）。
  验收：三组跑完，差异逐条有解释。读取器在仓库外（研究工作目录 `tools/*_f4.py`，清单
  `f4-replay-adapters.json`），仓库里没有要改的代码。在 `84f2a0a` 上重跑六组，875 份：836 份逐字节一致，
  31 份是已登记的新产物，8 份是 a11afd4 删掉 `table_adapters` 行带来的方法草稿变化，没有无法解释的差异。
  这 8 份里有 5 份的 `taxonomy_policy` 行跟着挪了位置（它排在 `table_adapters` 后面），不影响科学输出。之后 `87b0c8a` 把这一行放回原位，方法草稿只少 `table_adapters` 一行。
- [x] F5 小修：方法草稿的 `table_adapters = []` 行、`status` 把产品收据算进状态计数、数字检查放过
  `1_000` 和 `" 90 "`。每条带测试。提交 a11afd4（方法行）、0f8f1c7（状态计数）、657408e（数字检查；整数本来就用正则，只有 number 放过）。
- [x] F6 全量 `python scripts/check.py` 通过。在合并提交 `a8c79dc` 上：2536 passed，11 skipped，全部检查通过。
  同一提交上六组回放重跑：875 份里 836 份逐字节一致，31 份已登记新产物，8 份方法草稿只少 `table_adapters` 一行。
- [x] F7 再并入 main（到 `62be708`，标签 `paper-route2-v8`，11 个提交）。做法同 F0：main 的改动搬进现在管这段代码的模块
  （CrisprOpenDB 改进 `modules/crispr_host_prediction/scripts/crispropendb.py`；KEGG 复用绑定进 `modules/viral_abundance/module.yaml`
  的 reuse；复用丰度的读取（`abundance_producer` 等）、compare、audit、acceptance、SEN003 进 `modules/viral_abundance/`；KEGG 矩阵检查成为
  functional_summary 的 `kegg_abundance_matrices` 钩子；方法草稿里复用模块的段落由模块的 `reused`/`reused_paragraph` 钩子给出；
  export 按复用记录从来源运行取被复用模块的表，核心代码里不写模块名）；CHANGELOG 和 evidence 两边都保留；重新生成规划指纹（54/54）和
  module-map；六行 evidence 换成这个布局的摘要并写明原因（五行只因 main 的 `lib/tables.py` 文件权限修复，`mag_abundance` 记为从这次合并起观察）。
  一个测试夹具改为记录冻结版本的真实代码摘要（这个分支的 export 会核对它）。
  验收：合并提交 `664e8ca` 上 main 新增和改过的测试（`test_extend_reused_abundance_tools`、`test_extend_kegg_abundance`、
  `test_gtdbtk_release_env`、`test_shell_arguments`、`profile/test_slurm_generic`、`test_lib`、`test_abundance_default_policy`、
  `modules/crispr/tests/test_crispr_host`）都在并且通过；全量 `scripts/check.py` 通过（2581 passed，11 skipped，指纹 54/54，evidence 10/10）。

## 不在这一轮

- 在集群上用真实数据跑这个分支（验收第 5 项）：要提交作业，等 main 上的论文试跑跑完、owner 同意后再做。
- 推送、删除验收输出目录：要 owner 点头。
- IMG/VR 阈值合成一处设置、目标文件里没勾的长期结构项：以后再做。
