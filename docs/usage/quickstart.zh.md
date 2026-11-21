---
description: "写给要在 Slurm 集群上跑 ViroStack、并且用 AI 编程助手帮忙的组内同学；这页只讲最常用的路。"
---
# ViroStack 上手指南（中文）

写给要在 Slurm 集群上跑 ViroStack、并且用 AI 编程助手帮忙的组内同学。
英文文档是准绳；这页只讲最常用的路。命令里的 `/data/study-a` 换成你自己的项目目录。

## 1. 这是什么、适合谁

ViroStack 是一个 Snakemake 流程，从双端 reads 做到病毒 OTU（vOTU）目录、丰度、注释和宿主预测，也能从已有的 vOTU 目录接着做。
每个分析是一个模块，不打开就不会跑，也不需要对应的数据库。
内置模块的参数模板在代码目录的 `modules/模块名/config.yaml`。项目的阈值和其他覆盖值写在项目配置里。
要先说清楚：大多数模块还没有在真实数据上验证过，目前只有合成数据或小样本的记录。
每个模块验证到哪一步，看 [evidence](../development/evidence.md)；新集群先用一两个样本试跑。

项目、数据库和运行结果都放在代码目录（checkout）之外。所有命令从 checkout 里执行：

```bash
python scripts/pipeline.py --help
python scripts/pipeline.py skills install   # 给 AI 助手装上随仓库带的两个 skill，只需一次
```

## 2. 四条起步路线

`init` 不会覆盖已有文件。它在项目里写出 `samples.tsv`、`configs/<recipe>/config.yaml`、
`databases.yaml` 模板、`NEXT-STEPS.md`、`site.yaml` 和 `PLAN.md`。

**路线 A：reads 到 vOTU 丰度**（质控、组装、病毒识别、CheckV、vOTU 目录、丰度）

```bash
python scripts/pipeline.py init --project /data/study-a --recipe reads-to-votu-abundance
```

**路线 B：reads 到完整的病毒组生态分析**（在 A 之上加多样性、分类、生活方式、宿主、基因共享网络、AMG 证据和 MAG）

```bash
python scripts/pipeline.py init --project /data/study-a --recipe reads-to-virome-ecology
```

A 和 B 都要填 `samples.tsv` 的 `sample`、`read1`、`read2` 三列，其余列留空。

**路线 C：已有 vOTU 目录**（不做质控、组装、识别和聚类）

```bash
python scripts/pipeline.py init --project /data/study-a --recipe catalog-to-virome-ecology
```

- 在生成的 config 里把 `inputs.viral_catalog` 设成你的 vOTU 代表序列 FASTA（每个 vOTU 一条）。没设之前 `check` 会停下并报 `CFG015`。
- 序列 ID 就是之后所有表里的 vOTU ID。
- 默认把 `samples.tsv` 里的 reads 比对到这个目录来算丰度。reads 原样使用，因为质控是关的。

已经有丰度矩阵、没有 reads 时，不比对，改为导入。生成的 config 注释里写了同样的步骤：

1. `viral_abundance` 设 `enabled: false`；`samples.tsv` 的 `read1`、`read2` 留空，样本名要和矩阵列名一致。
2. `viral_diversity` 加 `parameters: {abundance: /path/votu_tpm.tsv}`。
3. `amg_evidence` 加 `parameters: {abundance: /path/votu_tpm.tsv}`（TPM 矩阵）。
4. `result_summary` 的 `parameters` 下加 `imports`，四个矩阵要么都给要么都不给：

```yaml
imports:
  counts: /path/votu_counts.tsv
  tpm: /path/votu_tpm.tsv
  rpkm: /path/votu_rpkm.tsv
  mean_depth: /path/votu_mean_depth.tsv
```

矩阵是制表符分隔，第一列列名为 `vOTU`，每个样本一列，行名要和目录里的序列 ID 一致。改完再跑 `check` 和 `plan`。

**路线 D：接着做别的流程已经跑完前几步的项目**

如果项目的前几步（读段质控、组装、病毒候选，也可能连 vOTU 目录和丰度矩阵）已经用别的流程跑完，不用重跑：
写一个小的布局文件（layout），说明那个流程把每样产物放在哪、怎么标记一个阶段跑完，然后

```bash
python scripts/pipeline.py init --project /data/study-a --import-layout LAYOUT.yaml \
  --from-run /data/old-run --from-stage NAME
```

它先检查那次运行（阶段标记、文件齐不齐、样本对不对得上），再生成配置和 `samples.tsv`，原文件只读不改。
布局文件的写法和完整例子见 [import-layouts](import-layouts.md)。`--recipe` 也可以给自己的配方文件路径（`--recipe PATH.yaml`）。

`init` 之后先看一眼机器和站点设置：

```bash
python scripts/pipeline.py doctor --project /data/study-a
```

## 3. 数据库

`check` 会列出你打开的模块缺哪些数据库、每个怎么获取。没打开的模块不需要数据库。

集群上已经有的库不要再下载，登记一下就行：

```bash
python workflow/scripts/databases/manage.py register --resource checkv \
  --source /shared/existing-checkv \
  --receipt /data/study-a/reference-receipts/checkv.json \
  --write-config /data/study-a/configs/reads-to-votu-abundance/databases.yaml
```

- `--source`：单文件库（比如 DIAMOND 索引）给文件本身，目录型的库给目录。
- `--receipt`：登记时写下的“回执”，记录这份库的内容，之后每次运行靠它确认库没变。
- `--write-config`：把结果写进项目的 `databases.yaml`。**不要手工改 `databases.yaml`**，让 `register` 来写，否则路径和回执对不上。
- 登记会把整个库完整读一遍。大库（几十上百 GB）要放进 Slurm 作业里跑，不要在登录节点上跑。

每个库的来源和安装方式见 [databases](databases.md) 和 [resource acquisition](resource-acquisition.md)。下载之前先问负责人（见第 8 节）。

## 4. 跑之前：check → plan → prepare

先把 Slurm profile 复制进项目，再填账号和分区：

```bash
mkdir -p /data/study-a/profiles
cp -r profiles/slurm /data/study-a/profiles/slurm
```

在复制出来的 `config.yaml` 里设置 `slurm_account` 和 `slurm_partition`，写法参考 `profiles/site.example/config.yaml`，说明见 [profiles](../../profiles/README.md)。
注意：`profiles/slurm` 目前还没有真实提交的记录，所以先做小规模试跑。

然后按顺序：

```bash
CONFIG=/data/study-a/configs/reads-to-votu-abundance/config.yaml
PROFILE=/data/study-a/profiles/slurm

python scripts/pipeline.py check   --config $CONFIG
python scripts/pipeline.py plan    --config $CONFIG --profile $PROFILE
python scripts/pipeline.py prepare --config $CONFIG --execute
```

- `check`：检查配置、样本表和数据库，不跑任何分析。
- `plan`：列出将要跑的全部作业，不提交。看一遍，确认是你想要的。
- `prepare --execute`：建好所选模块的 Conda 环境，并各自做一次冒烟测试。不加 `--execute` 只是查看。

## 5. 跑和看进度

提交作业之前先得到负责人同意。

```bash
python scripts/pipeline.py run --config $CONFIG --profile $PROFILE --detach
```

- `--detach`：控制进程自成一个会话，关终端或 SSH 断线不会让它停。
- 作业时限不够时用 `--stage` 分段，可选 `reads`、`viruses`、`quantify`、`annotate`、`mags`、`report`；之后用 `resume --stage 下一段` 继续，或不带 `--stage` 跑完剩下的。

看进度只用一条命令，它只读、不改任何东西：

```bash
RUN=/data/study-a/runs/run-001
python scripts/pipeline.py status --run $RUN            # 一屏说明，最后给出下一步该用的命令
python scripts/pipeline.py status --run $RUN --brief    # 一行
python scripts/pipeline.py status --run $RUN --json     # 给 AI 助手读，字段见 status-schema.md
```

中断或失败后，在同一个运行里继续：

```bash
python scripts/pipeline.py resume --config $CONFIG --profile $PROFILE
```

`resume` 不会把同一个作业提交两次。

**失败时先查原因。** 先看 `status`，需要别人帮忙时打一个诊断包：

```bash
python scripts/pipeline.py diagnose --run $RUN
```

它写到 `PROJECT/support/` 下，不含 reads、环境变量和完整日志，但发给外部之前仍要先问人。

**不要手动补文件，不要放空文件，不要手写 `status.json`。** 原因：

- 流程靠文件是否存在来判断一步是否完成。空文件会让下游把“失败”当成“没有结果”继续算，错误被藏起来，之后没人能发现。
- 结果必须来自工具的真实运行。工具确实什么都没找到时，流程会自己把这一点记录下来，不需要你动手。

更多情况见 [recovery](recovery.md)。

## 6. 跑完之后

结果都在运行目录里：

| 内容 | 位置（相对运行目录） |
|---|---|
| 各模块结果，每个模块带一个 `status.json` | `results/<module>/` |
| vOTU 代表序列和成员关系 | `results/viral_catalog/representatives.fna`、`membership.tsv`、`members.tsv` |
| vOTU 丰度矩阵（本次运行的默认策略，未另行配置时为 CoverM `primary`；每个策略另有自己的目录 `coverm_primary/`、`breadth_filtered/`） | `results/viral_abundance/votu_tpm.tsv`、`votu_counts_breadth_filtered.tsv`、`votu_rpkm.tsv`（同目录的 `status.json` 写明来自哪个策略） |
| 多样性 | `results/viral_diversity/alpha.tsv`、`bray_curtis.tsv`、`pcoa_scores.tsv` |
| 运行记录（代码版本、数据库、环境） | `provenance/` |
| HTML 总览 | `report/index.html` |

每个文件的含义见 [outputs](outputs.md)，文件状态和证据的解读见 [results](results.md)，列名见 [data dictionary](data-dictionary.md)。

验收报告（只读，不改运行目录）：

```bash
python scripts/acceptance.py --run $RUN
python scripts/acceptance.py --run $RUN --output acceptance.md   # 写成 Markdown 文件
```

写论文用的材料：

```bash
python scripts/pipeline.py methods --run $RUN   # 方法草稿、软件清单和引用，默认写到 PROJECT/methods/RUN_NAME
python scripts/pipeline.py export  --run $RUN   # 投稿材料包，默认写到 PROJECT/export/RUN_NAME
```

方法草稿是草稿，要自己读一遍再用。宿主预测和基因注释是计算证据，不等于感染或表达的证明。

## 7. 更新和修复

项目里有一个锁文件 `virostack.lock`，把项目固定在一个冻结的代码版本上。
所以 `git pull` 拉了新代码，项目不会跟着变，直到你明确接受。

先看，再接受：

```bash
python scripts/pipeline.py upgrade --config $CONFIG            # 只看：配置差异，以及按模块分组的改动文件
python scripts/pipeline.py upgrade --config $CONFIG --accept   # 接受：把锁移到当前 checkout 的版本
```

接受升级对之后的每次运行都是方法变更，要记在项目的 `PLAN.md` 里。接受之后分两种情况：

**运行还没跑完**：

```bash
python scripts/pipeline.py resume --config $CONFIG --profile $PROFILE --adopt-release
```

只有当改动的文件都属于还没产出结果的模块、并且没有环境变化时才允许，否则会拒绝。这样新旧代码不会混在同一份结果里。

**运行已经跑完**：在旁边开一个新运行，复用旧运行里校验过的结果。

```bash
python scripts/pipeline.py extend --from-run /data/study-a/runs/run-001 \
  --config $CONFIG --output /data/study-a/configs/run-002/config.yaml \
  --run runs/run-002 --dry-run
```

- `--dry-run` 只报告哪些会复用、哪些不会，不写任何东西。看过之后去掉它再执行。
- `--run` 是新的运行目录，相对项目根目录。
- 现在除了目录、丰度和注释表，iPHoP、CheckV 和 IMG/VR 的结果也会复用，不用重跑。
- 只想给跑完的运行加一个模块、别的都不变时，在 config 里打开它，用 `python scripts/pipeline.py add --config $CONFIG`。

## 8. 规矩

对人和对 AI 助手都一样（出自仓库的 `AGENTS.md`）：

- 做下面这些事之前**先问人**：提交或取消作业、下载、删除结果、把数据发到外部。
- 结果必须来自真实运行。一步失败了就查原因，不要用空文件或手写的状态顶替。
- 说清楚哪些是真的跑过的，哪些只是纸面上检查过的。
- 账号密码和未发表的研究数据不要写进 issue、文档和 git。

让 AI 助手干活时，把授权范围写明白，例如：

> 读 `skills/virome-use/SKILL.md`。项目在 `/data/study-a`。帮我跑 `check` 和 `plan`，告诉我缺哪些数据库。不要下载，不要提交作业。

## 9. 出错了去哪查

- 每条报错都带一个错误码（如 `CFG015`）、一行 `NEXT:`（下一步该做什么）和一行 `DOCS:`（文档位置）。先照 `NEXT:` 做。
- 错误码的含义：[errors](errors.md)。
- 运行状态和恢复办法：`status --run RUN`，然后看 [recovery](recovery.md)。
- 本地跑和集群跑的细节：[running](running.md)；配置怎么改：[configuration](../../config/README.md)。
