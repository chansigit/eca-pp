# subset 步骤 · 需求规格

> eca-pp 0.5.6 · 2026-10-26
> 从一个已标准化的产物里挑出一部分细胞，写成同样合格的标准形。
> 起因：tabula-sapiens-clean（28 个器官）是 2026-09-07 用临时脚本从 tabula-sapiens 挑出来的，
> X 里存的是原始计数，result.json 的数字也是从源产物照抄的；identify-columns 的探针做 HVG
> 时对 X 取 expm1，结果溢出成无穷大而崩溃。从一个产物派生另一个产物，以后只走这一步。
> **0.6.0（2026-12-02）**：标准形改为“X 是整数 counts，产物里只有这一个矩阵”
> （[standardize 规格](standardize-spec.md) §2、§5.6）。本步的源和输出都是这一形态。

## 1. 输入

- `src`：standardize 或 subset 的产物，可以给 OUTDIR，也可以给其中的 `standardized.h5ad`；
  同目录下的 `result.json` 的 status 必须是 `ok` 或 `needs_review`。
- 源产物必须是 0.6 的形态：`uns["eca_pp_standardize"]["X"] == "counts"`，X 的每个值都是非负整数（I1），
  并且 `uns["eca_pp_standardize"]["species"]` 存在。任一条件不满足，就以 rejected 结束
  （exit 2，`rejected_at: input`）。0.5.x 的产物（X 是 lognorm，counts 在 layer 里）不接受：
  先用 0.6 的 standardize 重做它的输入，这样基因轴也落在固定基因表上。

## 2. 筛选（全部在 X 的 counts 上算，按严格大于判断）

| 参数 | 保留条件 | 被丢弃时记下的理由 |
|---|---|---|
| `--obs COL=VALUE`（可多次） | 每一个给出的列都等于对应的值 | `obs COL!=VALUE` |
| `--min-genes N` | 检出基因数 > N | `n_genes<=N` |
| `--min-counts N` | 总计数 > N | `n_counts<=N` |

一个细胞同时不满足几条时，几条理由用 `+` 连起来。
`OUTDIR/dropped_cells.csv.gz` 有 `cell_id` 和 `reason` 两列，每个被丢弃的细胞占一行。

## 3. 输出契约

与 [standardize](standardize-spec.md) 的标准形相同：

| # | 不变量 | 本步的做法 |
|---|---|---|
| I1 | `X` = 整数原始 counts（uint32 CSR），唯一的矩阵 | 源产物 X 中被保留的那些行，原样保留 |
| I2 | 不存归一化值 | 无事可做 |
| I3 | 基因空间 | 不变：不丢基因，`var` 原样保留（固定基因表及其 `gene_space_sha256` 随之沿用） |
| I4 | 四个 QC 列 | 先删掉源产物的 QC 列，再在子集上重新计算（所以不会产生 `__original` 备份列） |
| I7 | 通过硬 QC 门 | 沿用源产物 result.json 的 `params`（min_cells、min_genes、no_gate）重新检查；不通过则 rejected（`final_gate`），不写 h5ad |
| I8 | 溯源 | `uns["eca_pp_standardize"]` 沿用源产物；`uns["eca_pp_subset"]` 记录本步版本、源和筛选条件；result.json 见 §4 |

- 输出只有 X、obs、var、uns：源文件里后来被加进去的 layers、obsm、obsp、varm 不带走，
  名字记在 `metrics.dropped`。
- obs 的删列规则与 standardize 相同（§5.6）：在子集里变成全缺失的列、变成重复的列被删掉并入账。
  0.6.1 起文本列的空值同样写成 `"missing"`（`metrics.obs_empty_filled`；0.6.0 的源产物没填过的，在这里补上）。
- `--counts-only`：0.6.0 起没有作用（产物本来就只有 counts），保留这个参数是为了旧的调用不报错。

## 4. result.json

格式与 standardize 相同（schema_version 2），区别如下：

- `step` 为 `subset`；
- `species` 照抄源产物的值；
- `metrics` 在子集上重新计算：`n_cells`、`n_vars`、`n_genes_detected`、`counts_integer`、`qc`、`dropped`；
- `status` 沿用源产物的 `ok` / `needs_review`，源产物的 `reasons` 一并带上；
- 新增 `derived_from` 一项，含：`src`、`src_sha256`、`src_step`、`src_step_version`、`filters`、`n_source_cells`、`n_dropped`。

下游的 ECA-RSI 0.4.18 起认 `step: subset` 的产物，与 standardize 的产物同等对待。

## 5. 输入检查（integration-probe 与 identify-columns）

两个步骤读入数据后，先用 `stancounts.detect_normalization` 检查 X（`probe.x_form`）：

- X 是整数 counts（0.6 的形态）：接受。probe 只取 `var["in_source"]` 为 True 的基因
  （固定基因表里补的全零列不是数据），并在抽样出的细胞上自己算 log1p(normalize_total)。
- X 是 log1p（0.5.x 的形态）：接受，照旧直接用。
- 两者都不是（比如缩放过的值）：以 rejected 结束（exit 2），并写明原因。

identify-columns 在调用模型之前就做这项检查。同一数据集的两种形态，probe 的结果只差在被合并的基因上
（实测 Tabula Sapiens Eye、mca3.0 Bladder：归一化 iLISI 相差不超过 0.0015）。

## 6. CLI

```
eca-pp-subset SRC -o OUTDIR [--obs COL=VALUE ...] [--min-genes N] [--min-counts N] [--counts-only]
bash run.sh subset SRC -o OUTDIR ...
```

退出码与 standardize 相同：0 表示 ok / needs_review，1 表示出错，2 表示 rejected。
