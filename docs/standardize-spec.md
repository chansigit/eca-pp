# standardize 步骤 · 需求规格(v2)

> eca-pp · 2026-08-17
> 分期:**v0.1 已交付**(F1/F3/F2)→ **v0.2 已交付**(F4a/F4/F5/F7)。
> 原 F6(元数据角色识别)**移出本环节**,独立为 agent 型环节
> [identify-columns](identify-columns-spec.md);F8(报告物)留此待做。
> 原则:从 eca-prefect-v2 继承的是**需求**,不是代码;实现可以重写。
> 从已标准化产物挑出一部分细胞,走 [subset](subset-spec.md)(0.5.6):输出同一标准形,不要手工派生。
> **0.6.0(2026-12-02,owner 决定)标准形改了**:产物只有一个矩阵,`X` = 整数 counts(uint32 稀疏),
> 不再有 `layers["counts"]` 和 lognorm 的 X;同一基因的多个 feature 求和;基因轴 = 该物种的固定基因表;
> 源文件的其他矩阵不带走;压缩写盘(§2、§5.3b、§5.6)。0.5.x 的产物不改写,读者按 §2 的标记区分两种形态。

## 1. 目标与架构原则

把任意来源的单样本 `.h5ad` 变成下游可无条件信赖的**标准形**,以独立 CLI 交付:
无框架依赖、无常驻进程、默认不联网,可被任何调用方(脚本 / Snakemake / agent / 人)调用。

三条架构原则,贯穿所有功能块:

1. **两层分工**:步骤 = 确定性 CLI(h5ad in → files out + result.json);
   编排层消费 result.json 与退出码。agent harness / agent loop **只存在于编排层**。
2. **本环节内 LLM 仅一处单 session 调用**(无文件工具,经 `eca_pp.agent`,与 identify-columns 同一后端、模型与凭据):
   物种解析 T2(§5.2),显式开启(`--llm`)、默认关、有确定性回退。
   列角色识别已移出为显式声明的 agent 型环节(identify-columns),
   其规则见该环节自己的规格。
3. **拍板权归编排层**:凡是"选哪个"的可逆决策(batch 列、物种存疑、counts 歧义),
   步骤只给证据与排名,不替调用方定;定不了就 exit 3 阻塞待决。

## 2. 输出契约(完整目标,验收以此为准)

产物:`OUTDIR/standardized.h5ad`(v0.2 起)+ `OUTDIR/merged_genes.csv.gz`(0.6.0 起,§5.3b)
+ `OUTDIR/result.json`(每次必写,含失败)。

| # | 不变量 | 落地期 | 下游依赖方 |
|---|---|---|---|
| I1 | `X` = 整数原始 counts,CSR、uint32、列下标有序、无显式零;**产物里唯一的矩阵**(无 layers / obsm / obsp / varm / varp / raw)。`uns["eca_pp_standardize"]["X"] == "counts"` 是这一形态的标记(0.5.x 的产物没有这个键:它们的 X 是 lognorm,counts 在 `layers["counts"]`) | v0.2;0.6.0 改为现状 | filter_cells、doublets、HVG |
| I2 | 产物**不存**归一化值;需要 log1p(normalize_total(counts, 1e4)) 的读者自己从 X 计算(`eca_pp.standardize.build.lognorm`;integration-probe 在抽样细胞上这样做) | 0.6.0 | 下游嵌入与表达分析 |
| I3 | 基因轴 = 该物种的**固定基因表**(stangene 参考表的全部记录,固定成员、固定顺序,§5.3b):`var_names` = 表里的唯一名字,`var["gene_id_harmonized"]` = 基因 ID;同一基因的多个 feature **求和**;源里没有的基因是全零列,`var["in_source"]` 为 False;**未映射基因默认丢弃**(可关);原名与 mapping 溯源在 `var` | v0.2;0.6.0 改为现状 | mito/hb 检测、跨数据集合并(同物种产物可直接按列拼接) |
| I4 | 常规 QC 列存在且为本步**权威计算**:`pct_counts_mt`、`pct_counts_hb`、`total_counts`、`n_genes_by_counts`(scanpy 惯例名)——这是本步写入 obs 的**唯一常规内容** | v0.2 | QC 图、filter_cells、dissect 诊断 |
| I5 | ~~批次候选识别~~ **移交 identify-columns 环节**(派生列以 TSV 值文件交付,本步不再物化) | 移出 | doublets 分组、Harmony/MrVI 校正(经 `--batch-col`) |
| I6 | ~~cell_type / organ / tissue 识别~~ **移交 identify-columns 环节** | 移出 | annotation_qc、atlas、dissect(经显式列参数) |
| I7 | 已通过硬 QC 门,否则不产出 h5ad | v0.1 ✅ | 整条链 |
| I8 | 溯源完整:counts 来源、物种判定、基因映射、丢弃统计、角色排名全部可查(var / uns / result.json) | 全程 | 人 / agent 审查 |

obs 哲学:**原有列的值原样保留**(batch 候选活在里面),本步只增 I4 的 QC 列;
0.6.0 起删掉两种列(§5.6):全缺失的列,和与更靠前的列取值完全相同的重复列。
0.6.1 起文本列里的空值(NaN、空字符串)写成 `"missing"`(§5.6)。
var 的列来自每个基因的第一个源 feature(只增不删),行(基因)按 I3 落在固定基因表上。

## 3. 功能块与分期

| 编号 | 功能 | 期 | 状态 |
|---|---|---|---|
| F1 | 输入校验(合法 h5ad) | v0.1 | ✅ 已交付 |
| F3 | 硬 QC 门(min_cells / min_genes):F2 前预检、F2 后按真 counts 复核 | v0.1 | ✅ 已交付 |
| F2 | counts 定位与恢复(stancounts + 三层防线,§5.1) | v0.1 | ✅ 已交付 |
| F4a | 物种解析(F4/F5 的共同前置;四级阶梯,§5.2) | v0.2 | ✅ 已交付 |
| F4 | 基因名统一(stangene;改名 + **默认丢弃未映射**,§5.3) | v0.2 | ✅ 已交付 |
| F5 | QC 指标(物种感知 mt/hb;权威计算,§5.4) | v0.2 | ✅ 已交付 |
| F7 | 构建标准形 + 原子写盘(没有写盘,F4/F5 白算——随本期) | v0.2 | ✅ 已交付 |
| F6 | 元数据角色识别 | — | **移出**:独立环节 identify-columns,从零实现,不依赖 stanmetacols |
| F8 | 报告物(report.md + qc.png) | 待排期 | 后置 |

验收记录:v0.1 13 项 + v0.2 19 项 = **32 项测试全绿 × 双环境**(Sherlock dl2025
原生 155s;`python:3.12-slim` Apptainer 容器纯本地源码安装 384s)。
T1 推断另有 stangene 侧 9 项单元测试(test_infer_species.py)。

## 4. v0.2 执行流程

```
①  F1       不载入:文件存在 → is_hdf5 → 有 obs/var 结构
②  F3-pre   不载入:h5py 读 shape 取 n_cells;不过 → rejected(毫秒级快拒)
③  载入      read_h5ad
④  F3-pre   n_genes 预门控:X 非零结构可信时判;不可信 → 跳过
⑤  F2       counts 定位与恢复(§5.1);不可恢复 → 永久拒绝
⑥  F3-final 在真 counts 上复核两门 —— 权威判定
⑦  F4a      物种解析(§5.2);定不了 → exit 3 阻塞待决
⑥b F7a      瘦身:counts 成为 X(uint32 CSR,此处**逐值**核对是非负整数;之前的整数检查
            只抽 200 个细胞),只留 obs / var / uns;有非整数值 → exit 3(§5.6)
⑧  F4       基因统一:stangene 映射 → 改名 → 默认丢弃未映射(§5.3)
            → 同一基因的 feature 求和、铺到物种固定基因表(§5.3b);
            之后复核 n_genes_detected 仍过 F3 门,不过 → rejected(final_gate)
⑨  F5       QC 指标:在最终基因空间上权威计算(§5.4)
⑩  F7       构建标准形(obs 删列、uns 只留标量与文本、var/uns 溯源,§5.6)
            → 原子写 OUTDIR/merged_genes.csv.gz 与压缩的 OUTDIR/standardized.h5ad
⑪           原子写 result.json,按 §7 退出
```

原则:预门控只负责"快拒"(省算力),终门控负责"准"(保正确);同一套阈值。
预门控使用显式指定的 counts layer;若存在其他 layer 或 raw,推迟基因
判断到 F2 之后。只有 X 时,当前仍在 X 存在且未检出负数的情况下使用其
非零结构预检。最终 counts gate 始终保留;稀疏矩阵存储的显式零不计为表达。

## 5. 功能块细则

### 5.0 F1b · .raw 优先:X 的基因少于 raw 时切到 raw

scanpy 流程常把全基因空间只留在 `adata.raw`(log 归一化),而把 X / layers 裁到
几千个 HVG。直接标准化 HVG 子集会丢掉大部分转录组,通常也过不了基因门。
因此加载后若 `raw.var_names ⊇ var_names` 且 raw 基因更多,则在 raw 的基因空间
重建对象:X ← raw.X(counts 由 F2 照常定位或逆推),obs/uns 保留,HVG
空间的 layers(含其整数 counts)丢弃——raw 被视为同一实验更完整的记录,
**不**与 HVG 空间的 counts 做交叉比对(2026-09-04 决定)。`metrics.raw_expansion`
记录是否切换、基因数与丢弃的层;`uns` 溯源记 `raw_expanded`。`--no-raw-expand`
关闭。raw 不覆盖 X 的基因名时不切换,仅记录原因。

### 5.1 F2 · counts 定位:三层防线(步骤内零 LLM)

stancounts 白名单(`counts/count/raw_counts/umi/...`)接不住奇名 layer 时:

1. **确定性扫描 + 一致性校验**:普查所有非排除 layer 的整数性;对整数候选验证
   `log1p(normalize_total(candidate)) ≈ X`(抽样逐行非零集合 + 单一缩放比)。
   唯一通过 → 直接采用,记 `name_recognized: false`。数学确认,非猜测。
2. **显式覆盖**:`--counts-layer NAME`,调用方拍板后指定,跳过一切推断。
3. **needs_review 挂钩**:候选歧义 / 逆推但旁有未识别整数 layer / 不可恢复但有
   可疑 layer → result.json 附全部 layer 诊断表,供调用方决策后重跑。

counts 采纳后成为产物的 `X`(§5.6);其余 layer(velocity、scale_data 等)**不带走**,
名字记在 `metrics.dropped.layers`。

**同名非 counts**:白名单名字(如 `counts`)但整数性检查不过的 layer,视同不存在——
counts 另行定位(其他层 / X / 逆推),该层和其他层一样不进产出,
`metrics.ignored_counts_layers` 与 `uns` 溯源记录之,并挂
`needs_review`(SoupX / CellBender / alevin 的小数 counts 属正当情形,调用方
可用 `--counts-layer` 明确采纳)。

**anndata ≥ 0.13 注意**:`adata.layers` 会把 X 暴露为 `layers[None]`,
`len(adata.layers)` 恒 ≥ 1;一切"是否还有别的层"判断走 `eca_pp.core.layers.layer_names`。

### 5.2 F4a · 物种解析:四级阶梯

物种是 F4(基因统一)和 F5(mt/hb)的共同前提。解析顺序:

| 级 | 机制 | 说明 |
|---|---|---|
| T0 | `--species CODE` 显式声明 | 永远最高优先级;批量可复现跑法 |
| T1 | 确定性推断(已实现于 stangene:`infer_species`) | 规则级联:① 稳定 ID 前缀(ENSG/ENSMUSG/FBgn/…,≥95% 一致即判决,混合前缀=矛盾直接停);② 特异线粒体命名风格(果蝇 `mt:`、线虫 nduo-*);③ 命名惯例圈定候选组后,与各候选物种 bundled 参考的 **symbol 交集率**裁决(margin ≥5pp);④ 灵长类平票默认 human(降置信 0.75,证据留注)。mt/hb 命中只进证据不做裁决。只写主干规则,不追长尾 |
| T2 | LLM session 调用(`--llm` 显式开启,默认关) | T1 无法确定时:抽样基因名 + T1 摘要,经 `submit_species` 校验;有 T3 兜底 |
| T3 | 阻塞待决(exit 3) | result.json 给全部证据,调用方拍板后带 `--species` 重跑 |

物种确定后,mt/hb 识别是 stangene 精确基因集查询,**不涉及任何猜测**。
stangene 未覆盖的物种 → T3(补参考数据的问题,不是猜的问题)。

T2 使用 `HARNESS` 与模型环境配置,默认 OpenAI + Doubao Turbo + medium reasoning。
confidence 必须为有限的 0–1 数值(拒绝布尔值),reason 必须非空;
非法提交允许模型在 session 中修正,有效 confidence <0.5 仍走 T3。
低置信度和异常原因写入日志,不改变 unresolved 的退出约定。

### 5.3 F4 · 基因统一:改名 + 默认丢弃未映射

stangene 六级映射瀑布(exact_id → 去版本 ID → approved symbol → alias/prev →
annotation_name → unmapped)逐行注释后,应用策略(annotation_name 自 stangene 0.6.0:GENCODE 历代注释
里只指过一个基因、该基因又在参考表里的旧名,如 `RP11-532N4.2` → `TRDN-AS1`;有歧义的旧名和
至今没有正式符号的基因仍是 unmapped):

- **改名**:采纳 canonical symbol;原名存 `var["original_feature_name"]`,mapping 溯源列并入
  `var`(I8;`gene_symbol_harmonized` 除外,它就是 `var_names`,见 §5.3b)。已有同名来源/mapping 列先按 §5.4 的备份规则保留。映射到同一基因的多个 feature
  在 §5.3b 求和(0.5.x 是 make_unique 保双列、不合并)。
- **丢弃(默认)**:`mapping_status ∈ {unmapped, ambiguous, non_gene_feature}`
  的基因从矩阵移除;`--keep-unmapped` 关闭丢弃(保留者维持原名,排在固定基因表之后)。
- **统计入账**:result.json 记 per-status 丢弃数与总丢弃比例;
  丢弃比例 > 30% → `needs_review`(非阻塞,exit 0)——通常意味着物种判错或
  非基因型 feature 表。
  **例外(0.6.1,owner 2026-12-02/03)**:映射不上的 feature 里**超过一半**是注释的"占位名"时不报
  (`harmonize.placeholder_name`)。占位名有三种:以 `.` 加一两位数字结尾的名字(克隆名 `RP11-34P13.7`、
  `AC013461.1`,R 写法的重复名 `CCDC7.1`);以 `-` 加一两位数字结尾的名字(anndata 写法的重复名 `MIR222HG-1`);
  **本物种**的裸 Ensembl 基因 ID(人 `ENSG…`、小鼠 `ENSMUSG…`,可带版本号)。它们是注释里没有正式符号的基因
  或重复出现的名字,固定基因表里没有位置;多了说明注释旧或没起名,不说明物种判错。别的物种的 Ensembl ID
  **不算**:按人处理的数据里出现 `ENSMUSG…` 正是这条复核要抓的情形。stangene 0.6.0 之后 Oak 上仍丢弃超过 30% 的
  41 个输入(全是人:Tabula Sapiens 28 个组织各 31.8%,其中 18,416 个是裸 ID;brickman-human;uniChondro 与 3ca
  的若干)全部属于这种情形,占位名占映射不上的 92–100%。个数记在 `harmonization.genes_unmappable_placeholder_named`。
- **顺序**:丢弃发生在 F5 / F7 之前——QC 分母与 normalize_total 都在最终基因
  空间上计算,全程自洽;丢弃后复核 F3 基因门。

### 5.3b F4 · 同一基因求和 + 物种固定基因表(0.6.0)

owner 2026-12-01/02 决定:同一基因的 feature 合并;同一物种的产物共用一张固定基因表,
成员固定、顺序固定、缺的基因填 0;用**整张参考表**,不是各数据集的并集。

- **基因表**(`harmonize.gene_space(species)`):stangene 参考表的每条记录一行,键是
  `gene_id_harmonized`(Ensembl ID;没有的用来源自己的 ID,如 `HGNC:` / `MGI:`),按 ID 排序;
  一个 ID 被两条记录共用时取靠后的那条(与 stangene 的查找一致;human 有 3 个,
  44,997 条记录 → 44,994 个基因)。名字 = symbol(缺 symbol 用 ID),重名加后缀成唯一。
  名字就是产物的 `var_names`,所以产物的 `var` 不再带 `gene_symbol_harmonized` 列(owner 2026-12-02):
  它与 `var_names` 是同一段文字(human 44,994 个全同,mouse 100,508 个里 2 个因重名加了后缀),
  而 HDF5 不压缩字符串,每个产物白占 1.3 MB(human)/ 3.1 MB(mouse)。
  表的身份记在 `uns["eca_pp_standardize"]` 和 `metrics.harmonization.gene_space`:
  `gene_space_species / _n / _sha256 / _reference / _stangene`。**`gene_space_sha256` 相同的两个
  产物,基因、名字、顺序完全相同**,可以直接按列拼接。表随 stangene 的参考版本变。
- **求和**:`gene_id_harmonized` 相同的 feature 的 counts 相加(一次稀疏乘法同时完成求和、排序、
  补零),之后核对总 count 不变。按 ID 合并与按 symbol 合并在已有的 512 个产物上结果相同。
  已知不能靠合并修正的一类:旧注释里的 symbol 后来换了所指的基因(NAA38:旧注释里指今天的 LSM8)。
- **没有源 feature 的基因**:全零列,不占存储(稀疏),`var["in_source"]` = False ——
  "没测"不是"测到 0"。`var["n_source_features"]` 是每个基因的源 feature 数;合并的基因其
  `original_feature_name` 与 mapping 列用 `|` 连接各 feature 的值。
- **`merged_genes.csv.gz`**:每个由多个 feature 合成的基因、每个源 feature 一行
  (`gene_id, gene, original_feature_name, mapping_status, n_cells, total_counts, n_cells_2plus`;
  `n_cells_2plus` = 该基因有两个以上 feature 同时有 count 的细胞数)。没有合并时只有表头。
- `metrics.n_vars` = 产物的列数(= 基因表大小,加 `--keep-unmapped` 留下的 feature);
  源里实际有的基因数是 `metrics.harmonization.genes_in_source`。

### 5.4 F5 · QC 指标:权威计算

- 在**最终基因空间**(F4 丢弃后)的真 counts 上逐细胞计算:
  `pct_counts_mt`、`pct_counts_hb`(分子 = stangene 物种 mt/hb 基因集在
  harmonized `var_names` 上的精确命中)、`total_counts`、`n_genes_by_counts`。
- **权威性**:数据自带的同名列不作数——写入前同名原列改名保留
  (后缀 `__original`,冲突时使用 `__original_2` 等空闲编号),覆盖行为记入 result.json。
  只在同一字段的备份家族内合并完全相同的列,保留最短现有备份名;
  不合并无关的作者 metadata 列。这套规则也用于 F4 的 var 来源/mapping 列。
- mt/hb 基因集命中数(`n_mt_genes` / `n_hb_genes`,只数 `in_source` 的基因)记入 result.json(metrics.qc);
  命中为 0 → 对应列全 0,**不触发 needs_review**——预过滤矩阵(上游已剔 mt 基因)
  与无 RBC 血红蛋白的物种(果蝇/线虫)都是正常情况,调用方按需查 metrics.qc。

### 5.6 F7 · 标准形:只留 counts,压缩写盘(0.6.0)

owner 2026-12-02 决定:产物尽可能小。512 个 0.5.x 产物共 894 GB,其中 X 与 counts 各占四成,
其余 layer 一成多;同样的数据按本节的形态约 75–80 GB。

- **矩阵**:只有 `X` = counts(`build.as_counts`):CSR、**统一 uint32**、列下标有序、无显式零;
  稠密的 counts(hcl、mca1.1)转稀疏。转换时逐值检查:非负、与整数相差不超过 1e-6、小于 2³²,
  否则 exit 3(`--counts-layer` 拍板)。uint16 在磁盘上只比 uint32 小 0.6%,而最大计数超过 65,535
  的产物存在(Tabula Sapiens 的 smart-seq:5,396,003),所以不分档。
- **不带走**:其余 layers、obsm、obsp、varm、varp、raw。名字记在 `metrics.dropped`。
- **obs 删列**(`build.prune_obs`),删了什么记在 `metrics.dropped`:
  - 全缺失的列:每个值都是 NaN / 空 / `NA` / `None` 等(`core.values.normalize_missing` 的拼写表)。
    整列是 `unknown`、`not reported` 这类占位文字的**不算**,保留(作者给的信息)。
  - 重复列:与更靠前的列取值完全相同(数值按 float64 比,其余按文本比),保留先出现的。
    owner 2026-12-02 看过对已有 512 个产物 obs 的普查后确认保留本规则:254 个产物、568 列被删,
    共省 212 MB,大头是重复的细胞条码列和计数列(tome-mouse、mouse-pansci、ma-devheart)。
    后果:identify-columns 的结果按列名指向 obs,**重跑 standardize 之后要跟着重跑 identify-columns**;
    现有 454 个结果里有 36 个指定的列会被本规则删掉(如 Tabula Sapiens 的 `10X_run`,它与 `sample_id`
    相同且排在后面),不重跑的话 eca-rsi 取不到该列,拒收这个源。
    **常数列不参与**:两个常数列是两个字段各有一个值,不是重复;常数列一律保留。
  - 四个 QC 列永远保留,并且算最靠前:与 QC 列相同的源列被删(如等于 `total_counts` 的 `nCount_RNA`)。
- **obs 空值**(`build.fill_empty`,0.6.1,owner 2026-12-02):删列之后,**每个文本列**(值全是字符串,
  或字符串类别的 categorical)里的空值——NaN 和空字符串——写成 `"missing"`,这样批次或供体没填的细胞
  在后面被选为批次列的那一列里有值可分组。哪一列是批次列要到 identify-columns 才知道,所以不按列名挑
  (0.6.1 之前是 standardize 之后另跑的脚本,只处理 13 个写死的列名)。数值列、布尔列的 NaN 不动;
  `"NA"`、`"None"` 这类写法不动(作者写的原样保留);整列全空的列已在上一条被删。每列填了多少个记在
  `metrics.obs_empty_filled` 和 `uns["eca_pp_standardize"]["obs_empty_filled"]`(后者只在有填充时写)。
  identify-columns 把 `"missing"` 当缺失读(`core.values.MISSING_STRINGS`),它的分组统计不受影响。
- **uns**:只留标量与文本(标题、DOI 这类),和本步的溯源 `eca_pp_standardize`;
  neighbors、pca、`*_colors` 这类描述已删内容的条目删掉,键名记在 `metrics.dropped.uns`。
- **压缩**:gzip 4 级;X 另加 byte shuffle(实测每个非零值 1.5 字节,不压缩 7.4,只 gzip 2.3;
  9 级再省 3%,写入慢 7–14 倍)。shuffle 只加在 X 上:HDF5 不允许给 uns 的标量加过滤器。
  读回是普通的 h5ad,`anndata.read_h5ad` 直接读(Eye:165 MB,3.7 秒)。

### 5.5 (原 F6)元数据角色识别 —— 已移出

列角色识别(批次列 / 细胞类型列)独立为 agent 型环节 **identify-columns**,
从零实现(不依赖 stanmetacols),以小规模整合试验做经验验证。
规格见 [identify-columns-spec.md](identify-columns-spec.md)。
本环节维持的约定不变:standardize 不写任何规范角色列,源列一概不动;
下游工具经显式列参数(`--batch-col` 等)消费识别结论。

## 6. CLI 接口(签名即终态,后续只增不改)

```bash
python -m eca_pp.standardize SRC.h5ad -o OUTDIR \
    [--species CODE] [--llm] \
    [--min-cells 100] [--min-genes 5000] \
    [--counts-layer NAME] [--no-ncell-ngene-gate] [--keep-unmapped]
# 环境引导:bash run.sh standardize <同上参数>;装了 eca-pp 命令的地方:eca-pp standardize <同上参数>
```

- 0.6.1:`--no-gate` 改名 `--no-ncell-ngene-gate`(owner 2026-12-02:旧名看不出关的是哪道门),旧名不再接受;
  result.json 的 `params.no_gate` 键名不变。
- 0.6.1:**`eca-pp run IN -o OUT`**(`eca_pp.run`)一条命令先后跑 standardize 与 identify-columns:
  产出 `OUT/standardize/`、`OUT/identify_columns/`(各自的 result.json 不变,没有汇总文件);IN、OUT 只收
  绝对路径;两步的全部参数(本步 8 个、identify-columns 6 个,名字不冲突)原样透传;standardize 退出码
  非 0 时不跑第二步、以该码退出,`needs_review`(exit 0)继续。只跑一步用子命令。
- 0.6.2(owner 2026-12-04,本步代码不变,镜像里的依赖变了):stancounts `cc24b86` 也还原**线性缩放**的矩阵
  (CPM、counts / size factor:不是整数、不是 log1p、没有负值,每个细胞的值都是其最小值的整数倍),
  `metrics.x_normalization` 多出 `is_linear` 与 `scores.linear`,`base` 可为 `"linear"`(3CA 的
  Geistlinger2020_ovarian 由此不再被拒);stangene `3a1e998` 不再因 category 型的 `var.feature_types`
  (CellRanger 列经 anndata 写出)报错(MSK pooled 的 10 个样本)。identify-columns 新增 `--batch COL|none`,
  `eca-pp run` 同样透传(identify-columns 的参数变为 7 个)。
- 0.6.8(owner 2026-12-05,本步代码不变,依赖变了):stancounts 0.3.1(`a141b05`,PyPI)。线性缩放而数值不大的矩阵
  (normalize_total 到 1e4、不取 log,最大值几百)以前被当成 log1p:expm1 的结果大到比值看起来都是整数,某个 log 底数
  得分过 0.7 就优先,还原溢出 int32,静默给出约 2e9 的计数。现在线性得分 > 0.95 且高于所有 log 底数时按线性还原
  (相等仍按 log1p);还原值放不进 int32 或非有限时 `reverse_log1p` 抛 OverflowError,`get_counts` 换下一个候选。
  已记录的 1250 个 standardize 决定无一改变(60 个带线性得分,都不翻转;其余 log1p 决定的得分都 ≥ 0.99)。
  stangene 0.6.0(`8f2411b`,PyPI,代码同 `3a1e998`)。依赖改为 `stancounts>=0.3.1`;安装不再从 GitHub 取这两个包。
- 0.6.9(owner 2026-12-05,本步代码不变,依赖变了):stancounts 0.3.2(`23ad19f`)还原 **normalize_total + log1p 做了
  两次**的矩阵(scanpy 在已 log 的数据上又跑一遍;Bai et al. 的 GSE164522):每个细胞 expm1(x) = a·log1p(s·c),由最小两档
  (c = 1 与 2 或 3)解出 s。`metrics.x_normalization` 多出 `is_log1p_twice` 与 `scores.e_twice`,`base` 可为
  `"e_twice"`;此时 `scale_factors` 为 NaN。只有 e_twice 得分 > 0.95 且比所有单次模型高 0.05 以上才采用(单次 log1p
  是它 s → 0 的极限,在单次 log 数据上它也得约 0.98)。GSE164522 全部细胞还原,再归一化两次与 X 相差 5e-7;Bai 的其余
  7 个 log 来源判定不变。依赖改为 `stancounts>=0.3.2`。

- v0.1 产出:仅 `result.json`;**v0.2 起产出 `standardized.h5ad` + `result.json`**。
- v0.2 新增参数:`--species` / `--llm`(F4a)、`--keep-unmapped`(F4)。
- report.md / qc.png 随 F8(v0.3)加入。

## 7. 退出码与 result.json

| 退出码 | 语义 | 覆盖 | 调用方动作 |
|---|---|---|---|
| 0 | ok(含非阻塞 needs_review) | 门全过、counts 可得、物种已定 | 跑下一步;needs_review 另行复核 |
| 2 | 永久性数据问题 | QC 拒绝(含 F4 丢弃后)、counts 不可恢复、非法 h5ad | 跳过,记录,**不重试** |
| 3 | **阻塞待决** | 物种定不了;counts 歧义 | 读 result.json 证据 → 拍板 → 补参数重跑(`--species` / `--counts-layer`)。**编排层 agent 的标准挂钩点** |
| 1 | 意外错误 | I/O、内存、bug | 重试或人工介入 |

区分标准:2 = 重试与补参数都救不回;3 = **补一个决策就能成**;1 = 原样重试可能就好。
`needs_review` 两种形态:非阻塞(产出成功但有存疑点,exit 0)与阻塞(exit 3,无产出)。

```jsonc
{
  "schema_version": 2,                       // v0.2 起
  "step": "standardize",
  "status": "ok | rejected | needs_review | error",
  "reasons": [],
  "rejected_at": "input | pre_gate | counts_recovery | final_gate | null",
  "src": "/abs/path.h5ad",
  "params": { "min_cells": 100, "min_genes": 5000, "counts_layer": null,
              "species": null, "llm": false, "keep_unmapped": false },
  "species": { "resolved": "human", "code": "hs",
               "source": "cli | inferred | llm | null",
               "confidence": 0.99,
               "evidence": { "n_features": 0, "rule": "ensembl_prefix | idiosyncratic_mito | symbol_overlap | primate_default | conflicting_prefixes | insufficient",
                             "ensembl_prefix_hits": {}, "naming_convention": "",
                             "mito_hits": {}, "hb_hits": {},
                             "symbol_overlap": {}, "note": "仅 primate_default 时" } },
  "metrics": {
    "n_cells": 0, "n_vars": 0, "n_genes_detected": 0,   // n_vars = 产物列数(§5.3b)
    "counts_source": "layer:<name> | X | raw | recovered",
    "x_normalization": { "is_log1p": true, "base": null, "is_integer": false },   // 源文件的 X
    "counts_integer": true,
    // 键名带量纲:数的是基因(feature),永远不是细胞
    "harmonization": { "genes_kept": 0,
                       "genes_dropped": { "unmapped": 0, "ambiguous": 0,
                                          "non_gene_feature": 0 },
                       "genes_dropped_frac": 0.0,
                       "genes_unmappable": { "unmapped": 0, "ambiguous": 0,
                                             "non_gene_feature": 0 },
                       "genes_unmappable_placeholder_named": 0,   // 0.6.1(§5.3)
                       "keep_unmapped": false,
                       // 0.6.0(§5.3b)
                       "genes_in_source": 0, "genes_merged": 0, "features_merged": 0,
                       "features_outside_gene_space": 0,
                       "gene_space": { "gene_space_species": "human", "gene_space_n": 44994,
                                       "gene_space_sha256": "", "gene_space_reference": "",
                                       "gene_space_stangene": "" } },
    "qc": { "n_mt_genes": 0, "n_hb_genes": 0, "overwritten_obs_cols": [],
            "median_pct_counts_mt": 0.0, "median_pct_counts_hb": 0.0,
            "median_counts_per_cell": 0.0, "median_genes_per_cell": 0.0 },
    // 0.6.0(§5.6):源里有、产物里没有的东西。layers 不含成为 X 的那一层;raw = 源带 .raw
    "dropped": { "layers": [], "obsm": [], "obsp": [], "varm": [], "varp": [], "raw": false,
                 "obs_all_missing": [], "obs_duplicate": { "<删掉的列>": "<保留的列>" }, "uns": [] },
    "obs_empty_filled": { "value": "missing", "columns": { "<列>": 0 } },   // 0.6.1(§5.6):每列填了多少个空值
    "timings": { "f1_validate": 0.0, "load": 0.0, "f2_counts": 0.0,
                 "f3_gates": 0.0, "f7a_slim": 0.0, "f4a_species": 0.0, "f4_harmonize": 0.0,
                 "f5_qc": 0.0, "f7_build_write": 0.0, "total": 0.0 }
  },
  "layers": [ { "name": "", "dtype": "", "is_integer": true,
                "sparsity": 0.9, "max": 0, "consistent_with_X": null } ]
}
```

## 8. 非功能需求

- **可复现**:同输入同参数 → 同判定与同产物(result.json 的时间戳/耗时字段除外);
  默认无网络、无 LLM。
- **正式文件原子发布**:临时文件 + rename;运行日志增量写入。
  重跑前旧 `result.json`、`standardized.h5ad`、`merged_genes.csv.gz` 移到 `.history/standardize-*/`。
  输入不得与待归档输出重叠。多文件发布不构成整体事务,以本轮 result.json 为准。
- **失败三分**:rejected ≠ error ≠ needs_review,是给调用方的正式接口。
- **可移植 / 可发行**:eca-pp 是规范 pip 包(pyproject.toml,py≥3.10;依赖 =
  标准科学栈 + stancounts/stangene,可选依赖走 `[probe]`、`[agent]`、
  `[openai]`、`[llm]`、`[claude]`、`[test]`)。代码不绑定任何集群。部署形态:
  ① Sherlock 原生:`run.sh` 引导 dl2025 venv(环境 fixup 只活在 run.sh);
  ② 任意机器:`pip install`(stan* 经 GitHub / PyPI);
  ③ CPU 容器:Sherlock 上用 Apptainer 运行测试环境。
  **验收含双环境**:原生 + 容器(v0.1 已建立,`scripts/test-in-container.sh`)。
- 单进程 CPU,无 GPU,内存与数据同量级。

## 9. 验收测试

跑法(双环境,同一套测试):

```bash
bash run.sh test tests -q                    # Sherlock 原生(计算节点)
pip install .[test] && pytest tests -q       # 任意机器
bash scripts/test-in-container.sh            # python:3.12-slim 容器(Apptainer)
```

**v0.1(已过,13 项 × 双环境)**:整数 X / 白名单层 / 奇名层一致性采纳 /
仅 log1p 逆推 / scaled X + counts 层 / `--counts-layer` 覆盖 / `--no-ncell-ngene-gate` /
逆推旁有可疑层 needs_review / 双候选阻塞 / 指定层缺失阻塞 /
细胞不足预门快拒(未载入)/ 基因不足 / 非 h5ad。

**v0.2 新增**:

| 用例 | 期望 |
|---|---|
| ENSG 前缀基因名 | species=human,source=inferred |
| ENSMUSG 前缀 ID / 纯 symbol 数据(交集率) | species=mouse / human,source=inferred |
| 证据矛盾、无 `--species` 无 `--llm` | exit 3,species.evidence 完整 |
| `--species hs` 显式声明 | source=cli,跳过推断 |
| `--llm` 开启且 T1 矛盾(mock LLM) | source=llm;LLM 失败 → 回退 exit 3 |
| 奇名/别名基因 | var_names 改为 canonical,原名在 var |
| 含 unmapped 基因(默认) | 被丢弃,harmonization 统计正确 |
| `--keep-unmapped` | 保留,维持原名 |
| 丢弃比例 > 30% | status=needs_review(exit 0) |
| 丢弃比例 > 30%,丢掉的多数是占位名(0.6.1) | status=ok |
| 丢弃后基因不足 | exit 2,rejected_at=final_gate |
| 已知 MT-/HB- 基因构造 | pct_counts_mt / pct_counts_hb 数值正确 |
| 全无 mt/hb 基因的矩阵 | status=ok,不触发 review;命中数=0 记于 metrics.qc |
| 数据自带 pct_counts_mt 列 | 原列改名 `__original`,新列为权威值,入账 |
| 正常全流程 | standardized.h5ad 满足 I1–I4;counts 源层已改名;写盘原子(中断不留半成品) |
| 重跑同输入 | result.json 判定与统计完全一致(时间戳/耗时字段除外) |

**0.6.0 新增**:

| 用例 | 期望 |
|---|---|
| 正常全流程,源带 layers / obsm / obsp / varm / uns 条目 | 产物只有 X(uint32 CSR)、obs、var、uns 的标量;每个源基因的 counts 不变;`metrics.dropped` 列全;X 以 gzip + shuffle 写盘 |
| 同一基因两个 feature | counts 求和,落在固定基因表上该基因的位置;`var_names`、`gene_id_harmonized` 与 `gene_space` 逐项相同;总 count 不变;`merged_genes.csv.gz` 两行 |
| obs 含重复列、全缺失列、常数列、占位文字列、等于 `total_counts` 的列 | 前两种与最后一种被删并入账,常数列与占位文字列保留 |
| counts 含小数 / 负数 / NaN / ≥ 2³² | `as_counts` 报错(流程中 exit 3) |
| probe:X 是 counts / 是 lognorm / 另有 50 个 `in_source=False` 的全零列 | 前两者指标相差 ≤ 0.002,补零列不改变结果 |

真实数据核对(2026-12-02,只写本地盘):hcl AdultCerebellum、mca3.0 Bladder、3ca Nam2019、
Tabula Sapiens Eye 的 0.5.x 产物按基因 ID 求和后与 0.6.0 的 X **没有一个值不同**,
`total_counts`、`pct_counts_mt` 相同;文件 1240 → 10、414 → 40、391 → 121、4241 → 165 MB。

## 10. 代码布局

```
src/eca_pp/
  core/                跨环节契约:result.json+退出码、原子写、列SPEC(colspec)
  standardize/         环节1(确定性):cli + countsloc/species/harmonize/qc/build
  identify_columns/    环节2(agent 型):cli + obsprofile + policies
  agent.py / harness.py  校验提交与后端选择;_harness_* 实现各后端
  probe/               独立工具(确定性仪器):integration-probe
tests/                 验收测试(原生与容器同一套);dsets/intdata 构造数据
run.sh                 Sherlock 环境引导(唯一集群相关文件)
```

组织规则:一个环节=一个子包,`cli.py` 是入口;`core/` 提供共享契约,
identify-columns 调用 probe 进行试验;所有模型调用经 `agent.py` / `harness.py`。
`[probe]` 安装计算依赖,`[agent]` 安装默认 OpenAI 与可选 DSH,
`[openai]` 仅安装 OpenAI 后端,`[llm]` 是 DSH 依赖的兼容 extra,
`[claude]` 安装 Claude 后端。未来环节
(doublets/integrate/dissect)以平级子包加入。

## 11. 不做的事(non-goals)

- 非 h5ad 输入(mtx / Seurat)——格式转换是上游步骤(stanobj 领域);
- watch-dir 扫描、样本发现、重试、调度、batch 列拍板、integration 迭代——编排层职责;
- 环节内 Agent loop——**确定性环节内永不**(agent 型环节须显式声明,
  本环节不是;standardize 内 LLM 仅物种解析一处单次调用,§1 原则 2);
- 多样本批处理——一次调用一个样本,批量由调用方循环;
- obs 原始列剥离——本步只删全缺失列与重复列(§5.6,0.6.0);按内容挑选的"干净版"
  做成编排层定案后的可选清理,不是本步默认行为;
- 改写已有产物——0.5.x 的产物不迁移(owner 2026-12-02:之后整体重跑),本步只决定新产物的形态。
