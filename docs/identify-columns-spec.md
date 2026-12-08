# identify-columns 环节 · 需求规格

> eca-pp · 2026-09-04 · v0.5 · 状态:✅ 回归验证通过(122 项)
> 前置:standardize 已交付;本环节从其范围中移出(原 F6),独立实现,不依赖 stanmetacols。

## 1. 目标与定位

从 standardized.h5ad 的 obs 中识别**批次列**(供 doublets 分组与 integration
校正)与**细胞类型列**,并以试验证据支撑结论:批次列选择不当往往到整合阶段
才暴露(批次过多或病态时 Harmony 不收敛或产出劣质嵌入),因此识别过程内置
**小规模整合试验**进行经验验证,而非仅依据列名与取值分布。

本环节服务于**图谱构建**:整合的目的是对齐不同实验中同类细胞的身份。由此
推出与差异分析场景不同的判定准则(§4)。

**这是本项目第一个 agent 型环节。** 对调用方它是普通 CLI(h5ad 输入 →
result.json 输出 → 退出码汇报);内部只有**一次**模型调用:模型通读每列的
取值计数表,一次给出批次列排序(≤3)与细胞类型列;随后程序按序用整合试验
验证批次候选。v0.5 起不再有"多轮决策循环"——v0.4 的名字分类器 + 梯队门禁 +
逐轮 agent 选择被证明是过度设计:模型只能在规则预筛后的列表里选,看到了
`ann0608` 的取值是细胞类型名也提交不了(abm-ilcp 测试,2026-09-04)。架构约束:

> **确定性环节内不引入 agent loop。agent 型环节须显式声明(本环节是第一个),
> 其所有工具调用必须是确定性 CLI——试验可复现、可比较、可审计;
> 模型只负责"读证据、做分类",试验与判定阈值由程序执行,分类连同理由记入审计记录。**

## 2. 判定空间

批次判定分为四类,均为正式判定结果:

| 判定 | 含义 | 状态 |
|---|---|---|
| ① 批次列 + **建议校正** | 已识别批次列,试验证实校正有益 | ok |
| ② 批次列 + **无需校正** | 已识别批次列,但整合前 iLISI 已高,批次效应可忽略 | ok(`correction: "unnecessary"`) |
| ③ **无批次结构** | 单批次数据:候选列均不存在、为常量或结构性不合格,且证据充分 | ok(`batch: null`) |
| ④ 无法判定 | 证据不足,或候选耗尽且无合格者 | ok(`batch: null`),附结构化 warning 与全部证据 |

细胞类型判定:已识别 / 未识别(null + 结构化 warning);两者均不阻断流程。

## 3. obs 画像(确定性,eca-pp 内实现)

三层证据,整体写入 result.json;agent 与人工复核使用同一份证据:

1. **逐列统计与抽样值**:列名、dtype、基数、缺失率、是否常量、是否每细胞
   唯一、取值计数表(基数 ≤50 时全量,否则最高频 50 个,附各取值的细胞数)。取值内容是主要信号;
   列名可能与内容不符,不能单独作为依据。空串、纯空白及明确的 NA 拼写
   在画像前统一归一为缺失值,不计为真实分组。
2. **分组规模统计**(候选分组列):组数、每组细胞数 min/median/max、
   归一化熵(均衡度)、微组(<25 细胞)占比。
3. **列间关系图**(候选分组列两两比较):**嵌套**(A 的每组恰落入 B 的
   一组,即 A 细分 B)与**等价**(相同划分、不同标签)。由
   groupby-nunique 计算,构成层级搜索所依据的偏序结构。

另做派生候选枚举:barcode 前/后缀拆分(基于 obs_names 的分隔符结构)、
双列复合(限基数乘积在阈值内的组合)。

## 4. 判定准则(写入 agent prompt,全文见附录 A)


模型在一次调用里读完整个画像后回答两个问题;程序只做存在性与可探测性校验,
不再按列名硬性过滤模型的答案。

1. **看值不看名**。程序给出的 `heuristic_class` 只是名字启发式的提示;列的
   取值计数表才是依据。
2. **批次列排序(≤3)**:技术因素(lane/channel/library/run/pool/well)优先,
   其次供体/样本/动物,再次实验条件;嵌套的技术层级取"组不以微组为主"的最细
   一层。嵌套在细胞类型样文本列之内、或取值形如 `<batch>-<celltype>` 的列是
   批次×注释的复合列,应改用较粗的技术列。注释列、QC 数值、每细胞标识符、
   常量、cluster ID、细胞周期等单细胞状态列不能做批次;只允许排入程序标为可探测的列,
   但可探测不等于是批次,没有样本/技术结构时应返回空列表。空列表 = obs
   中不存在合理的批次结构。
3. **细胞类型列**:作者注释,由取值判断(谱系名、本体术语、proB/CDP/ILC2P 一类
   缩写),列名无关紧要(ann0608、ImmGen_refine、labels_v2 皆可);绝不是算法
   聚类(leiden/louvain/seurat_clusters/纯整数)。多列并存时取命名可辨且粒度
   可用者,其余在理由中提及;不存在则 null。
4. **程序验证**:按阶梯依次 probe(≤ `--max-probes`,默认 4;阶梯见 §10.6),第一个满足
   "收敛 + iLISI 提升 ≥0.05"(按四位小数比较,0.6.6 起)或"整合前已混合"的候选即为结论;
   全部不合格 → `batch: null` + 结构化 warning,不猜测。
5. 判定跟 class 无关(2026-09-10 撤销此前的 condition/other 一律不采纳规则):
   目标是让同一细胞类型跨样本对齐,不在乎矫正掉的差异是技术噪音还是生物学差异。
   `condition` / `other` 类候选跟 `technical`/`donor` 一样,指标达标就采纳,只是
   采纳后另记一条 `biological_batch_fallback` warning,把"这次矫正的是一个实验
   条件或语义不明的分组"这件事摆明,而不是拦下来。

## 5. integration-probe · CLI 契约(确定性工具)

```bash
eca-pp-integration-probe SRC.h5ad -o OUTDIR --batch-col SPEC \
    [--n-cells 5000] [--n-hvg 2000] [--seed 0]
```

- **抽样**:对每个候选做固定 seed 的分组保留抽样(总量 ≤ n-cells):先为
  每个 batch group 保留最多 5 个细胞,再从剩余细胞均匀补齐。同输入、候选
  与 seed 得到同一子集;避免稀有但有效的 barcode group 在子样本中消失。
  **规模自适应**:`n_cells = clamp(50 × 候选中最大批次数, 5000, 30000)`,
  保证被试批次在子样本中每批期望 ≥50 细胞,避免"全量数据健康、子样本
  呈现伪病态"的采样偏差;候选集确定后计算一次抽样规模。
  相应地,**病态预检(§6.1)仅依据全量画像的组规模**,子样本仅用于计算
  整合指标。
- **输入的 X**(0.6.0 起,`probe.x_form`):整数 counts(0.6 的标准形)或 log1p(0.5.x 的标准形)
  都接受;其他一律 rejected(exit 2),identify-columns 在调用模型之前检查。X 是 counts 时,probe 只取
  `var["in_source"]` 为 True 的基因(物种固定基因表里补的全零列不是数据,不参与 HVG 分箱),并在
  抽样出的细胞上计算 log1p(normalize_total(counts, 1e4)):每个细胞的归一化只依赖它自己,
  所以先抽样再归一化与先归一化再抽样相同,不必归一化全量矩阵。
- 流程:抽样 →(X 是 counts 时归一化)→ HVG → PCA → Harmony → 指标。
  **PCA 用 eca-pca 计算**(0.6.11 起,owner 2026-12-06;0.5.8–0.6.10 用 brisc 的 IRLBA),**Harmony 用 eca-harmony**
  (0.6.4 起,owner 2026-12-04;此前是 brisc 的 Harmony)。PCA 仍是 scanpy 的 `scale(max_value=10)` + `pca`:
  每个 HVG 缩放到零均值、单位方差(ddof=1)并截断到 ±10,取 30 个主成分。我们自己的 eca-pca
  (`github.com/chansigit/eca-pca`)的 `pca(X, hvg, n_comps)` 在稀疏矩阵上完成缩放、截断和中心化 PCA,不生成稠密矩阵
  (brisc 时期由 eca-pp 自己把截断折进稀疏矩阵,再让 brisc 以 `scale=False` 做 IRLBA)。测试
  `test_pca_is_scanpy_scale_and_pca` 守住与 scanpy 的一致(每个 PC 相关 > 0.9999)。同一台机器上任意线程数逐位相同,
  不同 CPU 型号之间不保证逐位相同。换 eca-pca 前在 124 条已记录 trial 上对比(104 条增益在 0.05 ± 0.03 内,另 20 条
  随机;0.6.10 镜像对开发版,同一节点、16 线程):判定 0 条翻转、收敛 0 条变化;整合前归一化 iLISI 最多差 1e-4,
  整合后中位数差 2e-4、最大 0.012,无系统偏差;HVG+PCA 一步中位数 14.4 s → 4.4 s。截断不能省:稀疏数据里
  少数细胞表达的基因 z 值远超 10,不截断时 121 条已记录 trial 中 17 条的判定会变。
  Harmony 是我们自己的 eca-harmony(`github.com/chansigit/eca-harmony`,eca-rsi 整合用的同一个,其决定 0028)的
  `eharmonize`,Harmony2 默认参数,seed 取 `--seed`。线程数是作业分到的 CPU 数(进程的 affinity mask,即 Slurm
  的 cpuset,在导入 eca-pca 和 eca-harmony 之前读取;0.2.2 以前 eca-harmony 的导入会把 mask 放宽到整个节点),不压成单线程;PCA 也用
  同样多的线程。同一 seed、同一线程数结果可重复,线程数不同时略有差别,所以 `metrics.threads` 记下线程数。
  线程数超过空闲 CPU 时 Harmony 会急剧变慢(实测 3 万细胞:4 线程 0.14 s,被其他进程占满的 16 线程 4.8 s),
  不要在已被其他进程占用的分配里跑。HVG 仍由 scanpy 选取。
  identify-columns 在进程内调用 probe 时把已读入的数据集直接传给它(0.5.8 起),每个候选不再
  重读一遍 h5ad;命令行单独运行时照旧读文件,两种方式指标相同。
  `metrics.engine` 记录 PCA(eca-pca,此前 brisc)和 eca-harmony 的版本。
  换 eca-harmony 前在 40 条已记录 trial 上对比(30 条是增益离阈值 0.05 最近的,0.043–0.057,另 10 条随机;
  同一抽样、同一 PCA):判定 0 条改变,增益差中位数 −0.0003,范围 −0.0064 到 +0.0033,两者都收敛。
- **指标**:LISI 0.6.4 起由 eca-pp 自己算(`probe/lisi.py`):每个细胞除自身外的 90 个(3 × perplexity 30)精确
  欧氏近邻 0.6.13 起用我们自己的 eca-neighbors(`github.com/chansigit/eca-neighbors`,eca-rsi 用的同一个,其决定 0035)
  精确搜索:在 float32 嵌入上,平方距离按 double 累加,等距的按细胞序号排,任意线程数结果相同(此前用 scikit-learn
  的 brute-force 搜索,真实 trial 上近邻相同、距离差 1e-13 以内,近邻一步快约 5 倍),权重 exp(−β·d) 用 numba 核逐细胞并行
  二分求 β(取自 sjbench/lisi.py,github.com/chansigit/scalable-benchmarking @ c2df0b3),两者都用作业分到的线程。
  没有重合细胞时,数值与此前的 harmonypy 2.0 `compute_lisi` 逐细胞相差 1e-12 以内:40 条已记录 trial 重算的
  整合前 iLISI 全部相同。细胞在 PC 空间重合时(如在 HVG 上没有计数的细胞)会有小差别:第 90 名近邻落在一群
  等距的重合细胞中间时,取哪几个按细胞顺序,harmonypy 按它自己 kd-tree 的遍历顺序;最近邻是 30 个
  以上重合细胞的细胞,我们给均匀权重,harmonypy 记 LISI 为 0。3ca/Young2018_kidney 的 `patient` trial(78 个
  细胞重合在一点)上整合前归一 iLISI 按 scikit-learn 的顺序为 0.148420,0.6.13 起按细胞顺序为 0.1480,harmonypy 为
  0.148046,判定不变。换 eca-neighbors(同时 eca-harmony 0.2.5)前在 21 条已记录 trial 上对比(15 条增益离 0.05 最近,
  5 条随机,加 Young2018_kidney 的 `patient`;0.6.12 镜像对开发版,同一节点、16 线程):判定 0 条改变,19 条指标逐位相同;
  另 2 条是有重合细胞的 Young2018_kidney,只有整合前 iLISI 变了(`patient` 如上,`sample` 原始值 4.472 → 4.471)。
  LISI 一步中位数 4.1 s → 2.4 s(余下主要是 numba 编译)。3 万细胞 30 维上 1 s,harmonypy
  要 180 s。
  - **iLISI**(批次混合度):整合前 / 后,原始值与归一值
    `(iLISI−1)/(n_batches−1)`。整合前 iLISI 已高 → 判定 ②(无需校正);
    整合后的提升量是校正收益的核心信号。
  - **cLISI 不再计算**(0.5.8 起,owner 2026-12-01):此前要求整合后细胞类型纯度的下降不超过
    0.05(伪标签 0.15)。155 条已记录的 trial 里它只决定过 1 条判定(3ca Nam2019 的 `sample`,
    下降 0.058),150 条的整合前 cLISI 已 ≥ 0.99。随之去掉 `--cell-type-col`、Leiden 伪标签和
    结果里的 `clisi_*`、`cell_type_*`、`n_cells_clisi`、`pseudo_label_graph` 字段;
    细胞类型列仍照常识别和输出,只是不再传给 probe。
  - `harmony_converged`:**不收敛或运行失败是有效观测结果**(status=ok,
    如实记录)——它是病态批次的最强信号。判据:100 轮内目标函数的相对变化低于 0.01 即收敛
    (0.5.8 起 brisc 的判据,0.6.4 起读 eca-harmony 返回的 `converged`,判据相同;此前为 harmonypy
    在 20 轮内报告 Converged)。上限 0.6.6 前是 10 轮;起因是 baietal 的 SCP259、SCP1884:`SampleID` 分别在
    第 11、14 轮收敛,增益约 0.12,却因 10 轮上限被拒,阶梯退到条件列 `Patient` 或细胞名前缀。0.6.6(owner
    2026-12-05)10 轮未收敛时以 100 轮上限重跑一次;0.6.7(owner 同日)直接以 100 轮为上限跑一次:eca-harmony
    一收敛就停,上限只结束不收敛的运行(`brisc_kernel.pyx` 里 max_iterations 只进循环上限和 cold_start),所以
    10 轮内收敛的结果与上限 10 逐位相同,两种做法的嵌入和判定一样,只省掉白跑的 10 轮。eca-rsi 同样改为上限 100
    (`cellgraph.HARMONY_MAX_ITERATIONS`,dev 5edd259,待其发布)。`harmony_iterations` 记实际轮数,
    `harmony_max_iterations` 记上限(0.6.6 为 10 或重跑时的 100,0.6.7 起恒为 100)。Harmony 抛异常或输出
    非有限值时 `harmony_converged`=false,`harmony_iterations` 为 null(抛异常)或已跑的轮数。
  - 画像记录组规模与微组比例;probe 记录批次数、组大小摘要与批次对
    主成分的回归方差(辅助判定 ②)。当前未输出批次×细胞类型混杂度指标。
- 退出码:0 = 试验完成(与整合效果无关);2 = 输入不合法;1 = 意外错误。
- 依赖经 extras `[probe]` 安装:scanpy、eca-pca(PCA,0.6.11 起;此前 brisc)、eca-harmony(Harmony)、eca-neighbors(LISI 的
  近邻,0.6.13 起;此前 scikit-learn、threadpoolctl)、numba(LISI 的权重;0.6.4 起不再用 harmonypy)。scikit-learn 仍随 scanpy 装上。
  eca-harmony 0.6.13 起用 PyPI 上的 0.2.5(提交 d3347d9,owner 2026-12-07"都要升级,都接入");0.6.10–0.6.12 用 v0.2.4(提交 770cb27),
  0.6.5–0.6.9 用 v0.2.2,0.6.4 用 v0.2.1,当时从 release 附带的 wheel 以 `--find-links` 安装。`pyproject.toml` 钉
  `eca-harmony==0.2.5`;镜像按 sha256 装 cp312 的 manylinux_2_28 wheel(与 PyPI 上的是同一个文件)。0.2.5 在 SCP259、GSE164522 的
  PC 上(1 和 16 线程)与 0.2.4 逐位相同。eca-neighbors 用 PyPI 上的 0.0.2(提交 f15ad3d;manylinux2014,CPython 3.10–3.13,
  依赖 numpy、scipy),`pyproject.toml` 钉 `eca-neighbors==0.0.2`,镜像按 sha256 装 cp312 的 wheel(其输出与 eca-rsi 所锁的
  manylinux_2_38 构建逐位相同)。0.2.1 起会拒绝含 NaN 的输入(0.1.0、0.2.0 用 gcc 14 构建时会放过)。0.2.2 只修 bug
  (参数检查、float16 溢出、零范数质心等),合法输入的 CPU 结果与 0.2.1 逐位相同。0.2.4(0.2.3 只改测试和文档)修的是 probe 碰不到的边界情况(`OMP_DYNAMIC`、float32 NaN 标签、
  PyTorch 设备、`pca_gpu`、GPU 报错),合法输入的 CPU 结果与 0.2.2 逐位相同(owner 2026-12-06 升级)。eca-pca 用它的 release `v0.1.5`(提交
  2eeae38,0.6.15 起,owner 2026-12-08"做成 0.6.15 并发布";0.6.14 用 v0.1.4,0.6.12–0.6.13 用 v0.1.3,0.6.11 用 v0.1.1。在 probe 的规模上同一台
  机器上 0.1.0–0.1.5 逐位相同,0.1.2–0.1.5 改的是 ≥ 25 万细胞的调用和 GPU 路线)的 abi3 wheel(CPython ≥ 3.11,glibc ≥ 2.34,x86-64-v3,依赖只有 numpy;
  0.1.4 起另有 glibc 2.17 的 manylinux2014 wheel),`pyproject.toml` 钉
  `eca-pca==0.1.5`,安装时 `--find-links https://github.com/chansigit/eca-pca/releases/expanded_assets/v0.1.5`;镜像按
  sha256 装。0.5.8–0.6.10 的 brisc 是我们 fork `github.com/chansigit/brisc` 上游 f7b9812 原样的构建
  (`0.2.7.dev6+gf7b9812`,CPython 3.12,glibc ≥ 2.39),随 brisc 一起去掉的还有 polars。

探测方法固定为 Harmony;正式 integration 环节自行选择方法(Harmony /
scVI / MrVI),批次列的身份判定与层级选择与整合方法无关。已知偏差:对
数百微批次但结构规整的数据(如 plate-based),probe 的结论偏保守(倾向
上移一层)——出现此情形时在 result.json 中记录说明,供正式整合阶段改判。

## 6. 病态批次:三层防护

1. **预检阈值**:微组(<25 细胞)细胞占比 <5% → 列可采纳,附注说明;
   **多数组为微组** → 判为结构病态,不进入试验(通常为过细的复合列或
   近似标识符的列);
2. **试验验证**:预检未能排除者将在 probe 中暴露(不收敛或 iLISI 异常),
   如实记录;
3. **排序回退**:模型给出的排序中前一候选不合格时试验下一个(≤ max-probes)。

## 7. identify-columns · 环节契约


```bash
eca-pp-identify-columns SRC.h5ad -o OUTDIR \
    [--max-probes 4] [--n-cells 5000] [--no-probe] [--seed 0] [--model ID]
    [--platform auto|droplet|plate|microwell|split-pool] [--batch COL|none]
```

流程:

```
① obs 画像(确定性,§3)→ 候选与可探测集(名字启发式 + 病态预检,§6.1)
② 证据表:逐列 取值计数表 / dtype / 基数 / 缺失率 / heuristic_class /
   组规模 / 嵌套父列 / 等价列,加派生候选与关系图
③ 一次分类调用(§4):batch_ranked(≤3)+ cell_type + 逐列类别 + 理由;
   校验:批次列须在可探测集内且不重复,cell_type 须是 obs 列、非每细胞唯一、
   非 cluster;不合法的提交连同原因退回模型在同一会话内改正
④ 细胞类型列:直接采用分类结果;名字启发式未识别为 annotation 的列被选中时
   记 `cell_type_identified_from_values`;常量注释仍是有效输出
⑤ 按阶梯顺序 probe(≤ max-probes,§10.6),首个合格者即结论
⑥ 判定写入 result.json;选中派生列时另写值文件(§8)
```

- **终止条件**:某候选"收敛 + iLISI 提升显著" → 判定 ①;
  整合前 iLISI 已高 → 判定 ②;batch_ranked 为空 → 判定 ③(`no_batch_candidate`);
  排序内候选均不合格或超出 max-probes → 判定 ④(`batch_evidence_insufficient`)。
- 细胞数 < probe 下限(300)时不做试验,记 `dataset_too_small_to_probe`,
  cell_type 照常产出。
- `--no-probe`:仅输出画像、分类与细胞类型;batch=null、exit 0,
  记录 `probe_disabled` warning。
- `--batch COL|none`(0.6.2,owner 2026-12-04):运行的人指定 batch,用于探针分不清的数据。
  Tahoe-100M 的 `sample` 是 Parse 第一轮的孔,一孔一种药,探针把它当批次采纳,校正掉的是药物效应。
  `none`:batch=null,不做试验,`batch_evidence` 记 `set by the driver: --batch none`;sample 仍取阶梯里
  第一个 rung-1 列(`sample_unit` = sample);既无文库也无 sample 列时,0.6.9 起 `sample_unit` = whole(整个数据集
  当一个样本),不再是 stop(owner 2026-12-05:msk-pooled sample_E/H、tome-mouse E11.5/E13.5 找不到样本列,按无批次处理)。`COL`:须是 obs 的分组候选(平台排除的列如 split-pool 的
  `sublibrary` 也可以),只试这一列;batch 就是它。correction:adopted 为 recommended,correction_unnecessary
  (整合前已混合)为 unnecessary;rejected 时 0.6.6 起(owner 2026-12-05)分两种:Harmony 100 轮内不收敛为
  `not_converged`,收敛但增益不足 0.05(批次没混开,校正也混不开)为 `ineffective`,此前两者都记 unnecessary,
  与"本来就混得好"混在一起;Harmony 抛异常也记 not_converged。probe 无法试验(exit 2,如抽样后只剩一个批次)
  仍为 unnecessary,evidence 的 probe 部分为 `not tested: <probe 的原因>`;not_converged 的 evidence 同样写 probe 的原因。
  阶梯里其余候选不试验(ladder 记 not probed),但仍用于选 sample:指定的是条件列时,sample 仍取第一个
  rung-1 列(0.6.6 起;此前阶梯被换成只剩指定列,sample_unit 退成 batch)。不是分组候选时 exit 1。模型照常调用,cell_type 仍由它定。
  选项记在 `params.batch`。
- `--model ID`(或环境变量 `ECA_PP_AGENT_MODEL`):指定模型;缺省随 `HARNESS`。
  实际模型记录在 `classification.usage.model`,汇总于 `metrics.llm.models`。
- `AGENT_WALL_MIN`:单次 agent run 墙钟上限,默认 6 分钟(medium reasoning 需要)。
  超时不重试同一请求,改用名字启发式(`HeuristicClassifier`)继续。
- **无 API 凭据 / harness 不可用或调用失败**:名字启发式给出排序与 cell_type,
  记 `agent_unavailable` / `agent_failed` warning。
- 退出码沿用全项目契约:0 / 3 / 2 / 1。

## 8. 产物

| 文件 | 内容 |
|---|---|
| `OUTDIR/result.json` | 画像、候选、每轮试验(指标、理由)、判定(§2) |
| `OUTDIR/batch.tsv` | 仅当选中**派生**批次列时产生(`cell_id<TAB>value`);选中真实 obs 列时 `columns.batch.value` 直接为列名,无此文件 |

下游工具(doublets、integration、probe 自身)的 `--batch-col` 统一接受
"obs 列名或 TSV 路径";输入 h5ad 不被修改。

```jsonc
{
  "schema_version": 2,
  "step": "identify_columns",
  "status": "ok | error",
  "exit_code": 0,
  "src": "…/standardized.h5ad",
  "params": { "max_probes": 4, "n_cells": 5000, "no_probe": false, "seed": 0, "platform": "auto" },
  "profile": {
    "columns": [ { "column": "", "dtype": "", "n_unique": 0, "entropy": 0.0,
                   "missing_frac": 0.0, "examples": { "<取值>": 0 },
                   "group_sizes": { "min": 0, "median": 0, "max": 0,
                                    "tiny_frac": 0.0 } } ],
    "relations": [ { "finer": "", "coarser": "", "kind": "nested | equivalent" } ],
    "derived": [ { "label": "", "kind": "barcode | composite", "n_groups": 0 } ]
  },
  "candidates": {   // 名字启发式 + 病态预检:可探测集与兜底排序
    "batch": [ { "label": "", "class": "technical | donor | condition | other | derived",
                   "excluded": false, "note": "",
                   "nested_within": [ { "column": "", "class": "" } ],
                   "equivalent_to": "先出现的 canonical 候选或缺省" } ],
    "cell_type": [ { "label": "", "class": "annotation | other | cluster", "note": "" } ]
  },
  "warnings": [ { "code": "cell_type_not_found",
                   "message": "...", "details": {} } ],
  // 一次分类调用的完整记录(raw_reply = 模型回复全文)
  "classification": { "source": "agent | deterministic | deterministic_fallback",
                      "batch_ranked": [ { "column": "", "class": "", "reason": "" } ],
                      "cell_type": null, "cell_type_reason": "",
                      "columns": { "<列名>": "<class>" }, "notes": "",
                      "tools_used": [], "raw_reply": "",
                      "usage": { "model": "", "cost_usd": 0.0, "input_tokens": 0,
                                 "output_tokens": 0, "reasoning_tokens": 0 } },
  // 兼容旧汇总脚本的审计形态:恒为一条 action=classify
  "decisions": [ { "action": "classify", "candidate": "", "cell_type": null,
                   "source": "", "reason": "", "tools_used": [], "raw_reply": "",
                   "usage": {} } ],
  "trials": [ { "batch_col": "",
                "metrics": { "ilisi_pre": 0.0, "ilisi_post": 0.0,
                             "ilisi_norm_pre": 0.0, "ilisi_norm_post": 0.0,
                             "harmony_converged": true,
                             "harmony_iterations": 0, "harmony_max_iterations": 100,  // 0.6.6
                             "n_batches": 0, "pc_regression_r2": 0.0,
                             "timings": { "load": 0.0, "hvg_pca": 0.0, "harmony": 0.0,
                                          "lisi": 0.0, "total": 0.0 } },
                "verdict": "adopted | rejected | correction_unnecessary | biological",
                "class": "模型给该候选的类别", "reason": "模型的排序理由",
                "probe_reasons": [] } ],
  "columns": {
    "batch": { "value": "obs 列名 或 batch.tsv 路径 或 null",
               "kind": "existing | derived | null",
               "correction": "recommended | unnecessary | ineffective | not_converged | null",
               // ineffective、not_converged 只出现在 --batch COL(0.6.6)
               "confidence": 0.0, "evidence": "" },
    "cell_type": { "value": "", "kind": "existing", "confidence": 0.0,
                   "evidence": "" }, // 或 null;两者均为成功结果
    "library": { ... },  // 或 null,见 §10 文库
    "sample": { "value": "obs 列名", "kind": "existing", "label": "", "evidence": "" }  // 或 null,0.5.5 起,见 §10 样本单位
  },
  "metrics": {
    "timings": {},
    // LLM 用量汇总:cost_complete=false 表示部分调用未上报单价(如订阅认证)
    "llm": { "calls": 0, "models": [], "input_tokens": 0, "output_tokens": 0,
             "cache_creation_tokens": 0, "cache_read_tokens": 0,
             "cost_usd": 0.0, "cost_complete": true,
             "billing_url": "随 HARNESS 后端选择" }
  }
}
```

## 9. 非功能要求

- **审计**:分类结果与理由记入 classification/trials;同输入同 seed
  下 probe 指标完全可复现(模型的排序可能不同,但每条证据可独立复算验证)。
- **调用开销有界且可见**:每次运行恰好一次模型调用(失败则零次 + 兜底);
  token 用量与费用记入 `classification.usage`(OpenAI Responses 另记
  reasoning token)。
  `metrics.llm` 中 `calls` 包含失败/超时尝试,
  并分列 `successful_calls` / `failed_calls` / `timeout_calls` /
  `failed_seconds` / `failures`(附账户级账单查询 URL)。
- 打包:extras `[probe]`(scanpy/eca-pca/eca-harmony/eca-neighbors/numba)、
  `[agent]`(OpenAI + DSH/MCP)、`[openai]`(仅 OpenAI)、`[llm]`(DSH 兼容 extra)、
  `[claude]`(Claude 后端);核心包不引入模型 SDK。
- 默认 `HARNESS=openai`、`doubao-seed-2-1-turbo-260628`、reasoning=`medium`(`OPENAI_AGENTS_REASONING_EFFORT` 可调;minimal 曾漏看值计数表中的注释列)。
  `HARNESS=deepseek|claude` 显式选择其他后端;`--model` 或
  `ECA_PP_AGENT_MODEL` 独立选择模型。模型故障时使用确定性策略,不自动换后端。
- OpenAI 直接注册 Python submit tool,不经过 MCP;默认服务端会话续接、
  `parallel_tool_calls=False`,未提交时最多同会话 nudge 两次。
  三个后端在本步骤都只开放校验后的 submit tool,完整证据表放入 prompt。
- probe exit 2 是候选拒绝;exit 1 或异常退出会使主流程 exit 1、status=error。
  Harmony 不收敛仍作为试验观测记录。
- 等价候选必须分区与缺失位置都一致才可合并;整数值浮点 group ID 也可
  参与分组,常见整数 QC 指标仍被排除。
- QC 标记列(列名去掉 `_`、`.`、空格后含 doublet、singlet、dblfinder、scrublet、filter、
  qcpass、passqc、iscell、nonempty)和 QC 数值同类,不进批次候选,也不进复合列
  (0.6.3,owner 2026-12-04:MSK pooled 样本的 obs 只有这类列,阶梯把 `composite:doublet+filter`
  探测为批次并采用)。
- `batch.tsv` 原子发布。重跑时旧 result.json、batch.tsv、candidates/、trial_N/
  移入 `.history/identify_columns-*/`。需保留的 DSH session 日志使用唯一文件名,
  避免覆盖此前轮次;运行记录与正式结果文件的原子发布约定不同。
- 验收沿用双环境流程(原生 + 容器);agent 相关测试以 mock 驱动,不发起
  真实 API 调用。

## 10. 验收测试

| 用例 | 期望 |
|---|---|
| 画像:常量列 / 每细胞唯一列 / 均衡分组列 | 字段正确;前两类被预检排除 |
| 嵌套列对(donor ⊃ lane,合成数据) | relations 正确;候选带 nested_within |
| 排序验证(合成数据,首选不合格) | 依序 probe,第二候选被采纳;`--max-probes 0` 不试验 |
| 未按名识别的文本列被模型选为 cell_type | 采纳,记 `cell_type_identified_from_values` |
| barcode 前缀批次(合成数据) | 派生候选被枚举,选中时物化为 TSV |
| probe:两批次合成数据,真实批次列 vs 打乱标签 | 真实列的 iLISI 提升显著高于打乱标签 |
| probe:注入批次效应 vs 无效应数据 | 后者整合前 iLISI 已高 → correction_unnecessary |
| probe:数百微批次(病态) | 程序正常完成,harmony_converged=false 如实记录 |
| 单批次数据(无分组列) | 判定 ③,batch=null,exit 0 |
| Agent 不可用 | 确定性 policy 接管并继续,exit 0,warning 完整 |
| `--no-probe` | batch=null,cell type 尽力识别,exit 0,`probe_disabled` warning |
| `--batch none` / `--batch COL` | batch=null 不试验 / 只试 COL 且 batch=COL;不存在的列 exit 1 |
| 仅有 cluster、没有作者 annotation | cell_type=null,exit 0,warning 说明原因 |
| 常量作者 annotation | 正常输出该列 |
| 分类校验(mock SDK) | 排除列 / 不可探测列 / cluster 列 / 标识符被退回;合法答案通过 |
| Tabula Muris 实际数据 | 正确识别 channel/mouse.id 类批次列与细胞类型列 |

## 10.5 organ / tissue 角色(issue #3 part 1,2026-09-10)

纯白名单判定,**不经过模型**:列名命中 `tissue`/`organ` 关键词,或该列取值里
≥50% 命中已知器官/组织名表(建库自 mca1.1/2.0/3.0、tabula-muris、
tabula-sapiens、3CA、mouse-pansci 的真实取值,`adult`/`fetal`/`neonatal`
年龄前缀按子串处理),两者任一命中即采纳,同时命中则置信度更高。白名单判定
不了就留 null,不追加模型调用兜底——省时间是代价也是设计:宁可漏判,不为
这一个角色多花一次模型调用。结果落在 `columns.organ`,与 `batch`/`cell_type`
同级。

## 10.6 批次阶梯、平台与文库(0.5.2,2026-10-03)

owner 的定位:数据用于构建图谱和 foundation model 训练集,目标是把不同条件下的同一类细胞
认成一类;性别、年龄、化学版本、供体都是正当的批次信号。批次识别按固定阶梯进行,而不是
完全依赖模型排序:

- **阶**:代码给每个候选定档(`candidates.batch[].rung`)。
  - 第 1 档:现有列中类别为 technical / donor 的(样本、文库、通道、供体)。
  - 第 2 档:细胞名派生(barcode prefix / suffix / **head**;head = 去掉最后一段后的全部,
    如 `Donor1.M1-1.<barcode>` → `Donor1.M1-1`)。
  - 第 3 档:condition(化学版本、年龄等)、**sex**(此前永不参与,现为最后一档)、other,
    以及两列组合。
- **顺序**:模型的排序只决定同一档内的先后;代码按档稳定排序,并给模型没排到的档补上
  启发式第一名。probe 默认最多 4 次,遇到 adopted 或 correction_unnecessary 即停。
  `result.ladder` 记录每个候选的档与结局(adopted / rejected / correction_unnecessary /
  not probed),`columns.batch.rung` 记录采用的档。
- **平台**(`result.platform = {value, source, evidence}`):`--platform` 优先;否则
  Parse/SPLiT-seq 的 barcode 列(`bc1_well`、`bc2_wind`、`sublibrary` 等)→ split-pool;
  technology / reagent / assay 类列的取值(10x、Chromium、inDrop、Drop-seq → droplet;
  MARS-seq、Smart-seq、CEL-seq → plate;Rhapsody、Seq-Well → microwell)按细胞数投票;
  都没有 → unknown。
- **split-pool**(Parse Evercode、SPLiT-seq、sci-RNA-seq3、EasySci):第 1 轮之后每个孔、
  子文库、barcode 段都混有所有样本,是技术单位,没有批次效应。这些候选(technical 类、
  barcode 列、所有细胞名派生、含它们的组合)标为 excluded,注明原因;"无批次"是正常结论。
  PanSci 的 `scripts/mouse-pansci/gen.sh` 显式传 `--platform split-pool`。
- **文库**(`columns.library`,仅 droplet / microwell / unknown):一个 10x 通道最多回收
  约 2 万细胞,超过 3 万细胞的组一定是多个文库。在第 1、2 档候选中按档、再按组数从多到少,
  找第一个比批次更细、嵌套在批次之内(无批次时为整个数据集)、每组不超过 3 万细胞、且不太小的分组
  (数据里已有的列看中位组 ≥ 200 细胞:一个小文库仍是文库,Tabula Sapiens Ear 的 57 细胞文库曾让单位退到供体列;
  细胞名派生的段要求每组 ≥ 200),
  写入 `columns.library`(派生值写 `library.tsv`);找不到就不写,批次即 QC 单位。这样即使
  采用的批次较粗(患者、组),单样本 QC 仍按文库做:9 月已发布的 3CA 数据里,它找回了
  Wu2020、Yost2019、Wang2019 原来的 `sample`,并在另外 5 个数据集的细胞名里找到 GEM 编号。下游(eca-rsi)用它做单样本 QC 单位,
  批次仍是 `columns.batch`。Hua Heart:批次 = 供体(≡ reagent),文库 = 细胞名 head 的
  23 个文库,每个 5–9.6 千细胞。
- **样本单位**(`result.sample_unit = {value, reason}`,0.5.4 起,另有 `result.n_obs`):下游取什么做
  单样本 QC 单位的结论,规则只写在这里(`cli.sample_unit`),下游不再保留副本:有文库取 `library`;
  否则有 `columns.sample` 取 `sample`;否则有批次取 `batch`;都没有时,split-pool / plate 平台或不超过 3 万细胞取 `whole`(整个数据集是一个
  样本);否则 `stop`(大的液滴类数据没有批次,文库信息已丢,只能由下游的 sample map 指定或带
  `--platform` 重跑)。是否做批次校正仍看 `columns.batch.correction`。
  - **样本与批次分开**(0.5.5 起,owner 2026-10-08,eca-rsi #56):样本是实验单位,不随 Harmony 校正什么而变。
    采用的批次是第 3 档分组(条件、性别、组合),或没有候选通过试验,而阶梯里有第 1 档列(现有的技术 / 供体列)时,
    第一个第 1 档列写入 `columns.sample`,作样本单位;它自己的试验结论只决定是否校正。样本须嵌套在批次内
    (每个样本只有一个批次值,下游 Harmony 需要);跨批次的第 1 档列(同一供体多个时间点)不取,仍以批次为单位。条件或性别列仍可作批次
    (2026-09-10 的规则不变)。PanSci heart_Prkdc:批次 = Age_group(采用),样本 = sample_id(年龄 × 性别,被拒)。
- **重跑**:`scripts/rerun-identify-columns.sh [--platform P] <eca-pp 输出目录>...`,每个
  目录一个 sbatch,原地重跑,旧结果由本环节移入 `identify_columns/.history/`。

## 11. 范围之外(non-goals)

- 写入规范 obs 列、修改任何输入 h5ad——本环节仅产出结论与证据;
- 多协变量校正(Harmony 多 key)——后续工作;
- 整合方法选型(scVI/MrVI probe)——probe 固定使用 Harmony,
  正式整合是另一环节的职责;
- 细胞类型重注释——仅识别"哪一列是作者的标注",不生成新标注。

## 附录 A · agent prompt(与实现同步)

```
You are given the obs (cell metadata) profile of a standardized scRNA-seq
dataset: for every column its name, dtype, number of distinct values,
missing fraction, and a value -> cell-count table (all values when there are
at most 50, else the 50 most frequent), plus nesting/equivalence relations
between grouping columns and derived candidates (barcode prefix/suffix,
two-column composites). Read the VALUES of every column — names are hints,
values are the truth — and answer two questions in one submission.

1. BATCH column(s), ranked, at most 3. The program runs a small Harmony
   integration trial on candidates and keeps the first one that qualifies
   (clear iLISI gain with cell-type structure preserved, or "already mixed").
   It probes in a fixed ladder: rung 1 existing technical and donor/sample
   columns, rung 2 segments of the cell names (barcode prefix/suffix/head),
   rung 3 conditions, sex and composites. Your order decides which candidate
   goes first WITHIN a rung; the program fills a rung you leave empty.
   - Prefer technical factors (lane/channel/library/run/pool/10x well),
     then donor/sample/animal, then experimental condition. Among nested
     technical levels prefer the finest one whose groups are not mostly tiny.
   - Sex/gender and age are biological covariates but legitimate last-resort
     batches here (the data feeds atlases that align one cell type across
     sexes and ages): rank them only when nothing technical or donor-like
     exists.
   - A column nested inside a cell-type-like column, or whose values look like
     "<batch>-<cell type>" (e.g. "ABM2-ILC2P.4"), is batch x annotation:
     use the coarser technical column instead.
   - Never a batch: annotation columns, QC numbers, per-cell identifiers,
     constants, cluster IDs, per-cell biological STATES such as cell-cycle
     phase, activation/stress state, or doublet/QC bins — correcting on any
     of these would erase biology. Never class sex/gender as donor or
     technical. Only columns listed as probeable are allowed, but
     "probeable" only means the program can run a trial on it, not that it
     is a batch: return an EMPTY list rather than a state or annotation
     column when no sample/technical structure exists.
   - An empty list means no plausible batch structure exists in obs.
2. CELL TYPE column: the AUTHOR'S cell-type annotation, judged from values
   (lineage names, ontology terms, abbreviations such as proB, CDP, ILC2P,
   "1:CDP-like"), whatever the column is called (ann0608, ImmGen_refine,
   labels_v2 ...). Never an algorithmic clustering (leiden/louvain/
   seurat_clusters/bare integers). When several exist prefer the one with
   recognizable names at usable granularity and mention the others. null if
   none exists.

Also classify each grouping column (technical/donor/condition/annotation/
cluster/state/sex/qc_numeric/identifier/constant/other) in "columns".

Submit exactly this JSON through the provided tool:
{"batch_ranked": [{"column": "<name>", "class": "<class>", "reason": "<why, citing values>"}],
 "cell_type": "<column or null>", "cell_type_reason": "<quote 2-3 values>",
 "columns": {"<column>": "<class>"}, "notes": "<anything else worth recording>"}
```
