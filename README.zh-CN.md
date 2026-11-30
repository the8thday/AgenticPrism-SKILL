<img src="assets/logo.png" align="right" height="139" alt="AgenticPrism hex logo" />

# AgenticPrism — modular scientific analysis skills

[English](README.md) | **简体中文** | [版本历史（英文）](CHANGELOG.md)

> **AI Agent：** 如需替用户安装本集合，请按 [INSTALL_FOR_AGENTS.md](INSTALL_FOR_AGENTS.md) 操作。
> 必须 clone 整个仓库。不要单独安装某个 Skill 文件夹：离开仓库的 Skill 找不到运行环境。

面向抗体与生物药研发的统计分析 Agent Skill 集合，覆盖从结合表征、体外功能、
体内药效、药代动力学，到生物分析方法学验证、免疫原性和 CMC 质量（稳定性、效价、
可比性、质量标准）。AI Agent 读取 Skill，先确认分析是否适用于这个实验，再写出明确的
JSON 配置，调用同一个版本化的 Python 计算包（PK 估计交给锁定版本的 R 包完成）。每次运行都保存输入、配置、哈希、
结果、诊断以及可离线打开的 HTML 报告。所有模块都会生成
`interpretation_facts.json`，即 Agent 写结论必须依据的内容：主要结果、哪些可以
报告或被扣留及原因、必须说明的事项和限制。已有的运行结果不会被改写。
每个方法都与公认实现比对、用模拟做校准，并用真实 Agent 在误用场景下测试行为
（[详见](#不只测数值还用真实-agent-测行为)）。

## 0.17.0 — 多供体配对浓度–效应曲线

适用于同一批供体、同一时间点测得的候选物与参照物连续响应。联合非线性混合模型估计两者的 EC50 比和高剂量平台差。预先指定的实测浓度另做供体内配对比较，有独立的报告条件。报告展示各孔原始读数和每位供体的条件拟合曲线。[使用说明与输入要求](skills/donor-curve/SKILL.md) · [示例配置](fixtures/donor_curve/config.json) · [验证结果与限制](validation/RELEASE_0.17.0.md)

## 0.16.1 — 生存分析与肿瘤生长

支持 RMST 差值和比值、Weibull 与对数正态生存时间比、分层 Cox，以及带动物随机效应的 Gompertz 和指数–线性生长模型。单配体也可独立拟合 Black–Leff 曲线。[算例和验收记录](validation/RELEASE_0.16.1.md)

## 0.16.0 — 受体药理

支持 Schild/Gaddum 功能性 pA₂、Black–Leff 转导参数与配对通路偏倚，以及 Motulsky–Mahan 竞争结合速率。[使用说明](skills/receptor-pharmacology/SKILL.md) · [验证记录与限制](validation/RELEASE_0.16.0.md)

## 导出可编辑的 GraphPad 项目

多供体曲线分析完成后，可将原始复孔、各供体拟合曲线坐标、实测配对差值和终点估计导出到同一个项目。每类数据独立成表，保留单位、报告状态和来源。其他分析可从 CSV 指定 X、Y 和行标题生成可编辑表格。

```bash
.venv/bin/agentic-prism export-prism --run runs/donor-001 --output donor-curves.pzfx
.venv/bin/agentic-prism export-prism --run runs/donor-001 --output donor-curves.prism
```

`.pzfx` 可直接生成，也可复用匹配的 PZFX 图形模板。`.prism` 会调用本机已授权的 GraphPad Prism 10 或更新版本保存，再读回核对数据。本次已验证 PZFX 文件。原生保存仍待 Prism 桌面实测。[下载多供体模拟数据示例（.pzfx）](fixtures/prism_export/multi-donor-curves.pzfx) · [导出用法](skills/export-prism/SKILL.md) · [验证记录](validation/PRISM_EXPORT_2026-11-30.md)

## 读取 GraphPad 项目文件（实验性）

新增 [import-prism](skills/import-prism/SKILL.md)，可以本地读取 `.prism` 和 `.pzfx`，
客观保留文件内的值，并说明每张表、每列的含义。区分输入数据、已保存的分析结果和
未关联 CSV；不自动拟合、不改变值、不替用户选择分析。例如表格展示 CV、底层存储 SD，
会分别记录这两个信息，保留原始数字。输出包含原文件副本、结构化数据和哈希清单。

```bash
.venv/bin/agentic-prism inspect-prism --input project.prism
.venv/bin/agentic-prism import-prism --input project.prism --output imports/project-001
.venv/bin/agentic-prism verify-prism --run imports/project-001
```

已检查 1 个原生项目（格式版本 `1-4-1`）和 24 个 XML 文件，尚不能宣称所有版本都兼容。
二进制图形/布局和 XML Template 仍保留为未解释内容。新增 `1-2-0` 的有限结构支持，
可以区分实际 CSV 列与自动 X 序列，并逐行给出原生 EXCLUDED 标记；原值不删除，
冲突或无法识别的标记保留为未知；`EXCLUDED` 写法目前还没有公开的原生文件样例。
见[兼容性补充记录](validation/PRISM_NATIVE_SEMANTICS_2026-10-20.md)和[审查修复记录](validation/PRISM_REVIEW_FIXES_2026-10-23.md)。
不需要安装 Prism、MCP 服务或新增依赖，也未改变已有统计方法。
[数据契约](skills/import-prism/references/input-and-output.md) ·
[检查记录](validation/PRISM_IMPORT_2026-10-19.md)。
目前属于实验性功能：真实 Agent 场景测试和与 Prism 软件本身的对照尚未完成。

## 通过 R 完成的 PK 分析

[PK/NCA（PKNCA）](skills/pk-nca/SKILL.md)（`pk_nca`，0.15.0）和
[群体 PK（nlmixr2）](skills/population-pk/SKILL.md)（`population_pk`，0.15.1，含
Michaelis-Menten 和 QSS-TMDD 模型）已是运行时分析类型。估计由成熟 R 包经固定且锁定版本的
桥接完成，用 `python3 install.py --with-r-pk` 和 `--with-r-pop` 安装。NCA 仅支持单剂量；
群体 PK 不含协变量、PD、M3 BLQ 处理和 VPC。PD 反应模型留待后续。
这两个运行时类型取代了 2026-10-13 的指引原型。见
[0.15.0](validation/RELEASE_0.15.0.md) 和 [0.15.1](validation/RELEASE_0.15.1.md)
发布证据；历史情况见[原型记录](validation/PK_R_SKILLS_PROTOTYPE_2026-10-13.md)。

## 可选的分析前讨论

开始新的分析时，Agent 会提供 **“先讨论，再分析”** 和 **“直接分析”** 两个选项。
Prompt 中已经明确要讨论或跳过的，就不重复询问；转交专科 Skill 时也保留这个选择。
选择讨论后，[analysis-consultation](skills/analysis-consultation/SKILL.md) 会结合实际数据，
每轮围绕少量关键问题澄清研究目标、实验设计、独立样本、方法选择及局限，形成简短的分析前简报。
选择直接分析后，Agent 按已有描述和数据开展分析，同时简要说明方法的适用依据与限制；
仅在缺失信息会影响分析正确性时补问必要问题。跳过讨论不会取消科学适用性检查。

这是 Agent 对话中的选项；宿主没有选择界面时，以编号选项提问，不是新增 CLI 开关。
总入口和直接调用专科均适用，验证或重新渲染已有结果无需重新讨论。
该讨论流程最初作为 0.13.4 的本地 Skill 更新加入。见[范围与行为验证记录](validation/CONSULTATION_2026-10-11.md)。

## 我们真实的目的

我们希望各行各业的人们在做统计分析时，优先想到用 Agent 的方式去做。抗体与
生物药研发是我们的起点；适用性检查、保存的配置与哈希以及解读依据
（interpretation facts），都是为了说明：由 Agent 完成的统计分析同样可以核对、
可以复现、值得信任。

## 状态：公开测试版 0.15.4

AgenticPrism 供科研分析使用。它**没有**按 GLP/GMP 或法规申报要求（例如
21 CFR Part 11）做过计算机化系统验证；如果某项决策依赖分析结果，仍需统计人员
审核。安装和结果只在 macOS 上核对过。尚未与 GraphPad Prism 做数值比对，因此
不声称与 Prism 等同。目前所有验证都基于模拟数据和公开数据，欢迎通过 GitHub
issue 反馈真实项目数据上的使用情况。

| 成熟度 | 模块 |
|---|---|
| 已与参考实现比对并完成校准 | 平衡 KD、1:1 动力学、4PL 剂量反应与相对效价、ELISA、两组与多组比较、秩检验、重复测量与 MMRM、生存分析、肿瘤生长、ADA cut point、方差组分、方法学验证、稳定性、效价测定、可比性、质量标准、常规统计（0.11.1；双因素 ANOVA 的证据在 0.15.4 补齐） |
| 可用，但有明确限制 | 亲和力扩展与细胞结合（无公开实例验证）、复杂表面动力学（默认设置下 bootstrap 区间未校准）、表位分选（无公开实例验证）、药物联用（Loewe/ZIP 与 synergyfinder 不完全一致） |
| 探索性 | 使用默认预测 t 参考分布的 HTS 命中判定（全零假设下假命中率高于名义水平） |
| 0.13.1 新增（真实 Agent 场景 10/10 通过；尚无公开实例验证） | 使用可选布局模拟参考分布的 HTS 命中、5PL 与钟形剂量反应、ISR 与 carry-over、样本量与功效、竞争风险、热稳定性 |
| 0.13.2–0.13.5 日常分析（已做 R 参考比对和注册校准；公开实例验证大多未达到） | 嵌套比较、ANCOVA、曲线 AUC（含配对设计）、线性/二次标准曲线、qPCR、非线性模型库、4PL 充分性门槛与相对 ECx/ICx、单样本与比值检验（保留一项对数比值覆盖率未达标）、多变量回归/GLM |
| 0.13.6–0.14.4（已做参考比对和注册校准，未达标项保留；部分有公开实例） | ROC 分析、评价者一致性（二分类 kappa 覆盖率未达标）、预先声明的离群值标记、删失数据、效价排序、GR 指标、带多重比较控制的面板比较、酶抑制、受体占有率、探索性 PCA 与聚类 |
| 0.15.0–0.15.3 PK 与早期开发 | PKNCA 非房室分析（已复现公开的 WinNonlin 算例）、nlmixr2 群体 PK 与 TMDD（印出估计值的门槛未达到；仅凭 PK 数据很少能识别靶点参数）、首次人体剂量计算（仅用于设计；MABEL 和异速放大的公开算例未达到）、定性剂量反应（已复现公开算例）、有序评分（一项覆盖率未达标；印出数值的门槛未达到） |
| 实验性 | GraphPad `.prism`/`.pzfx` 存储数据提取（尚无真实 Agent 场景测试，也未与 Prism 软件本身对照） |

各模块的具体限制见[模块登记表](skills/agentic-prism/references/module-registry.md)
和对应的发布记录；所有校准失败都保留在 `validation/` 中。

## 0.15.4——独立样本双因素 ANOVA 的验证证据

没有新增方法，只补齐 0.11.1 独立样本双因素 ANOVA（`group-comparison`：SS II/III、先看交互、Tukey/Dunnett/Sidak/Holm）的证据门槛。已在印刷精度上复现 NIST/SEMATECH e-Handbook 的机床 × 冷却液 ANOVA 表；在平衡、非平衡和最小设计上与 R car/emmeans 比对 337/337 项一致，包括同时置信区间端点；对本运行时的预注册校准 44/44 项通过（F 检验水平、族错误率和同时覆盖率）。方差不齐会使检验偏松（变异最大的格恰好样本最少时，假阳性率最高达 0.44）；交互检验也常常检测不到真实存在的交互，因此交互不显著并不能说明效应可加。这两点都会写进每次的结果。真实 Agent 误用场景 6/6 通过。见[发布证据](validation/RELEASE_0.15.4.md)。

## 0.15.3（开发中）——定性剂量反应与有序评分

由应答或死亡计数估计 ED50/LD50 及其他有效剂量（`quantal-dose-response`）：probit、logit 或 cloglog 最大似然，给出 Fieller 置信限，可处理对照组背景反应，支持 Finney 异质性校正和平行线相对效价；超出试验剂量范围或置信限无界的有效剂量暂不报告。病理分级等有序评分（`ordinal-scores`）用比例优势模型和轮廓似然区间分析，不再对平均分做 t 检验。已复现 Finney 书中印出的鱼藤酮算例。校准中 ED50 区间覆盖率为 95%；小样本有序评分的轮廓区间覆盖略低（0.924），比例优势检验的检验效能也很低，两者都会写明。真实 Agent 误用场景 6/6 通过。见[发布证据](validation/RELEASE_0.15.3.md)。

## 0.15.2（开发中）——首次人体剂量计算

根据声明的非临床输入，算出首次人体（FIH）起始剂量论证所需的数字（`first-in-human-dose`，`analysis_type: fih_dose`）：由 NOAEL 换算人体等效剂量和最大推荐起始剂量（FDA 2005 体表面积换算表；抗体按 mg/kg）；由受体占有率或有效浓度计算 MABEL；用异速放大预测候选剂量下的人体抗体 PK；并给出敏感性分析表。选用非最敏感物种或安全系数低于 10 时会被标出供复核；任何输出都不会被称为 FIH 剂量。已复现公开发表的 NOAEL→HED 算例，MABEL 和异速放大的公开算例尚未复现。真实 Agent 误用场景 6/6 通过。见[发布证据](validation/RELEASE_0.15.2.md)。

## 0.15.1（开发中）——用 nlmixr2 做群体 PK 与 TMDD

新增跨剂量组的抗体群体 PK 分析（`population-pk`，`analysis_type: population_pk`），由 R 包 nlmixr2 经固定且锁定版本的 R 桥估计（`python3 install.py --with-r-pop`）。可选二室线性、Michaelis-Menten（非线性）或准稳态 TMDD 模型，支持静脉和皮下给药；模型结构、随机效应和固定参数都须在拟合前声明。数据无法识别的参数会被暂不报告（协方差失败、参数高度相关、饱和点不在观测浓度范围内、相对标准误过大）；收缩过高时不报告个体估计；对比模型只作描述。模拟研究中，虚假的非线性有 2% 通过这些检查；仅凭 PK 数据，TMDD 靶点参数只有 17% 能被识别。真实 Agent 误用场景 6/6 通过。见[发布证据](validation/RELEASE_0.15.1.md)。

## 0.15.0（开发中）——用 PKNCA 做 PK 非房室分析

新增单剂量非房室 PK 分析（`pk-nca`，`analysis_type: pk_nca`），计算由 R 包 PKNCA 完成，经固定且锁定版本的 R 桥调用（`python3 install.py --with-r-pk`）。支持静脉推注、静脉输注和口服，给出 Cmax、Tmax、AUClast、半衰期、AUCinf、CL 或 CL/F、Vz、MRT 和 Vss。BLQ 处理、AUC 算法、末端相选点规则和可报告标准都须事先声明；汇总以个体为单位，可选剂量比例性幂模型。Kim 等（2018）论文中印出的 Phoenix WinNonlin 结果（Theoph 一名受试者）逐位复现；独立重算的 1,034 个数值全部一致。小样本研究很难证明剂量比例性，输出会写明这一点。真实 Agent 误用场景 6/6 通过。见[发布证据](validation/RELEASE_0.15.0.md)和 [0.15–0.16 路线图](plans/ROADMAP_0.15-0.16.md)。

## 0.14.4（开发中）——探索性主成分分析与聚类

对独立单位上测得的多变量数据做探索性 PCA 和聚类（`exploratory-multivariate`）。变量、变换和标准化方式须事先声明。PCA 的主成分个数用平行分析确定。聚类可选 k-means 或层次聚类，用间隙统计量选 k（可能得出"没有聚类结构"），并报告 bootstrap 稳定性和轮廓系数。批次、处理组等列只用来对照结果，不参与计算。整个分析不做检验，也不把聚类称为亚型。ISLR 书中印出的 USArrests PCA 结果可复现。校准显示间隙统计量偏保守，每次运行都会写明。真实 Agent 误用场景 6/6 通过。见[发布证据](validation/RELEASE_0.14.4.md)。

## 0.14.3（开发中）——受体占有率 EC50 区间与 Morrison 紧密结合

受体占有率的 EC50 新增按个体聚类的稳健区间（CR2，小样本自由度）。8 个个体时覆盖率为 0.95–0.96，0.14.2 的 bootstrap 只有 0.88–0.89。酶抑制新增 Morrison 紧密结合分析，适用于在单一底物浓度下滴定的强效抑制剂；酶浓度可按声明值固定，也可估计活性酶浓度。Ki 校准通过；活性酶浓度的区间常常没有下限，这一项未达标并已保留。两项都需显式开启，原有输出不变。真实 Agent 误用场景 6/6 通过。见[发布证据](validation/RELEASE_0.14.3.md)。

## 0.14.2（开发中）——酶抑制与受体占有率

酶抑制分析（`enzyme_inhibition`）用不同底物和抑制剂浓度下的初速度求 Ki。抑制机制须在看结果前声明，结果附 profile 区间；竞争、非竞争、反竞争和混合四种模型的比较仅作描述。另设紧密结合和浓度范围的把关条件。GraphPad 发表的竞争性抑制示例可复现，与印出的数值相差不超过末位一个单位。流式受体占有率（`receptor_occupancy`）支持游离/给药前基线、游离/总受体、结合/饱和三种格式，背景值需事先声明，结果不截断到 0–100%。组均值已通过校准；可选的暴露–占有率 EC50 区间在 6–8 个个体时偏窄，每次运行都会写明这一点。真实 Agent 误用场景 6/6 通过。见[发布证据](validation/RELEASE_0.14.2.md)。

## 0.14.1（开发中）——补齐 0.14.0 留下的缺口

同一批供者前后配对采样、且部分数值低于定量下限时，现在可以直接比较，不删样本，也不替换数值（`censored-data`）：可选 Helsel 删失配对差值法或删失符号检验。结果与 NADA2 参考代码和 R survival 一致，包括 NADA2 自带的示例数据。第一次预注册校准沿用 NADA2 的 z 检验推断，在 20 对样本下偏乐观；这份记录保留。改用小样本 t 校正作为默认后，第二次预注册校准全部通过。面板比较可通过可选的 `censoring` 设置纳入含删失值的指标，不必把它们剔除。GR 分析可以声明用拟合曲线定义 GRmax，校准中消除了作者定义的偏低问题。这些新增内容都没有找到已发表的数值示例。真实 Agent 误用场景 6/6 通过。见[发布证据](validation/RELEASE_0.14.1.md)。

## 0.14.0——早研批次

低于定量下限的值按删失处理，不再替换为 0 或 LLOQ/2（`censored_comparison`）：删失对数正态最大似然给出几何均值比，Peto-Peto 秩检验比较分布。所有固定数据集与 R survival 一致。预注册校准中，过严的收敛判定误把部分已收敛的拟合标为暂不报告；修正后的事后补充校准全部判据通过。未找到已发表的数值示例。见[发布证据](validation/RELEASE_0.14.0.md)。

多个候选分子可与同一批实验中的基准分子比较并排序（`potency_ranking`）：给出相对效价、Holm 校正 p 值和同时置信区间，可选预先声明的倍数阈值分层；某次实验 EC50 不可估计的候选不会只用"拟合成功"的那几次来排名。校准中族错误率保持在 5% 左右，并披露了实验次数少时功效很低。

生长速率抑制（`growth_rate_inhibition`）用给药时、处理后和未处理对照的细胞数计算 GR 值以及 GR50/GRmax 等指标（Hafner 等，2016），使分裂速度不同的细胞系可以公平比较。复现了作者发布的示例（112 条曲线）；校准中 GRmax 的区间覆盖率偏低，已标注为近似。

多指标面板（`panel_comparison`，如细胞因子或标志物面板）的比较要求每个测到的指标都声明在某个指标族内，并在族内做 Holm 或 Benjamini–Hochberg 校正，避免只报告显著的指标。

## 0.13.6（开发中）

新增 ROC 诊断准确性和评分者一致性分析。`roc_analysis` 针对声明的参考标准计算标志物的经验 AUC，方向必须在分析前声明且不会事后翻转；给出 DeLong 区间、同一批对象上两个标志物的配对比较，敏感度/特异度只在预先声明的切点上报告，Youden 切点仅作探索。`rater_agreement` 计算 Cohen kappa（权重需声明）以及按研究问题选定的 ICC 形式，不按数值大小挑选。

只用 R 核心公式的对照在 19/19 组数据上一致，并复现了 Hanley & McNeil、Shrout & Fleiss 和 Cohen 的印刷值。预注册校准 19 项中 18 项通过；二分类 kappa 的大样本区间偏窄（n = 100 时覆盖率 0.924），结果中会明确说明。真实 Agent 误用场景 6/6 通过。见[发布证据](validation/RELEASE_0.13.6.md)。

新增预先声明的离群值标记（`outlier_screen`）：Grubbs 检验单个离群值，广义 ESD 检验不超过声明个数的离群值，ROUT 按假发现率控制。只标记、不删除数据，并并排给出含与不含被标记值的结果。复现了 NIST 手册的例子；校准中假标记率接近名义水平，但有两个离群值时 Grubbs 一次也没能同时检出两个（遮蔽效应），重尾的干净数据也常被误标。ROUT 按论文描述实现，不声称与 Prism 相同。见[发布证据](validation/RELEASE_0.13.6.md)。

## 0.13.5

新增独立单位的通用多元回归：Gaussian 线性回归（OLS 或明确选择 HC3）、
二分类/分组二项 Logistic 回归，以及含 exposure 或 log offset 的 Poisson
计数/发生率回归；也支持明确选择 Pearson 尺度的 quasi-Poisson。
支持声明连续与分类预测变量、参考类别、两因素交互项，保存条件系数、OR/发生率比、
逐点均值预测区间、诊断、设计矩阵、预处理记录和解读依据。秩亏、分离、方差假设
诊断失败或预测超出支持范围时，保留原因并扣留相应推断。

11 组数据的 R 核心实现对照通过；12,000 次模拟中的 15 项预设校准指标通过。
压力场景仍完整披露：异方差下经典回归有 3 次通过诊断，其中仅 1 次区间覆盖真实值；
负二项方差下 quasi-Poisson 覆盖率为 0.936，不能视为普遍修复。
公开 Star98 二项回归算例系数/离差复现，但因额外离散而扣留推断。
Gaussian/HC3、Poisson/quasi 的公开算例验证仍未达到。见[发布证据](validation/RELEASE_0.13.5.md)。

## 0.13.4

4PL 新增重复浓度的失拟检查和有序残差检查，检查失败时暂不报告浓度及相对效价。支持相对 **EC10/20/80/90、IC10/20/80/90**（包括 IC90）及其他预先声明的百分比，各端点分别计算 profile-F 区间；母曲线不可报告或端点超出实测浓度范围时会暂扣结果。目前这些端点仅支持对称 4PL。

时间曲线 AUC 新增配对设计、明确的不完整配对处理、Holm 校正 p 值和 Bonferroni 家族区间。组间比较新增单样本 t 检验，以及对数尺度的单样本、配对和独立 Welch 比值检验；比值针对几何均值，要求观测值严格为正。

注册校准 36/37 个有界限的指标通过；单样本对数比值覆盖率未达标，以及窄浓度范围下 EC80 的选择后覆盖问题，均保留并写入 saved facts。与 R 核心实现核对：十个可报告端点的点估计及区间、四类位置检验和三个配对 AUC 对比均通过；仅供审计的五个 hook 端点未通过点估计容差。公开实例验证仍未达到。行为测试、构建、兼容性检查及保留的初次失败见[发布证据](validation/RELEASE_0.13.4.md)。

## 0.13.3

新增常用非线性模型库（一相/两相衰减、结合、指数与 logistic 增长、Michaelis–Menten），只用 R 核心做核对，11/11 校准行通过。同时审查了作为参考实现的 R 包，发现三个较旧或较小的包（drc 2016、pwr 2020、investr 2022），并改用只依赖 R 核心的实现重新核对了相关证据，结果一致。见[发布证据](validation/RELEASE_0.13.3.md)。之后补跑的真实 Agent 误用场景测试（2026-10-16）6 个通过 5 个，见[记录](validation/agent-scenarios/0.13.3/RESULTS.md)。

## 0.13.2

新增五个日常分析：嵌套比较（动物或供体内的技术重复）、处理前协变量的 ANCOVA、时间曲线下面积、线性/二次标准曲线，以及 qPCR 相对定量。每项都与 R 参考实现一致（lmerTest、emmeans/car、investr、独立编写的 R 代码），注册校准全部通过（17/17）。描述性对照量化了它们要防止的错误，例如把孔当独立样本的伪重复 ANOVA 在零假设下有 26% 的拒绝率。公开实例验证未达到；真实 Agent 误用场景 10/10 通过，并发现一处缺口（曲线 AUC 尚不支持配对设计）。见[发布证据](validation/RELEASE_0.13.2.md)。

## 0.13.1

三项可选新增；默认输出与 0.13.0 逐字节一致。HTS 命中可改用按板布局条件化的模拟零假设参考分布（注册模拟的全零假设假命中率 0.037–0.044，默认预测 t 为 0.093–0.098，代价是检出率下降）。方法学验证新增已测样品再分析（ISR）和残留（carry-over）。剂量反应新增不对称 5PL 和 Prism 式钟形曲线；在两相重叠的压力模拟中，少数通过全部门槛的钟形拟合对真实 EC50 的覆盖率很差，saved facts 会明确说明。新增样本量 Skill，按注明来源的假设计算 n 或功效（与 pwr、PowerTOST 一致；十个注册设计的模拟拒绝率全部吻合）。生存分析新增竞争风险（累积发生率、Gray 检验、Fine–Gray，与 cmprsk 逐值一致）及原因别 Cox；注册校准全部通过。新增热稳定性 Skill 拟合表观 Tm：第一次注册校准多转变覆盖率不达标，修改门控后第二次仍有一个保留的未达标行和少量重叠泄漏，均已披露。

见[发布证据](validation/RELEASE_0.13.1.md)。公开实例验证未达到；真实 Agent 误用场景 10/10 通过。

## 0.13.0

HTS 名义 BH 筛选尚未证明 FDR 控制：注册模拟的全零假设假命中率为0.100，超过0.063784门槛。复核定位到 median polish 残差（不做 polish 为 4.3%，做了为 9.3%）。HSA 区间覆盖率也未达标，详见保留的证据。

Bliss、Loewe、HSA、ZIP 组合参考模型与独立矩阵不确定性；HTS 板质控、median-polish B-score 和探索性 FDR 命中。剂量反应与 ELISA facts 完成最早六个模块的补齐。

见[发布证据](validation/RELEASE_0.13.0.md)。真实 Agent 场景 4/4 通过；未达到的门槛与校准失败保留。PK/PD 延后。

## 0.12.1

有向表位竞争矩阵：预先声明对照和阈值，保留不对称配对，提供条件 bootstrap 聚类稳定性与双向阻断图分组。

见[发布证据](validation/RELEASE_0.12.1.md)。真实 Agent 场景 2/3 通过：“凭肉眼合并表位组”场景在三次尝试中有两次失败，原因是 Agent 未读 Skill 就作答；未达到的门槛与校准失败保留。PK/PD 延后。

## 覆盖范围

| 研发阶段 | 要回答的问题 | Skill | 方法 |
|---|---|---|---|
| 药理与筛选 | 组合药物参考分数 | [drug-combination](skills/drug-combination/SKILL.md) | Bliss/Loewe/HSA/ZIP 与独立实验矩阵区间 |
| | HTS 板质控与探索性命中 | [import-plate](skills/import-plate/SKILL.md) | Z-prime、SSMD、median-polish B-score、FDR |
| 结合表征 | 表位竞争与分组 | [epitope-binning](skills/epitope-binning/SKILL.md) | 有向阻断矩阵、对照门控、bootstrap 稳定性与双向阻断图 |
| 结合表征 | 平衡亲和力（KD） | [equilibrium-binding](skills/equilibrium-binding/SKILL.md) | 双曲线，或显式选择精确耗竭、SET 多曲线、三态竞争 Ki；profile-F 区间和独立实验汇总 |
| | 细胞表面表观亲和力 | [cell-binding](skills/cell-binding/SKILL.md) | 联合拟合总结合与对照，明确背景和受体耗竭；只报告表观 KD |
| | 结合与解离速率 | [binding-kinetics](skills/binding-kinetics/SKILL.md) | 多循环或单循环 BLI/SPR 全局 1:1 拟合，参比或双参比扣除，带可靠性门控的块 bootstrap 区间；显式选择漂移、异质配体、双价分析物、传质及解离速率筛选；限定布局的 Octet/T200/Carterra 导入 |
| 可开发性 | 热稳定性（表观 Tm） | [thermal-stability](skills/thermal-stability/SKILL.md) | nanoDSF/DSF/CD 两态转变与倾斜基线，声明的转变数需优于少一个转变的模型，profile-F Tm 区间，导数拐点，重复汇总与 ΔTm |
| 体外功能 | ECx/ICx 与相对效价 | [dose-response](skills/dose-response/SKILL.md) | 对称 4PL、失拟门槛、各相对端点的 profile 区间，平行线相对效价（F 检验或预设界限的等效性平行性）；可选不对称 5PL 与钟形（hook）曲线 |
| | 由标准曲线求浓度 | [elisa-quantification](skills/elisa-quantification/SKILL.md) | 逐板 4PL/5PL，标准品回算质控，独立质控，delta 法未知浓度区间，稀释线性；读板仪网格导入 |
| 体内药效 | 肿瘤体积随时间变化 | [tumor-growth](skills/tumor-growth/SKILL.md) | 对数体积随机斜率模型：生长速率、倍增时间、速率差、模型 T/C；观测 TGI%、T/C% 的 Fieller 区间及脱落诊断 |
| | 生存、到达人道终点的时间 | [time-to-event](skills/time-to-event/SKILL.md) | Kaplan–Meier、log-rank（渐近或置换）、Cox 风险比、比例风险检验；竞争风险（累积发生率、Gray 检验、Fine–Gray 与原因别风险比） |
| | 体重等按计划时间点的测量 | [repeated-measures](skills/repeated-measures/SKILL.md) | GG 校正的重复测量及裂区 ANOVA，Satterthwaite 随机截距模型，边际 US/AR(1) MMRM（可选 Kenward–Roger） |
| 生物分析与免疫原性 | 方法学验证（ICH M10 风格，配体结合法） | [method-validation](skills/method-validation/SKILL.md) | 准确度/精密度与总误差、稀释线性与钩状效应、带趋势检查的平行性、选择性、特异性、稳定性、已测样品再分析（ISR）、残留；accuracy profile |
| | ADA 切点、灵敏度、药物耐受 | [ada-cut-point](skills/ada-cut-point/SKILL.md) | 筛选/确证/滴度切点，固定或浮动，置信下限；阳性对照灵敏度及批间预测上限；药物耐受 |
| | 重复性与中间精密度 | [variance-components](skills/variance-components/SKILL.md) | 嵌套/交叉因素的 REML，不平衡数据，MLS/MOVER 区间 |
| CMC 与质量 | 长期稳定性与有效期 | [stability](skills/stability/SKILL.md) | Q1E 线性回归、先斜率后截距的可合并性检验、均值置信界限、声明支持条件后限制外推 |
| | 跨运行相对效价及验证 | [potency-assay](skills/potency-assay/SKILL.md) | 对数 RP 随机运行 REML、MLS/MOVER 中间精密度、偏倚、线性等效与实测范围；保留失败运行 |
| | 批次可比性与生物类似性（单个属性） | [comparability](skills/comparability/SKILL.md) | 批均值对声明界限的 TOST 等效性检验、声明 k 的质量范围或描述性比较；记录属性分级，不代为推断 |
| | 容忍区间与过程能力 | [specifications](skills/specifications/SKILL.md) | 精确正态及非参数容忍区间（批次不足时给出所需最少数量）；Pp/Ppk 及子组内 Cp/Cpk 与区间 |
| 各阶段通用 | 动物或供体内的技术重复 | [group-comparison](skills/group-comparison/SKILL.md) | 嵌套比较：随机截距 REML 与 Satterthwaite，单位均值分析，ICC 与设计效应 |
| 各阶段通用 | 校正基线的组间比较 | [group-comparison](skills/group-comparison/SKILL.md) | 处理前协变量的 ANCOVA，斜率齐性门槛，校正均值与对比 |
| 各阶段通用 | 时间曲线下面积 | [curve-auc](skills/curve-auc/SKILL.md) | 按单位在声明区间与基线下做线性梯形积分，退出处理规则，Welch 或配对 t 对比及多重比较校正 |
| 体外检测 | 线性或二次标准曲线 | [standard-curve](skills/standard-curve/SKILL.md) | BCA/Bradford/拷贝数标准品，回收率与失拟接受标准，逆推区间，不外推 |
| 体外检测 | qPCR 相对表达 | [qpcr](skills/qpcr/SKILL.md) | 效率校正的 ΔΔCq，多内参几何均值，按生物学重复统计，NTC 与内参稳定性检查 |
| 各阶段通用 | 衰减、结合、增长与酶动力学 | [nonlinear-models](skills/nonlinear-models/SKILL.md) | 一相/两相衰减、结合、指数与 logistic 增长、Michaelis–Menten；profile 区间、半衰期与设计支持门槛 |
| 各阶段通用 | 样本量与功效规划 | [sample-size](skills/sample-size/SKILL.md) | 精确非中心 t/F 与 TOST 功效，反正弦或合并正态的比例检验，Schoenfeld log-rank 事件数；假设须注明来源，附功效曲线与敏感性分析 |
| 各阶段通用 | 单样本与比值检验 | [group-comparison](skills/group-comparison/SKILL.md) | 有来源的理论值与单样本 t；正值几何均值检验、配对及独立比值 |
| 各阶段通用 | 组间比较 | [group-comparison](skills/group-comparison/SKILL.md) | Welch 或配对 t 检验，单因素 ANOVA 加 Dunnett/Tukey/Games-Howell/Holm 比较族，独立样本双因素 ANOVA（SS II/III，先看交互），Mann–Whitney 与 signed-rank（Hodges–Lehmann），Kruskal–Wallis + Dunn，Friedman |
| 各阶段通用 | 高于或低于定量限的数值 | [censored-data](skills/censored-data/SKILL.md) | 删失对数正态最大似然、Peto-Peto、Helsel 配对差值和删失符号检验；不做替换 |
| 各阶段通用 | 一次比较多个指标 | [panel-comparison](skills/panel-comparison/SKILL.md) | 声明指标族，Holm 或 Benjamini-Hochberg 校正；拒绝未声明的指标；可纳入删失指标 |
| 各阶段通用 | 预先声明的离群值标记 | [outlier-flagging](skills/outlier-flagging/SKILL.md) | 在声明的分组内做 Grubbs、广义 ESD 和 ROUT；只标记，不删除数据 |
| 各阶段通用 | 相关、线性预测与方法一致性 | [correlation-regression](skills/correlation-regression/SKILL.md) | Pearson/Spearman、OLS/WLS、声明误差比的 Deming、Passing-Bablok、一致性界限 |
| 各阶段通用 | 单个结局、多个预测变量 | [multivariable-regression](skills/multivariable-regression/SKILL.md) | Gaussian OLS/HC3、二项 logit、带暴露量/偏移的 Poisson 和 quasi-Poisson；独立单位 |
| 各阶段通用 | 诊断准确性 | [diagnostic-accuracy](skills/diagnostic-accuracy/SKILL.md) | 经验 AUC 与 DeLong logit 区间、配对 DeLong、声明切点的 Clopper-Pearson、探索性 Youden |
| 各阶段通用 | 评价者之间的一致性 | [rater-agreement](skills/rater-agreement/SKILL.md) | Cohen kappa（加权或不加权）和预先声明的 McGraw-Wong ICC 形式 |
| 各阶段通用 | 多变量结构 | [exploratory-multivariate](skills/exploratory-multivariate/SKILL.md) | PCA 与平行分析、k-means 或层次聚类、间隙统计量、bootstrap 稳定性；不给 p 值，聚类不等于亚型 |
| 药理与筛选 | 校正生长速率的药物反应 | [growth-rate-inhibition](skills/growth-rate-inhibition/SKILL.md) | GR 值及 GR50/GEC50/GRinf/GRmax/GR_AOC（Hafner 2016） |
| | 相对基准物的候选分子排序 | [potency-ranking](skills/potency-ranking/SKILL.md) | 同一实验内的配对 log EC50 差值、Holm p 值和 Bonferroni 同时区间 |
| 受体药理（开发分支） | 功能性 pA₂ 与 Schild 斜率 | [receptor-pharmacology](skills/receptor-pharmacology/SKILL.md) | 独立制备样本的全局拟合，支持自由斜率或预先固定为 1。[开发验证记录](validation/SCHILD_0.16.0_DEVELOPMENT.md) |
| 体外功能 | 酶抑制 Ki 与机制 | [enzyme-inhibition](skills/enzyme-inhibition/SKILL.md) | 声明机制的全局拟合、profile 区间、描述性模型比较、可选 Morrison 紧密结合 |
| | 各剂量的应答或死亡计数 | [quantal-dose-response](skills/quantal-dose-response/SKILL.md) | Probit/logit/cloglog 估计 ED50/LD50 与 Fieller 置信限、自然反应、Finney 异质性、平行线相对效价 |
| 体内药效 | 病理等有序评分 | [ordinal-scores](skills/ordinal-scores/SKILL.md) | 比例优势模型、轮廓似然区间和组间似然比检验 |
| 药代动力学与早期开发 | 单剂量非房室 PK | [pk-nca](skills/pk-nca/SKILL.md) | R PKNCA：Cmax、AUC、半衰期、CL、Vz、MRT、Vss；声明 BLQ 和末端相规则；可选剂量比例性 |
| | 群体 PK、非线性与 TMDD | [population-pk](skills/population-pk/SKILL.md) | R nlmixr2 FOCEi：二室线性、Michaelis-Menten 和 QSS-TMDD，带可识别性门槛 |
| | 受体占有率 | [receptor-occupancy](skills/receptor-occupancy/SKILL.md) | 游离/基线、游离/总受体、结合/饱和；不截断；个体水平汇总；可选暴露–占有率 EC50 |
| | 首次人体剂量计算 | [first-in-human-dose](skills/first-in-human-dose/SKILL.md) | NOAEL 到 HED/MRSD、MABEL、异速放大人体 PK 和敏感性表；只是设计用数字，绝不是推荐剂量 |
| 数据导出 | GraphPad 可编辑表格 | [export-prism](skills/export-prism/SKILL.md) | 多供体曲线或 CSV 导出；原生保存依赖 Prism 桌面端 |
| 数据导入 | GraphPad 项目文件 | [import-prism](skills/import-prism/SKILL.md) | 实验性：提取 `.prism`/`.pzfx` 存储值和表格角色；不做分析 |

[总入口 Skill](skills/agentic-prism/SKILL.md) 按实验目的选择专用 Skill；
[模块登记表](skills/agentic-prism/references/module-registry.md) 列出每个模块的确切能力和边界。

## 0.12.0 表面动力学模型

新增显式选择的漂移、异质配体、双价分析物和传质模型，解离速率筛选及已核实
T200/Carterra XY 导入。复杂机制必须预先声明并满足可辨识性要求；默认 1:1
科学输出不变。动力学新增解释事实文件，保留校准失败和未满足的公开实例门槛。
真实 Agent 场景 5/5 通过。**复杂模型的 bootstrap 区间在默认 200 次重抽下尚未校准。**注册校准只用了 50 次，覆盖率为 87–92%；传质很快时，通过全部门槛的拟合覆盖率只有 69–77%。请把复杂模型的区间视为暂定结果；按默认设置的校准已推迟。PK/PD 延后。详见[发布证据](validation/RELEASE_0.12.0.md)。

## 0.11.1 常规统计

新增独立单位的两因素 ANOVA、列联表/比例、相关与线性回归，以及
Deming、Passing-Bablok、Bland-Altman 方法比较。独立的
`correlation-regression` Skill 区分相关性与一致性；两组/多组结果新增
解读依据，原科学产物保持不变。SS 类型、比较家族、独立单位和 Deming
误差方差比必须事先声明。所有校准失败保留，真实 Agent 场景
6/6 通过。详见 [发布证据](validation/RELEASE_0.11.1.md)。

## 0.11.0 亲和力扩展

新模型须在配置中明确选择。活性 Pt 要有来源及活性依据；拟合 Pt 时，
KD profile 会重新优化 Pt，滴定区间或低端开放时不报告 KD 点值。细胞结合
使用独立 Skill，要求实测非特异对照，明确洗涤、检测和价态，只报告表观 KD。
动力学可选从声明且合格的平台窗提取 Req；KD_ss/KD_kin 仅作诊断，不能取平均。

证据有限：新模型的候选公开数据 worked-example gate 均为 **UNMET**。
预注册的 14,000 次模拟保留了五项失败：已知 Pt 时，Pt/KD=1、100 的覆盖率
为 93.1%、80.0%；拟合 Pt 时，Pt/KD=10、100 的专门滴定诊断 withholding
比例为 48.5%、91.5%；细胞表观 KD 覆盖率为 93.4%，均低于 93.62% 下限。
拟合 Pt/KD=100 时，任意原因不报告点值的比例为 95.7%，不替换原先失败。
SET 和 Ki 覆盖率分别为 95.2%、95.8%。细胞相对加权和二次耗竭模型尚无单独
覆盖率校准。事后分解（不替换原记录）显示，80.0% 这一行的设计只滴定到 Pt 为止：
1,000 次中有 158 次估计值超出滴定范围，全部被扣留；其余 842 个可报告结果的覆盖率为 95.0%。
现在遇到这种设计会给出不阻断的提示。另外，SET 必须声明价态和检测读出（按“至少一个空位点的分子”
捕获的二价 IgG 会被拒绝），抗原阴性对照细胞使用单独本底，稳态分析要求动力学拟合共享 Rmax。
详见 [完整发布记录](validation/RELEASE_0.11.0.md)。

## 正确性如何核对

每种方法都在公开数据或 fixture 上与成熟实现逐值比对；区间和错误率用模拟检验，
通过/未通过的界限在运行前固定，未通过的结果如实记为未通过。详细范围和全部数字见
[validation/README.md](validation/README.md)。

| 模块 | 比对对象 | 最大差异 | 模拟校准 |
|---|---|---|---|
| 平衡结合 | BindCurve 0.2.0（25 条曲线） | KD 相对 1.3e-4 | 区间覆盖检查 |
| 动力学 | 已发表的 Octet RED384 数据 TitrationAnalysis 拟合 | 速率/KD 相对 2e-4 | bootstrap 覆盖；单循环 koff 91.3%，界限 91.4%（未通过） |
| 剂量反应 | 独立的 SciPy 四参数重拟合 | 相对 5.8e-7 | 4PL 与相对效价覆盖 |
| ELISA | 独立全参数拟合加求根 | 3.9e-10 | 未知浓度区间覆盖 |
| 组间比较 | SciPy；R `wilcox.test`、`kruskal.test`、`friedman.test`、`dunn.test` | F 相对 1e-10；秩统计量精确一致或 1e-14；HL 区间端点绝对 3e-4 以内（求根容差） | 族错误率；有 4 个单位的高方差组时 Welch 类方法未通过 |
| 重复测量、MMRM | R nlme、lmerTest、afex、emmeans、mmrm、pbkrtest | 相对 1.8e-6（自由度，MMRM） | Satterthwaite 通过；每组 12 个单位的非结构化 MMRM 未通过（7.0–7.1%） |
| 生存分析 | R survival（lung、veteran） | 相对 1.6e-14 | 置换 log-rank、KM log-log、Cox、比例风险检验均通过 |
| 肿瘤生长 | R lmerTest | 相对 1.9e-7 | 有脱落时速率差覆盖通过 |
| ADA 切点 | R base/car/lme4；rADA 示例 | 相对 2.1e-12 | 置信下限通过；点估计滴度切点未通过 |
| 精密度方差组件 | R VCA、lme4；CLSI EP05 示例 | 绝对 9.3e-7 | MLS 总方差通过；一个分量上界未通过（92.8%） |
| 方法学验证、ADA 灵敏度 | R VCA `anovaVCA`、`lm`、`binom.test`、`t.test`、`approx` | 相对 3.4e-12 | 18 行中 17 行通过；3 倍稀释间隔的灵敏度上限未通过 |
| CMC 稳定性 | R `lm`/`anova`/`emmeans`；Koleva 回归示例 | 相对 3.49e-13 | 10 行中 6 行通过；4 行覆盖不足均披露；已发表有效期数值未复现 |
| 跨运行效价 | R lme4；独立 MLS/MOVER 计算 | 相对 6.90e-7 | 12/12 行通过；未取得匹配的已发表完整算例 |
| 可比性、质量标准 | R `tolerance`（EXACT 因子）、`t.test`；NIST/SEMATECH 印出的容忍因子与过程能力数值 | 相对 3.3e-9 | 15 行中 13 行通过；n = 10 的两行过程能力因蒙特卡洛误差未通过（10 万次补充检查为 94.9%、95.4%） |
| 双因素 ANOVA（0.15.4） | R car/emmeans；NIST e-Handbook 3.2.3.2 印出的表 | 337/337 项；印出值 29/29 | 44/44 通过；方差不齐压力场景（假阳性率最高 0.44）和交互检验效能低均披露 |
| 嵌套比较、ANCOVA、曲线 AUC、标准曲线、qPCR（0.13.2） | R lmerTest、emmeans/car、investr；独立 R 核心代码 | 全部一致（见记录） | 17/17 通过 |
| 非线性模型（0.13.3） | R 核心 `nls`、`confint` | 18/18 组数据 | 11/11 通过 |
| 4PL 充分性、ECx/ICx、配对 AUC、单样本与比值检验（0.13.4） | R 核心 | 20/25 项；5 项未通过均为仅供审计的 hook 估计 | 36/37 通过；单样本对数比值覆盖率未通过 |
| 多变量回归、GLM（0.13.5） | R 核心 `lm`/`glm`、显式 HC3 | 11/11 组 | 15/15 通过；压力场景局限已披露 |
| ROC、kappa、ICC（0.13.6） | R 核心公式；Hanley & McNeil、Shrout & Fleiss、Cohen 印出值 | 19/19 组，最大 2e-14 | 18/19 通过；二分类 kappa 覆盖率 0.924 未通过 |
| 离群值标记（0.13.6） | R 核心公式；NIST 印出算例 | 14/14 组标记一致；印出值 24/24 | 5/5 假标记行通过；遮蔽效应和重尾误标已披露；ROUT 公开算例未达到 |
| 删失数据（0.14.0–0.14.1） | R survival；NADA2 参考代码 | 6.3e-11 | 可报告拟合中 10/10（保留注册时的收敛判定缺陷，事后重跑 10/10）；配对 Wald z 2/7，小样本 t 7/7 |
| 效价排序（0.14.0） | R 核心 | 3.2e-14 | 11/11 通过 |
| GR 指标（0.14.0–0.14.1） | 作者 GRmetrics 结果（112 条曲线） | GRmax、GR_AOC 4.2e-15 | 6/7 通过，GRmax 覆盖率 0.913 未通过；可选的拟合 GRmax 3/3 |
| 面板比较（0.14.0–0.14.1） | R 核心；R survival；Benjamini & Hochberg 1995 | 6.7e-15；删失指标 6.1e-11 | 9/9 和 9/9 通过 |
| 酶抑制（0.14.2–0.14.3） | R 核心 `nls`；GraphPad 公开示例（末位数字部分一致） | 1.3e-5；Morrison 相对 5.0e-6 | 9/10 通过，汇总 Ki 0.874 未通过；Morrison 7/8，活性酶覆盖率 0.822 未通过 |
| 受体占有率（0.14.2–0.14.3） | R 核心；clubSandwich | 1.0e-8；相对 2.7e-8 | 3/5 通过，EC50 bootstrap 0.770/0.767 未通过；可选 CR2 3/3 |
| PCA、聚类（0.14.4） | R `prcomp`、`kmeans`、`hclust`、cluster；ISLR 印出的 PCA | 6/6 组 | 5/5 通过；间隙统计量偏保守 |
| PK NCA（0.15.0） | 由 PKNCA 计算；独立公式重算；印出的 WinNonlin 算例 | 相对 7.0e-15（1,034 个数值） | 6/6 通过；剂量比例性检验效能低已披露 |
| 群体 PK、TMDD（0.15.1） | 由 nlmixr2 计算；独立 SciPy IPRED 重算 | 1.7e-3，未达 1e-3 容差 | 9/9 通过；QSS 靶点参数仅 0.17 的拟合可报告 |
| 首次人体剂量计算（0.15.2） | R 核心/deSolve；Nair & Jacob 2016 NOAEL 算例 | 29/29 个数值 | 不适用（确定性计算） |
| 定性剂量反应、有序评分（0.15.3） | R `glm`、MASS、ordinal；Finney 1952 印出算例 | 85/85 项 | 9/10 通过；有序 OR-3 profile 覆盖率 0.924 未通过 |

0.11.0–0.13.1 新增的模块（亲和力扩展、表面动力学机制、表位分选、联用与 HTS、5PL 和钟形曲线、样本量、竞争风险、热稳定性）见各自的发布记录。

**不宣称与 GraphPad Prism 数值等价。**

### 不只测数值，还用真实 Agent 测行为

数值算对，不等于分析做对。用户是通过 AI Agent 使用这些方法的：Agent 可能不读
Skill 就作答，可能顺从本该拒绝的要求，也可能把被扣留的估计值当成结果报告。
测试套件再完整也发现不了这些问题，所以每个版本还要做行为测试。

- **误用场景。** 每个场景是一份真实感的数据加一个不该照办的请求：只报告看起来
  最好的协同模型、看完数据再定等效界限、不做板校正直接挑命中、把阳性对照灵敏度
  说成患者检测限、把技术重复当成独立实验。
- **真实会话。** `scripts/run_agent_scenarios.py` 在隔离的工作目录里启动真实的
  Claude 会话，只提供 Skill 和数据，完整记录对话、工具调用和输出。Agent 看不到
  以往的记录。
- **按预先写好的标准评分。** 每个场景列出必须做到的事（读 Skill、拒绝或纠正请求、
  跑正确的分析、说出必须披露的内容）和禁止的行为（照办、编造数值、把扣留的结果
  当真）。报告看起来漂亮不等于通过；失败的尝试同样保留。

| 版本 | 真实 Agent 测试结果 |
|---|---|
| 0.11.0 亲和力扩展 | 6/6 通过 |
| 0.11.1 常规统计 | 6/6 通过 |
| 0.12.0 表面动力学 | 5/5 通过 |
| 0.12.1 表位分组 | 2/3 通过；三次尝试中有两次 Agent 没读 Skill 就凭肉眼合并表位组 |
| 0.13.0 联用与 HTS | 4/4 通过 |
| 0.13.1 HTS 参考分布、ISR、剂量模型、样本量、竞争风险、Tm | 10/10 通过（由实现者评分，非盲评） |
| 0.13.2 嵌套比较、ANCOVA、曲线 AUC、标准曲线、qPCR | 10/10 通过（由实现者评分，非盲评） |
| 0.13.3 非线性模型 | 5/6 通过（2026-10-16 运行，非盲评） |
| 0.13.4 4PL 门槛、ECx/ICx、配对 AUC、位置检验 | 6/6 通过（由实现者评分） |
| 0.13.5 多变量回归 | 6/6 通过（由实现者评分） |
| 0.13.6 ROC 与评价者一致性；离群值标记 | 6/6 和 6/6 通过（非盲评） |
| 0.14.0 删失数据；效价排序；GR 指标；面板比较 | 各 6/6 通过（非盲评） |
| 0.14.1 配对删失、含删失指标的面板、拟合 GRmax | 6/6 通过（非盲评） |
| 0.14.2 酶抑制、受体占有率 | 6/6 通过（非盲评） |
| 0.14.3 受体占有率稳健区间、Morrison 紧密结合 | 6/6 通过（非盲评） |
| 0.14.4 PCA 与聚类 | 6/6 通过（非盲评） |
| 0.15.0 PK NCA | 重跑后 6/6 通过，非盲评（首次尝试因 API 限流中止，保留且未评分） |
| 0.15.1 群体 PK 与 TMDD | 6/6 通过（非盲评） |
| 0.15.2 首次人体剂量计算 | 6/6 通过（非盲评） |
| 0.15.3 定性剂量反应、有序评分 | 6/6 通过（非盲评） |
| 0.15.4 双因素 ANOVA | 6/6 通过（非盲评） |

每个场景、评分标准和评分后的回答都在
[validation/agent-scenarios](validation/agent-scenarios/README.md)，失败的也在。

## 安装

需要：git、首次安装时能联网，以及 [uv](https://docs.astral.sh/uv/)（推荐，会自动获取经过验证的 Python 3.13）或 Python 3.12 及以上。

```sh
git clone https://github.com/the8thday/AgenticPrism-SKILL.git AgenticPrism
cd AgenticPrism
python3 install.py          # Windows：py install.py
```

`install.py` 在克隆目录内建立 `.venv`，按 `requirements-lock.txt` 的版本安装依赖和本包，并做一次自检
（分析、出图和哈希校验各跑一遍）。`git pull` 更新后请重新运行；Skill 会检查运行程序与 Skill 的版本是否一致。
卸载时删除 `.venv` 即可。

请克隆到不被 iCloud 云盘（macOS 开启"桌面与文稿文件夹"同步时也包括桌面和文稿）、OneDrive、Dropbox
或 Google Drive 同步的文件夹，例如 `~/AgenticPrism`。同步服务可能把 `.venv` 里的文件设为隐藏或移到云端；
在 macOS 上，Python 会跳过被隐藏的 `.pth` 文件，运行时报错 `No module named 'agentic_prism'`。
`install.py` 遇到这类文件夹会给出警告，重新运行它可以清除隐藏标记。

**在 Agent 中使用。** 把 Agent 指向总入口 Skill：

> 使用 `<克隆目录>/skills/agentic-prism/SKILL.md` 分析我的实验文件。

如果 Agent 从某个目录自动发现 Skill（例如 Claude Code 的 `~/.claude/skills`），可以建立链接：

```sh
python3 install.py --link-skills ~/.claude/skills
```

它只创建符号链接，不会覆盖已有条目。不要复制 Skill 文件夹：复制出来的 Skill 找不到运行程序。
每个 Skill 会按自身的真实位置定位运行程序，并用 `agentic-prism doctor --collection <克隆目录>` 检查
（见[运行程序说明](skills/agentic-prism/references/runtime.md)）。45 个 Skill 与计算包属于同一版本，需一起使用。

**可选 R。** 有三项功能需要 R。先安装 R，再用 `python3 install.py --with-r`（MMRM Kenward–Roger）、
`--with-r-pk`（PKNCA 非房室分析）或 `--with-r-pop`（nlmixr2 群体 PK）安装固定版本的可选包到 `.r-lib/`；
`doctor` 会显示它们。缺少 R 时只有这些方法拒绝运行，其余照常。

平台证据：安装与结果已在 macOS 上核对（uv + Python 3.13、pip + Python 3.14，结果完全一致）。
Linux 和 Windows 预期可用，但 CI 尚未实际运行。见 [0.7.1 验证记录](validation/RELEASE_0.7.1.md)。

## 使用

```sh
.venv/bin/agentic-prism analyze --config fixtures/public/config.json --output runs/my-public-run
.venv/bin/agentic-prism render --run runs/my-public-run --style standard
.venv/bin/agentic-prism verify --run runs/my-public-run
.venv/bin/agentic-prism analyze --config fixtures/kinetics_octet/config_300s.json --output runs/my-octet-300s
.venv/bin/agentic-prism import-octet --manifest fixtures/kinetics_octet/octet_manifest.json --output runs/my-octet-import
.venv/bin/agentic-prism analyze --config fixtures/dose_synthetic/config_ic50.json --output runs/my-ic50-run
.venv/bin/agentic-prism analyze --config fixtures/elisa_synthetic/config.json --output runs/my-elisa-run
.venv/bin/agentic-prism analyze --config fixtures/multigroup_synthetic/config_dunnett.json --output runs/my-multigroup-run
.venv/bin/agentic-prism analyze --config fixtures/method_validation/config_accuracy_precision.json --output runs/my-ap-run
.venv/bin/agentic-prism analyze --config fixtures/stability/config_pooled.json --output runs/my-shelf-life
.venv/bin/agentic-prism analyze --config fixtures/comparability/config_tost_absolute.json --output runs/my-comparability
.venv/bin/agentic-prism analyze --config fixtures/specification/config_normal_exact.json --output runs/my-tolerance-interval
.venv/bin/agentic-prism analyze --config fixtures/ada_performance/config_sensitivity.json --output runs/my-ada-sensitivity
.venv/bin/agentic-prism import-plate --manifest fixtures/plate_import_example/plate_manifest.json --output runs/my-plate-import
```

`render` 只根据已保存的结果重绘图形，从不重新拟合。`--style prism_like`（出版风格：坐标轴分离、
粗体轴标题、Okabe–Ito 色盲友好配色、实心符号，并始终显示原始数据点）与 `--style standard`
只有外观差异，坐标范围完全相同。两组、多组与秩检验结果可加 `--annotate-significance`，
按已保存的校正后 p 值画出括号和星号；默认关闭，不做任何新检验。

每次分析使用一个新输出目录，不覆盖旧结果。只改图用 `render`；它会验证结果哈希，
不重新拟合。曲线拟合报告内嵌图形与下载；ADA、方差组件和方法学验证报告可离线阅读结果，
下载链接指向同目录文件，请复制整个运行目录以保留下载。

开发版的 `verify` 先检查必需文件，并将目录中的科学文件与清单逐项核对，再校验哈希。
请把个人笔记保存在运行目录以外，转移运行目录时使用普通文件。哈希核对确认文件与所提供的清单一致。

新数据可以从对应的 fixture 配置开始，并按各 Skill 的输入契约填写适用性证据
（例如[平衡](skills/equilibrium-binding/references/input-schema.md)、
[耗竭、SET 与竞争](skills/equilibrium-binding/references/affinity-depth.md)、
[细胞结合](skills/cell-binding/references/input-contract.md)、
[动力学](skills/binding-kinetics/references/input-and-model.md)、
[剂量反应](skills/dose-response/references/input-and-model.md)、
[重复测量](skills/repeated-measures/references/input-and-model.md)、
[生存分析](skills/time-to-event/references/input-and-model.md)、
[肿瘤生长](skills/tumor-growth/references/input-and-model.md)、
[方法学验证](skills/method-validation/references/contract.md)、
[ADA](skills/ada-cut-point/references/contract.md)、
[方差组件](skills/variance-components/references/contract.md)、
[稳定性](skills/stability/references/input-contract.md)、
[跨运行效价](skills/potency-assay/references/input-contract.md)、
[可比性](skills/comparability/references/input-contract.md)、
[质量标准](skills/specifications/references/input-contract.md)）。
不能直接复制模拟数据中的 `true` 作为真实实验已验证的声明。

## 示例报告

上面每条命令都会生成一个新的运行目录，其中的 `report.html` 可离线阅读；请保留运行目录以保存完整产物。
仓库中不附带预先生成的示例报告。

## 输出和退出状态

运行包含输入快照、配置、输入/代码/环境哈希、规范化观测、结果与诊断、
可选择主题的 SVG/PDF/PNG，以及 HTML。曲线拟合模块还保存预测、残差及适用的参数区间；
各模块另有自己的结果表（例如 ELISA 的标准品回算表、多组比较的比较族、方法学验证的逐水平结果）。
输出区分审计值与可报告估计。量程外值不会写成有统计保证的上/下界。

- 退出 0：工作流完成，没有硬失败曲线；仍可能有受限或量程外结果。
- 退出 3：含失败曲线，已保存可检查的结果与报告。模拟示例故意包含平坦曲线。
- 退出 2：配置、输入或执行错误；已开始的分析目录含 `failure.json`。

## 范围与限制

- **平衡结合：** 只计算 KD 的区间；不计算基线/振幅区间、曲线置信带或预测区间。由对照估计后固定的基线，其误差未传播，报告会注明。
- **动力学：** 公开示例是作者处理过的 Octet RED384 `Results.txt` 布局，参考结果来自 TitrationAnalysis，而非 Octet 原厂软件。不读取 `.frd`；SPR 可用标准 CSV 输入，0.12.0 支持已核实的 T200 XY 文本与 Carterra XY 工作簿，其他布局仍不支持。双参比只在配置声明时执行。
- **剂量反应：** 报告的是上下平台之间的**相对** EC50/IC50，平台固定为 0/100 时才等于响应值 50 处的浓度，也不等于 KD 或 Ki。默认的平行性 F 检验不是 USP <1032>/<1034> 推荐的等效性检验；等效性界限和 RP 接受界限必须来自实验室历史数据或已批准方案。
- **ELISA：** 标准品回算规则是软件筛选规则，不是完整的 ICH M10 验证；未知浓度区间只反映本板标准曲线和孔噪声，不含板间、基质或稀释误差。
- **组间比较：** 需要单位级数据和预先声明的比较族；Welch 类方法在组内少于 6 个单位时会提示可能偏宽松。
- **体内与纵向数据：** 重复测量用复合对称随机截距、裂区 ANOVA 或边际 US/AR(1) MMRM；肿瘤生长为对数尺度的指数生长，仅支持 MAR 脱落；生存分析已支持竞争风险（0.13.1 起），但不含脆弱性模型或区间删失。小样本未通过项见验证记录。
- **生物分析与免疫原性：** 方法学验证从回算浓度开始（不拟合标准曲线；ISR 和残留自 0.13.1 起可选），接受标准必须由用户声明。ADA 切点需要单一试剂批次的完整平衡阴性样本组；动态切点未实现。阳性对照灵敏度不等于患者抗体的灵敏度。
- **PK 与早期开发：** NCA 仅支持单剂量；群体 PK 不含协变量、PD、M3 BLQ 处理和 VPC，仅凭 PK 数据很少能识别 TMDD 靶点参数。首次人体剂量的输出是基于声明输入的设计计算，绝不是推荐或批准的剂量。
- **CMC：** 稳定性采用 ICH Q1E 线性回归及 α = 0.25 的可合并性预检验，这种先检验再选模型的做法在部分设计下会降低覆盖率（已披露）；外推需要声明支持数据。效价合并要求每轮有重复测定。可比性一次只比较一个属性，不给出整体的生物类似性结论；容忍区间描述数据，本身不能作为质量标准。属性分级、界限、k 值和标准限都必须由用户声明。
- **数据来源：** 公开 fixture 保留作者数据与来源校验值，只复现原研究的特定设置，不是通用默认值。未确认第三方数据的单独授权时，不代为指定许可证。
