# SingleCell Publication Workflow v0.1.0-alpha

## 样本范围与配对分析更新（未单独发版）

按预设方案在 `input` 下填写 `include_sample_ids: ["001", "002"]`，用引号保留前导零。不填或填 `[]` 表示全量。以合并元数据后的样本编号精确匹配，核对 `00_input_audit/cohort_selection_audit.csv`。改变名单、配对或比较设计后应新建运行，避免旧结果混入。

明确填写 `metadata.paired`。配对分析只使用各细胞类型过滤后完整的一对一配对。落单样本不补位，同一受试者同条件的多份文库先审查能否合并。非配对分析也要核对重复受试者。若没有受试者信息，必须另有依据说明各样本相互独立。组成分析以该样本全部保留细胞为分母。样本中未观察到某类细胞，比例记为 0%。伪批量细胞数下限只用于差异分析，所以两种分析的有效配对数可能不同。推断分析另查 `06_composition/composition_sample_audit.csv`、`07_differential_expression/de_sample_audit.csv` 和对应状态表。重复数不足只做描述。


这是一个面向医学与生命科学研究者的、配置驱动、样本感知、可审计的单细胞分析工作流。

项目仓库：[Potato-AI0815/singlecell-publication-workflow](https://github.com/Potato-AI0815/singlecell-publication-workflow)  
维护者：**Potato-AI**  
安全问题请通过邮箱联系：939191004@qq.com

## 作为 AI Skill 安装

**Skill 名称：** `single-cell-publication-workflow`

> 仓库名 ≠ Skill 名。Skill ID 是 `single-cell-publication-workflow`，仓库是 `Potato-AI0815/singlecell-publication-workflow`。

**安装：**

```bash
npx skills add Potato-AI0815/singlecell-publication-workflow \
  --skill single-cell-publication-workflow
```

Public GitHub installation: verified.

它的价值不是重新发明 Seurat、CellChat、CopyKAT、GeneNMF 或 hdWGCNA，而是把这些方法组织成一套受控执行系统：

```text
输入适配
→ 实验设计核对
→ QC/标准化/整合/聚类/初步注释
→ 样本级统计门控
→ 满足条件才运行高级模块
→ 独立投稿图与 Source Data
→ Methods、日志、manifest 和 Final QA
```

## Alpha 已验证范围

- GSE160763：小鼠脑皮层 8 个样本、40,666 个原始细胞；核心 SCT/RPCA 流程通过，QC 后 38,215 个细胞，18 个独立图，n=2 差异分析正确返回 `NOT_EVALUABLE`。
- GSE132465 六对 CRC 子集：基础肿瘤注释、配对 pseudobulk、CopyKAT、CellChat、GeneNMF 均完成真实运行验证。
- hdWGCNA：完成 metacell、soft power 与 TOM，模块检测阶段被人工停止，因此仅算部分验证。
- 轨迹、空间、药物敏感性和虚拟敲除：已有执行适配器，但尚未完成专用公共数据验证。


> **受限可选后端：** 默认依赖安装不会自动安装或再分发 CopyKAT 与 scTenifoldKnk。启用前必须审查其上游许可证与使用条件；CopyKAT 的修复安装只能通过用户显式传入 `-RepairCopykat` 触发。

## 一键运行

```powershell
run_one_click.cmd `
  -Config "C:\path\to\config.yml" `
  -Mode fast `
  -RscriptPath "D:\Ruanjian\R-4.5.3\bin\x64\Rscript.exe"
```

运行成功必须同时满足：

- R 退出码为 0；
- `14_qa/FINAL_STATUS.txt` 为 `PASS` 或 `PASS_WITH_WARNINGS`。

## 核心功能

- 10x、H5、Seurat RDS、SCE 和可选 H5AD 输入；
- 多样本 metadata 合并；
- 按样本 QC、可选 scDblFinder；
- LogNormalize 或 SCTransform v2；
- Seurat v5 RPCA、聚类和 UMAP；
- marker program＋竞争谱系＋可选 SingleR 的初步注释；
- cluster marker、样本级组成；
- `sample × cell type` pseudobulk edgeR；
- fgsea 富集；
- CNA、CellChat、轨迹、NMF、hdWGCNA、空间、药敏和虚拟敲除适配器；
- 每张图独立输出 PDF/SVG/TIFF/PNG、参数、Source Data 和视觉 QA；
- 完整 Methods、图注、软件版本、日志和 Final QA。

## 最重要的差异

这个工具不追求“无论如何都出结果”。数据前提不足时，模块应返回：

```text
NOT_EVALUABLE
```

它不会把细胞当作独立样本，也不会为了得到 P 值而降低预设重复数门槛。

## 当前边界

- 自动注释必须人工复核；
- 高级模型结果默认属于探索性证据；
- CNA 不是 DNA 证据；
- CellChat 不是因果或真实物理通讯；
- 药物分数不能用于临床用药；
- 虚拟敲除不能代替真实实验；
- 本版本仍是实验性 Alpha，不是经过所有平台与组织验证的生产级软件。

详细范围见 [VALIDATION_MATRIX.md](VALIDATION_MATRIX.md) 和 [KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md)。
