# B-4 / B-6 数据源可达性与下载记录（更新于 2026-12-06）

## 一、可达性探测结果（本轮复测）

| 数据源 | 用途 | 端点 | 状态 | 说明 |
|---|---|---|---|---|
| ChEMBL API（EBI） | B-4 靶点-药物机制核对 | `/target.json?target_components__accession=<UniProt>`；`/mechanism.json?target_chembl_id=` | ✅ 可达 | 6 靶点 ChEMBL ID 全部命中；关联药物机制 32 条落盘 |
| ChEMBL molecule 检索 | B-4 药物侧 molecule ID | `/molecule.json?` 名称/同义词/结构/InChIKey 过滤 | ✅ 可用（InChIKey 途径） | 名称/同义词检索 500；`name__iexact` 不生效；SMILES canonical 精确匹配受标准化写法差异影响；**`molecule_structures__standard_inchi_key` 按 PubChem InChIKey 检索唯一命中，详情页二次核对 InChIKey/pref_name**；按 ID 直取可用 |
| openFDA drug/event（FAERS） | B-6 严重不良反应计数 | `/drug/event.json?search=...` | ✅ 已恢复 | 此前 404，本轮复测 200；可按药物取 total/serious/death 计数（空格 AND、值不加引号） |
| openFDA drug/label | B-6 说明书级安全标注 | `/drug/label.json?search=openfda.generic_name=` | ✅ 可达 | 6 上市药命中；在研/天然产物无 label |
| ADMET-AI 公开 REST | B-6 定量 ADMET 预测 | `https://admet-ai.serve.scilifelab.se/predict` | ✅ 可达 | Chemprop-RDKit，TDC 41 终点；批量 POST 正常，无需本地 torch/权重 |
| PubChem PUG-REST | 药物 SMILES/名称回填 | `/rest/pug/compound/name/` | ✅ 可达 | 10 药 SMILES 已回填 |
| PubChem DrugBank xref | B-4 DrugBank ID | `/xrefs/DrugBank/JSON` | ❌ 400 | 不开放 DrugBank 交叉映射；RegistryID 未标来源库，无法识别 DB 编号 |
| DGIdb v4 | B-4 药物-基因互作 | `/api/v4/interactions` | ❌ 前端 HTML | 接口下线，返回页面非 JSON |
| Open Targets GraphQL | B-4 靶点-疾病-药物关联 | `/api/v4/graphql` | ❌ 415/400 | 端点不可用 |
| ADMETlab 3 | B-6 在线 ADMET 预测 | `admetlab3.scbdd.com` | ⚠️ 仅主页可达 | 预测接口需浏览器会话/鉴权，脚本不可直连；本轮未采用 |
| DrugBank 站内搜索 | B-4 DrugBank ID 在线核对 | `https://go.drugbank.com/search?q=<name>` | ✅ 会话内可达 | Best match 详情页 URL 含 DB 编号；9/10 药命中，brusatol 未收录；非批量 API，逐条核对 |

## 二、本轮落盘产物

| 文件 | 内容 | 来源 |
|---|---|---|
| `chembl_targets_check.csv` | 6 靶点 UniProt→ChEMBL ID/名称/类型核对表 | ChEMBL API |
| `chembl_target_mechanism.csv` | 靶点关联药物机制 32 条（molecule_chembl_id、action_type、MoA） | ChEMBL API |
| `fda_label_safety.csv` | 10 药说明书级安全标注（黑框警告/禁忌症/警告/不良反应/品牌） | openFDA drug/label |
| `faers_event_safety.csv` | 10 药 FAERS 总事件/严重/死亡计数与严重率 | openFDA drug/event |
| `admetai_predictions.csv` | 10 药 27 项 ADMET 模型终点（毒性/ADME/物化与结构警示） | ADMET-AI 服务 |
| `admet_safety_summary.csv` | 10 药安全汇总：risk_core、safety_score、风险标签、FAERS 计数与状态 | ADMET-AI + FAERS 合并 |

## 三、已闭环 / 仍存在的缺口

### 已闭环
- **FAERS 严重不良反应计数**：6 个上市药已取 total/serious/death；4 个在研/天然产物（brusatol、telaglenastat、sapanisertib、dicoumarol）无公开报告，置空标注。
- **定量 ADMET 预测**：hERG 心脏毒性、DILI 肝损伤、Ames 致突变、致癌、P-gp 底物、BBB 穿透、生物利用度、CYP 抑制/底物、半衰期/VDss/蛋白结合/溶解度、QED 与结构警示均已预测（`admetai_predictions.csv`）。
- **安全代理分**：`risk_core=mean(hERG,DILI,AMES,carcinogen)`，`safety_score=1-risk_core`，风险标签为概率 >0.5 的终点；口径透明可调，已写入溯源与方法学。
- **药物侧 molecule ChEMBL ID**：04d 经 RDKit 标准化 SMILES → ChEMBL `canonical_smiles` 结构精确匹配命中 7/10；剩余 3 药（metformin/canagliflozin/atorvastatin）结构匹配受标准化写法差异限制，改由 04e 经 PubChem InChIKey → ChEMBL `standard_inchi_key` 检索命中并二次核对详情页；**最终 10/10 药物 `molecule_chembl_id` 非空**（含匹配数 `chembl_match_count`）。
- **适应症证据分级**：openFDA `indications_and_usage` + ClinicalTrials.gov v2 试验分期，综合分级 `approved`(6) / `clinical_trial`(2) / `preclinical`(2)；试验明细落 `clinical_trials_evidence.csv`。
- **DrugBank ID（在线逐条核对）**：经 go.drugbank.com 站内搜索，按 Best match 药物详情页链接 URL 提取 DB 编号，**9/10 药命中回填** `drug_targets.drugbank_id`；仅 brusatol（天然产物）DrugBank 未收录，留空标注。检索日期 2026-12-06；未下载全库，按通用名逐条核对。

### 仍存在的缺口（外部源限制，非代码缺陷）
1. **brusatol 无 DrugBank 条目**：该苦木素类天然产物在 DrugBank 未建条目，无法分配 DB ID；以 ChEMBL ID（CHEMBL1702665）+ PubChem CID 作为替代标识。其余 9 药 DB ID 已回填。
2. ~~3 药 ChEMBL 结构未命中~~ **已闭环（2026-12-06）**：metformin CHEMBL1431、canagliflozin CHEMBL2048484、atorvastatin CHEMBL1487，经 InChIKey 途径唯一命中并核对详情页（均 max_phase 4）。
3. **模型概率的解读边界**：ADMET-AI 分类终点为阳性概率（非标签），无适用域校正；DILI 等模型在小分子上概率整体偏高，需结合临床/文献证据，不能直接作为毒性定论。

## 四、后续补接路径

- **DrugBank 全量表（可选）**：当前仅需 10 药 ID，已在线逐条核对完成；若后续批量课题需要全库映射，可在 DrugBank 官网注册学术/机构账号下载映射 CSV 本地关联（学术非商业免费；注意官网 Academic 下载曾临时暂停，商业数据下载需经 sales 开通）。
- **药靶-疾病复核**：待 DGIdb/Open Targets 上线后，按 gene symbol / SMILES 复核 approved/investigational drug 与作用类型。
- **安全性深化**：如需实验级毒性预测，可补本地 DeepChem 模型或接入 ADMETlab 批量接口；FAERS 报告量受上市时长/暴露量影响，仅作背景证据，不作毒性强弱排名。

