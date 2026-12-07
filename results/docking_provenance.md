# S5 分子对接溯源与结果说明（云主机验证环境）

## 1. 执行环境
- 系统：Ubuntu 22.04（Linux x86_64）；Python 3.12
- 对接引擎：AutoDock Vina 1.2.7（forlilab/AutoDock-Vina release v1.2.7，裸二进制 `vina`）
- 配体/受体准备：RDKit 2026.9.3、meeko 0.8.0、gemmi 0.7.5（纯 Python，免 ADFR/Open Babel）
- 检索日期：2026-12-06；结构来源 RCSB PDB（https://files.rcsb.org/download/<PDB>.pdb）

## 2. 受体结构选型（按共晶配体 + 低分辨率优先）

| 靶点 | 选用 PDB | 方法 | 分辨率(Å) | 共晶配体 | 口袋中心(Å) | 盒子(Å) | 说明 |
|---|---|---|---|---|---|---|---|
| GLS | 4O7D | X-ray | 2.30 | ONL（抑制剂） | (18.91, -6.79, 64.08) | 22³ | 肾小球型谷氨酰胺酶 |
| NQO1 | 8OK0 | X-ray | 1.60 | PMS | (-12.50, -7.21, 45.76) | 22³ | 四聚体，仅取 A 链口袋 |
| AKT1 | 3CQW | X-ray | 2.00 | CQW（抑制剂） | (5.99, 3.01, 17.34) | 24³ | 激酶 ATP 口袋 |
| MTOR | 4DRI | X-ray | 1.45 | RAP（雷帕霉素） | (35.51, 49.95, 36.03) | 26³ | mTOR 催化结构域 |

> 选型备选见 `receptor_candidates.csv`（6 靶点全部实验结构命中：NFE2L2 23、GLS 51、NQO1 31、AKT1 56、MTOR 79、PRKAA1 12）。

## 3. 对接结果（最佳构象结合能，kcal/mol）

| 药物 | 靶点 | 受体 | 结合能 | 备注 |
|---|---|---|---|---|
| telaglenastat (CB-839) | GLS | 4O7D | -7.971 | 谷氨酰胺酶抑制剂 |
| dicoumarol | NQO1 | 8OK0 | -7.548 | NQO1 工具抑制剂 |
| canagliflozin | AKT1 | 3CQW | -9.909 | 结合能最强（激酶口袋） |
| sapanisertib (MLN0128) | MTOR | 4DRI | -8.871 | mTOR 抑制剂 |

每个对接产物（`out/*_dock.pdbqt`）含 9 个构象，首行为最优结合能；Vina RESULT 行附结合自由能、离位距离、构象 RMSD。

## 4. 未纳入对接的靶点与原因
| 靶点 | 候选药物 | 原因 |
|---|---|---|
| NFE2L2 (NRF2) | brusatol | RCSB 仅有 KEAP1 结合的 ETGE/Neh2 肽段结构（2FLU/2LZ1 等），无全长蛋白药物口袋型晶体；对接需改用 AlphaFold 模型或已知 NRF2-KEAP1 界面，结果解释需谨慎。 |
| PRKAA1 (AMPKα1) | metformin | 12 个结构均为 AMPK 复合物/无共晶配体；metformin 为 AMPK 激活剂（非直接结合催化口袋），机制上不适合标准口袋对接。 |
| MTOR | metformin | metformin 经 AMPK 间接抑制 mTOR，非直接结合，未做直接对接。 |

## 5. 方法学局限（必读）
1. **受体电荷/质子化**：meeko 按 AD4 原子类型与 Gasteiger 类参数化；未做 pH 依赖质子化、未补结构水；正式发表前建议用 ADFR `prepare_receptor` 或 Protoss 复核质子化与原子类型。
2. **口袋定义**：中心取自共晶配体质心，盒子为经验尺寸；未做结合口袋残基几何复核。共晶配体与待对接药物骨架差异较大时，口袋可能偏移。
3. **结合能定性用途**：Vina 打分仅用于跨候选粗筛/排序，**不能等价于实验 IC50/亲和力**；同一靶点内可比较，跨靶点比较需谨慎。
4. **结构完整性**：清洗阶段剔除了侧链截端/磷酸化（TPO）等模板不识别残基；受体为刚性对接，未考虑受体柔性。
5. **配体构象**：RDKit 单构象 MMFF 优化后对接，未做多构象枚举。

## 6. 复现步骤
```bash
pip install rdkit meeko gemmi
# 下载 Vina v1.2.7 对应平台二进制到当前目录
python3 run_docking.py
# 结果：docking_summary.csv；构象：out/*_dock.pdbqt
```

## 7. 待办
- 受体质子化/原子类型用 ADFR 复核；补结构水与关键残基几何检查。
- NFE2L2、PRKAA1 若纳入，需先准备 AlphaFold 模型并界定界面/别构口袋。
- 对接排名与 S4 优先级、ADMET 分级合并，形成 S5 综合短名单。
