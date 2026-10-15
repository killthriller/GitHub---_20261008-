# CAFI analysis code

跨队列衰弱指数、死亡预测、轨迹与生存分析的 R/Python 运行代码。

本包对应当前论文分析版本，供作者自行上传 GitHub。它包含数据清洗、基线分析、纵向模型、轨迹、死亡预测、SHAP、敏感性分析、KM/Cox 和 ELSA 验证；不包含独立组图拼接、投稿排版或字体调整代码。

## 运行前准备

1. 安装 R 及 `environment/R_packages.txt` 中的依赖；记录版本见 `environment/recorded_R_versions.json`。CatBoost 和 LightGBM 需按平台安装。
2. Python 依赖见 `environment/python_requirements.txt`。版本证据见 `environment/recorded_python_versions.json`；这不是完整锁定环境。
3. 自行取得授权队列数据，放在与代码目录分离、互不嵌套的数据目录。文件名及路径见 [完整运行说明](REPRODUCIBILITY.md)。
4. 设置 `CAFI_BMI_QC_FILE`，指向另行授权的44条记录级 BMI 质量控制清单；本包不分发该清单，不提供跳过或空文件替代。

## 配置和执行

以下示例适用于 macOS/Linux；请替换示例路径。`.env.example` 仅为配置说明，脚本不会自动读取它。

```sh
cd /path/to/CAFI_analysis
export CAFI_REVISION_ROOT="$PWD"
export CAFI_ORIGINAL_ROOT="/path/to/licensed_cohort_data"
export CAFI_BMI_QC_FILE="/path/to/authorised/BMI_confirmed_errors.csv"
export RETICULATE_PYTHON="/path/to/python_with_sklearn"
export CAFI_ARTIFACT_PYTHON="/path/to/python_with_docx"
export CAFI_PLOT_PYTHON="/path/to/python_with_matplotlib"

python3 run_review.py --list-stages
python3 run_review.py --stages data --check
python3 run_review.py --stages data
python3 run_review.py --stages baseline,longitudinal,trajectory
python3 run_review.py --stages prediction
python3 run_review.py --stages shap,supplements
python3 run_review.py --stages survival
python3 run_review.py --stages elsa
```

`--check` 仅检查配置、路径和脚本是否存在，不运行模型，也不证明完整数值复现。模型计算可能耗时较长，各阶段依赖前面生成的本地结果。

## 文件与输出

- `code/`：数据处理、统计建模、SHAP 与分析图绘制。
- `results/.../code/`：生存分析及 ELSA 扩展的源码，目录内不附分析结果。
- `environment/`：依赖列表与记录版本。
- `restricted_inputs/`：未公开输入的说明。
- `SOURCE_MANIFEST.csv`、`PORTABILITY_CHANGES.diff`：原始代码来源、哈希及既有便携适配记录。
- `ARCHIVE_MANIFEST.csv`、`VERIFICATION.json`：本次代码包的完整性和检查范围。

运行后，数据、中间对象、预测、模型和结果会生成在代码目录中；`.gitignore` 已设置忽略规则，保留 `results/.../code/` 中的源码。不要使用强制添加把受限数据或生成对象上传到仓库。

本包不含原始/个体数据、参与者划分名单、预测、训练模型、SHAP对象、记录级 BMI 校正清单、凭据或个人绝对路径。没有替作者选择开源许可证，也没有创建或上传任何 GitHub 仓库。

本次仅打包和检查代码，没有重新拟合统计模型。保留的原始分析绘图代码不包含最终投稿组图的后续排版与文字调整。详细方法、授权输入及复现边界见 [REPRODUCIBILITY.md](REPRODUCIBILITY.md)。
