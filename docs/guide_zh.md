# 从水溶解度实验到 GitHub 项目

先看 [英文首页](../README.md) 和 [流程图](workflow.png)。这个项目要回答一个具体问题。固定模型和训练数据，给 17 个描述符加上 85 个结构片段计数，能否降低独立实验中未见骨架的预测误差？

## 第一步　打开正确的目录

解压项目包，进入能看到 `run.py`、`requirements.txt` 和 `README.md` 的那一层。在这里打开终端。若想沿用笔记本学习习惯，可先看 [walkthrough.ipynb](../walkthrough.ipynb)。它在本地 Jupyter 中运行，也能直接在 GitHub 上阅读。无需 GPU。

## 第二步　准备 Python 3.12

这一步给项目创建独立的依赖环境。以下两组命令任选一组。每次新开终端都应回到项目目录并使用同一个环境。

**Windows PowerShell**

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

后续命令中的 `python` 都可换成 `.\.venv\Scripts\python.exe`，无需修改脚本执行策略。

**macOS 或 Linux**

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

看到 `Ran 6 tests` 和 `OK` 代表基本检查通过。测试覆盖特征顺序、结构筛选、单位、分组、成对重抽样和下载缓存。安装依赖需要网络。若某个固定版本安装失败，先检查 Python 版本及当前包源是否有相应平台的安装包。

## 第三步　跑完整实验

**使用本地快照复现原结果。** 如果有单独的数据压缩包，将它直接解压进项目根目录。确认文件是 `data/aqsoldb.csv` 和 `data/chembl.csv`，避免出现两层 data 目录。不要用 Excel 重新保存它们。

```bash
python run.py --offline
python verify.py
```

**直接从公开来源获取数据。** 没有数据包时，在同一目录运行以下命令。已存在的缓存会被复用。

```bash
python run.py
python verify.py
```

要对比实时版本，可以运行 `python run.py --data data/live --out results/live`。外部接口的数据可能更新，请保留原缓存。检测到差异时对照两份 run.json，依次检查下载文件的 SHA-256、筛选计数、软件版本和使用的折号。

## 第四步　对照以前学过的步骤

| 问题 | 代码入口 | 如何检查 |
|---|---|---|
| 下载了什么？ | [sources.py](../solubility/sources.py) | 原始记录数为 9,982 和 1,763，外部原始单位是 µM |
| 为什么 A-3 消失了？ | [chemistry.py](../solubility/chemistry.py) 的 parse | 包含点号的多组分 SMILES 会被排除 |
| 为什么用 17 对 102？ | 同一文件的 features | 一次生成 102 列，两种模型共享前 17 列 |
| 训练时是否看过测试骨架？ | [models.py](../solubility/models.py) | 查看 [split_audit.csv](../reference/split_audit.csv)，Scaffold 五行的 shared 均为 0 |
| 训练的模型是否一样？ | 同一文件的 PARAMS 和 external | 两个模型都使用 150 轮，学习率 0.1，输入列数不同 |
| 收益是否稳定？ | [evaluate.py](../solubility/evaluate.py) | 将整个骨架作为抽样单位，两个模型使用相同的抽样结果 |
| 如何重画图？ | [plots.py](../solubility/plots.py) | 运行结束查看 results 中的两张 PNG |

原研究使用了两种计算描述符的方式。初始的 `hgb102` 使用 AqSolDB 自带的基础特征，骨架 RMSE 为 1.006。统一重算特征后的 `rdkit102` 为 1.003。对外部结果应使用 `rdkit17` 和 `rdkit102` 两行。

外部预测的 ΔRMSE 为 −0.153，95% 区间为 [−0.203, −0.105]。两个模型的外部 R² 仍为负，且极低溶解度区间的 MAE 增加。报告结果时同时交代相对改善和绝对性能。

## 第五步　上传到自己的 GitHub

建议先创建一个私有空仓库，核对文件后再决定公开范围。示例仓库名为 `solubility-scaffold-validation`，创建时留空 README、许可证和 .gitignore 选项。

**使用 Git 命令行** 可以完整保留隐藏文件。在项目根目录执行以下命令。把 YOUR_USERNAME 改成自己的账号，仓库名如有修改也要同步更改。

```bash
git init -b main
git add README.md requirements.txt run.py verify.py walkthrough.ipynb .gitignore .github solubility tests docs reference
git status --short
```

检查列表中没有原始数据、个人简历、令牌、虚拟环境或临时输出。再执行以下命令。提交会使用本机配置的 Git 用户名及邮箱。

```bash
git commit -m "Reproduce scaffold-based solubility prediction and external validation"
git remote add origin https://github.com/YOUR_USERNAME/solubility-scaffold-validation.git
git push -u origin main
```

**使用网页上传** 时，可以在仓库的上传文件页面拖入解压后的代码包内容，保留各子目录。检查首页能否直接显示 README、两张图以及 Notebook 链接。隐藏文件可能被系统略过，请检查 .gitignore 和 .github/workflows/test.yml。建议从一份新解压的纯代码目录上传，网页上传时需自行排除数据和临时文件。

[GitHub 文件上传说明](https://docs.github.com/en/repositories/working-with-files/managing-files/adding-a-file-to-a-repository)

## 第六步　做一次自己的对照实验

试着运行 `python run.py --offline --new-folds --out results/rebuilt`。对照新旧 split_audit.csv 和 metrics.csv。若若干骨架大小相同，不同平台上的排序方式可能改变骨架分折。外部模型仍然使用完整的 6,534 条训练记录，因而不受内部折号变化影响。

新实验请使用独立的输出目录，保留 reference 作为初始基准。调参时只在开发集上比较。若反复按外部测试结果选择特征或参数，需要再准备独立数据评价最终模型。
