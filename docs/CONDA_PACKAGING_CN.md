> **Language:** [English (canonical)](CONDA_PACKAGING.md) · 中文（本文档）

# PhyloDater 的 Conda 打包指南

本文说明如何将 PhyloDater 打包并发布到 conda 频道。

## 方式 1：通过 Bioconda 贡献

### 1. 准备 recipe

创建 `recipes/phylodater/meta.yaml`：

```yaml
package:
  name: phylodater
  version: "0.1.0"

source:
  path: ..

build:
  number: 0
  script: python -m pip install . -vv

requirements:
  host:
    - python >=3.9
    - pip
  run:
    - python >=3.9
    - biopython >=1.79
    - dendropy >=4.5.0
    - pyyaml >=6.0
    - scipy >=1.9.0
    - numpy >=1.21.0
    - psutil >=5.9.0
    - matplotlib >=3.5.0
    - pandas >=1.3.0

test:
  imports:
    - phylodater
  requires:
    - pytest

about:
  home: https://github.com/ZengZichao/phylodater
  license: MIT
  license_family: MIT
  summary: Multi-software parallel platform for phylogenetic molecular dating
  description: |
    PhyloDater is a unified phylogenetic molecular dating platform
    that integrates multiple dating software tools.
```

可选的可视化依赖（`ete3`、`ete4` 与 `plotly`）不是核心包的必需依赖，用户可另行安装。

### 2. 贡献步骤

1. Fork https://github.com/bioconda/bioconda-recipes
2. 在 `recipes/phylodater/` 中添加该 recipe
3. 提交 Pull Request
4. 等待 CI 测试与 recipe 审核完成

### 3. 说明

- Bioconda 只接受开源（OSI 认可）许可证
- 依赖项必须可在 conda-forge 或 bioconda 获取
- 外部定年引擎（PAML、IQ-TREE 2、treePL、PATHd8 等）需单独安装

## 方式 2：conda-forge

1. 通过 [conda-forge/staged-recipes](https://github.com/conda-forge/staged-recipes)
   提交 recipe。
2. 审核合并后，conda-forge 会创建 feedstock 仓库并为支持的平台构建软件包。
3. 后续更新通过向该 feedstock 提交 Pull Request 完成。

## 方式 3：个人 conda 频道

### 1. 构建软件包

```bash
conda install conda-build

conda build recipes/phylodater -c conda-forge

anaconda upload /path/to/build/package.tar.bz2
```

### 2. 使用该频道

```bash
conda config --add channels your_channel_name
conda install phylodater
```

## 推荐频道

**推荐使用 Bioconda**：它在生物学社区使用广泛，会自动构建并测试 recipe，并可通过
conda-forge 与 bioconda 解析生物信息学依赖。

## 外部引擎安装

conda 包不会捆绑外部定年引擎。请按 [EXTERNAL_TOOLS_CN.md](EXTERNAL_TOOLS_CN.md)
记录的途径单独安装。

### 方案 A：通过 conda 与 PyPI 安装可用引擎

```bash
conda install -c bioconda paml iqtree
pip install wlogdate
pip install git+https://github.com/iTaxoTools/pyr8s.git
pip install git+https://github.com/uym2/MD-Cat.git
```

`treePL` 与 `PATHd8` 需要源码构建（treePL 也可复用本地 conda 构建并配合
`patchelf`）；见 [EXTERNAL_TOOLS_CN.md](EXTERNAL_TOOLS_CN.md) §3–§4。

### 方案 B：在配置文件中指定路径

用户安装完成后在配置文件中指定引擎路径：

```yaml
software_paths:
  # 若 conda 包只装了单一版本的 PAML，只需设置 paml_path。
  # 若多个版本共存，请安装到不同目录并相应设置 paml_path。
  paml_path: /path/to/paml
  iqtree_bin: /path/to/iqtree2
  # 若 PATH 中存在同名的 mcmctree，可用完整路径强制指定版本：
  # mcmctree_bin: /path/to/paml/bin/mcmctree
```

## 测试 conda 构建

```bash
conda install conda-verify
conda build recipes/phylodater --test

conda build recipes/phylodater --output --python 3.12
```

## 支持的定年方法

PhyloDater 支持下列定年软件；每个都需要单独安装：

| 方法 | 依赖 | 说明 |
|------|------|------|
| MCMCTree | paml | PAML 包中的贝叶斯定年工具 |
| LSD2 | iqtree | IQ-TREE 2 中的快速定年方法 |
| r8s | r8s 或 pyr8s | 经典分子钟定年工具 |
| treePL | treepl | 惩罚似然定年方法 |
| PATHd8 | pathd8 | 分子钟校准方法 |
| wLogDate | wlogdate | 对数日期定年 |
| MD-Cat | mdcat | 矩阵校准定年 |
