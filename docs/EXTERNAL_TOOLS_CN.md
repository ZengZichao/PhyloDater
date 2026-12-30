> **Language:** [English (canonical)](EXTERNAL_TOOLS.md) · 中文（本文档）

# 外部定年引擎

PhyloDater 是一个编排层：每个 `dating` 方法都把实际估算交给外部引擎完成。本文说明各
引擎的获取方式，以及 PhyloDater 如何记录引擎版本，因为定年结果的可重复性取决于实际
执行该结果的二进制程序。

软件包的发行状态可能变化。如果某个引擎没有通过 conda 或 PyPI 发行，本文会明确说明，
并给出源码构建方式，而不是一条无法执行的命令。

## 1. 引擎对照表

| `--method` | 实际执行的引擎 | 发行状态 | 安装途径 |
|-----------|----------------|----------|----------|
| `mcmctree` | PAML `mcmctree`（速率估计阶段另用 `baseml`） | 在 bioconda 上 | `micromamba install -c bioconda paml` |
| `lsd2` | IQ-TREE 2（`--date`，最小二乘定年） | 在 bioconda 上 | `micromamba install -c bioconda iqtree` |
| `wlogdate` | `logdate` 包中的 `launch_wLogDate.py` | 在 PyPI 与 bioconda 上 | `pip install wlogdate` |
| `r8s` | `pyr8s` Python API（NPRS）或 `r8s` 二进制 | `pyr8s` 仅在 GitHub；`r8s` 仅在 SourceForge/GitHub | `pip install git+https://github.com/iTaxoTools/pyr8s.git` |
| `mdcat` | MD-Cat 的 `md_cat.py` | 仅在 GitHub | `pip install git+https://github.com/uym2/MD-Cat.git` |
| `treepl` | `treePL` 二进制 | bioconda/conda-forge/PyPI 均未发行 | 源码构建，或配合 `patchelf` 复用本地 conda 构建（见 §3） |
| `pathd8` | `PATHd8` 二进制 | bioconda/conda-forge/PyPI 均未发行 | 从官网源码构建（见 §4） |

> **软件频道说明。** `treepl`、`pathd8` 与 `r8s` 无法从 `bioconda`/`conda-forge` 获取，
> 因此 `conda install -c bioconda treepl pathd8 r8s` 无法工作。请使用本文给出的包或源码
> 构建方式。

## 2. Python 层依赖

```bash
micromamba install -n phylodater -c conda-forge -c bioconda \
    python=3.12 paml iqtree nlopt=2.7.1 patchelf
pip install wlogdate
pip install git+https://github.com/iTaxoTools/pyr8s.git
pip install git+https://github.com/uym2/MD-Cat.git
```

`nlopt=2.7.1` 仅 `treePL` 二进制需要（它链接 `libnlopt.so.0`）；NLopt ≥ 2.10 提供的是
`libnlopt.so.1`，不满足该二进制的依赖。

## 3. treePL

`treePL` 是唯一无法用单条包管理命令完成安装的引擎。支持两种方式：

**方式 A——从上游源码构建（推荐）：**

```bash
git clone https://github.com/blackrim/treePL.git
cd treePL/deps && tar xzf nlopt-*.tar.gz   # 或使用 §2 中的 conda nlopt
cd ../src && ./configure && make && make install
```

treePL 的优化需要 NLopt；ADOL-C 为可选项（并行交叉验证）。

**方式 B——复用本地 conda 构建并设置动态库搜索路径：**

`treepl 2.6.3 (h3fd9d12_0)` 包把可执行文件放在前缀根目录，
其 `RPATH = $ORIGIN/lib64:$ORIGIN/lib`；若不调整路径而直接复制到 `<prefix>/bin`，
动态库查找会失败：

```
error while loading shared libraries: libnlopt.so.0
```

将 `RPATH` 指向环境的 `lib` 目录即可：

```bash
patchelf --set-rpath '$ORIGIN/../lib' "$CONDA_PREFIX/bin/treepl"
```

参考构建属性：

| 项目 | 值 |
|------|----|
| 可执行文件 | `$CONDA_PREFIX/bin/treepl` |
| SHA-256（patchelf 之前） | `50d2894a61c3f2be78c7f5bbfa9986f506496d854754d1b14986eafd6eaf5962` |
| 来源 | conda 包 `treepl-2.6.3-h3fd9d12_0` 的 `info/paths.json` 中记录的 `treePL` 文件 |
| 自报版本横幅 | `treePL version 1.0`（即使是 2.6.3 构建，上游仍打印 1.0） |
| 所需动态库 | `libnlopt.so.0`（nlopt 2.7.1） |

PhyloDater 默认以 `treepl` 名称调用该二进制，同时兼容可执行文件名 `treePL`
（配置项 `software.treepl.treepl_bin`，可用 `--method-args treepl_bin=/abs/path/treePL`
覆盖）。

## 4. PATHd8

PATHd8 以可移植 C 源码形式发布在官网 <https://www2.math.su.se/PATHd8/>；整个程序
是一个翻译单元，包含 `headers/` 下的文件：

```bash
wget https://www2.math.su.se/PATHd8/PATHd8.zip && unzip PATHd8.zip
cc PATHd8.c -lm -O3 -o PATHd8
install -m 0755 PATHd8 "$CONDA_PREFIX/bin/"
```

在 gcc 11（Ubuntu 22.04）下编译无警告，且在基准数据集上能精确复现参考二进制的估计
（定年树完全一致；见 [TESTING_CN.md](TESTING_CN.md) §6）。

PATHd8 不打印版本横幅，也不接受 `--version`，因此 PhyloDater 记录解析到的可执行文件
路径；如需严格溯源，请自行固定版本。

## 5. r8s 与 pyr8s

显式配置的 `r8s_bin`（指向可执行文件）优先使用原版 `r8s` 二进制；未显式指定时，若
Python 包 `pyr8s` 可导入则优先使用它，否则回退到 PATH 上的 `r8s` 二进制。解读结果
时需注意以下行为：

* `pyr8s` **只实现 NPRS**。使用该后端时，配置的 `method`（`PL`、`LNL` 等）会被忽略，
  并记录 `EnvironmentWarning` 警告。
* 原版 `r8s`（Sanderson 2003）发布在 <https://sourceforge.net/projects/r8s/>，并在
  <https://github.com/R8S/r8s> 有镜像。
* `pyr8s` 未发布到 PyPI 或任何 conda 频道；请从源码安装。

## 6. PhyloDater 自动记录的版本信息

每次运行都会在 `runtime_metadata.json` 的 `software_versions` 中记录
`validate_environment()` 发现的引擎标识：

```json
"software_versions": {"mcmctree": "MCMCTREE in paml version 4.10.10, 29 Jan 2026"}
```

基准记录到的参考版本字符串：

| 方法 | 记录的版本字符串 |
|------|------------------|
| `mcmctree` | `MCMCTREE in paml version 4.10.10, 29 Jan 2026` |
| `lsd2` | `IQ-TREE version 3.1.3 for Linux x86 64-bit built Jul 26 2026` |
| `r8s` | `pyr8s 0.3.1 (NPRS only)` |
| `treepl` | `treePL version 1.0` |
| `wlogdate` | `wLogDate 1.0.2` |
| `mdcat` | `1.0.1` |
| `pathd8` | `PATHd8 (no version banner): /…/bin/PATHd8` |

## 7. Docker 镜像覆盖范围

[`Dockerfile`](../Dockerfile) 基于上游源码包构建，包含 7 个引擎中的 3 个：

| 引擎 | 是否在镜像中 | Dockerfile 使用的来源 |
|------|--------------|------------------------|
| MCMCTree | 是 | GitHub（`abacus-gene/paml`）的 PAML 4.10.8 发布包 |
| LSD2 | 是 | IQ-TREE 2.3.4 Linux 发布包 |
| PATHd8 | 是 | 来自 `www2.math.su.se` 的 `PATHd8.zip`，用 `gcc -O3` 编译 |
| treePL | 否 | — |
| r8s / pyr8s | 否 | — |
| wLogDate | 否 | — |
| MD-Cat | 否 | — |

要在容器中使用其余方法，请按 §2–§5 的途径补充安装（`apt` 包 `libnlopt0` 与
`libnlopt-dev` 已安装，便于后续构建 treePL）。Dockerfile 变更时请同步更新本表。

> **Docker 镜像内容。** `complete` 阶段包含 MCMCTree（PAML 4.10.8）、LSD2
> （IQ-TREE 2.3.4 `--date`）与 PATHd8。在该镜像中请求 `treepl`、`r8s`、`wlogdate`
> 或 `mdcat` 会在 `validate_environment()` 因缺少可执行文件而失败，`phylodater check`
> 也会把这四个引擎报告为不可用。要运行全部七个引擎，请使用 §2 的 conda 环境，或按
> 上述途径扩展镜像。
