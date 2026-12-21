> **Language:** English (canonical) · [中文](CONDA_PACKAGING_CN.md)

# Conda Packaging Guide for PhyloDater

This guide explains how to package and publish PhyloDater on conda channels.

## Option 1: Contributing via Bioconda

### 1. Prepare the recipe

Create `recipes/phylodater/meta.yaml`:

```yaml
package:
  name: phylodater
  version: "0.1.1"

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
  home: https://github.com/ZengZichao/PhyloDater
  license: MIT
  license_family: MIT
  summary: Multi-software parallel platform for phylogenetic molecular dating
  description: |
    PhyloDater is a unified phylogenetic molecular dating platform
    that integrates multiple dating software tools.
```

Optional visualization dependencies (`ete3`, `ete4`, and `plotly`) are not
required by the core package and can be installed separately by users.

### 2. Contribution steps

1. Fork https://github.com/bioconda/bioconda-recipes
2. Add the recipe to `recipes/phylodater/`
3. Submit a Pull Request
4. Wait for CI tests and recipe review to complete

### 3. Notes

- Bioconda only accepts open source (OSI-approved) licenses
- Dependencies must be available in conda-forge or bioconda
- External dating engines (PAML, IQ-TREE 2, treePL, PATHd8, etc.) are installed separately

## Option 2: conda-forge

1. Submit the recipe through
   [conda-forge/staged-recipes](https://github.com/conda-forge/staged-recipes).
2. After review and merge, conda-forge creates a feedstock repository and
   builds packages for supported platforms.
3. Future updates are made through Pull Requests to that feedstock.

## Option 3: Personal conda channel

### 1. Build the package

```bash
conda install conda-build

conda build recipes/phylodater -c conda-forge

anaconda upload /path/to/build/package.tar.bz2
```

### 2. Use the channel

```bash
conda config --add channels your_channel_name
conda install phylodater
```

## Recommended channel

**Bioconda is recommended** because it is widely used in the biology community,
builds and tests recipes automatically, and resolves bioinformatics dependencies
through conda-forge and bioconda.

## External engine installation

Conda packages do not bundle the external dating engines. Install them separately
using the routes documented in [EXTERNAL_TOOLS.md](EXTERNAL_TOOLS.md).

### Option A: Install available engines from conda and PyPI

```bash
conda install -c bioconda paml iqtree
pip install wlogdate
pip install git+https://github.com/iTaxoTools/pyr8s.git
pip install git+https://github.com/uym2/MD-Cat.git
```

`treePL` and `PATHd8` require a source build (or a local conda build plus
`patchelf` for treePL); see [EXTERNAL_TOOLS.md](EXTERNAL_TOOLS.md) §3–§4.

### Option B: Configure paths in the configuration file

Users specify engine paths after installation:

```yaml
software_paths:
  # If the conda package ships a single PAML version, set paml_path only.
  # For coexisting versions, install them in separate directories and set paml_path accordingly.
  paml_path: /path/to/paml
  iqtree_bin: /path/to/iqtree2
  # When a same-named mcmctree exists in PATH, force a specific version with the full path:
  # mcmctree_bin: /path/to/paml/bin/mcmctree
```

## Testing conda builds

```bash
conda install conda-verify
conda build recipes/phylodater --test

conda build recipes/phylodater --output --python 3.12
```

## Supported dating methods

PhyloDater supports the following dating software; each one requires separate
installation:

| Method | Dependency | Note |
|--------|-----------|------|
| MCMCTree | paml | Bayesian dating tool in the PAML package |
| LSD2 | iqtree | Fast dating method in IQ-TREE 2 |
| r8s | r8s or pyr8s | Classical molecular clock dating tool |
| treePL | treepl | Penalized likelihood-based dating method |
| PATHd8 | pathd8 | Molecular clock calibration method |
| wLogDate | wlogdate | Log-date dating |
| MD-Cat | mdcat | Matrix-calibrated date |
