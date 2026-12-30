> **Language:** English (canonical) · [中文](EXTERNAL_TOOLS_CN.md)

# External Dating Engines

PhyloDater is an orchestration layer: every `dating` method delegates the actual
estimation to an external engine. This document describes how to obtain each
engine and how PhyloDater records engine versions, because a dating result is only
as reproducible as the binary that produced it.

Package availability changes over time. Where an engine is not distributed
through conda or PyPI, this document states that explicitly and gives the source
build route instead of a command that cannot work.

## 1. Engine map

| `--method` | Engine actually executed | Distribution status | Install route |
|-----------|--------------------------|---------------------|---------------|
| `mcmctree` | PAML `mcmctree` (+ `baseml` for the rate-estimation stage) | on bioconda | `micromamba install -c bioconda paml` |
| `lsd2` | IQ-TREE 2 (`--date`, least-squares dating) | on bioconda | `micromamba install -c bioconda iqtree` |
| `wlogdate` | `launch_wLogDate.py` from the `logdate` package | on PyPI and bioconda | `pip install wlogdate` |
| `r8s` | `pyr8s` Python API (NPRS) or the `r8s` binary | `pyr8s`: GitHub only; `r8s`: SourceForge/GitHub only | `pip install git+https://github.com/iTaxoTools/pyr8s.git` |
| `mdcat` | `md_cat.py` from MD-Cat | GitHub only | `pip install git+https://github.com/uym2/MD-Cat.git` |
| `treepl` | `treePL` binary | not published on bioconda/conda-forge/PyPI | source build, or reuse a local conda build with `patchelf` (see §3) |
| `pathd8` | `PATHd8` binary | not published on bioconda/conda-forge/PyPI | source build from the official site (see §4) |

> **Channels.** `treepl`, `pathd8`, and `r8s` are not available from
> `bioconda`/`conda-forge`, so `conda install -c bioconda treepl pathd8 r8s`
> does not work. Use the package or source-build routes given in this document.

## 2. Python-level dependencies

```bash
micromamba install -n phylodater -c conda-forge -c bioconda \
    python=3.12 paml iqtree nlopt=2.7.1 patchelf
pip install wlogdate
pip install git+https://github.com/iTaxoTools/pyr8s.git
pip install git+https://github.com/uym2/MD-Cat.git
```

`nlopt=2.7.1` is required only by the `treePL` binary (it links `libnlopt.so.0`);
NLopt ≥ 2.10 ships `libnlopt.so.1` instead, which does not satisfy that binary.

## 3. treePL

`treePL` is the only engine whose installation requires more than one package
command. Two options are supported:

**Option A — build from upstream source (recommended):**

```bash
git clone https://github.com/blackrim/treePL.git
cd treePL/deps && tar xzf nlopt-*.tar.gz   # or use the conda nlopt from §2
cd ../src && ./configure && make && make install
```

treePL needs NLopt for optimisation; ADOL-C is optional (parallel cross-validation).

**Option B — reuse a local conda build and set its library search path:**

The `treepl 2.6.3 (h3fd9d12_0)` package places the executable at the prefix root
with `RPATH = $ORIGIN/lib64:$ORIGIN/lib`; copying it into `<prefix>/bin` without
adjusting the path breaks the library lookup:

```
error while loading shared libraries: libnlopt.so.0
```

Point `RPATH` at the environment's `lib` directory:

```bash
patchelf --set-rpath '$ORIGIN/../lib' "$CONDA_PREFIX/bin/treepl"
```

Reference build properties:

| item | value |
|------|-------|
| executable | `$CONDA_PREFIX/bin/treepl` |
| SHA-256 (before patchelf) | `50d2894a61c3f2be78c7f5bbfa9986f506496d854754d1b14986eafd6eaf5962` |
| provenance | the `treePL` file recorded in `info/paths.json` of the conda package `treepl-2.6.3-h3fd9d12_0` |
| self-reported banner | `treePL version 1.0` (upstream prints 1.0 even in the 2.6.3 build) |
| required shared library | `libnlopt.so.0` (nlopt 2.7.1) |

PhyloDater defaults to the command name `treepl` and also recognizes `treePL`
(`software.treepl.treepl_bin`, overridable with
`--method-args treepl_bin=/abs/path/treePL`).

## 4. PATHd8

PATHd8 ships as portable C source from the official site
<https://www2.math.su.se/PATHd8/>; the whole program is one translation unit that
includes the files in `headers/`:

```bash
wget https://www2.math.su.se/PATHd8/PATHd8.zip && unzip PATHd8.zip
cc PATHd8.c -lm -O3 -o PATHd8
install -m 0755 PATHd8 "$CONDA_PREFIX/bin/"
```

On gcc 11 (Ubuntu 22.04) this compiles without warnings and reproduces the
reference binary's estimates exactly on the benchmark dataset (identical dated
tree; see [TESTING.md](TESTING.md) §6).

PATHd8 prints no version banner and accepts no `--version`, so PhyloDater records
the resolved executable path instead; pin the version yourself if you need strict
provenance.

## 5. r8s versus pyr8s

An explicitly configured `r8s_bin` (pointing to an executable) takes precedence and
runs the original `r8s` binary. Without an explicit binary, PhyloDater prefers
`pyr8s` when the Python package is importable and otherwise falls back to `r8s` on
PATH. Note the following behavior when interpreting results:

* `pyr8s` implements **NPRS only**. When it is the active backend, the configured
  `method` (`PL`, `LNL`, …) is ignored and an `EnvironmentWarning` is logged.
* The original `r8s` (Sanderson 2003) is distributed from
  <https://sourceforge.net/projects/r8s/> and mirrored at
  <https://github.com/R8S/r8s>.
* `pyr8s` is not published on PyPI or on any conda channel; install it from source.

## 6. What PhyloDater records automatically

For every run, `runtime_metadata.json` contains the engine identification that
`validate_environment()` discovered:

```json
"software_versions": {"mcmctree": "MCMCTREE in paml version 4.10.10, 29 Jan 2026"}
```

Reference version strings recorded by the benchmark:

| method | recorded version string |
|--------|-------------------------|
| `mcmctree` | `MCMCTREE in paml version 4.10.10, 29 Jan 2026` |
| `lsd2` | `IQ-TREE version 3.1.3 for Linux x86 64-bit built Jul 26 2026` |
| `r8s` | `pyr8s 0.3.1 (NPRS only)` |
| `treepl` | `treePL version 1.0` |
| `wlogdate` | `wLogDate 1.0.2` |
| `mdcat` | `1.0.1` |
| `pathd8` | `PATHd8 (no version banner): /…/bin/PATHd8` |

## 7. Docker image coverage

[`Dockerfile`](../Dockerfile) builds from upstream tarballs and includes three of
the seven engines:

| engine | in the image? | source used by the Dockerfile |
|--------|---------------|-------------------------------|
| MCMCTree | yes | PAML 4.10.8 release tarball from GitHub (`abacus-gene/paml`) |
| LSD2 | yes | IQ-TREE 2.3.4 Linux tarball |
| PATHd8 | yes | `PATHd8.zip` from `www2.math.su.se`, compiled with `gcc -O3` |
| treePL | no | — |
| r8s / pyr8s | no | — |
| wLogDate | no | — |
| MD-Cat | no | — |

To use the other methods inside a container, add the routes from §2–§5 (`apt`
packages `libnlopt0` and `libnlopt-dev` are already installed for a future treePL
build). Update this table whenever the Dockerfile changes.

> **Docker image contents.** The `complete` stage contains MCMCTree (PAML 4.10.8),
> LSD2 (IQ-TREE 2.3.4 `--date`), and PATHd8. Requesting `treepl`, `r8s`,
> `wlogdate`, or `mdcat` in this image fails at `validate_environment()` with a
> missing-executable error, and `phylodater check` reports those four engines as
> unavailable. To run all seven engines, use the conda environment from §2 or
> extend the image with the routes above.
