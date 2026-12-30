> **Language:** English (canonical) · [中文](CITATION_CN.md)

# Citation Guide

If PhyloDater contributes to your research, please cite the software using the
metadata below.

## Software citation (plain text)

> Zeng, Zichao, & Wang, Yinzhao. (2026). PhyloDater: a unified platform integrating
> multiple methods for phylogenetic molecular dating (Version 0.1.2) [Software].
> GitHub. https://github.com/ZengZichao/PhyloDater
> Concept DOI: 10.5281/zenodo.23066788 (https://doi.org/10.5281/zenodo.23066788)
> Latest archived version DOI (v0.1.1): 10.5281/zenodo.25475128 (https://doi.org/10.5281/zenodo.25475128)
> ORCID: 0000-0001-6553-970X (Z. Zeng); 0000-0001-8715-1386 (Y. Wang)

## Archived software citation (Zenodo, concept DOI)

The Zenodo concept DOI below always resolves to the latest archived PhyloDater
version. For a version-pinned reference, use the version DOI of that release.
The v0.1.2 version DOI will be added here once Zenodo archives the release.

> Zeng, Zichao, & Wang, Yinzhao. (2026). PhyloDater: a unified platform integrating
> multiple methods for phylogenetic molecular dating (Version 0.1.1) [Software]. Zenodo.
> https://doi.org/10.5281/zenodo.25475128

| Identifier | Value | Points at |
|---|---|---|
| Concept DOI (all versions) | `10.5281/zenodo.23066788` | latest archived PhyloDater version |
| Version DOI (v0.1.2) | pending | v0.1.2 once archived on Zenodo |
| Version DOI (v0.1.1) | `10.5281/zenodo.25475128` | v0.1.1 as archived |
| Version DOI (v0.1.0) | `10.5281/zenodo.23067037` | v0.1.0 as archived |
| Source tag | https://github.com/ZengZichao/PhyloDater/releases/tag/v0.1.2 | the v0.1.2 GitHub release |

## Software citation (BibTeX)

```bibtex
@software{zeng2026phylodater,
  author = {Zeng, Zichao and Wang, Yinzhao},
  title = {PhyloDater: a unified platform integrating multiple methods for phylogenetic molecular dating},
  year = {2026},
  url = {https://github.com/ZengZichao/PhyloDater},
  doi = {10.5281/zenodo.23066788},
  version = {0.1.2},
  note = {ORCID: 0000-0001-6553-970X (Z. Zeng); 0000-0001-8715-1386 (Y. Wang)}
}
```

## Machine-readable citation

Use the standard [CITATION.cff](CITATION.cff) file when a machine-readable record
is needed (for example, in GitHub, Zenodo, or Zotero). It is the authoritative
metadata record; this guide and [CITATION_CN.md](CITATION_CN.md) are its
human-readable English and Chinese versions. Keep all three files in sync when
the version, release date, or author list changes.

## Citing the dating engines

A dated result is produced jointly by PhyloDater and the engine that estimated it.
Cite both. The calibration semantics each engine supports (and any semantic
degradation) are documented in [docs/TESTING.md](docs/TESTING.md) §8; engine
versions and installation provenance are documented in
[docs/EXTERNAL_TOOLS.md](docs/EXTERNAL_TOOLS.md).

## Licence

PhyloDater is released under the MIT License — see [LICENSE](LICENSE). Optional
dependencies may carry other terms; see
[THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).
