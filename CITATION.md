> **Language:** English (canonical) · [中文](CITATION_CN.md)

# Citation guide

If PhyloDater contributes to your research, please cite the software. Once the
companion manuscript is published, please cite that too.

## Software citation (plain text)

> Zeng, Zichao, & Wang, Yinzhao. PhyloDater: a unified platform integrating
> multiple methods for phylogenetic molecular dating. GitHub repository.
> https://github.com/ZengZichao/phylodater
> DOI: 10.5281/zenodo.23067037 (https://doi.org/10.5281/zenodo.23067037)
> ORCID: 0000-0001-6553-970X (Z. Zeng); 0000-0001-8715-1386 (Y. Wang)

## Archived software citation (Zenodo, version DOI)

The v0.1.0 release is archived on Zenodo and has a registered, resolvable DOI.
Cite this one when you want a version-pinned reference:

> Zeng, Zichao. (2026). PhyloDater (Version 0.1.0) [Software]. Zenodo.
> https://doi.org/10.5281/zenodo.23067037

| Identifier | Value | Points at |
|---|---|---|
| Version DOI (this release) | `10.5281/zenodo.23067037` | v0.1.0 as archived |
| Concept DOI (any version) | `10.5281/zenodo.23066788` | all PhyloDater versions |
| Source tag | https://github.com/ZengZichao/phylodater/releases/tag/v0.1.0 | the GitHub release |

Both DOIs were read back from the Zenodo record itself
(`https://zenodo.org/api/records/23067037`, retrieved 2026-10-08; the record's
publication date is 2026-09-30, which is the `date-released` in
[CITATION.cff](CITATION.cff)): licence MIT, version `v0.1.0`, and the same
keyword list as [CITATION.cff](CITATION.cff).

## Software citation (BibTeX)

```bibtex
@software{zeng2026phylodater,
  author = {Zeng, Zichao and Wang, Yinzhao},
  title = {PhyloDater: a unified platform integrating multiple methods for phylogenetic molecular dating},
  year = {2026},
  url = {https://github.com/ZengZichao/phylodater},
  doi = {10.5281/zenodo.23067037},
  version = {0.1.0},
  note = {ORCID: 0000-0001-6553-970X (Z. Zeng); 0000-0001-8715-1386 (Y. Wang)}
}
```

## Companion paper (preprint / manuscript)

**There is none yet, so no article is quoted here.** The only DOIs registered
for PhyloDater are the Zenodo software identifiers above — they identify the
archived code, not a peer-reviewed write-up. This file deliberately does not
carry a `10.XXXX/XXXX` article placeholder — machine-readable and
human-readable citation consumers (GitHub, Zenodo, Zotero) cannot tell a
placeholder from a real identifier, and a fake DOI in a citable record is worse
than no DOI.

Once the manuscript appears, add here — and only here — the real journal, year,
volume, issue, pages and DOI, and add the matching `preferred-citation` block to
[CITATION.cff](CITATION.cff).

## Machine-readable citation

Rather than copying the blocks above by hand, use the machine-readable
[CITATION.cff](CITATION.cff): it is standard CFF, readable directly by Zenodo,
GitHub's CITATION.cff parser and Zotero.

> **Which citation is authoritative?** [CITATION.cff](CITATION.cff) is the
> machine-readable record; this file and
> [CITATION_CN.md](CITATION_CN.md) are the human-readable English/Chinese
> versions of the same information. Keep all three in sync when the version,
> release date or author list changes.

## Citing the dating engines

A dated result is produced jointly by PhyloDater and the engine that estimated it.
Cite both: the calibration semantics each engine supports (and loses) are documented
method by method in [docs/TESTING.md](docs/TESTING.md) §8, with the engine
versions and provenance recorded in [docs/EXTERNAL_TOOLS.md](docs/EXTERNAL_TOOLS.md).

## Licence

PhyloDater is released under the MIT License — see [LICENSE](LICENSE). Optional
dependencies may carry other terms; see
[THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).

---

> 📚 The Chinese counterpart of this citation guide is
> [CITATION_CN.md](CITATION_CN.md), the human-readable Chinese version of the
> information above and of [CITATION.cff](CITATION.cff).
