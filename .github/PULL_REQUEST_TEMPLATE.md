> **Language:** English (canonical) · [中文](PULL_REQUEST_TEMPLATE_CN.md)

## Summary

<!-- Briefly describe the purpose and scope of this pull request. -->

## Change type

- [ ] Bug fix (fix)
- [ ] New feature (feat)
- [ ] Documentation (docs)
- [ ] CI / build (ci)
- [ ] Dependency update (deps)
- [ ] Refactor (refactor)

## Checklist

- [ ] `black --check` / `isort --check` / `ruff check` / `mypy phylodater` pass locally
- [ ] New or changed logic is covered by tests (`pytest`)
- [ ] Bilingual docs updated as pairs (`*.md` + `*_CN.md`)
- [ ] `python scripts/check_docs.py` passes when documentation changes
