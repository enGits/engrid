# Building this manual

The manual is Markdown in `docs/`, built with [MkDocs](https://www.mkdocs.org) and the
[Material](https://squidfunk.github.io/mkdocs-material/) theme. `mkdocs.yml` at the root of the source tree holds
the navigation and the theme settings.

## Set-up

```bash
python3 -m venv ~/.venvs/mkdocs
~/.venvs/mkdocs/bin/pip install -r requirements-docs.txt
```

## Write

```bash
~/.venvs/mkdocs/bin/mkdocs serve      # live preview at http://127.0.0.1:8000, rebuilds on save
```

A new page is a Markdown file under `docs/` plus one line in the `nav:` section of `mkdocs.yml`.
Screenshots live beside the page that uses them. Admonitions, tabs, tables, footnotes and Mermaid diagrams are available; see the Material reference for the
syntax. Math is not enabled yet: the first page that needs formulas adds `pymdownx.arithmatex` and a *vendored*
MathJax or KaTeX under `docs/javascripts/`, not a CDN link, so the standalone build stays complete offline.

## Build and hand out

```bash
~/.venvs/mkdocs/bin/mkdocs build --strict      # -> site/
```

`site/` is self-contained: the `privacy` plugin fetches the fonts and scripts the theme would load from other
servers at build time (the build needs a network connection once; the downloads are cached in `.cache/`), and the
`offline` plugin makes navigation and search work from `file://`, so a zip of the folder is the standalone manual. `--strict` turns broken links and missing pages into errors.

## Publish

```bash
~/.venvs/mkdocs/bin/mkdocs gh-deploy           # pushes site/ to the gh-pages branch of origin
```

Only enGrid publishes to GitHub Pages; the same set-up serves the DrNUM and DucsiFlow manuals as standalone sites.
