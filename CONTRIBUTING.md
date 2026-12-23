# Contributing

Issues and pull requests are welcome.

```bash
pip install -e ".[geo,dev]"
ruff check .
mypy
pytest
```

* Keep the editor a single offline HTML file with no external libraries.
* New rock patterns: add them to `PATTERNS` in `src/exploregeo/app/static/section_editor.html` with a group,
  colour and a motif spec (see `genMotif`).
* Never add real project data, company names or real coordinates; use the demo area (`exploregeo.demo`).
