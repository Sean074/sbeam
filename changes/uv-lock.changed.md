- **The developer environment is built from a committed `uv.lock`**:
  `uv sync --locked --extra dev`. The pins of `requirements-ci.txt` and
  `requirements-compat.txt` are now the `dev` and `compat` extras of `pyproject.toml`;
  CI installs with uv (process standard P1 §11).
