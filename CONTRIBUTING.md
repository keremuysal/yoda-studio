# Contributing to Yoda Studio

Thank you for your interest in contributing to **Yoda Studio**! Whether you are fixing a bug, adding a biophysical analysis feature, improving 3D rendering performance, or adding a new UI translation, your contributions are welcome.

By participating in this project, you agree to abide by our [Code of Conduct](CODE_OF_CONDUCT.md).

---

## Getting Started

### Prerequisites
- **Python 3.10+** (3.11 or 3.12 recommended)
- Git

### Local Development Setup

```bash
git clone https://github.com/keremuysal/yoda-studio.git
cd yoda-studio

python -m venv .venv
# Windows:
.venv\Scripts\activate
# macOS / Linux:
source .venv/bin/activate

pip install -e ".[gui,dev]"
```

Run the test suite to verify everything passes locally:

```bash
pytest -v
```

> **Note for headless environments (CI / SSH / Linux without display):**
> Set `QT_QPA_PLATFORM=offscreen` before running `pytest`.

---

## Architectural Guidelines

Yoda Studio separates domain logic from the desktop UI to keep algorithms fast, deterministic, and testable without a GUI:

1. **Keep `yoda_core` Qt-Free:** Never import `PySide6` or `yoda_ui` inside `yoda_core/`.
2. **Keep VTK / PyVista Isolated:** Pure scientific modules in `yoda_core/` should depend only on the Python standard library, `numpy`, `scipy`, and `requests`. VTK/PyVista rendering helpers belong in `yoda_core/meshing.py` or `yoda_core/viz/` and are exposed lazily via PEP 562 in `yoda_core/__init__.py`. This invariant is enforced by `tests/test_package_isolation.py`.
3. **Keep UI Responsive:** Long-running compute or network operations in `yoda_ui/` must execute off the main thread using `ComputeWorker` / `FetchWorker` (`QThreadPool`) with cancellation tokens and generation guards (`yoda_ui/workers.py`).
4. **Offline-Safe Tests:** Unit and GUI tests must never depend on live internet access (RCSB, AlphaFold, NCBI). Use local fixtures or monkeypatching.

---

## Adding or Updating Translations (i18n)

Yoda Studio ships with English (`en`) as the default language and Turkish (`tr`) built in. All UI strings live in [`yoda_ui/i18n.py`](yoda_ui/i18n.py).

### Adding a New Language (e.g., German `de`, Spanish `es`, Japanese `ja`)
1. Register the language code and display label in `SUPPORTED_LANGUAGES` in `yoda_ui/i18n.py`.
2. Copy the `'en'` dictionary in `TRANSLATIONS` under your new language code and translate every string.
3. Preserve all format placeholders (e.g., `{count}`, `{rmsd:.3f}`, `{path}`) and list lengths (for dropdowns such as `rep_modes`, `color_modes`, `shader_modes`).
4. Wire the new language action into `BaseAppWindow.setup_menus()` (`yoda_ui/windows/base.py`) and `HomeWindow` (`yoda_ui/windows/home.py`).
5. Run `pytest tests/test_i18n.py` to verify 100% key, type, list-length, and placeholder parity.

### Adding New UI Strings
Whenever you add a new UI key to `'en'`, add the corresponding translation to **all** locales in `TRANSLATIONS` so `tests/test_i18n.py` stays green.

---

## Pull Request Workflow

1. Fork the repository and create a feature branch from `main`:
   ```bash
   git checkout -b feat/your-feature-name
   ```
2. Write clean, well-typed Python code following PEP 8.
3. Add or update unit/GUI tests in `tests/`.
4. Verify all tests pass:
   ```bash
   pytest -v
   ```
5. Use clear, conventional commit messages when possible:
   - `feat(core): add ...`
   - `fix(ui): resolve ...`
   - `i18n: add German translation`
   - `docs: update ...`
   - `perf(core): speed up ...`
6. Open a Pull Request describing **what** changed, **why**, and how you tested it.

---

## Reporting Bugs & Requesting Features

- **Bug Reports:** Use the [Bug Report template](.github/ISSUE_TEMPLATE/bug_report.md) and include OS, Python version, steps to reproduce, and any relevant PDB/UniProt ID or traceback.
- **Feature Requests:** Use the [Feature Request template](.github/ISSUE_TEMPLATE/feature_request.md) and explain the scientific or workflow use case.

Thank you for helping make open-source structural biology tools better for everyone!
