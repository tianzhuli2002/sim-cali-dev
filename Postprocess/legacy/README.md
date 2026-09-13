# Legacy Postprocess diagnostics

This directory contains historical implementations retained for
reproducibility. `b_enhanced_selection.py` and `render_b_enhanced.py` are the
older CSV-oriented b-enhanced diagnostic and renderer; they are not called by
the maintained `runDiagnostics.py` registry.

The maintained public diagnostic is:

```bash
python3 Postprocess/runDiagnostics.py b-enh-diagnostics ttbar
```
