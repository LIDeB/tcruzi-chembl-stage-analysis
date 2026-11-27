#!/usr/bin/env python3
"""Re-runs the pipeline in a temporary folder and compares the tables with the ones stored in results/tables.
Numeric columns are compared with a small tolerance (platform/library differences); text columns exactly.
Figures are not compared byte-by-byte (PNG/PDF/TIFF metadata depend on the matplotlib version)."""
import hashlib, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[1]
raw = sorted((root / "data" / "raw").glob("*.tsv"))[0]
EXPECTED_SHA = (root / "data" / "raw" / "SHA256SUMS.txt").read_text().split()[0]
sha = hashlib.sha256(raw.read_bytes()).hexdigest()
print(f"raw file SHA-256 {'OK' if sha == EXPECTED_SHA else 'MISMATCH'}  ({raw.name})")
bad = sha != EXPECTED_SHA
with tempfile.TemporaryDirectory() as tmp:
    subprocess.run([sys.executable, "-I", str(root / "src" / "tcruzi_pipeline.py"), "--input", str(raw), "--outdir", tmp,
                    "--download-date", "2026-11-17", "--chembl-version", "ChEMBL 37", "--original-filename", raw.name],
                   check=True, stdout=subprocess.DEVNULL)
    for f in sorted((root / "results" / "tables").glob("*.csv")):
        a, b = pd.read_csv(f), pd.read_csv(Path(tmp) / "tables" / f.name)
        ok = a.shape == b.shape and list(a.columns) == list(b.columns)
        if ok:
            for c in a.columns:
                if pd.api.types.is_numeric_dtype(a[c]):
                    ok &= bool(np.allclose(a[c].astype(float), b[c].astype(float), rtol=1e-6, atol=1e-6, equal_nan=True))
                else:
                    ok &= bool((a[c].fillna("").astype(str) == b[c].fillna("").astype(str)).all())
        print(("OK   " if ok else "DIFF ") + f.name)
        bad |= not ok
sys.exit(1 if bad else 0)
