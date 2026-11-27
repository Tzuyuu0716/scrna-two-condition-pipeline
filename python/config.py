"""Shared configuration for the scanpy pipeline (scripts 01-10)."""
import os
from datetime import date
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent

# Input matrix from `cellranger aggr`; override with the SCRNA_DATA environment variable.
DATA_PATH = Path(os.environ.get('SCRNA_DATA', PROJECT_DIR / 'data' / 'filtered_feature_bc_matrix.h5'))
RESULTS_ROOT = PROJECT_DIR / 'results'

# Category order used for plots and tables (control first).
CONDITIONS = ['ctrl', 'treat']

# Barcode suffix added by `cellranger aggr` -> condition label.
# Verify against your own aggregation.csv: the suffix follows the library order in that file.
BARCODE_SUFFIX_TO_CONDITION = {'1': 'ctrl', '2': 'treat'}


def start_new_run(root=RESULTS_ROOT):
    """Create <root>/<YYYY-MM-DD>[_n] and point <root>/.current_run at it."""
    base = date.today().isoformat()
    name, n = base, 2
    while (root / name).exists():
        name, n = f'{base}_{n}', n + 1
    run_dir = root / name
    run_dir.mkdir(parents=True)
    (root / '.current_run').write_text(name)
    return run_dir


def current_run_dir(root=RESULTS_ROOT):
    """Run folder most recently started under <root> (by the path's first script)."""
    marker = root / '.current_run'
    if not marker.exists():
        raise SystemExit(f'No {marker} found; run the first script of this path to start a new run.')
    return root / marker.read_text().strip()
