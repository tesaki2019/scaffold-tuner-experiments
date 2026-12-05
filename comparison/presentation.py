"""Keep notebook/terminal output short; preserve diagnostics locally."""
from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run_logged(name, fn, *args, **kwargs):
    """Redirect Python progress messages to a local log; never suppress failures."""
    path = ROOT / 'local_logs' / f'{name}.log'
    path.parent.mkdir(exist_ok=True)
    print(f'Running {name}; progress: {path.relative_to(ROOT)}', flush=True)
    try:
        with path.open('a', encoding='utf-8') as log, redirect_stdout(log), redirect_stderr(log):
            return fn(*args, **kwargs)
    except Exception:
        print(f'{name} failed. See {path.relative_to(ROOT)} for diagnostics.', flush=True)
        raise


def completion(status, expected):
    """Single compact status line; missing runs remain missing, not zero scores."""
    completed = int((status.status == 'completed').sum())
    return f'{completed}/{expected} scheduled runs completed'
