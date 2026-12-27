"""Regeneration must work without existing figures, derived summaries or generator logs."""
from pathlib import Path
from shutil import copy2
import subprocess
import sys
from unittest.mock import patch

from PIL import Image
import pytest


@pytest.mark.parametrize('option,folder', [
    ([], 'artwork'),
    (['--png'], 'figures'),
    (['--earlier'], 'figures_earlier'),
])
def test_figures(tmp_path, option, folder):
    source = Path(__file__).resolve().parents[1]
    pub = tmp_path / 'publication'
    (pub / 'data').mkdir(parents=True)
    (tmp_path / 'data').mkdir()
    for script in (source / 'publication').glob('*.py'):
        copy2(script, pub)
    for name in ['data/comparison_panel.csv', 'publication/data/per_parent_task.csv',
                 'publication/data/input_errors.csv']:
        copy2(source / name, tmp_path / name)
    result = subprocess.run([sys.executable, '-B', str(pub / 'figures.py'), *option],
                            cwd=tmp_path, capture_output=True, text=True, check=True)
    assert len(result.stdout.splitlines()) == 1
    if not option:
        assert (pub / 'table_s3.csv').read_bytes() == (source / 'publication/table_s3.csv').read_bytes()
    expected = ['1', '2', '3', 'S1'] if option == ['--earlier'] else ['1', '2', '3', '4', 'S1']
    template = 'Figure_{}.png' if option else 'Fig{}.tif'
    assert set((pub / folder).iterdir()) == {pub / folder / template.format(n) for n in expected}
    for path in (pub / folder).iterdir():
        with Image.open(path) as image:
            if option:
                assert image.format == 'PNG' and image.width >= 2000
            else:
                assert image.format == 'TIFF' and image.mode == 'RGB'
                assert image.info['dpi'] == (1200, 1200) and image.width == 8220
                assert image.info['compression'] == 'tiff_lzw'
                if path.stem == 'Fig1':
                    assert 99 <= image.height / 1200 * 25.4 <= 101
                if path.stem == 'Fig2':
                    # Portrait panel with room for its caption on an A4 page.
                    assert 210 <= image.height / 1200 * 25.4 <= 230
            image.verify()


def test_parent_intervals(monkeypatch):
    """Reference rates and percentile limits from independent parent resampling."""
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / 'publication'))
    # The comparison suite also imports a module named report.
    with patch.dict(sys.modules):
        sys.modules.pop('report', None)
        from figures import panels, rate_intervals
        estimates = rate_intervals(panels()['Common (48)'])
    assert len(estimates) == 5 * (4 + 4) * 2
    assert all(0 <= lo <= point <= hi <= 100 for point, lo, hi in estimates.values())
    assert estimates['Scaffold-tuner', 'prefix_100'] == pytest.approx(
        (86.80556, 83.10185, 90.28356), abs=1e-5)
    assert estimates['LibInvent + RL', 'strict_prefix_1000'] == pytest.approx(
        (34.18210, 29.93827, 38.50309), abs=1e-5)


def test_final_summary(monkeypatch):
    """The common panel must match Table S2 (unique) and Table 1 (all outputs)."""
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / 'publication'))
    with patch.dict(sys.modules):
        sys.modules.pop('report', None)
        from figures import final_summary, panels
        data = final_summary(panels()['Common (48)'])
    assert data.round({'n_unique': 1, 'success': 2, 'strict_success': 2}).to_numpy().tolist() == [
        [267.8, 89.58, 34.95],
        [917.4, 89.27, 45.37],
        [840.8, 83.26, 38.27],
        [366.4, 87.19, 29.17],
        [5614.9, 89.58, 57.56],
    ]
