"""Regeneration must work without existing figures, derived summaries or generator logs."""
from pathlib import Path
from shutil import copy2
import subprocess
import sys

from PIL import Image
import pytest


@pytest.mark.parametrize('option,folder,count', [
    ([], 'artwork', 5),
    (['--png'], 'figures', 5),
    (['--earlier'], 'figures_earlier', 4),
])
def test_figures(tmp_path, option, folder, count):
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
    expected = ['1', '2', '3', 'S1', 'S2'][:count]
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
            image.verify()
