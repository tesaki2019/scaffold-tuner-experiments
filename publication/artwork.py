"""Draw full-width TIFFs directly from plot objects, never from preview PNGs."""
import gc

import matplotlib.pyplot as plt
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.text import Text
from PIL import Image

DPI = 1200
WIDTH = round(174 / 25.4 * DPI)  # 8,220 pixels at the selected full-page width.


def save(fig, path, preview_dpi):
    """Use the original PNG settings only for optional, archived layouts."""
    if path.suffix == '.png':
        fig.savefig(path, dpi=preview_dpi, facecolor='white')
        plt.close(fig)
        return

    # The archived panels use different logical canvas sizes. Scale typography
    # to the same physical width, keeping labels at least 8 pt at final size.
    gc.collect()  # Drop any previous Agg canvas before allocating the next.
    scale = WIDTH / DPI / fig.get_figwidth()
    for text in fig.findobj(Text):
        text.set_fontsize(max(8.0, text.get_fontsize() * scale))
    fig.set_size_inches(fig.get_size_inches() * scale, forward=False)
    fig.set_dpi(DPI)
    canvas = FigureCanvasAgg(fig)
    canvas.draw()
    with Image.frombuffer('RGBA', canvas.get_width_height(), canvas.buffer_rgba()) as rgba:
        with rgba.convert('RGB') as rgb:
            rgb.save(path, compression='tiff_lzw', dpi=(DPI, DPI))
    plt.close(fig)


def verify(path):
    """Fail before publishing an incomplete, downsampled or clipped plate."""
    gc.collect()
    with Image.open(path) as img:
        if (img.format != 'TIFF' or img.mode != 'RGB' or img.width != WIDTH
                or img.height / DPI * 25.4 > 234 or img.info.get('dpi') != (DPI, DPI)
                or img.n_frames != 1 or img.tag_v2.get(258) != (8, 8, 8)):
            raise ValueError(f'Unexpected artwork format: {path.name}')
        img.load()
        w, h = img.size
        for box in [(0, 0, w, 10), (0, h-10, w, h), (0, 0, 10, h), (w-10, 0, w, h)]:
            if img.crop(box).getextrema() != ((255, 255),) * 3:
                raise ValueError(f'Ink on outer margin: {path.name}')
        if min(img.convert('L').getextrema()) > 100:
            raise ValueError(f'Blank image: {path.name}')
