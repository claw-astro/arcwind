"""The arcwind plot style uses only font weights that matplotlib's fonts provide."""
import logging

import matplotlib
matplotlib.use("Agg")

from arcwind.plotting._style import plt


def test_style_no_font_warnings(caplog):
    p = plt()
    fig, ax = p.subplots()
    ax.set_xlabel(r"V$_{\rm LSR}$ (km s$^{-1}$) $\theta$")
    ax.set_title("arcwind")
    with caplog.at_level(logging.WARNING, logger="matplotlib.font_manager"):
        fig.canvas.draw()
    p.close(fig)
    assert not [r for r in caplog.records if "findfont" in r.getMessage()]
