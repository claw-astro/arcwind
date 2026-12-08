"""PV-diagram figures: one diagram, a grid of cuts, a high-contrast gallery, and
longitudinal slits along the wind axis (one, a grid, and a stack near the axis)."""
from __future__ import annotations

import numpy as np

from ..pv import contour_levels, longitudinal_ridge, stack_longitudinal
from ._style import cut_label, draw_curve, finish, grid, label_grid, plt, tidy_grid_ticks

__all__ = ["plot_pv", "plot_pv_grid", "plot_gallery", "plot_longitudinal",
           "plot_longitudinal_grid", "plot_longitudinal_stack"]


def plot_pv(pv, ax=None, contours=True, show_mask=False, cmap="magma", gamma=0.5,
            start_sigma=5.0, step_sigma=5.0, model=None, trace=None, xlim=None, vlim=None,
            save=None):
    """Show one :class:`~arcwind.pv.PVDiagram`.

    Parameters
    ----------
    pv : PVDiagram
    ax : matplotlib Axes, optional
    contours : bool
        Contours from ``start_sigma`` in steps of ``step_sigma`` x rms.
    show_mask : bool
        Outline the pixels excluded from the trace (cyan).
    cmap, gamma : str, float
        Color map and power-law stretch.
    model : ModelCurve, FitResult or list, optional
        Curve(s) to overlay (a FitResult is evaluated at ``pv.y0``).
    trace : Trace, optional
        Trace points to overlay.
    xlim, vlim : tuple, optional
    save : str, optional
        File to write.

    Returns
    -------
    matplotlib Axes

    Examples
    --------
    >>> ax = cube.pv(1.0).plot(show_mask=True, model=result)     # doctest: +SKIP
    """
    from matplotlib.colors import PowerNorm
    p = plt()
    if ax is None:
        fig, ax = p.subplots(figsize=(5, 4))
    d = pv.data
    ax.imshow(np.clip(d, 0, None), origin="lower", aspect="auto", extent=pv.extent, cmap=cmap,
              interpolation="nearest",
              norm=PowerNorm(gamma, vmin=0, vmax=max(np.nanmax(d), 5 * pv.rms)))
    if contours:
        lev = contour_levels(pv.rms, np.nanmax(d), start_sigma, step_sigma)
        ax.contour(pv.x, pv.v, d, levels=lev, colors="w", linewidths=0.35, alpha=0.8)
    if show_mask and pv.excluded is not None:
        ax.contour(pv.x, pv.v, pv.excluded.astype(float), levels=[0.5], colors="c",
                   linewidths=0.5)
    if trace is not None and trace.n:
        wl = np.abs(np.asarray(trace.side)) == 2       # wall points (mode="ring")
        ax.errorbar(trace.x[~wl], trace.v[~wl], yerr=trace.err[~wl], fmt="o", ms=3,
                    color="k", mfc="k", mec="k", lw=0.6, capsize=1.5, zorder=5)
        if wl.any():
            ax.errorbar(trace.x[wl], trace.v[wl], xerr=trace.xerr[wl], fmt="s", ms=3,
                        color="k", mfc="w", mec="k", lw=0.6, capsize=1.5, zorder=5)
    for m in ([] if model is None else (model if isinstance(model, (list, tuple)) else [model])):
        c = m.curve(pv.y0) if hasattr(m, "curve") else m
        draw_curve(ax, c, color="lime", lw=1.0)
    ax.text(0.03, 0.95, cut_label(pv.y0, pv.zc_au), transform=ax.transAxes, color="w",
            va="top", fontsize="x-small")
    if xlim:
        ax.set_xlim(*xlim)
    if vlim:
        ax.set_ylim(*vlim)
    ax.set_xlabel("X (arcsec)")
    ax.set_ylabel(r"$V_{\rm LSR}$ (km s$^{-1}$)")
    finish(ax.figure, save)
    return ax


def plot_pv_grid(cube, y_offsets=None, result=None, show_mask=False, ncols=None, save=None):
    """Transverse PV diagrams of many cuts (Louvet+2018 Fig. 7 style).

    Parameters
    ----------
    cube : WindCube
    y_offsets : array-like, optional
        Default: ``plot.pv_grid_offsets_arcsec`` or the fit cuts.
    result : FitResult, optional
        Model curve to overlay on the cuts with y0 > 0.
    show_mask : bool
    ncols : int, optional

    Returns
    -------
    Figure
    """
    cfg = cube.config
    pc = cfg.plot
    from ..config import _offsets
    ys = (np.atleast_1d(y_offsets) if y_offsets is not None else
          (_offsets(pc.pv_grid_offsets_arcsec) if pc.pv_grid_offsets_arcsec is not None
           else cfg.y_offsets))
    fig, axs = grid(len(ys), ncols or pc.ncols)
    for ax, y0 in zip(axs.flat, ys):
        pv = cube.pv(y0, with_mask=show_mask)
        model = [result] if (result is not None and y0 > 0) else None
        plot_pv(pv, ax=ax, show_mask=show_mask, cmap=pc.cmap, start_sigma=pc.contour_start_sigma,
                step_sigma=pc.contour_step_sigma, model=model)
        ax.plot(0, cube.vsys, "+", color="cyan", ms=8, mew=1.2)
        ax.set_xlabel("")
        ax.set_ylabel("")
    a0 = axs.flat[0]
    a0.set_xlim(*(pc.xlim or (cube.x[0], cube.x[-1])))
    if pc.vlim:
        a0.set_ylim(*pc.vlim)
    tidy_grid_ticks(axs)
    fig.supxlabel("X: distance to the wind axis (arcsec)")
    fig.supylabel(r"$V_{\rm LSR}$ (km s$^{-1}$)")
    fig.suptitle(f"{cfg.source.name}: transverse PV diagrams (contours from "
                 f"{pc.contour_start_sigma:g} sigma; + = (0, Vsys))", fontsize="small")
    fig.subplots_adjust(wspace=0.04, hspace=0.04)
    return finish(fig, save, cfg.output.dpi)


def plot_gallery(cube, y_offsets=None, result=None, n_boot_curves=0, gamma=0.5,
                 contour_sigma=3.0, cmap="Greys", common_scale=False, show_mask=False,
                 ncols=4, panel=(3.0, 2.5), seed=42, save=None):
    """High-contrast gallery of transverse PV diagrams along the wind.

    Parameters
    ----------
    cube : WindCube
    y_offsets : array-like, optional
        Default: the fit cuts.
    result : FitResult, optional
        Model curve (red) and ring center (x); ``n_boot_curves`` bootstrap curves (gold).
    gamma : float
        Power-law stretch.
    contour_sigma : float
        First contour and half the step, in units of the rms.
    common_scale : bool
        One intensity scale for all panels (default: each panel to its peak).

    Returns
    -------
    Figure
    """
    from matplotlib.colors import PowerNorm
    cfg = cube.config
    ys = np.atleast_1d(y_offsets) if y_offsets is not None else cfg.y_offsets
    pvs = {y: cube.pv(y, with_mask=show_mask) for y in ys}
    gmax = max(np.nanmax(p.data) for p in pvs.values())
    fig, axs = grid(len(ys), ncols, panel)
    xl = cfg.plot.xlim or (cube.x[0], cube.x[-1])
    rng = np.random.default_rng(seed)
    draws = result.draws() if (result is not None and n_boot_curves) else None
    for ax, y0 in zip(axs.flat, ys):
        pv = pvs[y0]
        vmax = 0.6 * (gmax if common_scale else np.nanmax(pv.data))
        ax.imshow(np.clip(pv.data, 0, None), origin="lower", aspect="auto", extent=pv.extent,
                  cmap=cmap, norm=PowerNorm(gamma, vmin=0, vmax=vmax), interpolation="nearest",
                  rasterized=True)
        lev = contour_levels(pv.rms, np.nanmax(pv.data), contour_sigma, 2 * contour_sigma)
        ax.contour(pv.x, pv.v, pv.data, levels=lev, colors="0.45", linewidths=0.35)
        if show_mask and pv.excluded is not None:
            ax.contour(pv.x, pv.v, pv.excluded.astype(float), levels=[0.5], colors="c",
                       linewidths=0.5)
        if result is not None and y0 > 0:
            if draws is not None:
                for k in rng.choice(len(draws), size=n_boot_curves,
                                    replace=len(draws) < n_boot_curves):
                    draw_curve(ax, result.curve(y0, draws[k]), color="gold", lw=0.4, alpha=0.4)
            draw_curve(ax, result.curve(y0), color="tab:red", lw=1.2)
            rg = result.ring_at(y0)
            ax.plot(rg["xc"] / cube.dist, rg["vcent"], "x", color="tab:red", ms=6, mew=1.5)
        ax.axvline(0, color="0.6", lw=0.5, ls=":")
        ax.axhline(cube.vsys, color="0.6", lw=0.5, ls=":")
        ax.text(0.04, 0.95, f"y = {y0:+.2f}″\nz ≈ {cube.zc_au(y0):.0f} au",
                transform=ax.transAxes, va="top", fontsize="x-small",
                bbox=dict(fc="w", ec="none", alpha=0.75, pad=1.5))
        ax.set_xlim(*xl)
        if cfg.plot.vlim:
            ax.set_ylim(*cfg.plot.vlim)
        ax.tick_params(top=False, right=False, direction="out", labelsize=8)
    tidy_grid_ticks(axs)
    fig.subplots_adjust(wspace=0.05, hspace=0.07)
    label_grid(fig, axs, "distance to the wind axis, X (arcsec)", r"velocity (km s$^{-1}$)",
               f"{cfg.source.name}: transverse PV diagrams along the wind")
    return finish(fig, save, cfg.output.dpi)


# ------------------------------------------------------------------ longitudinal
def _shade(cube, shade_kms):
    if isinstance(shade_kms, str):
        if shade_kms != "auto":
            raise ValueError("shade_kms must be 'auto', None or a list of (v1, v2)")
        return cube.foreground_ranges()
    return list(shade_kms or [])


def _model_y(result, y):
    """Heights > 0 at which a model is evaluated on a longitudinal slit."""
    yy = np.asarray(y, float)
    return yy[yy > 0]


def plot_longitudinal(lpv, ax=None, contours=True, cmap="magma", gamma=0.5, start_sigma=5.0,
                      step_sigma=5.0, model=None, vsys=None, shade_kms=None, ridge=None,
                      label=True, xlim=None, vlim=None, save=None):
    """Show one :class:`~arcwind.pv.LongitudinalPV` (velocity against position
    along the wind axis).

    Parameters
    ----------
    lpv : LongitudinalPV
    ax : matplotlib Axes, optional
    contours : bool
        Contours from ``start_sigma`` in steps of ``step_sigma`` x rms.
    cmap, gamma : str, float
        Color map and power-law stretch.
    model : FitResult or (y, v), optional
        Model branches to overlay (a FitResult is evaluated with
        :meth:`~arcwind.FitResult.longitudinal_curve` at ``lpv.x0``): solid, the
        upper branch; dashed, the lower one.
    vsys : float, optional
        Draws a cross at the disk center (y = 0) and Vsys.
    shade_kms : list of (float, float), optional
        Velocity ranges to shade (e.g. a foreground cloud).
    ridge : ndarray (n, 3), optional
        Points (y, v) to mark, e.g. :func:`~arcwind.pv.longitudinal_ridge`.
    label : bool
        Write the offset ``x0`` in the panel.
    xlim, vlim : tuple, optional
    save : str, optional

    Returns
    -------
    matplotlib Axes

    Examples
    --------
    >>> ax = cube.longitudinal_pv(0.1).plot(model=result, vsys=cube.vsys)   # doctest: +SKIP
    """
    from matplotlib.colors import PowerNorm
    p = plt()
    if ax is None:
        fig, ax = p.subplots(figsize=(5, 4))
    d = lpv.data
    vmax = max(np.nanmax(d) if np.any(np.isfinite(d)) else 0.0, 5 * lpv.rms)
    ax.imshow(np.clip(np.nan_to_num(d), 0, None), origin="lower", aspect="auto",
              extent=lpv.extent, cmap=cmap, interpolation="nearest",
              norm=PowerNorm(gamma, vmin=0, vmax=vmax), rasterized=True)
    if contours:
        lev = contour_levels(lpv.rms, np.nanmax(d), start_sigma, step_sigma)
        ax.contour(lpv.y, lpv.v, np.nan_to_num(d), levels=lev, colors="w", linewidths=0.35,
                   alpha=0.8)
    for v1, v2 in (shade_kms or []):
        ax.axhspan(v1, v2, color="c", alpha=0.15, lw=0)
    if model is not None:
        ym, vm = (model.longitudinal_curve(lpv.x0, y=_model_y(model, lpv.y))
                  if hasattr(model, "longitudinal_curve") else model)
        ax.plot(ym, vm[:, 0], color="lime", lw=1.0)
        ax.plot(ym, vm[:, 1], color="lime", lw=1.0, ls="--")
    if ridge is not None and len(ridge):
        ax.plot(ridge[:, 0], ridge[:, 1], "o", ms=3.5, mfc="none", mec="w", mew=1.0)
    if vsys is not None:
        ax.plot(0, vsys, "+", color="cyan", ms=8, mew=1.2)
    if label:
        ax.text(0.03, 0.95, f'x = {lpv.x0:+.2f}"', transform=ax.transAxes, color="w", va="top",
                fontsize="x-small")
    ax.set_xlim(*(xlim or (lpv.y[0], lpv.y[-1])))
    if vlim:
        ax.set_ylim(*vlim)
    ax.set_xlabel("Y: position along the wind axis (arcsec)")
    ax.set_ylabel(r"$V_{\rm LSR}$ (km s$^{-1}$)")
    finish(ax.figure, save)
    return ax


def plot_longitudinal_grid(cube, x_offsets=None, result=None, width=None, shade_kms=None,
                           ncols=5, panel=(2.6, 2.3), vlim=None, save=None):
    """Longitudinal PV diagrams across the wind (Louvet et al. 2018, Fig. A.3):
    one slit along the axis per offset ``x0``, from +X (top left) to -X.

    Parameters
    ----------
    cube : WindCube
    x_offsets : array-like, optional
        Default: :meth:`WindCube.longitudinal_offsets` (every beam across the axis,
        out to half the grid's half-width).
    result : FitResult, optional
        Model branches to overlay (:meth:`~arcwind.FitResult.longitudinal_curve`).
    width : float, optional
        Slit width; default: the beam across the axis.
    shade_kms : list of (float, float) or 'auto', optional
        Velocity ranges to shade; 'auto': :meth:`WindCube.foreground_ranges`.
    ncols : int
    vlim : tuple, optional
        Default: ``plot.vlim``.

    Returns
    -------
    Figure
    """
    cfg = cube.config
    pc = cfg.plot
    xs = np.atleast_1d(x_offsets) if x_offsets is not None else cube.longitudinal_offsets()
    shade = _shade(cube, shade_kms)
    fig, axs = grid(len(xs), ncols, panel)
    for ax, x0 in zip(axs.flat, xs):
        lpv = cube.longitudinal_pv(float(x0), width=width)
        plot_longitudinal(lpv, ax=ax, cmap=pc.cmap, start_sigma=pc.contour_start_sigma,
                          step_sigma=pc.contour_step_sigma, model=result, vsys=cube.vsys,
                          shade_kms=shade)
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.tick_params(labelsize=8)
    vl = vlim or pc.vlim
    if vl:
        axs.flat[0].set_ylim(*vl)
    fig.subplots_adjust(wspace=0.04, hspace=0.05)
    title = (f"{cfg.source.name}: longitudinal PV diagrams (contours from "
             f"{pc.contour_start_sigma:g} sigma; + = (0, Vsys)")
    if result is not None:
        title += "; green: model, solid upper and dashed lower branch"
    label_grid(fig, axs, "Y: position along the wind axis (arcsec)",
               r"$V_{\rm LSR}$ (km s$^{-1}$)", title + ")")
    return finish(fig, save, cfg.output.dpi)


def plot_longitudinal_stack(cube, result=None, x_max=None, dy=0.2, width=None, shade_kms=None,
                            v_range=None, snr_min=4.0, vlim=None, save=None):
    """The longitudinal slits within ``x_max`` of the axis averaged and binned along
    the axis, with the velocity of the emission peak at each height (white
    circles, :func:`~arcwind.pv.longitudinal_ridge`) and the model branches of
    ``result`` (green; the median over the slits averaged).

    Parameters
    ----------
    cube : WindCube
    result : FitResult, optional
    x_max : float, optional
        Slits with ``|x0| <= x_max`` (from :meth:`WindCube.longitudinal_offsets`) are
        averaged; default: a quarter of ``grid.x_half_width_arcsec``.
    dy : float
        Bin size along the axis (arcsec).
    shade_kms : list of (float, float) or 'auto', optional
        Velocity ranges shaded and left out of the peak search.
    v_range : (float, float), optional
        Velocities searched for the peak; default: ``vsys + mask.vrel_range_kms``
        (all velocities if that is not set).
    snr_min : float
        Peaks below this S/N are not shown.

    Returns
    -------
    Figure
        With ``fig.stack`` (the binned stack), ``fig.ridge`` (y, v_peak, snr) and
        ``fig.x_offsets`` (the slits averaged).
    """
    cfg = cube.config
    pc = cfg.plot
    x_max = 0.25 * cfg.grid.x_half_width_arcsec if x_max is None else x_max
    xs = [x for x in cube.longitudinal_offsets() if abs(x) <= x_max + 1e-9]
    st = stack_longitudinal([cube.longitudinal_pv(float(x), width=width) for x in xs])
    if dy:
        st = st.rebin(dy)
    shade = _shade(cube, shade_kms)
    vr = v_range
    if vr is None and cfg.mask.vrel_range_kms is not None:
        vr = tuple(cube.vsys + np.asarray(cfg.mask.vrel_range_kms, float))
    ridge = longitudinal_ridge(st, v_range=vr, exclude_kms=shade, snr_min=snr_min)
    p = plt()
    fig, ax = p.subplots(figsize=(7.5, 4.8))
    model = None
    if result is not None:
        ym = _model_y(result, st.y)
        with np.errstate(all="ignore"):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                vm = np.nanmedian([result.longitudinal_curve(float(x), y=ym)[1] for x in xs],
                                  axis=0)
        model = (ym, vm)
        if result.traces:
            ax.axvline(max(result.traces), color="0.7", ls=":", lw=0.8)
    plot_longitudinal(st, ax=ax, cmap=pc.cmap, start_sigma=3.0, step_sigma=3.0, model=model,
                      vsys=cube.vsys, shade_kms=shade, ridge=ridge, label=False,
                      vlim=vlim or pc.vlim)
    ax.set_title(f'{cfg.source.name}: slits within {x_max:g}" of the axis averaged, '
                 f'{dy:g}" bins (contours from 3 sigma)', fontsize="small")
    fig.stack, fig.ridge, fig.x_offsets = st, ridge, np.array(xs)
    return finish(fig, save, cfg.output.dpi)
