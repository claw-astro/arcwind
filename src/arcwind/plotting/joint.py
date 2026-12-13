"""Figures of joint fits (:mod:`arcwind.joint`)."""
from __future__ import annotations

import numpy as np

from ._style import finish, plt

__all__ = ["plot_joint_rotation"]

_DCOL = ["tab:blue", "tab:purple", "tab:green", "tab:orange", "tab:brown"]
_DMRK = ["o", "s", "D", "^", "v"]


def plot_joint_rotation(joint, profiles=None, z=None, save=None):
    """Rotation of a joint fit vs height, with the cuts of every dataset.

    Panels: (1) specific angular momentum j = R V_phi, (2) V_phi = j/R. The red
    curve and band are the joint j(z) law and its 16-84% range
    (:meth:`~arcwind.JointFitResult.profiles`: bootstrap samples, else draws from
    the covariance kept within the parameter bounds). Symbols are j fitted to each
    cut alone with the joint geometry and velocity law held fixed
    (:func:`~arcwind.rotation_per_cut` on
    :meth:`~arcwind.JointFitResult.result_for`), one color per dataset; open
    symbols are cuts the model fits poorly. Dotted lines: the Keplerian value at
    the cone radius, for scale. Heights outside the cuts of all datasets are
    shaded (the law is extrapolated there).

    Parameters
    ----------
    joint : JointFitResult
    profiles : list of RotationProfile, optional
        One per dataset (default: computed here).
    z : array-like, optional
        Heights (au) of the curves.
    save : str, optional

    Returns
    -------
    Figure
    """
    from ..constants import GM_SUN_AU_KMS2 as GM_SUN
    from ..rotation import rotation_per_cut
    p = plt()
    res = [joint.result_for(i) for i in range(len(joint.datasets))]
    if profiles is None:
        profiles = []
        for r in res:
            try:
                profiles.append(rotation_per_cut(r))
            except ValueError:
                profiles.append(None)
    zc = np.concatenate([[r.geometry.zc_au(y) for y in r.traces] for r in res])
    zlo, zhi = zc.min(), zc.max()
    if z is None:
        z = np.linspace(0.85 * zlo, 1.1 * zhi, 200)
    z = np.asarray(z, float)
    P = joint.profiles(z)
    g = res[0].geometry
    gm = GM_SUN * g.mstar_msun if g.mstar_msun else None
    fig, axs = p.subplots(1, 2, figsize=(10, 3.9))
    lims = []
    for ax, q in zip(axs, ("j", "Vphi")):
        ax.axhline(0, color="k", lw=0.6)
        ax.fill_between(z, P[q + "_lo"], P[q + "_hi"], color="tab:red", alpha=0.22, lw=0)
        ax.plot(z, P[q], color="tab:red", lw=1.6,
                label="joint fit, 16-84%" if ax is axs[0] else None)
        vals = [P[q], P[q + "_lo"], P[q + "_hi"]]
        for k, (prof, d) in enumerate(zip(profiles, joint.datasets)):
            if prof is None:
                continue
            col, mk = _DCOL[k % len(_DCOL)], _DMRK[k % len(_DMRK)]
            v = prof.j if q == "j" else prof.Vphi
            e = prof.j_err if q == "j" else prof.Vphi_err
            good = ~prof.poor
            ax.errorbar(prof.z[good], v[good], yerr=e[good], fmt=mk, color=col, mec=col,
                        ms=5, capsize=2, lw=0.8, label=f"{d.label}, per cut" if ax is axs[0] else None)
            if prof.poor.any():
                ax.errorbar(prof.z[~good], v[~good], yerr=e[~good], fmt=mk, color=col, mfc="none",
                            mec=col, ms=5, capsize=2, lw=0.6, alpha=0.7)
            vals += [(v - e)[good], (v + e)[good]]
        if gm:
            for sgn in (1, -1):
                kep = np.sqrt(gm * P["R"]) if q == "j" else np.sqrt(gm / P["R"])
                ax.plot(z, sgn * kep, color="0.4", ls=":", lw=1.0,
                        label="Keplerian at R(z)" if (sgn > 0 and ax is axs[0]) else None)
        lo = min(np.nanmin(np.concatenate(vals)), 0.0)
        hi = max(np.nanmax(np.concatenate(vals)), 0.0)
        pad = 0.08 * (hi - lo or 1.0)
        lims.append((lo - pad, hi + pad))
        for a, b in ((z[0], zlo), (zhi, z[-1])):
            if b > a:
                ax.axvspan(a, b, color="0.92", lw=0, zorder=0)
        ax.set_xlim(z[0], z[-1])
        ax.set_xlabel("height z (au)")
    for ax, lim in zip(axs, lims):
        ax.set_ylim(*lim)
    if any(pr is not None and pr.poor.any() for pr in profiles):
        axs[0].plot([], [], "o", mfc="none", mec="0.4", label="cut fitted poorly")
    h, lab = axs[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=min(len(lab), 5), fontsize="x-small",
               numpoints=1, frameon=False)
    axs[0].set_ylabel(r"$j = R\,V_\phi$ (au km s$^{-1}$)")
    axs[1].set_ylabel(r"$V_\phi$ (km s$^{-1}$)")
    axs[0].set_title("specific angular momentum", fontsize="small")
    axs[1].set_title("rotation velocity", fontsize="small")
    names = " + ".join(d.label for d in joint.datasets)
    fig.suptitle(f"joint fit of {names}: geometry and velocities shared", fontsize="small")
    fig.tight_layout(rect=(0, 0.08, 1, 0.95))
    return finish(fig, save)
