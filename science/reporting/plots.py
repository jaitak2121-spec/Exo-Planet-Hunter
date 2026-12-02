"""Publication-style static figures from the measured cadence arrays."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
import numpy as np


def raw_plot(obs, path):
    fig, axes = plt.subplots(2, 1, figsize=(11, 6), sharex=True, layout="constrained")
    for ax, name in zip(axes, ("SAP_FLUX", "PDCSAP_FLUX")):
        flux = obs.photometry[name]
        shown = np.isfinite(obs.time) & np.isfinite(flux)
        for flagged, color, label in [(False, "#245789", "Quality zero"), (True, "#aa5718", "Quality flagged")]:
            mask = shown & ((obs.quality != 0) == flagged)
            ax.scatter(obs.time[mask], flux[mask], s=2, color=color, alpha=0.65,
                       linewidths=0, label=f"{label} ({mask.sum():,})")
        ax.set_ylabel(f"{name}\n(electrons/s)")
        ax.grid(alpha=0.16)
        ax.legend(loc="lower right", markerscale=2.5, framealpha=0.95)
    axes[-1].set_xlabel("Time (BTJD = BJD TDB − 2,457,000)")
    fig.suptitle(f"TESS SPOC original photometry | TIC {obs.headers['TICID']} | Sector {obs.headers['SECTOR']}")
    fig.savefig(path, dpi=170)
    plt.close(fig)


def detection_plot(prepared, candidate, arrays, path):
    fig, axes = plt.subplots(2, 2, figsize=(12, 7), layout="constrained")
    curve, spectrum, folded, residual = axes.flat
    curve.scatter(prepared.time, prepared.flux, s=1.3, color="#245789", alpha=0.55, linewidths=0)
    curve.set(xlabel="Time (BTJD)", ylabel="Detrended relative flux", title="Detrended photometry")
    spectrum.plot(arrays["period_days"], arrays["power"], color="#245789", lw=0.8)
    period = candidate["period_days"]
    spectrum.axvline(period, color="#aa5718", ls="--", label=f"Peak {period:.6f} d")
    spectrum.set(xscale="log", xlabel="Trial period (days)", ylabel="Log-likelihood improvement", title="Blind BLS periodogram")
    ticks = [tick for tick in (0.5, 1, 2, 4, 8, 16, 32)
             if arrays["period_days"].min() <= tick <= arrays["period_days"].max() * 1.01]
    spectrum.set_xticks(ticks, labels=[str(tick) for tick in ticks])
    spectrum.xaxis.set_minor_formatter(NullFormatter())
    spectrum.legend(frameon=False)
    hours = arrays["phase_days"] * 24
    order = np.argsort(hours)
    for ax, values in ((folded, prepared.flux), (residual, prepared.flux - arrays["model_flux"])):
        ax.scatter(hours, values, s=1.6, color="#245789", alpha=0.35, linewidths=0)
        ax.set_xlabel("Time from fitted mid-transit (hours)")
        ax.set_xlim(-min(2 * candidate["duration_hours"], period * 12),
                    min(2 * candidate["duration_hours"], period * 12))
    folded.plot(hours[order], arrays["model_flux"][order], color="#aa5718", lw=1.4, label="BLS box model")
    folded.legend(frameon=False)
    folded.set(title="Transit-centered fold", ylabel="Detrended relative flux")
    residual.axhline(0, color="#aa5718", lw=1)
    residual.set(title="Box-model residuals", ylabel="Relative flux residual")
    for ax in axes.flat:
        ax.grid(alpha=0.16)
    fig.savefig(path, dpi=170)
    plt.close(fig)
