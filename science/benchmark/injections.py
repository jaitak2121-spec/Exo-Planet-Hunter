"""Sample circular-orbit occultations on the original TESS integrations."""

from dataclasses import dataclass, replace
from hashlib import sha256
from itertools import product

import numpy as np
from scipy.constants import G

from science.detection.bls import phase_days
from science.benchmark.metrics import truth_coverage


@dataclass(frozen=True)
class Transit:
    period_days: float
    epoch_btjd: float
    depth_ppm: int
    density: float
    impact: float

    @property
    def radius(self):
        return np.sqrt(self.depth_ppm / 1e6)

    @property
    def semimajor_axis(self):
        return (G * self.density * 1000 * (self.period_days * 86400) ** 2 / (3 * np.pi)) ** (1 / 3)

    @property
    def duration_days(self):
        numerator = (1 + self.radius) ** 2 - self.impact ** 2
        denominator = self.semimajor_axis ** 2 - self.impact ** 2
        return float(self.period_days / np.pi * np.arcsin(np.sqrt(numerator / denominator)))


def transit_drop(time, transit, cadence_days, subsamples):
    """Geometric overlap of uniform discs, averaged over a rectangular exposure."""
    result = np.zeros_like(time, dtype=float)
    radius = transit.radius
    for offset in ((np.arange(subsamples) + 0.5) / subsamples - 0.5) * cadence_days:
        angle = phase_days(time + offset, transit.period_days, transit.epoch_btjd) * 2 * np.pi / transit.period_days
        separation = np.hypot(transit.semimajor_axis * np.sin(angle), transit.impact * np.cos(angle))
        front = np.abs(angle) < np.pi / 2
        full = front & (separation <= 1 - radius)
        partial = front & (separation > 1 - radius) & (separation < 1 + radius)
        z = separation[partial]
        planet_angle = np.arccos(np.clip((z * z + radius * radius - 1) / (2 * z * radius), -1, 1))
        star_angle = np.arccos(np.clip((z * z + 1 - radius * radius) / (2 * z), -1, 1))
        chord = np.sqrt(np.maximum(0, (-z + radius + 1) * (z + radius - 1)
                                    * (z - radius + 1) * (z + radius + 1)))
        result[full] += radius ** 2
        result[partial] += (radius ** 2 * planet_angle + star_angle - chord / 2) / np.pi
    return result / subsamples


def inject(observation, flux_column, transit, continuum, cadence_days, subsamples):
    decrement = transit_drop(observation.time, transit, cadence_days, subsamples)
    photometry = {**observation.photometry,
                  flux_column: observation.photometry[flux_column] - continuum * decrement}
    return replace(observation, photometry=photometry)


def gap_geometry(prepared, minimum_gap):
    left = np.array([row["left_btjd"] for row in prepared.summary["gaps"]
                     if row["duration_days"] > minimum_gap])
    right = np.array([row["right_btjd"] for row in prepared.summary["gaps"]
                      if row["duration_days"] > minimum_gap])
    return left, right


def gap_distance(time, edges):
    return np.min(np.abs(np.asarray(time)[..., None] - edges), axis=-1) if edges.size else np.full(np.shape(time), np.inf)


def plans(prepared, target, conf, mode):
    settings = conf["injections"]
    left, right = gap_geometry(prepared, conf["evaluation"]["gap_minimum_days"])
    near_edges = np.r_[left, right]
    far_edges = np.r_[near_edges, prepared.time[0], prepared.time[-1]]
    inside = prepared.time[gap_distance(prepared.time, far_edges) >= settings["interior_minimum_days"]]
    prefix = "smoke_" if mode == "smoke" else ""
    for depth, period in product(settings[prefix + "depths_ppm"], settings[prefix + "periods_days"]):
        key = f"{settings['seed']}:{target['tic']}:{depth}:{period}"
        seed = int.from_bytes(sha256(key.encode()).digest()[:8], "big")
        rng = np.random.default_rng(seed)
        geometry = Transit(period, 0.0, depth, float(rng.choice(settings["stellar_densities"])),
                           float(rng.uniform(settings["impact_min"], settings["impact_max"])))
        edge_anchor = None
        if near_edges.size:
            index = int(rng.integers(len(near_edges)))
            direction = -1 if index < len(left) else 1
            edge_anchor = float(near_edges[index] + direction * geometry.duration_days / 4)
        interior_anchor = float(rng.choice(inside)) if inside.size else None
        for arm, anchor in (("edge", edge_anchor), ("interior", interior_anchor)):
            yield f"{target['tic']}-{depth}-{period}-{arm}", arm, replace(geometry, epoch_btjd=anchor), near_edges


def preservation(control, injected, transit, edges, search, cadence_days, subsamples):
    """Paired local regression separates detrending loss from BLS shape mismatch."""
    time = control.time
    if not np.array_equal(time, injected.time):
        raise ValueError("Injected and control search time arrays differ")
    drop = transit_drop(time, transit, cadence_days, subsamples)
    difference = control.flux - injected.flux
    width = transit.duration_days
    phase = phase_days(time, transit.period_days, transit.epoch_btjd)
    cycles = np.rint((time - transit.epoch_btjd) / transit.period_days).astype(int)
    truth_events = truth_coverage(time, transit.period_days, transit.epoch_btjd, width,
                                  search["minimum_cadences_per_event"])
    output = []
    for cycle in truth_events:
        local = (cycles == cycle) & (np.abs(phase) <= 2 * width)
        x, y = drop[local], difference[local]
        if (x > 0).sum() < 5 or (x == 0).sum() < 5:
            continue
        x_center = x - x.mean()
        slope = np.dot(x_center, y) / np.dot(x_center, x_center)
        center = transit.epoch_btjd + cycle * transit.period_days
        distance = float(gap_distance(center, edges)) * 24
        output.append({"cycle": int(cycle), "epoch_btjd": float(center), "preservation": float(slope),
                       "gap_distance_hours": distance if np.isfinite(distance) else None,
                       "in_transit_template_cadences": int((x > 0).sum())})
    distances = gap_distance(transit.epoch_btjd + truth_events * transit.period_days, edges)
    closest = float(np.min(distances) * 24) if len(distances) and edges.size else None
    return output, closest
