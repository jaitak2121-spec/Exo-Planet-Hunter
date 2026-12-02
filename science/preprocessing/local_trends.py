"""Running locations based on observed timestamps within one segment."""

from bisect import bisect_left, insort

import numpy as np


def truncated_median(time, values, half_window):
    left = np.searchsorted(time, time - half_window, side="left")
    right = np.searchsorted(time, time + half_window, side="right")
    active = []
    start = stop = 0
    trend = np.empty_like(values)
    for index, (lo, hi) in enumerate(zip(left, right)):
        while stop < hi:
            insort(active, values[stop])
            stop += 1
        while start < lo:
            active.pop(bisect_left(active, values[start]))
            start += 1
        middle = len(active) // 2
        trend[index] = active[middle] if len(active) % 2 else (active[middle - 1] + active[middle]) / 2
    return trend


def _biweight_location(values, tuning):
    center = np.median(values)
    mad = np.median(np.abs(values - center))
    if mad == 0:
        return center
    for _ in range(2):
        u = (values - center) / (tuning * mad)
        selected = np.abs(u) < 1
        weights = (1 - u[selected] ** 2) ** 2
        if weights.size:
            center = np.average(values[selected], weights=weights)
    return center


def biweight_trend(time, values, half_window, anchor_days, tuning):
    anchors = np.r_[np.arange(time[0], time[-1], anchor_days), time[-1]]
    left = np.searchsorted(time, anchors - half_window, side="left")
    right = np.searchsorted(time, anchors + half_window, side="right")
    location = [_biweight_location(values[lo:hi], tuning) for lo, hi in zip(left, right)]
    return np.interp(time, anchors, location)
