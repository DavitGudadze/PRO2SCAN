"""Geometric helper functions for PRO2SCAN (Fibonacci sphere, centroids, peak-finding)."""

import math


def dist3d(a: tuple, b: tuple) -> float:
    return math.dist(a, b)


def centroid(coords: list) -> tuple:
    if not coords: return (0.0, 0.0, 0.0)
    return tuple(sum(c) / len(coords) for c in zip(*coords))


def normalise(values: list) -> list:
    if not values: return []
    lo, span = min(values), max(values) - min(values)
    return [0.0] * len(values) if span < 1e-9 else [(v - lo) / span for v in values]


def moving_average(signal: list, window: int) -> list:
    half, n = window // 2, len(signal)
    return [sum(signal[max(0, i - half) : min(n, i + half + 1)]) / (min(n, i + half + 1) - max(0, i - half)) for i in range(n)]


def find_peaks(signal: list, min_dist: int = 2) -> list:
    raw = [(i, val) for i, val in enumerate(signal) if 0 < i < len(signal) - 1 and signal[i-1] < val > signal[i+1]]
    kept = []
    for p in sorted(raw, key=lambda x: -x[1]):
        if not any(abs(p[0] - k[0]) < min_dist for k in kept): kept.append(p)
    return kept


def fibonacci_sphere(n: int) -> list:
    if n <= 0: return []
    if n == 1: return [(0.0, 1.0, 0.0)]
    golden = math.pi * (3 - math.sqrt(5))
    return [
        (math.sqrt(max(0, 1 - (y := 1 - (i / (n - 1)) * 2)**2)) * math.cos(golden * i), y,
         math.sqrt(max(0, 1 - y**2)) * math.sin(golden * i))
        for i in range(n)
    ]
