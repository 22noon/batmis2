"""sizing.py: how many reads a timing run gets, shared by bench.py and edit_score.py.

A series is one read set, tool, mode and thread count, run with K going up. Each run should take
between min_s and the time limit, aiming at target_s (wall time, start-up included):

  predict_cost   the per-read cost at K from the series' measured runs below K: the cost at the
                 highest measured K, times the growth per K seen between the two highest (or the
                 calibration's, with one point), clamped to [GROWTH_MIN, GROWTH_MAX] per K
  reads_for_cost the ladder step that fits target_s at that cost (the whole set when it fits)
  resize_after_probe   a larger size when the probe (the warm-up) ran shorter than min_s
  after_timeout  a tenth of the reads, for one retry of a run that timed out

Costs are seconds per read at the run's thread count, start-up excluded: (wall - startup) / reads.
"""

GROWTH_MIN, GROWTH_MAX = 1.5, 20.0


def on_ladder(want, ladder, floor, total):
    """The largest ladder step at most `want` (at least `floor`), or the whole set when it fits."""
    if total and want >= total:
        return total
    n = floor
    for step in ladder:
        if step <= want:
            n = max(n, step)
    return min(n, total) if total else n


def run_cost(wall_s, startup_s, reads):
    """Seconds per read of a finished run, start-up excluded (never below a microsecond's
    hundredth, so that a run shorter than its start-up still gives a usable number)."""
    return max(1e-8, (wall_s - startup_s) / max(1, reads))


def predict_cost(points, k, cal_growth=None):
    """points: {K: cost} measured in the series. The cost predicted at K from the points below K,
    or None when there is none."""
    below = sorted(kk for kk in points if kk < k)
    if not below:
        return None
    kp = below[-1]
    if len(below) >= 2:
        kq = below[-2]
        g = (points[kp] / points[kq]) ** (1.0 / (kp - kq))
    else:
        g = cal_growth if cal_growth else GROWTH_MIN
    g = min(GROWTH_MAX, max(GROWTH_MIN, g))
    return points[kp] * g ** (k - kp)


def reads_for_cost(cost, startup_s, target_s, ladder, floor, total):
    """The ladder step whose run takes about target_s at `cost` seconds per read."""
    budget = max(1.0, target_s - startup_s)
    want = budget / cost if cost > 0 else float("inf")
    return on_ladder(want, ladder, floor, total)


def resize_after_probe(wall_s, startup_s, reads, total, min_s, target_s, ladder, floor):
    """The size the timed repeats should use after a probe of `reads` reads took wall_s: larger
    when the probe ran under min_s and the set has more reads, else `reads`."""
    if wall_s >= min_s or (total and reads >= total):
        return reads
    n = reads_for_cost(run_cost(wall_s, startup_s, reads), startup_s, target_s, ladder, floor, total)
    return n if n > reads else reads


def after_timeout(reads, ladder, floor):
    """The size of the one retry after a timeout at `reads` reads: a tenth, on the ladder; None
    when that falls below the floor (then the timeout stands)."""
    if reads // 10 < floor:
        return None
    return on_ladder(reads // 10, ladder, floor, 0)
