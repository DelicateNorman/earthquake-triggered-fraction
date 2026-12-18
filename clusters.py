"""Direct tree generation. Diagnostic only; no time horizon or size cutoff."""

import numpy as np

rng = np.random.default_rng(80318751)
n = 0.4
L = 0.2


def block(size):
    ids = np.arange(size)
    ts = np.zeros(size)
    chunks = []
    while ids.size:
        v = (1 - 0.75 * rng.random(len(ids))) ** (-0.5)
        chunks.append((ids, ts, v))
        mult = rng.poisson(0.3 * v)
        ids = np.repeat(ids, mult)
        ts = np.repeat(ts, mult) + rng.pareto(0.75, len(ids))
    ids, t, v = [np.concatenate(z) for z in zip(*chunks)]
    counts = np.bincount(ids)
    order = np.lexsort((t, ids, counts[ids]))
    t, v = t[order], v[order]
    length = accepted = wrong = at = 0
    for count, batch in enumerate(np.bincount(counts)):
        if batch == 0:
            continue
        cut = at + batch * count
        times = t[at:cut].reshape(batch, count)
        weights = v[at:cut].reshape(batch, count)
        at = cut
        # Sweep all starts. Test *every* target at the chosen y=3/4.
        end = np.maximum.accumulate(times + 1.5 * weights, axis=1)
        length += np.sum(end[:, -1]) - np.sum(np.maximum(0, times[:, 1:] - end[:, :-1]))
        accepted += batch + np.count_nonzero(times[:, 1:] >= end[:, :-1])
        # Deliberately wrong: a point itself undetected in the isolated
        # catalog (at its actual mark) casts no shadow on a later target.
        # This diagnostic is only for the within-cluster count.
        seen = np.full_like(times, -np.inf)
        for j in range(count):
            if not j:
                kept = np.ones(batch, dtype=bool)
                wrong += batch
            else:
                dt = times[:, j, None] - times[:, :j]
                z = 2 * seen[:, :j]
                kept = np.all(dt * weights[:, j, None] >= z, axis=1)
                wrong += np.count_nonzero(np.all(dt >= 0.75 * z, axis=1))
            seen[kept, j] = weights[kept, j]
    assert at == len(t) and wrong >= accepted
    return (1 - n) / size * np.array([len(t), length, accepted, wrong])


if __name__ == "__main__":
    data = np.array([block(10000) for _ in range(160)])
    J = L * data[:, 1] - np.log(data[:, 2])
    derived = np.column_stack((data, data[:, 3] - data[:, 2], J, np.exp(-J)))
    print("160 independent blocks, 10000 immigrants each; means and empirical SE")
    for name, values in zip(
        (
            "size scaled",
            "normalized length",
            "A",
            "observed-only within",
            "difference",
            "J per block",
            "survival per block",
        ),
        derived.T,
    ):
        print(
            name,
            "%.8f %.8f" % (values.mean(), values.std(ddof=1) / np.sqrt(len(values))),
        )
    print(
        "pooled J, survival",
        L * data[:, 1].mean() - np.log(data[:, 2].mean()),
        np.exp(-L * data[:, 1].mean()) * data[:, 2].mean(),
    )
