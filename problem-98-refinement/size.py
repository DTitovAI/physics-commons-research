"""Conservative byte count for the old explicit certificate format. No gated inputs."""

from audit import load, folder, jsonload, R, F, ov, prove
from expansion import expansion
from certificate import add, group, onsite


def bound():
    prove.enable()
    s, r = load(folder)
    sites, v, d = expansion(s, r)
    a = jsonload(R / "results.json")
    credit = F(a["credit_each"])
    groups = tuple(tuple(tuple(p) for p in g) for g in s["groups"])
    lookup = {p: 2 * i for i, p in enumerate(sites)}
    for idx in ov.local_base(r, groups).passive:
        for word, f in onsite(groups[idx]).items():
            k = sum(("XYZ".index(z) + 1) << lookup[x, y, u] for x, y, u, z in word)
            gain = credit * f * d
            assert gain.denominator == 1
            add(v, k, -int(gain))
    # A nonzero term is at least [1,[]] even before listing any sites.
    count = sum(bool(z) for z in v.values())
    images = len(group())
    assert images == 32
    minimum = 6 * count * images
    assert minimum > 8 * 2**20
    return dict(
        nonzero_words_per_image=count,
        images=images,
        conservative_min_bytes=minimum,
        limit=8 * 2**20,
    )


if __name__ == "__main__":
    print(bound())
