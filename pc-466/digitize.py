"""Extract data markers and whiskers of Fig. 5, experimental panel. Requires PyMuPDF."""
import hashlib
import json
import sys
from pathlib import Path
import pymupdf

SOURCE_SHA = '70f3ecf00dc008d92594b84bc8e39673188a6b7d4e4e83326f97abcd0339ffa3'


def extract(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SOURCE_SHA
    document = pymupdf.open(path)
    paths = document[3].get_drawings()
    axis = next(d for d in paths if d['type'] == 's' and d['items'][0][0] == 're'
                and 330 < d['rect'].x0 < 331 and 95 < d['rect'].width < 96
                and 400 < d['rect'].y0 < 403)
    box = axis['rect']
    size = lambda x: round(50*(x-box.x0)/box.width)
    time_ms = lambda y: 14*(box.y1-y)/box.height
    centers, whiskers = {}, {}
    for d in paths:
        rect = d['rect']
        if d['type'] == 'fs' and 2 < rect.width < 2.6 and 2 < rect.height < 2.6:
            x, y = (rect.x0+rect.x1)/2, (rect.y0+rect.y1)/2
            if box.x0 < x < box.x1+0.2 and box.y0 < y < box.y1:
                length = size(x)
                assert abs(50*(x-box.x0)/box.width-length) < .23
                value = round(time_ms(y), 3)
                assert centers.setdefault(length, value) == value
        if d['type'] != 's' or any(item[0]=='c' for item in d['items']):
            continue
        for segment in d['items']:
            if segment[0] != 'l':
                continue
            p, q = segment[1], segment[2]
            if abs(p.x-q.x) > .0005 or not box.x0+.5 < p.x <= box.x1+.05:
                continue
            lo, hi = sorted((p.y, q.y))
            if not box.y0+.05 < lo < hi < box.y1-.05:
                continue
            length = size(p.x)
            if abs(50*(p.x-box.x0)/box.width-length) < .25:
                value = (round(time_ms(hi), 3), round(time_ms(lo), 3))
                assert whiskers.setdefault(length, value) == value
    assert len(centers) == 48 and set(range(1, 33)) <= centers.keys()
    result = []
    for length, center in sorted(centers.items()):
        row = {'L': length, 'mean_ms': center}
        if length in whiskers:
            lo, hi = whiskers[length]
            assert lo-.04 < center < hi+.04
            row.update(low_ms=lo, high_ms=hi)
        result.append(row)
    return result


if __name__ == '__main__':
    print(json.dumps(extract(Path(sys.argv[1])), indent=2))
