"""Recreate estimates of marker centres from Sun et al., Fig. 4 (no fit curves).
Usage: python3 digitize.py path-to-arxiv-2412.06682v2.pdf > new.csv
The byte parser is intentionally specific to the identified public document.
"""
import hashlib
import math
from pathlib import Path
import re
import sys
import zlib

DIGEST = '25443561cbcd532efba38684929ee821b6ba57a2a72298f658c9fec184fb08d6'
# object, left axis x, first marker x, step, labelled major ticks (top down)
PANELS = [(337, 883, 1176, 292.2, [k*math.pi/2 for k in range(3, -3, -1)]),
          (338, 987, 1320, 333, [k*math.pi/2 for k in range(5, -1, -1)]),
          (339, 944, 1236, 292.2, [6, 4, 2, 0]),
          (340, 944, 1281, 337.2, [6, 4, 2, 0])]


def stream(data, number):
    start = data.split(b'\n%d 0 obj' % number, 1)[1]
    header, compressed = start.split(b'stream\n', 1)
    return header, zlib.decompress(compressed)


def panel(data, number, axis, origin, pitch, labels):
    header, rgb = stream(data, number)
    w, h, mask = (int(re.search(b'/'+key+rb' (\d+)', header)[1])
                  for key in (b'Width', b'Height', b'SMask'))
    assert len(rgb) == 3*w*h
    alpha = stream(data, mask)[1]
    stride = (w+7)//8
    assert len(alpha) == stride*h
    x = axis-50
    column = ''.join(str((alpha[y*stride+x//8] >> (7-x%8)) & 1) for y in range(h))
    ticks = [(m.start()+m.end()-1)/2 for m in re.finditer('1{6,}', column)]
    assert len(ticks) == len(labels)
    step = (labels[-1]-labels[0])/(ticks[-1]-ticks[0])
    assert max(abs((v-labels[0])/step+ticks[0]-y)
               for y, v in zip(ticks, labels)) < 1.6
    print(number, 'tick centres', ticks, file=sys.stderr)
    result = []
    for j in range(14 if number % 2 else 12):
        x = round(origin+j*pitch)
        pair = []
        for colour in (b'\x00\x80\x00', b'\x80\x00\xff'):
            # Count only the horizontal arms of the pluses. Ignore their
            # vertical stems, differently coloured fitted lines and the key.
            rows = []
            for y in range(600 if number >= 339 else 0, h):
                start = 3*(w*y+x-78)
                if rgb[start:start+471].count(colour) >= 72:
                    rows.append(y)
            assert 12 <= len(rows) <= 26 and rows[-1]-rows[0]+1 == len(rows), (number, j, rows)
            centre = (rows[0]+rows[-1])/2
            # Recheck the ordinate using only the outer ends of both arms.
            hits = [(i, k) for k in range(int(centre)-30, int(centre)+31)
                    for i in range(x-81, x+82) if rgb[3*(w*k+i):3*(w*k+i)+3] == colour]
            left = min(i for i, k in hits)
            right = max(i for i, k in hits)
            assert 126 <= right-left+1 <= 127
            ends = [k for i, k in hits if i <= left+13 or i >= right-13]
            assert min(ends)+max(ends) == 2*centre
            pair.append((centre, labels[0]+step*(centre-ticks[0])))
        result.append(pair)
    return result


def extract(data):
    assert hashlib.sha256(data).hexdigest() == DIGEST
    a, b, c, d = (panel(data, *args) for args in PANELS)
    print("scan,j,line,y_phase,y_voltage,phase_rad,voltage_nV")
    for name, ph, volts in [('delay', a, c), ('pump', b, d)]:
        for j, (p, v) in enumerate(zip(ph, volts)):
            for i, key in enumerate(('G', 'V')):
                print(f"{name},{j},{key},{p[i][0]:.1f},{v[i][0]:.1f},{p[i][1]:.7f},{v[i][1]:.7f}")


if __name__ == '__main__':
    extract(Path(sys.argv[1]).read_bytes())
