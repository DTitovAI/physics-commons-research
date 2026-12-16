"""Optional control on the proposer's pinned polygon data, external to the claim."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys, json
from hashlib import sha256
from fractions import Fraction as F
from point import point,R

def control(src):
    raw=src.read_bytes()
    assert sha256(raw).hexdigest()=='888130f9038800a2304934d4a0f455f5754bebc3fd661f79bc2d410aa589325c'
    rows=[]
    squares=set()
    for polygon in json.loads(raw)['open_polygons']:
        p=[tuple(F(x)*96 for x in pt) for pt in polygon]
        assert all(x.denominator==1 for pt in p for x in pt)
        (a,c),(b,e),(f,d),(g,h)=p
        assert e==c and f==b and g==a and h==d and a<b and c<d
        assert max(a*a,b*b)+max(c*c,d*d)<=96**2
        rows.append(list(map(int,(a,b,c,d))))
        for i in range(int(a),int(b)):
            for j in range(int(c),int(d)):
                assert (i,j) not in squares
                squares.add((i,j))
    assert len(squares)==96**2
    with TemporaryDirectory() as base:
        src=Path(base)/'control.json'
        src.write_text(json.dumps(dict(rectangles=[[i,i+1,j,j+1] for i,j in sorted(squares)])))
        v=point(src,360000,R(27)/400,R(1)/60)
        assert v<R('5.484789')
        central=point(src,360000,R(27)/400,0)
        assert central>v
    print('reference below comparison threshold, middle of strip stronger')
if __name__=='__main__':
    control(Path(sys.argv[1]))
