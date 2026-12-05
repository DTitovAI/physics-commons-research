"""Independent Arb verification of the canonical-to-chart inclusion for a chart tape.

Each record contains twelve little-endian binary64 endpoints in the arbitrary
canonical frame. The last two dimensions are the free orientations. Each box
must fit at least one independently reconstructed local chart. Midpoint floats
only choose the order of candidate charts. They cannot certify a box.
"""
from argparse import ArgumentParser
from bisect import bisect_left
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path
import struct
from contextlib import nullcontext

from flint import arb, arb_mat, ctx

CONTACTS = [(0,2,4,1),(1,0,0,3),(1,2,5,2),(2,0,1,4),(2,1,2,5)]
RECORD = struct.Struct('<12d')
CHARTS_SHA = '3237cf5447489b47a73584b16fde632ca76b510c3290214ae206351c7256f8f1'


def unit(angle):
    return angle.cos(), angle.sin()


class ChartTest:
    def __init__(self, release):
        self.pi7 = arb.pi() / 7
        self.apothem = self.pi7.cos()
        vertices = [unit(2*j*self.pi7) for j in (1,2,3)]
        (x1,y1),(x2,y2),(x3,y3) = vertices
        self.distance = 1 + self.apothem
        solve = arb_mat([[y2-y1,y2-y3],[x2-x1,x2-x3]]).solve(
            arb_mat([[y2-y1],[self.distance/2 - x1 + x2]]))
        a = solve[0,0]
        self.px, self.py = 2*(x1+a*(x2-x1)), 2*(y1+a*(y2-y1))
        u = self.apothem
        density = 2*(-111+492*u-356*u**2)/97
        heptagon_area = 7*(2*self.pi7).sin()/2
        critical = heptagon_area/(2*density)
        self.target_margin = arb(1.5326754446782214)-critical
        if not self.target_margin>0:
            raise ArithmeticError('The binary64 pruning threshold must exceed the exact critical area')
        center = [arb(0)]*6
        zero_rows = self.contacts(center, derivative=True)
        cols = [0,2,3,4,5]
        shape = arb_mat([[row[j] for j in cols] for row in zero_rows])
        rhs = arb_mat([[-row[1]] for row in zero_rows])
        solution = shape.solve(rhs)
        self.v = [arb(0)]*6
        self.v[1] = arb(1)
        for i,j in enumerate(cols):
            self.v[j] = solution[i,0]
        raw = (release/'runs'/'charts_w030c.json').read_bytes()
        if sha256(raw).hexdigest() != CHARTS_SHA:
            raise ValueError('Unexpected source chart file')
        records = [q for q in json.loads(raw) if q['ok']]
        self.charts = []
        for idx,q in enumerate(records):
            z = [arb(t) for t in q['zc']]
            jac = self.contacts(z, derivative=True) + [self.v]
            # Reconstruct exact geometric derivatives, including the flex row.
            # q['s_c'] is only used to sort candidates, never in a membership test.
            for i,row in enumerate(jac):
                for j,value in enumerate(row):
                    lo=math.nextafter(math.nextafter(q['Jlo'][i][j],-math.inf),-math.inf)
                    hi=math.nextafter(math.nextafter(q['Jhi'][i][j],math.inf),math.inf)
                    if not (value>=arb(lo) and value<=arb(hi)):
                        raise ArithmeticError(f'Chart {idx} has an unenclosed derivative at {i},{j}')
            self.charts.append((float(q['s_c']), idx, z, jac, arb(q['rho']), arb(q['eta'])))
        self.by_index = list(self.charts)
        self.charts.sort()
        self.locations = [c[0] for c in self.charts]
        self.refined_boxes = 0

    def contacts(self, z, derivative=False):
        c = [(arb(0),arb(0)),(self.distance+z[0],z[1]),(self.px+z[3],self.py+z[4])]
        theta = [arb(0),z[2],self.pi7+z[5]]
        out=[]
        for own, other, vertex, edge in CONTACTS:
            nx,ny = unit(theta[own]+(2*edge+1)*self.pi7)
            vx,vy = unit(theta[other]+2*vertex*self.pi7)
            dx = c[other][0]+vx-c[own][0]
            dy = c[other][1]+vy-c[own][1]
            if not derivative:
                out.append(nx*dx+ny*dy-self.apothem)
                continue
            row=[arb(0)]*6
            if own:
                j=3*(own-1)
                row[j],row[j+1],row[j+2]=-nx,-ny,-ny*dx+nx*dy
            if other:
                j=3*(other-1)
                row[j],row[j+1],row[j+2]=nx,ny,-nx*vy+ny*vx
            out.append(row)
        return out

    def canonical(self, flat):
        if (not all(math.isfinite(t) for t in flat)
                or any(flat[2*j] > flat[2*j+1] for j in range(6))):
            raise ValueError('Invalid box endpoint')
        return [arb(flat[j]).union(arb(flat[j+1])) for j in range(0,12,2)]

    def map_box(self, flat):
        d,x,y,t0,t1,t2 = self.canonical(flat)
        a = -t1-4*self.pi7
        ca,sa=unit(a)
        dx=x-d
        return [ca*dx-sa*y-self.distance,sa*dx+ca*y,t2-t1,
                -ca*d-self.px,-sa*d-self.py,t0-t1-self.pi7]

    def canonical_gaps(self,flat):
        d,x,y,t0,t1,t2=self.canonical(flat)
        points=[(d,arb(0)),(x,y),(arb(0),arb(0))]
        angles=[t1,t2,t0]
        result=[]
        for i,j,m,k in CONTACTS:
            # Rotating back to the original frame adds two heptagon vertices.
            nx,ny=unit(angles[i]+(2*k+5)*self.pi7)
            delta=angles[j]-angles[i]+(2*m-2*k-1)*self.pi7
            dx,dy=points[j][0]-points[i][0],points[j][1]-points[i][1]
            result.append(nx*dx+ny*dy+delta.cos()-self.apothem)
        return result

    def enclosures(self, flat):
        z=self.map_box(flat)
        first=self.contacts(z)
        second=self.canonical_gaps(flat)
        largest_gap=max(min(g.upper(),h.upper()) for g,h in zip(first,second))
        return z,largest_gap

    def fits(self, z, largest_gap, chart):
        _,_,center,jac,rho,eta=chart
        if not largest_gap<=eta:
            return False
        dz=[value-anchor for value,anchor in zip(z,center)]
        for j in (5,0,1,2,3,4):
            bound=eta if j==5 else rho
            if not abs(sum((a*b for a,b in zip(jac[j],dz)),arb(0)))<=bound:
                return False
        return True

    def split_check(self, flat, chart, depth):
        if self.fits(*self.enclosures(flat), chart):
            return True
        if depth==0:
            return False
        dims=range(0,len(flat),2)
        i=max(dims,key=lambda j:flat[j+1]-flat[j])
        mid=(flat[i]+flat[i+1])/2
        if not flat[i]<mid<flat[i+1]:
            return False
        low,high=list(flat),list(flat)
        low[i+1]=high[i]=mid
        return self.split_check(low,chart,depth-1) and self.split_check(high,chart,depth-1)

    def check_claim(self, flat, identifier):
        if not 0<=identifier<len(self.by_index):
            return False
        chart=self.by_index[identifier]
        if self.fits(*self.enclosures(flat),chart):
            return True
        if self.split_check(flat,chart,8):
            self.refined_boxes+=1
            return True
        return False

    def check_box(self, flat):
        z,largest_gap=self.enclosures(flat)
        parameter=sum((v*t for v,t in zip(self.v,z)),arb(0))
        s=float(parameter.mid())
        right=bisect_left(self.locations,s)
        left=right-1
        nearest=[]
        # Usually one of the first two overlapping charts suffices.
        while left>=0 or right<len(self.charts):
            if right==len(self.charts) or (left>=0 and s-self.locations[left]<self.locations[right]-s):
                cur=left
                left-=1
            else:
                cur=right
                right+=1
            chart=self.charts[cur]
            if self.fits(z,largest_gap,chart):
                return chart[1]
            if len(nearest)<24:
                nearest.append(chart)
        # A large natural interval enclosure may straddle a chart boundary even
        # when the true image is inside. Both closed halves must pass in the
        # same chart. A failed search never certifies a removal.
        midbox=tuple(y for j in range(0,12,2) for y in [(flat[j]+flat[j+1])/2]*2)
        center,center_gap=self.enclosures(midbox)
        for chart in nearest:
            if self.fits(center,center_gap,chart) and self.split_check(flat,chart,8):
                self.refined_boxes+=1
                return chart[1]
        return None


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('release',type=Path)
    parser.add_argument('tape',type=Path)
    parser.add_argument('sweep_report',type=Path)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--write-ids',type=Path,help='write one little-endian uint16 chart index per box (gzip)')
    mode.add_argument('--use-ids',type=Path,help='verify the given chart for each box (gzip uint16)')
    args=parser.parse_args()
    ctx.prec=192
    test=ChartTest(args.release)
    report=json.loads(args.sweep_report.read_text())
    if (report['stage'] not in ('39g','39h') or report['start']!='original root'
            or report['processed_before']!=0):
        raise ValueError('A complete chart audit requires an original-root tape')
    sweep=report['sweep']
    leaves=sum(sweep[k] for k in ('infeasible','first','second','dual','chart'))
    if (sweep['processed']!=report['processed_total'] or sweep['processed']!=2*sweep['split']+1
            or leaves!=sweep['split']+1 or report['chart_boxes']!=sweep['chart']):
        raise ValueError('Split and leaf counts do not cover the original root')
    if sha256(args.tape.read_bytes()).hexdigest()!=report['tape_digest']:
        raise ValueError('Tape digest and sweep record disagree')
    count=0
    chart_ids=set()
    witness_hash=sha256()
    tape_hash=sha256()
    ids_hash=sha256()
    ids_file=gzip.open(args.write_ids,'xb') if args.write_ids else nullcontext()
    given_file=gzip.open(args.use_ids,'rb') if args.use_ids else nullcontext()
    with ids_file as ids, given_file as given, gzip.open(args.tape,'rb') as stream:
        while True:
            raw=stream.read(RECORD.size)
            if not raw:
                break
            box=RECORD.unpack(raw)
            if given is None:
                identifier=test.check_box(box)
                if identifier is None:
                    raise ArithmeticError(f'No enclosing chart at box {count}: {box!r}')
            else:
                encoded=given.read(2)
                if len(encoded)!=2:
                    raise ValueError(f'Missing chart index for box {count}')
                identifier=struct.unpack('<H',encoded)[0]
                if not test.check_claim(box,identifier):
                    raise ArithmeticError(f'Box {count} outside claimed chart {identifier}')
            encoded=struct.pack('<H',identifier)
            tape_hash.update(raw)
            ids_hash.update(encoded)
            if ids is not None:
                ids.write(encoded)
            witness_hash.update(raw+struct.pack('<I',identifier))
            chart_ids.add(identifier)
            count+=1
        if given is not None and given.read(1):
            raise ValueError('Extra chart indices at end of stream')
    if count!=report['chart_boxes']:
        raise ValueError('Tape length and excluded-box count disagree')
    if not sweep['done'] or sweep['open'] or sweep['stuck'] or report['stuck']:
        raise ArithmeticError('Tape check succeeded but the root sweep is incomplete')
    print(json.dumps({'stage':report['stage'],'covered_exclusions':count,'coordinate_guard':0,
                      'sweep_target_minus_critical_area':str(test.target_margin),
                      'distinct_charts':len(chart_ids),'subdivided_boxes':test.refined_boxes,
                      'uncompressed_tape_sha256':tape_hash.hexdigest(),
                      'chart_ids_u16le_sha256':ids_hash.hexdigest(),
                      'witness_sha256':witness_hash.hexdigest()},indent=2))


if __name__=='__main__':
    main()
