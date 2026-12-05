"""Replay the exact boundary certificates with a C++17 compiler or a given executable."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse,json,subprocess

windows={2:(3,1),3:(6,2),4:(7,1),5:(6,2),6:(4,1),7:(5,2),8:(6,1),9:(5,2),10:(5,1)}


def verify(exe,heights):
    def window(h,n,q,mode):
        data=json.loads(subprocess.check_output([str(exe),str(h),str(n),str(q),mode],text=True))
        assert data['height']==h and data['width']==n and data['prefix']==q
        return data
    certificates=[];bases=[];exceptions=[]
    for h in heights:
        w,q=windows[h]
        step=window(h,w,q,'full')
        assert step['failed_sectors']==0 and step['matchings']==step['reached']
        assert step['boundary_masks']==2**(h-1)
        certificates.append(step)
        initial=[n for n in range(2,w) if h*n%2==0]
        if h==3:initial.append(6)  # n=4 is exceptional, so n=6 is checked directly.
        for n in initial:
            data=window(h,n,0,'base')
            if data['failed_sectors']:exceptions.append([h,n])
            bases.append(data)
    assert exceptions==[[h,n] for h,n in [(3,4),(4,3),(4,4)] if h in heights]
    return {'height_windows':certificates,'base_boxes':bases,'disconnected_oriented_base_boxes':exceptions,
            'sum_boundary_conditioned_matchings':sum(d['matchings'] for d in certificates)}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--heights',nargs='+',type=int,choices=sorted(windows),default=sorted(windows))
    p.add_argument('--executable',type=Path)
    args=p.parse_args()
    heights=sorted(set(args.heights))
    with TemporaryDirectory() as temp:
        exe=args.executable.resolve() if args.executable else Path(temp)/'strip-frontier'
        if not args.executable:
            source=Path(__file__).with_name('strip_frontier.cpp')
            subprocess.run(['c++','-std=c++17','-O3',str(source),'-o',str(exe)],check=True)
        print(json.dumps(verify(exe,heights),indent=2))


if __name__=='__main__':
    main()
