"""Read the Siedentop et al. public supplementary ZIP, without extracting files.
Usage: python3 samples.py path-to-pgae383_supplementary_data.zip
Requires NumPy. Diagnostics, not a spectral computation.
"""
import gzip, hashlib, struct, sys, zipfile
import numpy as np
source = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11424690.1/pgae383_supplementary_data.zip"
data = sys.argv[1]
with open(data, 'rb') as f:
    assert hashlib.sha256(f.read()).hexdigest() == 'a028c19d47f87a1799f7ec468f36630cf490cf0a8b1c9ee1d416a41438dc003b'
with zipfile.ZipFile(data) as z:
    for item in sorted(z.namelist()):
        b = z.read(item)
        name = b[10:].split(b'\0',1)[0].decode()
        raw = gzip.decompress(b)
        count = struct.unpack('<I',raw[80:84])[0]
        assert len(raw) == 84 + 50*count
        tri = np.ndarray((count,3,3),dtype='<f4',buffer=raw,
                         offset=96,strides=(50,12,4)).astype(float)
        # Exact edge pairing on the stored coordinates, no welding tolerance.
        xyz, ids = np.unique(tri.reshape(-1,3),axis=0,return_inverse=True)
        ids = ids.reshape(-1,3).astype(np.int64)
        a0=ids.ravel()
        b0=np.roll(ids,-1,axis=1).ravel()
        edges=np.sort(a0*len(xyz)+b0)
        print('matched opposite edge multiset', np.array_equal(edges,np.sort(b0*len(xyz)+a0)),
              'repeated oriented edges',len(edges)-len(np.unique(edges)))
        lo = tri.min(axis=(0,1))
        hi = tri.max(axis=(0,1))
        span = hi-lo
        u,v,w = (tri - (hi+lo)/2).transpose(1,0,2)
        s = np.cross(v-u,w-u)/2
        V = (s*u).sum()/3
        # Verify determinant sum in integer arithmetic with common binary scale.
        power = max(float(t).as_integer_ratio()[1] for t in xyz.ravel())
        ints = (tri * power).astype(np.int64)
        assert np.array_equal(ints.astype(float)/power,tri)
        det = 0
        for row in ints.reshape(-1,9):
            a,b1,c,d,e,f,g,h,i = map(int,row)
            det += a*(e*i-f*h)+b1*(f*g-d*i)+c*(d*h-e*g)
        exact = det/(6*power**3)
        print('integer determinant sum',det,'binary scale',power,'signed volume',format(exact,'.9f'))
        print('absolute origin translation discrepancy',format(abs(exact-V),'.3g'))
        imbalance = np.linalg.norm(s.sum(axis=0))/np.linalg.norm(s,axis=1).sum()
        print(name, count, 'span',*(f'{x:.4f}' for x in span))
        print(f'signed volume {V:.3f} box fraction {V/np.prod(span):.7f} relative vector area {imbalance:.2e}')
        # Areas in planar end caps on opposite faces at 1e-4 STL units.
        for j in range(3):
            caps = [abs(s[abs(tri[:,:,j]-val).max(axis=1)<1e-4,j].sum()) for val in [lo[j],hi[j]]]
            print(f'axis {j} end areas {caps[0]:.4f} {caps[1]:.4f}')
