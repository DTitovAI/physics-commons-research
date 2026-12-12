"""Threefold rotation bound. Adapted from PC-966 #660, bounds.py
(Denis Titov, commit 013cd2ecee6fd8f598905548bfe294d9a2f7da37).
Python 3, NumPy and python-flint. Run with assertions enabled.
"""
import numpy as np
from flint import arb, ctx
from functools import lru_cache

ctx.prec = 100
S = 2**22
R = 10000
I = np.int64

def down(x):
    return int(arb(x).lower().floor().unique_fmpz())

def up(x):
    return -down(-x)

def ends(xs, scale=R):
    lo = np.array([down(x*scale) for x in xs], dtype=I)
    hi = np.array([up(x*scale) for x in xs], dtype=I)
    return lo, hi

@lru_cache(None)
def levels():
    # Compare squared distances (in units S^-2) to exp(2k/R).
    u = [((arb(2)*k/R).exp()*(S*S)) for k in range(-10*R, R+1)]
    return ends(u, 1)

def table(ds, L, N):
    r0, r1 = ends([(-ds*i).exp() for i in range(L+1)], S)
    c0, c1 = ends([(arb.pi()*i/N).cos() for i in range(N+1)], S)
    r0 = np.maximum(0, r0[1:,None])
    r1 = np.minimum(S, r1[:-1,None])
    dl = (S-r1)**2 + 2*r0*np.maximum(0, S-c1[:-1])
    dh = (S-r0)**2 + 2*r1*(S-c0[1:])
    ll, lh = levels()
    assert ll[-1] > dh.max() and lh[0] <= dl[dl>0].min()
    # D >= ceil(exp(2k/R)*S^2) implies ell >= k/R.
    lo = np.searchsorted(lh, dl, side='right')-1-10*R
    hi = np.searchsorted(ll, dh, side='left')-10*R
    assert np.count_nonzero(dl==0)==1 and dl[0,0]==0
    # The radial average of -ell in this cell is <= 1-log(ds)+ds.
    lo[0,0] = -up((1-ds.log()+ds)*R)
    # Only a lower bound on k0 is used. Truncation also keeps products small.
    k = R//2+np.minimum(16*R, R*(S*S-r1*r1)//(2*dh[:,::-1]))
    assert np.max(np.abs(lo))<=11*R and np.max(np.abs(hi))<=11*R
    return lo,hi,k

def product(x, y):
    """Upper bound on x*y for a scalar Arb x and an array y of exact integers."""
    return np.maximum(down(x*R)*y, up(x*R)*y)

class Cells:
    def __init__(self,m,H,L,N,tab=None):
        self.ds = ds = arb(H)/L
        self.L,self.N = L,N
        assert 0 < ds < 1 and L <= 2400 and N <= 2400
        self.lo,self.hi,self.k = tab if tab is not None else table(ds,L,N)
        self.a = a = arb(2)/m
        self.il,self.iu = ends([ds*i for i in range(L+1)])
        wl,wu = ends([(-a*ds*i).exp() for i in range(L+1)])
        self.wl,self.wu = wl[1:,None],wu[:-1,None]
        self.grid = np.arange(N)
        self.vert = np.arange(L)

    def Q(self,k):
        return (1-(-self.a*self.ds*k).exp())/self.a

    def functional(self,B,T,u,v):
        # Upper enclosure of A(0,B*ds) - u*c0 - v*A(j*pi/N,T*ds).
        # u,v here are percentages. Return the j-independent part.
        D,E = 1/self.Q(B),arb(v)/100/self.Q(T)
        assert 0 <= u <= 100 and 0 <= v <= 100 and 0 < D < 1 and 0 <= E < 2
        C = D-E
        assert C > 0 or C < 0
        near = np.minimum(self.vert+1,B)
        far = np.minimum(self.vert,T)
        z0 = np.maximum(B-1-self.vert,self.vert-B)
        z1 = np.maximum(T-1-self.vert,self.vert-T)
        P = 2*(product(D,self.iu[near,None]-self.lo[z0,:])
               +product(-E,self.il[far,None])
               +product(C,(self.hi if C>0 else self.lo)[:,::-1])
               -u*(R//100)*self.k)
        # A negative log singularity with a negative multiplier has an
        # integral upper bound. Add headroom for arbitrary partial cells.
        for i in (B-1,B):
            if 0 <= i < self.L:
                P[i,0] = 2*R*R*60
        if C < 0:
            P[0,-1] = 2*R*R*60
        return P,product(E,self.hi[z1,:])

    def prefixes(self,fun,j):
        P,V = fun
        def fold(k):
            z = k % (2*self.N)
            return np.minimum(z,2*self.N-1-z)
        d = P+V[:,fold(self.grid+j)]+V[:,fold(self.grid-j)]
        # Each entry divided by R bounds the cell average. Ceil before sums.
        f = -np.floor_divide(-np.maximum(self.wl*d,self.wu*d), 2*R*R)
        return np.vstack((np.zeros(self.N,dtype=I),np.cumsum(f,axis=0)))

    def test(self,fun,p,q,T,rhs):
        # p <= N b(t)/pi <= q, where t=T*ds.
        a = self.prefixes(fun,q)
        if p==0 and rhs==0:
            # Every positive admissible prefix is negative, even within cell 1.
            return a[1:,:q].max(initial=-1)<0 and a[1:T+1,q:].max(initial=-1)<0
        hi = int(a[T:,:p].max(axis=0).sum()+a[:,p:q].max(axis=0).sum()
                 +a[:T+1,q:].max(axis=0).sum())
        return bool(hi*100 < down(arb(rhs)*R*self.N/self.ds))


def speed(m,H):
    # Enclose the Fourier integral over every prefix [0,b] and every height.
    a=arb(2)/m
    K,nh,nb=48,80,256
    angles=[arb.pi()*arb(2*j+1,1)/(2*nb) for j in range(nb)]
    sine=[[(b*n).sin()/arb.pi()/(n*n) for b in angles] for n in range(1,K+1)]
    prev=[(arb(1),arb(1)) for _ in range(K)]
    best=-1
    for i in range(1,nh+1):
        h=arb(H)*i/nh
        r=(-a*h).exp()
        q=(1-r)/a
        mean=1/a-h*r/(1-r)
        # Use the upper endpoint for b/pi in the nonnegative linear term.
        v=[mean*(j+1)/nb+2/(arb.pi()*K) for j in range(nb)]
        for n in range(1,K+1):
            e=(-n*h).exp()
            s=(1-e*r)/(n+a)/q
            t=(r-e)/(n-a)/q
            l,k=prev[n-1]
            prev[n-1]=(s,t)
            S=s.union(l)
            T=t.union(k)
            coeff=(T+S if n%2 else T-S)
            v=[x+coeff*y for x,y in zip(v,sine[n-1])]
        best=max(best,max(up(x*R) for x in v))
    assert (best < R if m==3 else 4*best < m*R),(m,best)
    print('speed',m,H,'bound in units 1/10000',best)

def earlier_bounds():
    assert __debug__
    cuts3=[249,607,903,1053,1141,1197,1235,1263,1284,1300,1313,1324,1333,
           1341,1348,1355,1361,1367,1372,1377,1382,1387,1392,1397,1402,1407,
           1412,1418,1424,1431,1439,1448,1459,1473,1492,1520,1568,1760]
    g=Cells(3,'4.4',1760,1760)
    left=0
    for v,cut in [(66,cuts3[:1]),(98,cuts3[1:])]:
        form=g.functional(1760,660,100-v,v)
        for q in cut:
            assert left<q and g.test(form,left,q,660,0),(3,left,q)
            left=q
    assert left==1760
    print('height',3,'4.4 all cuts excluded')
    del g,form
    for m in range(4,12):
        N=400 if m==4 else 200
        H='2.8' if m==4 else '2.9'
        g=Cells(m,H,N,N)
        T=3*N//8
        p=0
        for v,ends_ in [(40, [49,81] if m==4 else [17,45]),
                        (86, [176,227,255,272,283,291,297,302,306,309,312,315,
                              318,321,324,327,330,334,339,346,357,394,400]
                         if m==4 else [94,122,138,150,160,171,198,200])]:
            fun=g.functional(N,T,100-v,v)
            for q in ends_:
                assert p<q and g.test(fun,p,q,T,0),(m,p,q)
                p=q
        assert p==N
        print('height',m,H,'all cuts excluded')
    for x,points in enumerate([[360],[328,360],[297,334,360],[282,311,360],
                               [272,300,321,360],[263,294,309,324,360]],23):
        L=x*16
        g=Cells(4,arb(x)/10,L,360)
        p=0
        for q in points:
            v=50 if p else 0
            assert p<q and g.test(g.functional(L-16,160,0,v),p,q,160,100-v)
            p=q
        assert p==360
        print('speed',4,'through',x,'tenths: all cuts excluded')
    for m,H in [(4,'2.2'),(5,'2.9'),(6,'2.9'),(7,'2.9'),(8,'2.9'),(9,'2.9'),(12,4)]:
        speed(m,H)

# (upper height index, test height index, coefficient in percent, endpoints)
CUTS = [
    [1120,403,52,[1339,1436,1499,1567,1760]],
    [1200,432,60,[1211,1344,1394,1425,1448,1467,1484,1500,1517,1537,1563,1604,1760]],
    [1240,446,64,[1277,1391,1456,1511,1575,1760]],
    [1280,461,69,[1216,1345,1409,1454,1493,1533,1587,1760]],
    [1320,475,72,[1244,1342,1396,1433,1463,1490,1517,1549,1596,1760]],
    [1360,524,75,[1193,1303,1357,1391,1416,1435,1451,1466,1480,1495,1511,1530,1556,1598,1760]],
    [1400,539,78,[1061,1248,1317,1357,1383,1402,1417,1429,1439,1448,1456,1463,1470,1477,1484,1492,1501,1511,1523,1539,1562,1602,1760]],
    [1420,547,79,[1218,1313,1367,1404,1433,1458,1482,1508,1540,1588,1760]],
    [1440,554,81,[935,1225,1310,1360,1395,1422,1445,1466,1487,1511,1542,1589,1760]],
    [1460,562,82,[1105,1252,1321,1364,1394,1418,1438,1456,1474,1493,1515,1544,1590,1760]],
    [1480,570,83,[1013,1218,1298,1345,1377,1401,1420,1437,1452,1467,1482,1499,1519,1546,1591,1760]],
    [1500,608,84,[1060,1223,1294,1337,1366,1388,1405,1420,1433,1445,1457,1469,1482,1497,1516,1543,1588,1760]],
    [1520,616,86,[1080,1218,1285,1326,1354,1375,1392,1406,1418,1429,1439,1449,1459,1470,1482,1497,1516,1542,1587,1760]],
    [1540,624,87,[1072,1209,1276,1317,1345,1365,1381,1394,1405,1415,1424,1432,1440,1448,1456,1465,1475,1486,1500,1518,1543,1587,1760]],
    [1560,632,88,[1072,1203,1269,1309,1336,1356,1371,1383,1393,1402,1410,1417,1424,1430,1436,1442,1448,1455,1462,1470,1479,1489,1502,1519,1544,1587,1760]],
    [1570,636,88,[1095,1219,1284,1325,1354,1376,1394,1410,1424,1438,1452,1467,1484,1505,1534,1581,1760]],
    [1580,640,89,[1093,1213,1277,1318,1347,1369,1387,1402,1416,1429,1442,1455,1469,1485,1505,1533,1580,1760]],
    [1590,644,89,[921,1152,1242,1295,1330,1355,1375,1391,1405,1418,1430,1442,1455,1469,1485,1505,1533,1580,1760]],
    [1600,648,90,[1114,1218,1277,1315,1342,1363,1380,1394,1407,1419,1431,1443,1455,1468,1484,1504,1532,1579,1760]],
    [1610,684,90,[1024,1176,1249,1294,1325,1348,1366,1381,1394,1406,1417,1428,1439,1451,1464,1480,1500,1528,1575,1760]],
    [1620,688,91,[872,1119,1214,1269,1305,1331,1351,1367,1381,1393,1404,1415,1426,1437,1449,1462,1477,1497,1525,1573,1760]],
    [1630,693,91,[1058,1184,1250,1292,1321,1343,1360,1374,1386,1397,1408,1418,1428,1439,1450,1463,1478,1498,1526,1573,1760]],
    [1640,697,92,[1052,1175,1241,1283,1312,1334,1351,1365,1377,1388,1398,1408,1417,1427,1437,1448,1461,1476,1496,1524,1572,1760]],
    [1650,701,92,[1028,1164,1234,1278,1308,1330,1347,1361,1373,1384,1394,1403,1412,1421,1430,1440,1451,1463,1478,1497,1525,1573,1760]],
    [1660,706,93,[888,1102,1195,1250,1286,1312,1332,1348,1361,1372,1382,1391,1400,1409,1418,1427,1437,1448,1460,1475,1494,1522,1570,1760]],
    [1670,710,93,[961,1129,1210,1259,1292,1316,1335,1350,1363,1374,1384,1393,1402,1410,1419,1428,1437,1448,1460,1475,1494,1522,1570,1760]],
    [1680,714,94,[780,1058,1166,1228,1268,1296,1317,1333,1346,1357,1367,1376,1384,1392,1399,1406,1413,1421,1429,1438,1448,1460,1474,1493,1521,1569,1760]],
    [1690,718,94,[933,1109,1194,1245,1279,1304,1323,1338,1350,1361,1370,1378,1386,1393,1400,1407,1414,1421,1429,1438,1448,1460,1474,1493,1521,1569,1760]],
    [1700,722,94,[1020,1147,1216,1259,1289,1311,1328,1342,1353,1363,1372,1380,1387,1394,1401,1408,1415,1422,1430,1439,1449,1461,1475,1494,1521,1569,1760]],
    [1710,727,95,[958,1111,1190,1239,1272,1296,1314,1329,1341,1351,1360,1368,1375,1382,1389,1395,1401,1407,1414,1421,1429,1437,1447,1458,1472,1491,1519,1567,1760]],
    [1720,731,95,[612,1011,1136,1205,1249,1279,1301,1318,1332,1344,1354,1363,1371,1378,1385,1392,1399,1406,1413,1420,1428,1436,1446,1458,1472,1491,1519,1567,1760]],
    [1730,735,95,[929,1099,1183,1234,1268,1293,1312,1327,1339,1349,1358,1366,1373,1380,1386,1392,1398,1404,1410,1416,1423,1430,1438,1447,1458,1472,1491,1519,1567,1760]],
    [1740,740,96,[864,1062,1157,1214,1252,1279,1299,1315,1328,1339,1348,1356,1363,1370,1376,1382,1388,1394,1400,1406,1412,1419,1426,1434,1444,1455,1469,1488,1516,1565,1760]],
    [1750,744,96,[858,1060,1156,1213,1251,1278,1298,1314,1327,1338,1347,1355,1362,1369,1375,1381,1387,1393,1399,1405,1411,1418,1425,1433,1443,1454,1468,1487,1515,1564,1760]],
    [1755,746,96,[822,1049,1152,1213,1253,1282,1304,1321,1335,1347,1358,1368,1377,1386,1395,1404,1413,1423,1434,1447,1463,1483,1512,1562,1760]],
    [1760,748,97,[889,1065,1156,1212,1250,1278,1299,1316,1330,1342,1353,1363,1372,1381,1390,1399,1408,1418,1429,1442,1458,1479,1509,1560,1760]],
]

def verify():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    earlier_bounds()
    speed(3,'2.6')
    N = 1760
    tab = table(arb(1)/400,N,N)
    B = 1040
    count = 0
    for L,T,v,cuts in CUTS:
        assert 0 < T <= B < L <= N and 0 < v < 100
        g = Cells(3,arb(L)/400,L,N,[arr[:L] for arr in tab])
        form = g.functional(B,T,0,v)
        p = 0
        for q in cuts:
            assert p < q <= N and g.test(form,p,q,T,100-v), (B,L,T,p,q)
            p = q
            count += 1
        assert p == N
        B = L
    assert B == N
    print(len(CUTS),"height intervals,",count,"cuts: c < 1 at all smooth heights")

if __name__ == "__main__":
    verify()
