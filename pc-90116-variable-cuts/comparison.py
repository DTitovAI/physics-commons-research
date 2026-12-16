"""Optional point witnesses for issues 1700 (Zhang and Cui) and 1712 (Qian)."""
from pathlib import Path
from hashlib import sha256
from point import point,R
import sys
if __name__=='__main__':
    first,second=map(Path,sys.argv[1:])
    assert sha256(first.read_bytes()).hexdigest()=='933e2567e666c64dc58ebfd53f8d367f0b0eac3f7bd8d2d681c15e5f5db26171'
    assert sha256(second.read_bytes()).hexdigest()=='11429e897d76194789cd81de67e05a4c02730148b9e3bc377ff4b3d08800b8f2'
    assert point(first,440000,R(3)/20,R(1)/60)<R('5.556881')
    assert point(second,360000,R(3)/20,R(1)/60)<R('5.559094')
    print('both comparison witnesses passed')
