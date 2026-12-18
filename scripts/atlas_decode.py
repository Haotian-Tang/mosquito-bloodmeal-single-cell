"""Read CELLxGENE Matrix FlatBuffers using the published NetEncoding schema.

Only read operations, with bounds/type/shape validation. No generated runtime needed.
Schema: github.com/chanzuckerberg/single-cell-explorer/blob/main/fbs/matrix.fbs
"""
import json
import struct
from pathlib import Path
import numpy as np
import pandas as pd

def decode(path):
    b = Path(path).read_bytes()
    def u32(p): return struct.unpack_from('<I', b, p)[0]
    def field(t, i):
        v = t - struct.unpack_from('<i', b, t)[0]
        if 4 + 2*i >= struct.unpack_from('<H', b, v)[0]: return 0
        o = struct.unpack_from('<H', b, v+4+2*i)[0]
        return t+o if o else 0
    def ptr(p): return p+u32(p) if p else 0
    def vector(t, i, dtype):
        v = ptr(field(t, i))
        if not v: return np.array([], dtype=dtype)
        n = u32(v); a = np.frombuffer(b, dtype=dtype, count=n, offset=v+4)
        return a.copy()
    def array(kind, t):
        if kind == 0: return None
        if kind in (1,2,3,4):
            return vector(t, 0, {1:'<f4',2:'<i4',3:'<u4',4:'<f8'}[kind])
        if kind == 5: return json.loads(vector(t,0,'u1').tobytes())
        if kind in (6,7,8):
            codes = vector(t,0,{6:'i1',7:'<i2',8:'<i4'}[kind])
            lookup = json.loads(vector(t,1,'u1').tobytes())
            return [lookup[str(int(c))] for c in codes]
        if kind == 9:
            codes = vector(t,0,'<i2')
            mx = struct.unpack_from('<f',b,field(t,1))[0]
            mn = struct.unpack_from('<f',b,field(t,2))[0]
            nb = struct.unpack_from('<i',b,field(t,3))[0]
            return codes*(mx-mn)/nb+mn
        raise ValueError(f'Unsupported array type {kind}')
    root = u32(0)
    nr, nc = u32(field(root,0)), u32(field(root,1))
    kp = field(root,3); kind = b[kp] if kp else 0
    names = array(kind,ptr(field(root,4))) if kind else list(range(nc))
    if np.isscalar(names): names = [names]
    assert len(names) == nc
    v = ptr(field(root,2)); assert u32(v) == nc
    cols = {}
    for i in range(nc):
        t = ptr(v+4+4*i); k = b[field(t,0)]
        a = array(k,ptr(field(t,1)))
        assert len(a) == nr, (names[i],len(a),nr)
        cols[names[i]] = a
    out = pd.DataFrame(cols)
    assert out.shape == (nr,nc) and out.columns.is_unique
    return out

if __name__ == '__main__':
    import sys
    x = decode(sys.argv[1]); x.to_csv(sys.argv[2],index=False)
    print(x.shape, x.head().to_string(index=False))
