"""Independent exact rational testing of the deposited C primitives.
This never writes to the original or root's full-rerun directories.
"""
import ctypes as ct
import importlib.util
import json
import math
from pathlib import Path
import random
import struct
import sys
import time
from fractions import Fraction as F

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('audit_mpfr_bounds',HERE/'mpfr_bounds.py')
mp=importlib.util.module_from_spec(spec);spec.loader.exec_module(mp)

class CI(ct.Structure):
    _fields_=[('lo',ct.c_double),('hi',ct.c_double)]
lib=ct.CDLL(str(HERE/'interval_core_original.so'))
lib.iv_environment.restype=ct.c_int
lib.iv_operations.argtypes=[ct.c_int,CI,CI,ct.POINTER(CI)]
assert lib.iv_environment()==1
rng=random.Random(2026112302)

def finite_random():
    while True:
        bits=rng.getrandbits(64)
        if ((bits>>52)&2047)!=2047:
            return struct.unpack('d',struct.pack('Q',bits))[0]

def bounds_check(lo,hi,true_lo,true_hi,tag):
    assert not math.isnan(lo) and not math.isnan(hi),(tag,'NaN',lo,hi)
    assert lo<=hi,(tag,'reversed',lo,hi)
    assert lo!=math.inf and hi!=-math.inf,(tag,'invalid infinity',lo,hi)
    assert lo==-math.inf or F.from_float(lo)<=true_lo,(tag,'lower',lo,true_lo)
    assert hi==math.inf or F.from_float(hi)>=true_hi,(tag,'upper',hi,true_hi)

seed=[0.,-0.,math.ulp(0.),-math.ulp(0.),2.**-1022,-2.**-1022,
      1.,-1.,math.nextafter(1.,math.inf),math.nextafter(1.,0.),
      sys.float_info.max,-sys.float_info.max,2.**-500,-2.**-500,
      2.**500,-2.**500]
start=time.time();counts={name:0 for name in ('add','sub','mul','div')}
nonfinite_valid=0
for n in range(10000):
    vals=[seed[(n+j*7)%len(seed)] if n<256 else finite_random() for j in range(4)]
    a=sorted(vals[:2]);b=sorted(vals[2:])
    for op,name in [(0,'add'),(1,'sub'),(2,'mul')]:
        exact=[]
        for x in a:
            for y in b:
                xx,yy=F.from_float(x),F.from_float(y)
                exact.append(xx+yy if op==0 else xx-yy if op==1 else xx*yy)
        out=CI();lib.iv_operations(op,CI(*a),CI(*b),ct.byref(out))
        bounds_check(out.lo,out.hi,min(exact),max(exact),(name,a,b))
        nonfinite_valid+=int(not math.isfinite(out.lo) or not math.isfinite(out.hi))
        counts[name]+=1
    den=sorted([abs(y) if y else math.ulp(0.) for y in b])
    exact=[F.from_float(x)/F.from_float(y) for x in a for y in den]
    out=CI();lib.iv_operations(3,CI(*a),CI(*den),ct.byref(out))
    bounds_check(out.lo,out.hi,min(exact),max(exact),('div',a,den))
    nonfinite_valid+=int(not math.isfinite(out.lo) or not math.isfinite(out.hi))
    counts['div']+=1

rat_count=0
for n in range(10000):
    numerator=rng.getrandbits(rng.randrange(1,4000))*(-1 if rng.randrange(2) else 1)
    denominator=rng.getrandbits(rng.randrange(1,4000)) or 1
    q=F(numerator,denominator)
    try:
        z=mp.rat(q)
    except OverflowError:
        continue
    bounds_check(z.lo,z.hi,q,q,('rat',q))
    rat_count+=1

# Independent high-precision reference for the MPFR endpoint wrappers.
# This checks implementation/precision consistency, not independence of MPFR.
def high_unary(name,x,upper):
    a,b=mp.M(x,prec=768),mp.M(prec=768)
    rnd=mp.RNDU if upper else mp.RNDD
    getattr(mp._lib,'mpfr_'+name)(ct.byref(b.s),ct.byref(a.s),rnd)
    return mp._lib.mpfr_get_d(ct.byref(b.s),rnd)
def high_pow(x,y,upper):
    a,b,c=mp.M(x,prec=768),mp.M(y,prec=768),mp.M(prec=768)
    rnd=mp.RNDU if upper else mp.RNDD
    mp._lib.mpfr_pow(ct.byref(c.s),ct.byref(a.s),ct.byref(b.s),rnd)
    return mp._lib.mpfr_get_d(ct.byref(c.s),rnd)

trans_count=0
for n in range(1000):
    x=math.ldexp(rng.uniform(.5,1.),rng.randrange(-1000,1000))
    for name in ('sqrt','cbrt'):
        lo,hi=mp.unary(name,x),mp.unary(name,x,True)
        assert lo<=high_unary(name,x,False)<=high_unary(name,x,True)<=hi,(name,x,lo,hi)
        trans_count+=1
    x=math.ldexp(rng.uniform(.5,1.),rng.randrange(-20,20))
    y=rng.uniform(-3,3)
    lo,hi=mp.binary('pow',x,y),mp.binary('pow',x,y,True)
    assert lo<=high_pow(x,y,False)<=high_pow(x,y,True)<=hi,('pow',x,y,lo,hi)
    trans_count+=1

rec=dict(pass_audit=True,c_primitive_tests=counts,
         valid_infinite_enclosures=nonfinite_valid,
         rational_conversion_tests=rat_count,
         mpfr_192_vs_768_endpoint_checks=trans_count,
         mpfr_version=mp.version(),elapsed_seconds=time.time()-start,
         scope='Independent primitive/environment audit; not the full spectral certificate')
(HERE/'independent_primitive_audit.json').write_text(json.dumps(rec,indent=2)+'\n')
print(json.dumps(rec,indent=2))
