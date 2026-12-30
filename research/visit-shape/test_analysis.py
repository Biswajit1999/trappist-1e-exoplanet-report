import numpy as np
from analyze import load, center_rms, design

b,d,e=load()
assert d.shape == e.shape == (6,4,59)
assert np.isfinite(d).all() and (e>0).all()
delta=np.array([[10.,20.,30.],[-2.,7.,11.]])
w=np.array([1.,2.,1.])
o,c,r=center_rms(delta,w)
assert np.allclose((c*w).sum(axis=-1),0)
assert np.allclose(r,center_rms(delta+123,w)[2])
assert np.allclose(r,center_rms(-delta,w)[2])
assert np.allclose(center_rms(np.ones_like(delta)*50,w)[2],0)
mask, pairs=design(b,d,e,0,6,"width")
assert mask.sum()==59 and len(pairs)==6
assert np.isclose(np.median(pairs[0][4]),254.17,atol=.01)
print("Source identity, matched support, sign/offset invariance, and regression: passed")
