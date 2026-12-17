import unittest
from unittest.mock import patch
import numpy as np
from tracking import *
class Checks(unittest.TestCase):
 def test_split(self):
  p,v,q=sites(); sets=[set(map(tuple,a[:,:2])) for a in (p,v,q)]
  # p and v are row-disjoint; they can share a horizontal column, but q cannot.
  self.assertFalse(set(map(tuple,p))&set(map(tuple,v))); self.assertFalse((sets[0]|sets[1])&sets[2])
 def test_trajectory(self):
  for f in FAMILIES:
   x=trajectory(f,2026)/SCALE; self.assertTrue(np.all((x>LO)&(x<HI))); self.assertEqual(len(x),24); self.assertEqual(np.ptp(x[:,3]),0)
 def test_linearity(self):
  p,_,_=sites(); x=trajectory('smooth',2026)[0]; y=x.copy();y[3]*=2; np.testing.assert_allclose(observe(p,y),2*observe(p,x))
 def test_predict(self):
  a=COLD.copy(); b=a.copy();b[0]+=.1; b[3]+=.1; p=predict([a,b]);self.assertAlmostEqual(p[0],.2);self.assertEqual(p[3],b[3])
 def test_predict_bounds(self):
  self.assertTrue(np.all(predict([LO,HI])<HI));self.assertTrue(np.all(predict([HI,LO])>LO))
 def test_noiseless(self):
  p,v,_=sites();x=trajectory('smooth',2026)[0]; f,_=step('cold',[],p,observe(p,x),v,observe(v,x)); np.testing.assert_allclose(f*SCALE,x,atol=1e-5)
 def test_accept(self):
  p,v,_=sites();x=trajectory('smooth',2026)[0]; f,d=step('rollback',[x/SCALE,x/SCALE],p,observe(p,x),v,observe(v,x));self.assertTrue(d['accepted']);np.testing.assert_allclose(f*SCALE,x,atol=1e-5)
 def test_rollback(self):
  p,v,_=sites();x=trajectory('smooth',2026)[0];h=[COLD.copy(),COLD.copy()];old=np.array(h);y=observe(p,x);z=observe(v,x)+100; a,d=step('rollback',h,p,y,v,z);b,_=step('warm',h,p,y,v,z);self.assertTrue(d['rejected']);np.testing.assert_array_equal(a,b);np.testing.assert_array_equal(h,old)
 def test_determinism(self):
  a=run('turn',2026);b=run('turn',2026);self.assertEqual(a,b)
 def test_receipt(self):
  d=json.loads(Path(__file__).with_name('results.json').read_text());self.assertEqual(len(d['runs']),12); self.assertEqual(sum(len(r['truth']) for r in d['runs']),288); self.assertEqual(d['summary'],summary(d['runs']));self.assertEqual(d['summary']['rollback']['accepted']+d['summary']['rollback']['rejected'],264)
if __name__=='__main__':unittest.main()
