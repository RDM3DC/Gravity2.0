import unittest
import numpy as np
from hillside import *
class Checks(unittest.TestCase):
 def test_conservation(self):
  a,b=geometry(); self.assertEqual(a.shape,b.shape); np.testing.assert_allclose(b[:,0]-a[:,0],650); np.testing.assert_allclose(a[:,2]+b[:,2],60)
  for d in DAYS:
   ledger=mass_ledger(d);self.assertEqual(len(ledger),128);self.assertAlmostEqual(ledger.sum(),0,places=5);self.assertTrue(np.all(ledger[:64]<=0));self.assertTrue(np.all(ledger[64:]>=0))
 def test_bounds_monotone(self):
  t=np.array([truth(d) for d in DAYS]);self.assertTrue(np.all((t>=0)&(t<=1)));self.assertTrue(np.all(np.diff(t,axis=0)>=0));self.assertEqual(t[0].sum(),0);self.assertEqual(t[-1].sum(),47)
 def test_top_first(self):
  t=truth(15).reshape(-1,4);self.assertTrue(np.all(t[:,:3]==0));self.assertTrue(np.all(t[:,3]>0))
 def test_partition(self):
  p,q=points();self.assertEqual(len(p)+len(q),48);self.assertFalse(set(map(tuple,p))&set(map(tuple,q)))
 def test_reference(self):
  k=kernel(REF[None,:]);np.testing.assert_allclose(k[0,[0,3]],0,atol=1e-30)
 def test_gradient(self):
  p=np.array([[-200.,0,5.]]);d=np.array([[0,0,.01]]);a=kernel(p); g=-C*C*(kernel(p+d)[:,0]-kernel(p-d)[:,0])/.02*1e8;np.testing.assert_allclose(g,a[:,1],rtol=1e-7,atol=1e-7)
 def test_tidal(self):
  p=np.array([[-200.,0,5.]]);d=np.array([[0,0,.01]]);g=(kernel(p+d)[:,1]-kernel(p-d)[:,1])/.02*10;np.testing.assert_allclose(g,kernel(p)[:,2],rtol=1e-7,atol=1e-7)
 def test_quadrature(self):
  p,_=points();a=kernel(p,3);b=kernel(p,5);self.assertLess(np.linalg.norm(a[:,1]-b[:,1])/np.linalg.norm(b[:,1]),.01)
 def test_uniform_inverse(self):
  p,_=points();a=kernel(p)[:,1];w,b=invert(a,a@np.full(64,.4)+2,'uniform');np.testing.assert_allclose(w,.4,atol=1e-4);self.assertAlmostEqual(b,2,places=3)
 def test_voxel_bounds(self):
  p,_=points();a=kernel(p)[:,1];w,b=invert(a,a@truth(90)+3,'voxel');self.assertTrue(np.all((w>=0)&(w<=1)));self.assertLess(abs(w.sum()/47-1),.03)
if __name__=='__main__':unittest.main()
