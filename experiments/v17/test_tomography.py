import unittest
import numpy as np
from scipy.integrate import quad
from tomography import *
class Checks(unittest.TestCase):
 def setUp(self): self.p=np.array([[100.,200.,20.]]); self.s=np.array([[15.,25.,-200.]])
 def test_clock(self):
  r=np.linalg.norm(self.p-self.s); rr=np.linalg.norm(REF-self.s); self.assertAlmostEqual(kernel(self.p,self.s)[0,0,0]/(-GM/C**2),1/r-1/rr,places=14)
 def test_gravity_derivative(self):
  for i in range(3):
   h=np.eye(3)[i]*.01; diff=(kernel(self.p+h,self.s)[0,0,0]-kernel(self.p-h,self.s)[0,0,0])/.02
   np.testing.assert_allclose(-C*C*diff,kernel(self.p,self.s)[0,1+i,0],rtol=1e-7)
 def test_tidal_derivative(self):
  for j,(a,b) in enumerate([(0,0),(1,1),(0,1),(0,2),(1,2)]):
   h=np.eye(3)[b]*.01; diff=(kernel(self.p+h,self.s)[0,1+a,0]-kernel(self.p-h,self.s)[0,1+a,0])/.02
   np.testing.assert_allclose(diff,kernel(self.p,self.s)[0,4+j,0],rtol=1e-7)
 def test_integral(self):
  e=self.p+np.array([63.,0.,0.]); u=(e-self.p)/63; ref=quad(lambda t:1/np.linalg.norm(self.p+t*u-self.s),0,63,epsabs=1e-13)[0]
  np.testing.assert_allclose(integral(self.p,e,self.s)[0,0],ref,rtol=1e-12)
 def test_linear(self):
  s=np.vstack([self.s,self.s+[10,20,30]]); k=kernel(self.p,s); np.testing.assert_allclose(k@[2,3],2*kernel(self.p,s[:1])[:,:,0]+3*kernel(self.p,s[1:])[:,:,0],rtol=1e-14,atol=0)
 def test_split(self):
  p,q=sensors(); self.assertFalse(set(map(tuple,p[:,:2]))&set(map(tuple,q[:,:2])))
 def test_fit(self):
  A=np.eye(3)*100; np.testing.assert_allclose(fit(A,np.array([100,200,300])),[1,2,3],rtol=1e-5)
 def test_refine(self):
  s=grid(200); x=refine(s,np.arange(len(s))); self.assertEqual(len(x),len(np.unique(x,axis=0))); self.assertTrue((x[:,2]<=-100).all()); self.assertTrue((x[:,2]>=-500).all()); self.assertTrue(set(map(tuple,s))<=set(map(tuple,x)))
 def test_zero(self): self.assertTrue((fit(np.eye(3),np.zeros(3))==0).all())
 def test_shell_nonuniqueness(self):
  # numerical exterior angular average of a uniform spherical shell vs point mass
  r=400.; a=100.; k=quad(lambda mu:1/np.sqrt(r*r+a*a-2*r*a*mu),-1,1,epsabs=1e-13)[0]/2
  self.assertAlmostEqual(k,1/r,places=13)
if __name__=='__main__': unittest.main()
