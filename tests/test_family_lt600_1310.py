"""Verify the published interface and data of the 1310 nm LT ridge family."""
import hashlib
import json
from pathlib import Path
import unittest
import numpy as np
from modelib import load_family

FAMILY=Path(__file__).resolve().parents[1]/'families'/'lt600_ridge_1310'

class LT600Ridge1310Tests(unittest.TestCase):
 @classmethod
 def setUpClass(cls): cls.family=load_family(FAMILY)
 def test_checksums(self):
  m=json.loads((FAMILY/'family.json').read_text());checks=m['sha256'];names={'sections.npz','overlaps.npz','README.md','validation.json'}
  self.assertEqual(set(checks),names|{'family.json'})
  for name in names:
   with self.subTest(name=name):self.assertEqual(hashlib.sha256((FAMILY/name).read_bytes()).hexdigest(),checks[name])
  expected=checks.pop('family.json');self.assertEqual(hashlib.sha256((json.dumps(m,indent=2,ensure_ascii=False)+'\n').encode()).hexdigest(),expected)
 def test_grid_and_arrays(self):
  f=self.family;np.testing.assert_allclose(f.w_um,np.arange(18,801)/100,rtol=0,atol=1e-12)
  for name in ('neff','te_fraction','ridge_fraction','native_mode'):self.assertEqual(getattr(f,name).shape,(783,32))
  self.assertEqual(f.overlap_conj.shape,(782,32,32));self.assertAlmostEqual(f.wavelength_m,1310e-9,places=15)
  for row in f.native_mode:self.assertEqual(sorted(row.tolist()),list(range(1,33)))
 def test_wide_modes(self):
  f=self.family;index=f.section_index(8.)
  for mode,expected in (('TE0',1.9938),('TM0',1.9366)):
   with self.subTest(mode=mode):self.assertLessEqual(abs(f.neff[index,f.mode_index(8.,mode)].real-expected),.005)
 def test_identity_and_reciprocal_propagation(self):
  f=self.family;i=f.section_index(1.);identity=f.transfer_cells([],first=i,last=i);np.testing.assert_allclose(identity,np.eye(32),rtol=0,atol=1e-12)
  matrix=f.transmission([(0.,1.),(20.,4.)]);self.assertTrue(np.isfinite(matrix).all());self.assertTrue(np.all((abs(matrix)**2).sum(axis=0)<=1+1e-9))
 def test_validation_library_values(self):
  f=self.family;validation=json.loads((FAMILY/'validation.json').read_text());self.assertEqual(sum(len(t['comparison']) for t in validation['tapers']),12)
  for taper in validation['tapers']:
   start,end=taper['widths_um']; mode=taper['input_mode']
   for row in taper['comparison']:
    with self.subTest(start=start,end=end,length=row['length_um']):
     matrix=f.transmission([(0.,start),(row['length_um'],end)]);src=f.mode_index(start,mode);powers=abs(matrix)**2;columns=list(f.bound_modes(end).values())
     for label,value in zip(taper['output_modes'],row['library']):
      if value is None:continue
      actual=powers[columns,src].sum() if label=='all_bound_modes' else f.power(matrix,start,mode,end,label)
      self.assertAlmostEqual(actual,value,places=9)

if __name__=='__main__':unittest.main()
