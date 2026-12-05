import unittest,numpy as np
from cationize_protein.potential_solvers import screened_coulomb,pbsa_input,pbsa_to_thermal
class Potentials(unittest.TestCase):
 def test_unscreened_single_charge_and_salt_reduce_potential(self):
  a=screened_coulomb([[0,0,0]],[1],[[10,0,0]],temperature_K=298.,dielectric=78.5,salt_M=0.)
  self.assertAlmostEqual(float(a[0]),.7143,delta=.002)
  b=screened_coulomb([[0,0,0]],[1],[[10,0,0]],temperature_K=298.,dielectric=78.5,salt_M=.15)
  self.assertGreater(b[0],0);self.assertLess(b[0],a[0])
  np.testing.assert_allclose(screened_coulomb([[0,0,0]],[-1],[[10,0,0]],salt_M=0),-a,rtol=1e-10)
 def test_invalid_field_and_singular_point_rejected(self):
  with self.assertRaises(ValueError):screened_coulomb([[0,0,0]],[1],[[0,0,0]])
  with self.assertRaises(ValueError):screened_coulomb([[0,0,0]],[1],[[1,0,0]],salt_M=-1)
 def test_pbsa_units_and_input_are_explicit(self):
  text=pbsa_input(temperature_K=298.,salt_M=.15,spacing_A=.75,solute_dielectric=2.,solvent_dielectric=78.5,ion_radius_A=2.,fillratio=4.)
  for token in ('radiopt=0','npbopt=0','solvopt=1','phiform=2','istrng=150','pbtemp=298'):self.assertIn(token,text)
  self.assertAlmostEqual(pbsa_to_thermal(np.array([.00198720425864083*298]),298)[0],1.)


class MergedTypeTests(unittest.TestCase):
 def test_pbsa_topology_shares_identical_bonded_types_without_changing_energy(self):
  import numpy as np,parmed as pmd
  from openmm import Context,VerletIntegrator,Platform,unit
  from openmm.app import NoCutoff
  from pathlib import Path
  from cationize_protein.workflow import _pdb_structure
  from cationize_protein.resources import default_parameters
  from cationize_protein.potential_solvers import merge_bonded_types
  peptide=Path(__file__).resolve().parents[1]/'examples/pdb_checks/reference_peptide.pdb'
  structure,_=_pdb_structure(peptide,default_parameters())
  def energy(item):
   c=Context(item.createSystem(nonbondedMethod=NoCutoff),VerletIntegrator(.001),Platform.getPlatformByName('Reference'))
   c.setPositions(np.asarray(structure.coordinates)*unit.angstrom)
   return c.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
  plain=pmd.amber.AmberParm.from_structure(structure);merged=pmd.amber.AmberParm.from_structure(structure)
  before=merged.pointers['NPTRA'];merge_bonded_types(merged)
  self.assertLess(merged.pointers['NPTRA'],before)
  self.assertAlmostEqual(energy(merged),energy(plain),places=6)
  np.testing.assert_array_equal([a.charge for a in merged.atoms],[a.charge for a in plain.atoms])


class TimeoutTests(unittest.TestCase):
 def test_pbsa_time_limit_is_reported_as_a_solver_error(self):
  import subprocess,sys,tempfile
  from pathlib import Path
  from unittest.mock import patch
  from cationize_protein.electrostatics import APBSConfig,APBSError
  from cationize_protein.potential_solvers import run_pbsa
  from cationize_protein.topology import inspect_structure
  from cationize_protein.workflow import _pdb_structure
  from cationize_protein.resources import default_parameters
  peptide=Path(__file__).resolve().parents[1]/'examples/pdb_checks/reference_peptide.pdb'
  structure,_=_pdb_structure(peptide,default_parameters())
  with tempfile.TemporaryDirectory() as tmp, \
       patch('subprocess.run',side_effect=subprocess.TimeoutExpired('pbsa',5)):
   with self.assertRaisesRegex(APBSError,'solver limit'):
    run_pbsa(structure,inspect_structure(structure),np.zeros((1,3)),Path(tmp)/'pb',
             APBSConfig(executable=sys.executable,spacing_A=.75,timeout_seconds=5.))

