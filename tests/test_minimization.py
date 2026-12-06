import math
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import openmm
from openmm import unit

from cationize_protein import minimization
from cationize_protein.minimization import amber_input, group_restraints, parse_amber_minimum


class MinimizationTests(unittest.TestCase):
    def test_group_restraints_keep_exact_indices_without_mask_length_limit(self):
        indices=list(range(0,6000,3))+[5999]
        text=group_restraints(indices,10.)
        recovered=[]
        for line in text.splitlines():
            if line.startswith('ATOM '):
                numbers=list(map(int,line.split()[1:]))
                for a,b in zip(numbers[::2],numbers[1::2]):recovered.extend(range(a-1,b))
        self.assertEqual(recovered,sorted(indices))
        self.assertTrue(text.endswith('END\nEND\n'))

    def test_amber_minimization_has_no_dynamics_and_uses_explicit_group_restraints(self):
        text=amber_input([0,3],restraint=10.,tolerance=.1,max_iterations=20000)
        self.assertIn('imin=1',text)
        self.assertIn('igb=8',text)
        self.assertIn('saltcon=0.0',text)
        self.assertIn("restraintmask=''",text)
        self.assertIn('ATOM 1 1 4 4',text)

    def test_amber_parser_requires_final_complete_finite_gradient(self):
        text='FINAL RESULTS\n NSTEP ENERGY RMS GMAX NAME NUMBER\n 88 -123.50 0.010 0.050 CA 5\n Total wall time: 1.0 seconds\n'
        result=parse_amber_minimum(text,.1)
        self.assertEqual(result['steps'],88)
        self.assertEqual(result['energy_kcal_mol'],-123.50)
        self.assertEqual(parse_amber_minimum(text.replace('Total wall time: 1.0 seconds','5. TIMINGS\n| Run done at 15:25:17.077 on 10/20/2026'),.1)['steps'],88)
        for bad in [text.replace('Total wall time:','interrupted'),text.replace('0.010','NaN'),text.replace('0.010','1.5')]:
            with self.subTest(bad=bad),self.assertRaises(RuntimeError):parse_amber_minimum(bad,.1)

    def test_openmm_minimize_scales_tolerance_to_component_rms_and_polishes_float32_stall(self):
        coords = np.zeros((2, 3), float)
        typed = SimpleNamespace(coordinates=coords.copy())
        info = SimpleNamespace(atoms=[0, 1], coordinates=coords.copy(), protected_atoms=(0,))
        calls = []
        created_contexts = []

        class FakeSystem:
            def addForce(self, force):
                return 0

        class FakeState:
            def __init__(self, vec_rms):
                self._vec = vec_rms

            def getPositions(self, asNumpy=True):
                return coords * unit.angstrom

            def getForces(self, asNumpy=True):
                # Uniform per-atom force norm == self._vec (in kcal/(mol A) converted to kJ/(mol nm)).
                arr = np.tile([self._vec, 0.0, 0.0], (2, 1)) * 41.84
                return arr * unit.kilojoules_per_mole / unit.nanometer

            def getPotentialEnergy(self):
                return -10.0 * unit.kilojoules_per_mole

        class FakeContext:
            def __init__(self, system, integrator, platform, props):
                if props.get('Precision') == 'double':
                    raise Exception('double unsupported')
                self.platform_name = platform.getName()
                self.props = dict(props)
                created_contexts.append((self.platform_name, self.props))

            def setPositions(self, pos):
                pass

            def getState(self, **kw):
                return FakeState(0.13 if self.platform_name == 'OpenCL' else 0.06)

        class FakePlatform:
            def __init__(self, name):
                self._name = name

            def getName(self):
                return self._name

        def fake_minimize(ctx, tol, max_iter):
            tol_kcal_A = tol.value_in_unit(unit.kilojoules_per_mole / unit.nanometer) / 41.84
            calls.append((ctx.platform_name, round(tol_kcal_A, 8), max_iter))

        with (
            patch('cationize_protein.parameter_assignment.parameterize', return_value=(typed, FakeSystem())),
            patch('cationize_protein.topology.inspect_structure', return_value=info),
            patch.object(openmm, 'Context', FakeContext),
            patch.object(openmm, 'VerletIntegrator', lambda dt: SimpleNamespace()),
            patch.object(openmm, 'CustomExternalForce', lambda expr: SimpleNamespace(addGlobalParameter=lambda *a: None, addPerParticleParameter=lambda *a: None, addParticle=lambda *a: None)),
            patch.object(openmm.Platform, 'getPlatformByName', staticmethod(lambda name: FakePlatform(name))),
            patch.object(openmm.LocalEnergyMinimizer, 'minimize', staticmethod(fake_minimize)),
        ):
            _, rec = minimization.minimize(
                typed, 'unused', tolerance_kcal_A=0.1, max_iterations=200, platform='OpenCL', threads=1,
            )

        self.assertAlmostEqual(calls[0][1], 0.1 / math.sqrt(3.0), places=7)
        self.assertIn('OpenCL', [c[0] for c in calls])
        self.assertEqual(calls[-1][0], 'CPU')
        self.assertEqual(rec['platform'], 'OpenCL')
        self.assertEqual(rec['polish_platform'], 'CPU')
        self.assertLessEqual(rec['RMS_force_kcal_mol_A'], 0.105)
        self.assertEqual(created_contexts[0], ('OpenCL', {}))
        self.assertEqual(created_contexts[-1][0], 'CPU')

    def test_openmm_steepest_descent_bridge_recovers_on_same_platform_without_fallback(self):
        coords = np.zeros((2, 3), float)
        typed = SimpleNamespace(coordinates=coords.copy())
        info = SimpleNamespace(atoms=[0, 1], coordinates=coords.copy(), protected_atoms=(0,))
        min_calls = []

        class FakeSystem:
            def addForce(self, force):
                return 0

        class FakeState:
            def __init__(self, vec_rms):
                self._vec = vec_rms

            def getPositions(self, asNumpy=True):
                return coords * unit.angstrom

            def getForces(self, asNumpy=True):
                arr = np.tile([self._vec, 0.0, 0.0], (2, 1)) * 41.84
                return arr * unit.kilojoules_per_mole / unit.nanometer

            def getPotentialEnergy(self):
                return -10.0 * unit.kilojoules_per_mole

        class FakeContext:
            def __init__(self, system, integrator, platform, props):
                self.platform_name = platform.getName()
                self.minimize_count = 0

            def setPositions(self, pos):
                pass

            def getState(self, **kw):
                return FakeState(0.15 if self.minimize_count <= 1 else 0.05)

        class FakePlatform:
            def __init__(self, name):
                self._name = name

            def getName(self):
                return self._name

        def fake_minimize(ctx, tol, max_iter):
            ctx.minimize_count += 1
            min_calls.append(ctx.platform_name)

        with (
            patch('cationize_protein.parameter_assignment.parameterize', return_value=(typed, FakeSystem())),
            patch('cationize_protein.topology.inspect_structure', return_value=info),
            patch.object(openmm, 'Context', FakeContext),
            patch.object(openmm, 'VerletIntegrator', lambda dt: SimpleNamespace()),
            patch.object(openmm, 'CustomExternalForce', lambda expr: SimpleNamespace(addGlobalParameter=lambda *a: None, addPerParticleParameter=lambda *a: None, addParticle=lambda *a: None)),
            patch.object(openmm.Platform, 'getPlatformByName', staticmethod(lambda name: FakePlatform(name))),
            patch.object(openmm.LocalEnergyMinimizer, 'minimize', staticmethod(fake_minimize)),
        ):
            _, rec = minimization.minimize(
                typed, 'unused', tolerance_kcal_A=0.1, max_iterations=200, platform='OpenCL', threads=1,
            )

        self.assertEqual(min_calls, ['OpenCL', 'OpenCL'])
        self.assertEqual(rec['platform'], 'OpenCL')
        self.assertNotIn('polish_platform', rec)
        self.assertAlmostEqual(rec['RMS_force_kcal_mol_A'], 0.05, places=6)


if __name__=='__main__':unittest.main()
