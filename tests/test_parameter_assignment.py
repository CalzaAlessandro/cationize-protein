import importlib.util
import unittest


class AssignmentAPITests(unittest.TestCase):
    def test_unsupported_force_field_never_falls_back_to_ff14(self):
        from cationize_protein.parameter_assignment import parameterize
        with self.assertRaisesRegex(ValueError, 'Unknown protein force field'):
            parameterize(None, '.', force_field='OpenFF')

    @unittest.skipUnless(importlib.util.find_spec('openmm') is not None and importlib.util.find_spec('parmed') is not None,'Numerical runtime required')
    def test_missing_unrelated_product_template_does_not_block_native_alternate_field(self):
        from test_native_states import native_peptide
        from cationize_protein.parameter_assignment import parameterize
        from cationize_protein.resources import default_parameters
        native=native_peptide('HIE')
        for field in ('ff19SB','ff99SBildn'):
            with self.subTest(force_field=field):
                typed,system=parameterize(native,default_parameters(),force_field=field)
                self.assertEqual(len(typed.atoms),system.getNumParticles())


class BondedCoverageTests(unittest.TestCase):
    class _Force:
        def __init__(self, name, count):
            self.name, self.count = name, count
        def getNumBonds(self):
            return self.count
        getNumAngles = getNumBonds

    class _System:
        def __init__(self, bonds, angles):
            self.forces = [BondedCoverageTests._Force('HarmonicBondForce', bonds), BondedCoverageTests._Force('HarmonicAngleForce', angles)]
        def getForces(self):
            return [type('HarmonicBondForce', (), {'getNumBonds': lambda s, n=self.forces[0].count: n})(),
                    type('HarmonicAngleForce', (), {'getNumAngles': lambda s, n=self.forces[1].count: n})()]

    class _Topology:
        # chain of 4 atoms: 3 bonds, 2 angles
        def bonds(self):
            atoms = [type('A', (), {'index': i})() for i in range(4)]
            return [(atoms[i], atoms[i + 1]) for i in range(3)]

    def test_complete_terms_pass(self):
        from cationize_protein.bonded_coverage import check_bonded_coverage
        check_bonded_coverage(self._System(3, 2), self._Topology())

    def test_missing_angle_or_bond_term_is_an_error(self):
        from cationize_protein.bonded_coverage import check_bonded_coverage
        for bonds, angles in ((3, 1), (2, 2)):
            with self.subTest(bonds=bonds, angles=angles):
                with self.assertRaisesRegex(ValueError, 'lacks parameters'):
                    check_bonded_coverage(self._System(bonds, angles), self._Topology())


if __name__ == '__main__': unittest.main()
