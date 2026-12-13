"""Verify custom alkyl-amide carbon type JC, fitted tau1 torsion, and native PRO isolation."""
import unittest
from openmm import unit
from openmm.app import Element
import numpy as np
import parmed

from cationize_protein import forcefields, off, parameter_assignment
from cationize_protein.resources import default_parameters


class CustomTorsionTests(unittest.TestCase):
    def test_jc_torsion_assigned_across_all_force_fields_without_altering_native_pro(self):
        pdir = default_parameters()
        asc = off.read_units(pdir / 'ASC.lib')['ASC']
        el_by_z = {z: Element.getByAtomicNumber(z) for z in (1, 6, 7, 8, 16)}
        u_types = {a['name']: a['amber_type'] for a in asc['atoms']}
        self.assertEqual(u_types['C5'], 'JC')

        for ff_name in ('ff14SB', 'ff19SB', 'ff99SBildn'):
            ff = forcefields.load_forcefield(pdir, ff_name, implicit=False)
            struct = parmed.Structure()

            def add_native(rname):
                res_t = ff._templates[rname]
                resnum = len(struct.residues) + 1
                pdb_name = rname[1:] if len(rname) == 4 and rname[0] in ('N', 'C') else rname
                amap = {}
                for a in res_t.atoms:
                    el = ff._atomTypes[a.type].element
                    pa = parmed.Atom(name=a.name, atomic_number=el.atomic_number, mass=el.mass.value_in_unit(unit.dalton))
                    struct.add_atom(pa, pdb_name, resnum)
                    amap[a.name] = pa
                for i1, i2 in res_t.bonds:
                    struct.bonds.append(parmed.Bond(amap[res_t.atoms[i1].name], amap[res_t.atoms[i2].name]))
                return amap

            m_n = add_native('NALA')
            resnum = len(struct.residues) + 1
            m_u = {}
            for a in asc['atoms']:
                el = el_by_z[a['atomic_number']]
                pa = parmed.Atom(name=a['name'], atomic_number=a['atomic_number'], mass=el.mass.value_in_unit(unit.dalton))
                struct.add_atom(pa, 'ASC', resnum)
                m_u[a['name']] = pa
            for i1, i2 in asc['bonds']:
                struct.bonds.append(parmed.Bond(m_u[asc['atoms'][i1]['name']], m_u[asc['atoms'][i2]['name']]))
            m_c = add_native('CPRO')
            struct.bonds.append(parmed.Bond(m_n['C'], m_u['N1']))
            struct.bonds.append(parmed.Bond(m_u['C2'], m_c['N']))
            struct.coordinates = np.array([[i * 1.5, (i % 3) * 1.2, (i % 5) * 0.8] for i in range(len(struct.atoms))], float)

            typed, sys_omm = parameter_assignment.parameterize(struct, pdir, force_field=ff_name, implicit=False)
            ptf = next(f for f in sys_omm.getForces() if type(f).__name__ == 'PeriodicTorsionForce')
            t_by_idx = {a.idx: a for a in typed.atoms}
            jc_terms = []
            for ti in range(ptf.getNumTorsions()):
                i1, i2, i3, i4, per, ph, k = ptf.getTorsionParameters(ti)
                if not all(t_by_idx[x].residue.idx == 1 for x in (i1, i2, i3, i4)):
                    continue
                ts = tuple(u_types[t_by_idx[x].name] for x in (i1, i2, i3, i4))
                if ts in (('C', 'N', 'JC', 'CT'), ('CT', 'JC', 'N', 'C')):
                    vk = k.value_in_unit(unit.kilocalories_per_mole) * (1.0 if abs(ph.value_in_unit(unit.radians)) < 1e-3 else -1.0)
                    if abs(vk) > 1e-6:
                        jc_terms.append((per, round(vk, 3)))
            self.assertEqual(sorted(jc_terms), [(1, 0.256), (2, 0.759), (3, 0.353)], ff_name)

            if ff_name == 'ff14SB':
                pro_res = typed.residues[2]
                p_idx = {a.name: a.idx for a in pro_res.atoms}
                c_prev = next(a.idx for a in typed.residues[1].atoms if a.name == 'C2')
                pro_quad = {(p_idx['CG'], p_idx['CD'], p_idx['N'], c_prev),
                            (c_prev, p_idx['N'], p_idx['CD'], p_idx['CG'])}
                pro_terms = [
                    (per, round(k.value_in_unit(unit.kilocalories_per_mole), 3))
                    for ti in range(ptf.getNumTorsions())
                    for i1, i2, i3, i4, per, ph, k in (ptf.getTorsionParameters(ti),)
                    if (i1, i2, i3, i4) in pro_quad and k.value_in_unit(unit.kilocalories_per_mole) > 1e-6
                ]
                self.assertEqual(sorted(pro_terms), [(1, 2.0), (2, 2.0), (3, 0.4)])


if __name__ == '__main__':
    unittest.main()
