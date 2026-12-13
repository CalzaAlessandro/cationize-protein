"""Protein force-field profiles and explicit transfer of custom RESP products.

OpenMM is an engine, not a force field. Product RESP charges are retained across
profiles; alternate profiles transfer native protein parameters by analogy.
ff19SB backbone type identity is inherited from the parent residue so CMAP is
not silently lost when the product has a new three-letter residue name.
"""
from functools import lru_cache
import os
from pathlib import Path
import xml.etree.ElementTree as E

_PROFILES = {
    'ff14SB': dict(xml='amber14/protein.ff14SB.xml', water='TIP3P', cmap=False),
    'ff19SB': dict(xml='amber19/protein.ff19SB.xml', water='OPC', cmap=True),
    'ff99SBildn': dict(xml='amber99sbildn.xml', water='TIP3P', cmap=False),
}


def profile(name):
    if name not in _PROFILES:
        raise ValueError('Unknown protein force field: '+str(name))
    return dict(name=name, **_PROFILES[name])


def data_directory():
    import openmm.app
    return Path(openmm.app.__file__).parent/'data'


def force_field_status(name):
    spec = profile(name)
    try:
        exists = (data_directory()/spec['xml']).is_file()
    except ImportError:
        exists = False
    return dict(**spec, available=exists, parameter_family='Amber protein + fixed custom RESP charges',
                validation_scope='ff14SB HSA/capped-model checks; alternate fields require profile-specific transfer/export validation')


@lru_cache(maxsize=16)
def _parsed_native_xml(path_str, mtime_ns, size):
    """Cache read-only native force-field XML trees keyed by file stamp."""
    return E.parse(path_str).getroot()


def custom_xml(folder, force_field, names=None, *, data_dir=None):
    from .catalog import by_name
    from .off import read_units
    from .topology import _REUSED_MAPS
    xml_path = Path(data_dir or data_directory()) / profile(force_field)['xml']
    stamp = os.stat(xml_path)
    native = _parsed_native_xml(os.fspath(xml_path), stamp.st_mtime_ns, stamp.st_size)
    types = {t.get('name'): t for t in native.find('AtomTypes')}
    templates = {r.get('name'): {a.get('name'): a.get('type') for a in r.findall('Atom')}
                 for r in native.find('Residues')}
    nb = native.find('NonbondedForce')
    per_residue_charge = any(a.tag == 'UseAttributeFromResidue' and a.get('name') == 'charge' for a in nb)
    root = E.Element('ForceField')
    custom_types = E.SubElement(root, 'AtomTypes')
    residues = E.SubElement(root, 'Residues')
    output_nb = None
    if not per_residue_charge:
        output_nb = E.SubElement(root, 'NonbondedForce', **nb.attrib)

    def normalized(value):
        return value.removeprefix('protein-')

    def basic_type(amber_type, atomic_number):
        aliases = {'2C':'CT', '3C':'CT', 'CX':'CT', 'C8':'CT', 'CO':'C'}
        symbols = {1:'H',6:'C',7:'N',8:'O',16:'S'}
        for wanted in (amber_type, aliases.get(amber_type, amber_type)):
            matches = [name for name, row in types.items()
                       if normalized(row.get('class','')) == wanted
                       and row.get('element') == symbols[atomic_number]]
            preferred = 'protein-'+wanted
            if preferred in matches:
                return preferred
            if matches:
                return matches[0]
        raise ValueError(f'{force_field}: no supported protein type for {amber_type}')

    def nonbonded(type_name):
        cls = types[type_name].get('class')
        for row in nb:
            if row.tag == 'Atom' and (row.get('type') == type_name or row.get('class') == cls):
                return row
        raise ValueError('Missing native nonbonded definition for '+type_name)

    found = []
    for library in sorted(Path(folder).glob('*.lib')):
        name = library.stem
        if names is not None and name not in names:
            continue
        spec = by_name(name)
        source_name = ('N' if spec['context']=='n_terminal' else 'C' if spec['context']=='c_terminal' else '')+spec['parent']
        cym_fallback = source_name not in templates and spec['parent'] == 'CYM'
        if cym_fallback:
            source_name = ('N' if spec['context']=='n_terminal' else 'C' if spec['context']=='c_terminal' else '')+'CYS'
        if source_name not in templates:
            raise ValueError(f'{force_field}: native parent template {source_name} is unavailable')
        parent = templates[source_name]
        mapping = _REUSED_MAPS.get(spec.get('reused_from'), {})
        inverse = {new: old for old, new in mapping.items()}
        unit = read_units(library)[name]
        residue = E.SubElement(residues, 'Residue', name=name)
        for atom in unit['atoms']:
            role = inverse.get(atom['name'], atom['name'])
            # Keep parent-specific N/CA/C types, including ff19SB CMAP identities.
            carbonyl_changed = ('side' in spec['modified_groups'] and role in ('CG','CD','OD1','OE1'))
            # The C-terminal carboxylate is an amide here; the parent's O would be the carboxylate O2 type.
            carbonyl_changed = carbonyl_changed or ('terminal' in spec['modified_groups'] and role=='O')
            # When falling back from missing CCYM/NCYM to CCYS/NCYS, CB/SG take CYM thiolate types from the .lib.
            carbonyl_changed = carbonyl_changed or (cym_fallback and role in ('CB', 'SG'))
            type_name = parent.get(role) if atom['atomic_number'] != 1 and not carbonyl_changed else None
            type_name = type_name or basic_type(atom['amber_type'], atom['atomic_number'])
            if not per_residue_charge:
                unique = f'cation-{name}-{atom["name"]}'
                attributes = dict(types[type_name].attrib)
                attributes['name'] = unique
                E.SubElement(custom_types, 'Type', **attributes)
                parameters = nonbonded(type_name)
                E.SubElement(output_nb, 'Atom', type=unique, charge=str(atom['initial_template_charge_e']),
                             sigma=parameters.get('sigma'), epsilon=parameters.get('epsilon'))
                type_name = unique
            E.SubElement(residue, 'Atom', name=atom['name'], type=type_name,
                         charge=str(atom['initial_template_charge_e']))
        for i,j in unit['bonds']:
            E.SubElement(residue, 'Bond', atomName1=unit['atoms'][i]['name'], atomName2=unit['atoms'][j]['name'])
        if spec['context'] != 'n_terminal':
            E.SubElement(residue, 'ExternalBond', atomName=mapping.get('N','N'))
        if spec['context'] != 'c_terminal':
            E.SubElement(residue, 'ExternalBond', atomName=mapping.get('C','C'))
        if spec['parent'] == 'CYX':
            E.SubElement(residue, 'ExternalBond', atomName='SG')
        found.append(name)
    if names is not None and set(found) != set(names):
        raise ValueError('One or more requested custom templates are unavailable')
    return E.tostring(root, encoding='unicode')


def check_bonded_coverage(system, topology):
    """Fail when a bond or angle of the topology has no force-field term.

    OpenMM leaves a bond or angle without parameters unrestrained and silent, so a
    missing term is otherwise only noticed as a geometry that falls apart.
    """
    bonds = sum(f.getNumBonds() for f in system.getForces() if type(f).__name__ == 'HarmonicBondForce')
    angles = sum(f.getNumAngles() for f in system.getForces() if type(f).__name__ == 'HarmonicAngleForce')
    degree = {}
    edges = list(topology.bonds())
    for first, second in edges:
        degree[first.index] = degree.get(first.index, 0) + 1
        degree[second.index] = degree.get(second.index, 0) + 1
    expected_angles = sum(d * (d - 1) // 2 for d in degree.values())
    if bonds != len(edges) or angles != expected_angles:
        raise ValueError(f'Force field lacks parameters: {bonds}/{len(edges)} bond and '
                         f'{angles}/{expected_angles} angle terms; check the atom types of the residue templates')


@lru_cache(maxsize=32)
def _cached_forcefield(folder_str, force_field, implicit, names_key, stamp):
    """Build and cache OpenMM ForceField objects across repeated steps."""
    import io
    from openmm.app import ForceField

    del stamp  # Cache invalidation key only.
    names = None if names_key is None else list(names_key)
    if force_field == 'ff14SB':
        from .openmm_backend import template_xml

        files = ['amber14/protein.ff14SB.xml']
        if implicit:
            files.append('implicit/gbn2.xml')
        return ForceField(*files, io.StringIO(template_xml(folder_str, names)))
    files = [profile(force_field)['xml']]
    if implicit:
        files.append('implicit/gbn2.xml')
    return ForceField(*files, io.StringIO(custom_xml(folder_str, force_field, names)))


def load_forcefield(folder, force_field='ff14SB', implicit=False, names=None):
    """Return a cached OpenMM ForceField invalidated if any loaded library file changes."""
    profile(force_field)
    folder_path = Path(folder).resolve()
    names_key = None if names is None else tuple(sorted(set(names)))
    if names_key is None:
        lib_paths = sorted(folder_path.glob('*.lib'))
    else:
        lib_paths = [folder_path / f'{name}.lib' for name in names_key]
    stamp = tuple(
        (p.name, st.st_mtime_ns, st.st_size) if p.is_file() else (p.name, None, None)
        for p in lib_paths
        for st in ((p.stat(),) if p.is_file() else (None,))
    )
    return _cached_forcefield(os.fspath(folder_path), force_field, bool(implicit), names_key, stamp)
