"""Find the custom residue library in a checkout or an installed wheel."""
from importlib import metadata
from pathlib import Path
import sysconfig


def _installed_manifest():
    """Locate the data files through the installation record (venv, --user, --prefix)."""
    try:
        files = metadata.distribution('cationize-protein').files or []
    except metadata.PackageNotFoundError:
        return None
    for entry in files:
        if entry.name == 'manifest.json' and entry.parent.name == 'parameters':
            path = Path(entry.locate()).resolve()
            if path.is_file():
                return path
    return None


def default_parameters():
    source = Path(__file__).resolve().parents[2]/'parameters'
    if (source/'manifest.json').is_file():
        return source
    installed = _installed_manifest()
    if installed is not None:
        return installed.parent
    return Path(sysconfig.get_path('data'))/'share/cationize-protein/parameters'
