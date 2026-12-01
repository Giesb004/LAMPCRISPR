"""LAMP-primerdesign met CRISPR-crRNA-plek tussen de primers."""
from .design import Settings as LampSettings, design  # noqa: F401
from .crispr import Settings as CrisprSettings, find_sites  # noqa: F401
from .pipeline import run  # noqa: F401

__version__ = "0.1.0"
