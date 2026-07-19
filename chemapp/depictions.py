"""2D depiction and highlight image generation."""

from __future__ import annotations

from io import BytesIO

from PIL import Image
from rdkit import Chem
from rdkit.Chem import Draw, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D


def prepare_2d_mol(mol: Chem.Mol, *, explicit_hydrogens: bool = False) -> Chem.Mol:
    """Return a molecule copy with 2D coordinates."""

    working = Chem.Mol(mol)
    if explicit_hydrogens:
        working = Chem.AddHs(working)
    rdDepictor.Compute2DCoords(working)
    return working


def mol_to_png_bytes(
    mol: Chem.Mol,
    *,
    size: tuple[int, int] = (900, 700),
    atom_numbers: bool = False,
    explicit_hydrogens: bool = False,
) -> bytes:
    """Render a publication-quality PNG depiction."""

    working = prepare_2d_mol(mol, explicit_hydrogens=explicit_hydrogens)
    if atom_numbers:
        for atom in working.GetAtoms():
            atom.SetProp("atomNote", str(atom.GetIdx()))
    image = Draw.MolToImage(working, size=size, kekulize=True)
    buffer = BytesIO()
    image.save(buffer, format="PNG")
    return buffer.getvalue()


def mol_to_svg(
    mol: Chem.Mol,
    *,
    size: tuple[int, int] = (900, 700),
    atom_numbers: bool = False,
    explicit_hydrogens: bool = False,
    highlight_atoms: list[int] | None = None,
) -> str:
    """Render an SVG depiction, optionally highlighting atoms."""

    working = prepare_2d_mol(mol, explicit_hydrogens=explicit_hydrogens)
    if atom_numbers:
        for atom in working.GetAtoms():
            atom.SetProp("atomNote", str(atom.GetIdx()))
    drawer = rdMolDraw2D.MolDraw2DSVG(size[0], size[1])
    opts = drawer.drawOptions()
    opts.clearBackground = False
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, working, highlightAtoms=highlight_atoms or [])
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def png_to_pil(png_bytes: bytes) -> Image.Image:
    """Convert PNG bytes to a Pillow image for Streamlit display."""

    return Image.open(BytesIO(png_bytes))

