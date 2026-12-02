"""In-memory RDKit drawings shared by Workbench and project views."""
from functools import lru_cache
import re

from rdkit import Chem
from rdkit.Chem import Draw, rdChemReactions


@lru_cache(maxsize=128)
def depict_structure(text, kind, thumbnail=False):
    """Return a generated SVG and query legend without writing project media."""
    is_reaction = kind in ("reaction", "reaction-smiles")
    if is_reaction:
        # Project schemes contain actual molecules; recipe templates contain
        # queries. SMILES parsing preserves implicit hydrogens and valence.
        structure = rdChemReactions.ReactionFromSmarts(text, useSmiles=kind == "reaction-smiles")
        if structure is None or not structure.GetNumReactantTemplates() or not structure.GetNumProductTemplates():
            raise ValueError("Enter reaction SMARTS with reactants and products separated by >>.")
        molecules = list(structure.GetReactants()) + list(structure.GetProducts()) + list(structure.GetAgents())
    else:
        structure = Chem.MolFromSmarts(text) if kind == "smarts" else Chem.MolFromSmiles(text)
        if structure is None:
            raise ValueError(f"Enter valid {kind.upper()} to display the structure.")
        molecules = [structure]
    if sum(mol.GetNumAtoms() for mol in molecules) > 1000:
        raise ValueError("Live previews support up to 1,000 atoms.")
    legend = []
    for molecule in molecules:
        for atom in molecule.GetAtoms():
            query = atom.DescribeQuery().strip() if atom.HasQuery() else ""
            if query and ("\n" in query or not atom.GetAtomicNum()):
                label = f"q{len(legend) + 1}"
                smarts = atom.GetSmarts()
                description = ""
                # Keep complex atom constraints visible instead of RDKit's '?' label.
                if atom.GetAtomicNum():
                    symbol = atom.GetSymbol().lower() if atom.GetIsAromatic() else atom.GetSymbol()
                    atom.SetProp("atomLabel", symbol + (f":{atom.GetAtomMapNum()}" if atom.GetAtomMapNum() else ""))
                    hydrogen_counts = sorted(set(re.findall(r"AtomHCount (\d+) = val", query)), key=int)
                    if hydrogen_counts:
                        description = f"{symbol}: H count " + ", ".join(hydrogen_counts)
                if not thumbnail:
                    atom.SetProp("atomNote", label)
                legend.append({"label": label, "smarts": smarts, "description": description})
    width, height = (1000, 260) if is_reaction else (240, 140) if thumbnail else (600, 180)
    drawer = Draw.rdMolDraw2D.MolDraw2DSVG(width, height)
    drawer.drawOptions().padding = 0.08
    if is_reaction:
        drawer.DrawReaction(structure)
    else:
        drawer.DrawMolecule(structure)
    drawer.FinishDrawing()
    return {"svg": drawer.GetDrawingText(), "legend": legend}
