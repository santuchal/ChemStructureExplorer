"""RDKit descriptor calculation and property presentation metadata."""

from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Any

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, Crippen, Descriptors, GraphDescriptors, Lipinski, rdMolDescriptors


@dataclass(frozen=True)
class PropertyRecord:
    """A single property row for UI display and export."""

    group: str
    property: str
    value: Any
    unit: str = ""
    guideline: str = "No universal limit"
    interpretation: str = "Context dependent"
    source: str = "RDKit"

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


def _safe_float(value: Any, digits: int = 4) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(number):
        return None
    return round(number, digits)


def _count_ring_systems(mol: Chem.Mol) -> int:
    rings = [set(ring) for ring in mol.GetRingInfo().AtomRings()]
    systems: list[set[int]] = []
    for ring in rings:
        merged = False
        for system in systems:
            if ring & system:
                system.update(ring)
                merged = True
                break
        if not merged:
            systems.append(set(ring))
    changed = True
    while changed:
        changed = False
        for i in range(len(systems)):
            for j in range(i + 1, len(systems)):
                if systems[i] & systems[j]:
                    systems[i].update(systems[j])
                    del systems[j]
                    changed = True
                    break
            if changed:
                break
    return len(systems)


def _gasteiger_charge_summary(mol: Chem.Mol) -> dict[str, float | None]:
    working = Chem.Mol(mol)
    try:
        AllChem.ComputeGasteigerCharges(working)
    except Exception:
        return {
            "Maximum partial charge": None,
            "Minimum partial charge": None,
            "Maximum absolute partial charge": None,
            "Minimum absolute partial charge": None,
        }
    charges: list[float] = []
    for atom in working.GetAtoms():
        value = atom.GetProp("_GasteigerCharge") if atom.HasProp("_GasteigerCharge") else ""
        try:
            charge = float(value)
        except ValueError:
            continue
        if np.isfinite(charge):
            charges.append(charge)
    if not charges:
        return {
            "Maximum partial charge": None,
            "Minimum partial charge": None,
            "Maximum absolute partial charge": None,
            "Minimum absolute partial charge": None,
        }
    absolute = [abs(charge) for charge in charges]
    return {
        "Maximum partial charge": _safe_float(max(charges)),
        "Minimum partial charge": _safe_float(min(charges)),
        "Maximum absolute partial charge": _safe_float(max(absolute)),
        "Minimum absolute partial charge": _safe_float(min(absolute)),
    }


def calculate_properties(mol: Chem.Mol) -> list[PropertyRecord]:
    """Calculate identity, physicochemical, and topological descriptors."""

    mol = Chem.Mol(mol)
    formula = rdMolDescriptors.CalcMolFormula(mol)
    canonical = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
    isomeric = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    inchi = Chem.MolToInchi(mol)
    inchikey = Chem.MolToInchiKey(mol)
    atoms = mol.GetAtoms()
    heavy_atoms = [atom for atom in atoms if atom.GetAtomicNum() > 1]
    carbon_atoms = [atom for atom in atoms if atom.GetAtomicNum() == 6]
    hetero_atoms = [atom for atom in heavy_atoms if atom.GetAtomicNum() not in {1, 6}]
    stereo = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)

    values: list[PropertyRecord] = [
        PropertyRecord("Molecular Identity", "Canonical SMILES", canonical, source="RDKit Chem.MolToSmiles"),
        PropertyRecord("Molecular Identity", "Isomeric SMILES", isomeric, source="RDKit Chem.MolToSmiles"),
        PropertyRecord("Molecular Identity", "Molecular formula", formula, source="RDKit rdMolDescriptors.CalcMolFormula"),
        PropertyRecord("Molecular Identity", "Exact molecular weight", _safe_float(Descriptors.ExactMolWt(mol)), "Da"),
        PropertyRecord("Molecular Identity", "Average molecular weight", _safe_float(Descriptors.MolWt(mol)), "Da"),
        PropertyRecord("Molecular Identity", "InChI", inchi, source="RDKit InChI"),
        PropertyRecord("Molecular Identity", "InChIKey", inchikey, source="RDKit InChI"),
        PropertyRecord("Molecular Identity", "Formal charge", Chem.GetFormalCharge(mol), "e"),
        PropertyRecord("Molecular Identity", "Number of atoms", mol.GetNumAtoms()),
        PropertyRecord("Molecular Identity", "Number of heavy atoms", len(heavy_atoms)),
        PropertyRecord("Molecular Identity", "Number of heteroatoms", len(hetero_atoms)),
        PropertyRecord("Molecular Identity", "Number of carbon atoms", len(carbon_atoms)),
        PropertyRecord("Lipophilicity and Polarity", "Crippen logP", _safe_float(Crippen.MolLogP(mol)), "", "<= 5 in Lipinski RO5", "Higher values imply greater lipophilicity"),
        PropertyRecord("Lipophilicity and Polarity", "Molar refractivity", _safe_float(Crippen.MolMR(mol)), "", "40-130 in Ghose filter", "Proxy for polarizability and volume"),
        PropertyRecord("Lipophilicity and Polarity", "Topological polar surface area", _safe_float(rdMolDescriptors.CalcTPSA(mol)), "A^2", "<= 140 in Veber rule", "Higher polarity can reduce passive permeability"),
        PropertyRecord("Lipophilicity and Polarity", "Labute approximate surface area", _safe_float(rdMolDescriptors.CalcLabuteASA(mol)), "A^2"),
        PropertyRecord("Hydrogen Bonding", "Hydrogen-bond donors", Lipinski.NumHDonors(mol), "", "<= 5 in Lipinski RO5"),
        PropertyRecord("Hydrogen Bonding", "Hydrogen-bond acceptors", Lipinski.NumHAcceptors(mol), "", "<= 10 in Lipinski RO5"),
        PropertyRecord("Flexibility and Rings", "Rotatable bonds", Lipinski.NumRotatableBonds(mol), "", "<= 10 in Veber rule"),
        PropertyRecord("Flexibility and Rings", "Total rings", rdMolDescriptors.CalcNumRings(mol)),
        PropertyRecord("Flexibility and Rings", "Aromatic rings", rdMolDescriptors.CalcNumAromaticRings(mol)),
        PropertyRecord("Flexibility and Rings", "Aliphatic rings", rdMolDescriptors.CalcNumAliphaticRings(mol)),
        PropertyRecord("Flexibility and Rings", "Saturated rings", rdMolDescriptors.CalcNumSaturatedRings(mol)),
        PropertyRecord("Flexibility and Rings", "Ring systems", _count_ring_systems(mol)),
        PropertyRecord("Flexibility and Rings", "Fraction of sp3 carbons", _safe_float(rdMolDescriptors.CalcFractionCSP3(mol)), "", "No universal limit"),
        PropertyRecord("Structural Complexity", "Bertz complexity", _safe_float(GraphDescriptors.BertzCT(mol))),
        PropertyRecord("Structural Complexity", "Balaban J index", _safe_float(GraphDescriptors.BalabanJ(mol))),
        PropertyRecord("Structural Complexity", "Hall-Kier alpha", _safe_float(Descriptors.HallKierAlpha(mol))),
        PropertyRecord("Structural Complexity", "Kappa 1", _safe_float(Descriptors.Kappa1(mol))),
        PropertyRecord("Structural Complexity", "Kappa 2", _safe_float(Descriptors.Kappa2(mol))),
        PropertyRecord("Structural Complexity", "Kappa 3", _safe_float(Descriptors.Kappa3(mol))),
        PropertyRecord("Structural Complexity", "Chi0", _safe_float(Descriptors.Chi0(mol))),
        PropertyRecord("Structural Complexity", "Chi1", _safe_float(Descriptors.Chi1(mol))),
        PropertyRecord("Structural Complexity", "Chi0n", _safe_float(Descriptors.Chi0n(mol))),
        PropertyRecord("Structural Complexity", "Chi1n", _safe_float(Descriptors.Chi1n(mol))),
        PropertyRecord("Structural Complexity", "Chi0v", _safe_float(Descriptors.Chi0v(mol))),
        PropertyRecord("Structural Complexity", "Chi1v", _safe_float(Descriptors.Chi1v(mol))),
        PropertyRecord("Structural Complexity", "Fraction of heavy atoms", _safe_float(len(heavy_atoms) / max(mol.GetNumAtoms(), 1))),
        PropertyRecord("Structural Complexity", "Number of stereocentres", len(stereo)),
        PropertyRecord("Structural Complexity", "Number of unspecified stereocentres", sum(1 for _, label in stereo if label == "?")),
        PropertyRecord("Structural Complexity", "Number of bridgehead atoms", rdMolDescriptors.CalcNumBridgeheadAtoms(mol)),
        PropertyRecord("Structural Complexity", "Number of spiro atoms", rdMolDescriptors.CalcNumSpiroAtoms(mol)),
        PropertyRecord("Additional Descriptors", "Number of valence electrons", Descriptors.NumValenceElectrons(mol)),
        PropertyRecord("Additional Descriptors", "Number of radical electrons", Descriptors.NumRadicalElectrons(mol)),
        PropertyRecord("Additional Descriptors", "Heavy-atom molecular weight", _safe_float(Descriptors.HeavyAtomMolWt(mol)), "Da"),
        PropertyRecord("Additional Descriptors", "Max EState index", _safe_float(Descriptors.MaxEStateIndex(mol)), source="RDKit EState"),
        PropertyRecord("Additional Descriptors", "Min EState index", _safe_float(Descriptors.MinEStateIndex(mol)), source="RDKit EState"),
        PropertyRecord("Additional Descriptors", "Max absolute EState index", _safe_float(Descriptors.MaxAbsEStateIndex(mol)), source="RDKit EState"),
        PropertyRecord("Additional Descriptors", "Min absolute EState index", _safe_float(Descriptors.MinAbsEStateIndex(mol)), source="RDKit EState"),
    ]
    for name, charge_value in _gasteiger_charge_summary(mol).items():
        values.append(PropertyRecord("Additional Descriptors", name, charge_value, "e", source="RDKit Gasteiger charges"))
    values.append(PropertyRecord("Calculation Metadata", "RDKit version", rdBase.rdkitVersion, source="RDKit"))
    return values


def properties_to_dict(records: list[PropertyRecord]) -> dict[str, Any]:
    """Return a property-name keyed dict for rule calculations and exports."""

    return {record.property: record.value for record in records}

