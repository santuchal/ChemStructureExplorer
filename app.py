"""Streamlit entry point for ChemStructure Explorer."""

from __future__ import annotations

import logging
from datetime import datetime, timezone
from io import BytesIO

import pandas as pd
import py3Dmol
import streamlit as st
import streamlit.components.v1 as components
from rdkit import Chem, rdBase

from chemapp import APP_NAME, APP_VERSION, DEVELOPER_EMAIL, DEVELOPER_NAME
from chemapp.conformers import ConformerResult, generate_conformer
from chemapp.depictions import mol_to_png_bytes, mol_to_svg, png_to_pil
from chemapp.descriptors import PropertyRecord, calculate_properties, properties_to_dict
from chemapp.druglikeness import evaluate_druglikeness
from chemapp.exporters import (
    ExportMetadata,
    mol_block,
    pdb_block,
    properties_csv,
    properties_json,
    sdf_block,
    summary_txt,
    xyz_block,
)
from chemapp.input_parser import parse_smiles, validate_formula
from chemapp.pubchem_client import PubChemClient, PubChemCompound, PubChemError
from chemapp.standardization import StandardizationResult, standardize_molecule
from chemapp.structural_alerts import detect_alerts
from chemapp.ui_components import grouped_property_tables, property_dataframe, rule_dataframe
from chemapp.validation import clamp_int, safe_text

logging.basicConfig(level=logging.INFO)
LOGGER = logging.getLogger(__name__)


SMILES_EXAMPLES = {
    "Ethanol": "CCO",
    "Aspirin": "CC(=O)OC1=CC=CC=C1C(=O)O",
    "Caffeine": "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
    "Ibuprofen": "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O",
    "Chiral lactic acid": "C[C@H](O)C(=O)O",
    "Salt example": "CC[NH+](CC)CC.[Cl-]",
}

FORMULA_EXAMPLES = {
    "Ethanol isomers": "C2H6O",
    "Caffeine": "C8H10N4O2",
    "Ibuprofen": "C13H18O2",
    "Aspirin": "C9H8O4",
    "Many aromatic isomers": "C7H8O",
}


@st.cache_data(show_spinner=False, ttl=60 * 60)
def cached_formula_search(formula: str, limit: int) -> list[dict[str, object]]:
    """Cache PubChem formula lookups as serializable dictionaries."""

    client = PubChemClient()
    return [compound.__dict__ for compound in client.search_formula(formula, limit=limit)]


@st.cache_data(show_spinner=False)
def cached_parse_standardize(
    smiles: str,
    remove_salts: bool,
    canonicalize_tautomer: bool,
) -> tuple[dict[str, object], list[PropertyRecord], StandardizationResult]:
    """Parse and standardize a SMILES string through deterministic RDKit steps."""

    parse_result = parse_smiles(smiles)
    if not parse_result.ok or parse_result.mol is None:
        raise ValueError("; ".join(parse_result.errors))
    standardized = standardize_molecule(
        parse_result.mol,
        remove_salts=remove_salts,
        canonicalize_tautomer=canonicalize_tautomer,
    )
    records = calculate_properties(standardized.standardized_mol)
    parse_payload = {
        "canonical_smiles": parse_result.canonical_smiles,
        "isomeric_smiles": parse_result.isomeric_smiles,
        "warnings": parse_result.warnings,
        "original_input": parse_result.original_input,
    }
    return parse_payload, records, standardized


def reset_state() -> None:
    """Clear Streamlit session selections."""

    for key in [
        "selected_formula_candidate",
        "formula_candidates",
        "formula_last_query",
        "formula_error",
    ]:
        st.session_state.pop(key, None)


def build_sidebar() -> dict[str, object]:
    """Render sidebar controls and return current settings."""

    with st.sidebar:
        st.title(APP_NAME)
        input_type = st.radio("Input type", ["SMILES", "Molecular formula"], horizontal=True)
        examples = SMILES_EXAMPLES if input_type == "SMILES" else FORMULA_EXAMPLES
        example_name = st.selectbox("Example input", ["Custom"] + list(examples))
        default_value = examples.get(example_name, "")
        user_input = st.text_input("Molecule input", value=default_value, max_chars=500)

        st.divider()
        st.subheader("3D Generation")
        num_conformers = st.slider("Number of conformers", 1, 50, 10)
        max_iters = st.slider("Maximum optimization iterations", 50, 2000, 500, step=50)
        force_field = st.radio("Force field", ["MMFF94", "UFF"], horizontal=True)
        include_h = st.toggle("Add hydrogens to 3D conformer", value=True)

        st.divider()
        st.subheader("Standardization")
        remove_salts = st.checkbox("Use largest organic fragment for calculations", value=False)
        canonicalize_tautomer = st.checkbox("Canonicalize tautomer", value=False)

        if st.button("Reset", use_container_width=True):
            reset_state()
            st.rerun()

        st.divider()
        with st.expander("About and Scientific Limitations", expanded=False):
            st.write(
                "A molecular formula can map to multiple structural isomers. Formula inputs are resolved "
                "through PubChem candidates; the app never invents a structure from a formula."
            )
            st.write(
                "3D conformers are computational models generated with ETKDGv3 and force-field optimization. "
                "They are not experimentally validated bioactive conformations."
            )
            st.caption(f"App {APP_VERSION}; Developer: {DEVELOPER_NAME} <{DEVELOPER_EMAIL}>; RDKit {rdBase.rdkitVersion}")

    return {
        "input_type": input_type,
        "user_input": user_input,
        "num_conformers": clamp_int(num_conformers, minimum=1, maximum=50),
        "max_iters": clamp_int(max_iters, minimum=1, maximum=2000),
        "force_field": force_field,
        "include_h": include_h,
        "remove_salts": remove_salts,
        "canonicalize_tautomer": canonicalize_tautomer,
    }


def candidate_dataframe(candidates: list[PubChemCompound]) -> pd.DataFrame:
    """Return PubChem candidates for display."""

    return pd.DataFrame(
        [
            {
                "Compound name": item.name,
                "PubChem CID": item.cid,
                "Canonical SMILES": item.canonical_smiles,
                "Isomeric SMILES": item.isomeric_smiles,
                "Molecular weight": item.molecular_weight,
                "Molecular formula": item.molecular_formula,
            }
            for item in candidates
        ]
    )


def resolve_formula_input(user_input: str) -> tuple[str | None, PubChemCompound | None, list[str]]:
    """Validate formula and render PubChem candidate selection."""

    validation = validate_formula(user_input)
    for warning in validation.warnings:
        st.warning(warning)
    if validation.errors:
        for error in validation.errors:
            st.error(error)
        return None, None, validation.warnings

    st.warning(
        "Molecular formulas are not unique. Select the intended PubChem structure before calculations continue."
    )
    limit = st.slider("PubChem result limit", 20, 50, 30, key="pubchem_limit")
    search_clicked = st.button("Search PubChem candidates", type="primary")
    if search_clicked or st.session_state.get("formula_last_query") != validation.formula:
        try:
            with st.spinner("Searching PubChem by molecular formula..."):
                records = cached_formula_search(validation.formula, limit)
            st.session_state["formula_candidates"] = records
            st.session_state["formula_last_query"] = validation.formula
            st.session_state.pop("formula_error", None)
            st.session_state.pop("selected_formula_candidate", None)
        except PubChemError as exc:
            st.session_state["formula_error"] = str(exc)
        except Exception as exc:
            LOGGER.exception("Formula search failed")
            st.session_state["formula_error"] = f"Formula search failed: {exc}"

    if st.session_state.get("formula_error"):
        st.error(f"PubChem is unavailable or returned an error: {st.session_state['formula_error']}")
        return None, None, validation.warnings

    records = st.session_state.get("formula_candidates") or []
    if not records:
        st.info("No PubChem candidates are loaded yet.")
        return None, None, validation.warnings

    candidates = [PubChemCompound(**record) for record in records]
    table = candidate_dataframe(candidates)
    st.dataframe(table, use_container_width=True, hide_index=True)
    labels = [f"{row.name} | CID {row.cid} | {row.isomeric_smiles}" for row in candidates]
    selected_label = st.selectbox("Select intended compound", labels)
    selected = candidates[labels.index(selected_label)]
    st.session_state["selected_formula_candidate"] = selected.__dict__
    return selected.isomeric_smiles, selected, validation.warnings


def metric_value(props: dict[str, object], key: str) -> object:
    return props.get(key, "N/A")


def render_summary(
    records: list[PropertyRecord],
    standardized: StandardizationResult,
    parse_payload: dict[str, object],
    iupac_name: str | None,
    warnings: list[str],
) -> None:
    """Render molecular identity and compact metrics."""

    props = properties_to_dict(records)
    lipinski_violations = sum(
        1
        for item in evaluate_druglikeness(props)
        if item.filter_name == "Lipinski Rule of Five"
        and item.criterion != "Total violations"
        and not item.within_guideline
    )
    cols = st.columns(4)
    cols[0].metric("Molecular weight", metric_value(props, "Average molecular weight"))
    cols[1].metric("logP", metric_value(props, "Crippen logP"))
    cols[2].metric("TPSA", metric_value(props, "Topological polar surface area"))
    cols[3].metric("Lipinski violations", lipinski_violations)
    cols = st.columns(4)
    cols[0].metric("H-bond donors", metric_value(props, "Hydrogen-bond donors"))
    cols[1].metric("H-bond acceptors", metric_value(props, "Hydrogen-bond acceptors"))
    cols[2].metric("Rotatable bonds", metric_value(props, "Rotatable bonds"))
    cols[3].metric("Fraction Csp3", metric_value(props, "Fraction of sp3 carbons"))

    st.subheader("Identity")
    identity = {
        "Original SMILES": standardized.original_smiles,
        "Standardized SMILES": standardized.standardized_smiles,
        "Canonical SMILES": props.get("Canonical SMILES"),
        "Isomeric SMILES": props.get("Isomeric SMILES"),
        "Molecular formula": props.get("Molecular formula"),
        "IUPAC name": iupac_name or "Not available",
        "InChI": props.get("InChI"),
        "InChIKey": props.get("InChIKey"),
    }
    st.dataframe(pd.DataFrame(identity.items(), columns=["Field", "Value"]), use_container_width=True, hide_index=True)

    all_warnings = list(parse_payload.get("warnings", [])) + standardized.warnings + warnings
    if all_warnings:
        st.subheader("Warnings")
        for warning in all_warnings:
            st.warning(warning)

    st.subheader("Standardization Notes")
    if standardized.steps:
        for step in standardized.steps:
            st.info(step)
    else:
        st.caption("No standardization changes were required.")


def render_2d(mol: Chem.Mol) -> tuple[bytes | None, str | None]:
    """Render the 2D tab and return depiction bytes for downloads."""

    atom_numbers = st.checkbox("Show atom numbering", value=False)
    explicit_h = st.checkbox("Display explicit hydrogens in 2D", value=False)
    try:
        png = mol_to_png_bytes(mol, atom_numbers=atom_numbers, explicit_hydrogens=explicit_h)
        svg = mol_to_svg(mol, atom_numbers=atom_numbers, explicit_hydrogens=explicit_h)
        st.image(png_to_pil(png), use_container_width=True)
        return png, svg
    except Exception as exc:
        st.error(f"2D depiction failed: {exc}")
        return None, None


def style_for_representation(representation: str, show_hydrogens: bool) -> dict[str, object]:
    """Build a py3Dmol style dictionary."""

    selector = {} if show_hydrogens else {"elem": "H"}
    if representation == "Stick":
        return {"stick": {"radius": 0.18}, **({"hidden": True} if selector else {})}
    if representation == "Ball-and-stick":
        return {"stick": {"radius": 0.14}, "sphere": {"scale": 0.28}, **({"hidden": True} if selector else {})}
    return {"sphere": {"scale": 1.0}, **({"hidden": True} if selector else {})}


def render_3d(mol: Chem.Mol, settings: dict[str, object]) -> ConformerResult:
    """Generate and render 3D conformer tab."""

    representation = st.selectbox("Representation", ["Stick", "Ball-and-stick", "Space-filling"])
    background = st.selectbox("Background", ["white", "black", "lightgray"])
    show_labels = st.checkbox("Atom labels", value=False)
    show_h = st.checkbox("Show hydrogens", value=bool(settings["include_h"]))
    spin = st.checkbox("Spin animation", value=False)

    with st.spinner("Generating ETKDGv3 conformers and optimizing force-field energies..."):
        result = generate_conformer(
            mol,
            num_conformers=int(settings["num_conformers"]),
            max_iters=int(settings["max_iters"]),
            force_field=str(settings["force_field"]),
            include_hydrogens=show_h,
        )
    if result.mol is None:
        st.error(result.optimization_status)
        return result

    block = Chem.MolToMolBlock(result.mol)
    view = py3Dmol.view(width="100%", height=520)
    view.addModel(block, "mol")
    if show_h:
        view.setStyle(style_for_representation(representation, True))
    else:
        view.setStyle({}, {"stick": {"radius": 0.18}} if representation == "Stick" else {"stick": {"radius": 0.14}, "sphere": {"scale": 0.28}})
        view.setStyle({"elem": "H"}, {"hidden": True})
    if representation == "Space-filling":
        view.setStyle({"sphere": {"scale": 1.0}})
        if not show_h:
            view.setStyle({"elem": "H"}, {"hidden": True})
    view.setBackgroundColor(background)
    if show_labels:
        for atom in result.mol.GetAtoms():
            if not show_h and atom.GetSymbol() == "H":
                continue
            view.addLabel(
                f"{atom.GetSymbol()}{atom.GetIdx()}",
                {"position": {"x": 0, "y": 0, "z": 0}, "fontSize": 10, "showBackground": False},
                {"serial": atom.GetIdx() + 1},
            )
    if spin:
        view.spin(True)
    view.zoomTo()
    components.html(view._make_html(), height=560)

    rows = [
        ("Conformers requested", result.requested_conformers),
        ("Conformers generated", result.generated_conformers),
        ("Force field requested", result.force_field_requested),
        ("Force field used", result.force_field_used),
        ("Optimization status", result.optimization_status),
        ("Selected conformer ID", result.selected_conformer_id),
        ("Selected energy", result.selected_energy),
    ]
    st.dataframe(pd.DataFrame(rows, columns=["Detail", "Value"]), use_container_width=True, hide_index=True)
    for warning in result.warnings:
        st.warning(warning)
    st.info(
        "The selected conformer is the lowest-energy successfully optimized generated conformer, not an experimentally validated bioactive conformation."
    )
    return result


def render_alerts(mol: Chem.Mol) -> None:
    """Render structural alert matches and highlighted substructures."""

    st.info("Structural alerts are screening flags and are not proof of toxicity or assay interference.")
    alerts = detect_alerts(mol)
    if not alerts:
        st.success("No configured RDKit FilterCatalog alerts matched this molecule.")
        return
    st.dataframe(pd.DataFrame([alert.as_dict() for alert in alerts]), use_container_width=True, hide_index=True)
    for idx, alert in enumerate(alerts, start=1):
        with st.expander(f"{idx}. {alert.catalog}: {alert.name}", expanded=idx == 1):
            st.write(f"Matches: {alert.match_count}")
            st.write(f"Atom indices: {alert.matching_atom_indices}")
            if alert.smarts:
                st.code(alert.smarts)
            highlight = sorted({atom for match in alert.matching_atom_indices for atom in match})
            if highlight:
                svg = mol_to_svg(mol, size=(650, 420), highlight_atoms=highlight)
                components.html(svg, height=440)


def make_metadata(
    settings: dict[str, object],
    standardized: StandardizationResult,
    warnings: list[str],
    conformer: ConformerResult | None,
) -> ExportMetadata:
    """Build common export metadata."""

    return ExportMetadata(
        original_input=str(settings["user_input"]),
        input_type=str(settings["input_type"]),
        original_smiles=standardized.original_smiles,
        standardized_smiles=standardized.standardized_smiles,
        calculation_timestamp=datetime.now(timezone.utc).isoformat(),
        force_field=conformer.force_field_used if conformer else None,
        conformer_settings={
            "num_conformers": settings["num_conformers"],
            "max_iters": settings["max_iters"],
            "force_field_requested": settings["force_field"],
            "hydrogens": settings["include_h"],
        },
        warnings=warnings,
    )


def render_downloads(
    records: list[PropertyRecord],
    standardized: StandardizationResult,
    png: bytes | None,
    svg: str | None,
    conformer: ConformerResult | None,
    settings: dict[str, object],
    warnings: list[str],
) -> None:
    """Render all download buttons."""

    metadata = make_metadata(settings, standardized, warnings, conformer)
    col1, col2 = st.columns(2)
    col1.download_button("Properties CSV", properties_csv(records, metadata), "chemstructure_properties.csv", "text/csv")
    col2.download_button("Properties JSON", properties_json(records, metadata), "chemstructure_properties.json", "application/json")
    col1.download_button("Molecule summary TXT", summary_txt(records, metadata), "chemstructure_summary.txt", "text/plain")
    col2.download_button("Standardized SDF", sdf_block(standardized.standardized_mol, metadata), "chemstructure_standardized.sdf", "chemical/x-mdl-sdfile")
    col1.download_button("Standardized MOL", mol_block(standardized.standardized_mol), "chemstructure_standardized.mol", "chemical/x-mdl-molfile")
    if png:
        col2.download_button("2D structure PNG", png, "chemstructure_2d.png", "image/png")
    if svg:
        col1.download_button("2D structure SVG", svg, "chemstructure_2d.svg", "image/svg+xml")
    if conformer and conformer.mol is not None:
        col2.download_button("3D conformer SDF", sdf_block(conformer.mol, metadata), "chemstructure_3d.sdf", "chemical/x-mdl-sdfile")
        col1.download_button("3D conformer PDB", pdb_block(conformer.mol), "chemstructure_3d.pdb", "chemical/x-pdb")
        col2.download_button("3D conformer XYZ", xyz_block(conformer.mol), "chemstructure_3d.xyz", "chemical/x-xyz")


def render_calculation_details(
    settings: dict[str, object],
    standardized: StandardizationResult,
    conformer: ConformerResult | None,
    selected_candidate: PubChemCompound | None,
    warnings: list[str],
) -> None:
    """Render transparency and provenance details."""

    details = {
        "Application version": APP_VERSION,
        "Developer": f"{DEVELOPER_NAME} <{DEVELOPER_EMAIL}>",
        "RDKit version": rdBase.rdkitVersion,
        "Input type": settings["input_type"],
        "Original input": safe_text(settings["user_input"]),
        "Original SMILES": standardized.original_smiles,
        "Standardized SMILES": standardized.standardized_smiles,
        "Largest fragment SMILES": standardized.largest_fragment_smiles,
        "Salt removed": standardized.salt_removed,
        "Tautomer canonicalized": standardized.tautomer_canonicalized,
    }
    if selected_candidate:
        details["PubChem CID"] = selected_candidate.cid
        details["PubChem compound name"] = selected_candidate.name
    if conformer:
        details.update(
            {
                "Conformers requested": conformer.requested_conformers,
                "Conformers generated": conformer.generated_conformers,
                "Force field requested": conformer.force_field_requested,
                "Force field used": conformer.force_field_used,
                "Selected conformer energy": conformer.selected_energy,
                "Optimization status": conformer.optimization_status,
            }
        )
    st.dataframe(pd.DataFrame(details.items(), columns=["Detail", "Value"]), use_container_width=True, hide_index=True)
    if warnings:
        st.subheader("Warnings Included in Exports")
        for warning in warnings:
            st.warning(warning)


def main() -> None:
    """Run Streamlit app."""

    st.set_page_config(page_title=APP_NAME, page_icon="CSE", layout="wide")
    st.markdown(
        """
        <style>
        .block-container {padding-top: 1.2rem; max-width: 1420px;}
        div[data-testid="stMetric"] {border: 1px solid #d9dee7; border-radius: 8px; padding: 0.75rem; background: #ffffff;}
        h1, h2, h3 {letter-spacing: 0;}
        </style>
        """,
        unsafe_allow_html=True,
    )
    settings = build_sidebar()
    st.title(APP_NAME)
    st.caption("RDKit-driven molecular structure, descriptor, alert, and conformer exploration.")

    selected_candidate: PubChemCompound | None = None
    iupac_name: str | None = None
    formula_warnings: list[str] = []
    smiles: str | None
    if settings["input_type"] == "Molecular formula":
        smiles, selected_candidate, formula_warnings = resolve_formula_input(str(settings["user_input"]))
        if selected_candidate:
            iupac_name = selected_candidate.name
    else:
        smiles = str(settings["user_input"]).strip()

    if not smiles:
        st.info("Enter a valid SMILES string or resolve a formula through PubChem to begin.")
        return

    parse_result = parse_smiles(smiles)
    if not parse_result.ok or parse_result.mol is None:
        for error in parse_result.errors:
            st.error(error)
        return

    try:
        parse_payload, records, standardized = cached_parse_standardize(
            smiles,
            bool(settings["remove_salts"]),
            bool(settings["canonicalize_tautomer"]),
        )
    except Exception as exc:
        st.error(f"Calculation could not continue: {exc}")
        return

    all_warnings = (
        list(parse_payload.get("warnings", []))
        + list(standardized.warnings)
        + formula_warnings
    )

    tabs = st.tabs(
        [
            "Molecule Summary",
            "2D Structure",
            "3D Structure",
            "Physicochemical Properties",
            "Drug-Likeness",
            "Structural Alerts",
            "Downloads",
            "Calculation Details",
        ]
    )

    png: bytes | None = None
    svg: str | None = None
    conformer: ConformerResult | None = None

    with tabs[0]:
        render_summary(records, standardized, parse_payload, iupac_name, all_warnings)
    with tabs[1]:
        png, svg = render_2d(standardized.standardized_mol)
    with tabs[2]:
        conformer = render_3d(standardized.standardized_mol, settings)
    with tabs[3]:
        grouped_property_tables(records)
    with tabs[4]:
        st.info(
            "These filters are heuristic property screens. They do not label a molecule as a drug or non-drug and are not evidence of efficacy, safety, permeability, or clinical suitability."
        )
        criteria = evaluate_druglikeness(properties_to_dict(records))
        st.dataframe(rule_dataframe(criteria), use_container_width=True, hide_index=True)
    with tabs[5]:
        render_alerts(standardized.standardized_mol)
    with tabs[6]:
        if png is None:
            try:
                png = mol_to_png_bytes(standardized.standardized_mol)
                svg = mol_to_svg(standardized.standardized_mol)
            except Exception:
                png = None
                svg = None
        if conformer is None:
            conformer = generate_conformer(
                standardized.standardized_mol,
                num_conformers=int(settings["num_conformers"]),
                max_iters=int(settings["max_iters"]),
                force_field=str(settings["force_field"]),
                include_hydrogens=bool(settings["include_h"]),
            )
        render_downloads(records, standardized, png, svg, conformer, settings, all_warnings)
    with tabs[7]:
        render_calculation_details(settings, standardized, conformer, selected_candidate, all_warnings)


if __name__ == "__main__":
    main()

