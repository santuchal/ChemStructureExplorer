"""Rule-based drug-likeness and property-filter calculations."""

from __future__ import annotations

from dataclasses import dataclass, asdict


@dataclass(frozen=True)
class RuleCriterion:
    """A single heuristic filter criterion."""

    filter_name: str
    criterion: str
    value: float | int | str | None
    accepted_range: str
    within_guideline: bool
    note: str = "Heuristic screen; not evidence of efficacy, safety, or clinical suitability."

    def as_dict(self) -> dict[str, object]:
        return asdict(self)


def _num(props: dict[str, object], key: str, default: float = 0.0) -> float:
    value = props.get(key, default)
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return default


def evaluate_druglikeness(props: dict[str, object]) -> list[RuleCriterion]:
    """Evaluate Lipinski, Veber, Ghose, Egan, and Muegge filters."""

    mw = _num(props, "Average molecular weight")
    logp = _num(props, "Crippen logP")
    hbd = _num(props, "Hydrogen-bond donors")
    hba = _num(props, "Hydrogen-bond acceptors")
    rot = _num(props, "Rotatable bonds")
    tpsa = _num(props, "Topological polar surface area")
    mr = _num(props, "Molar refractivity")
    atoms = _num(props, "Number of atoms")
    rings = _num(props, "Total rings")
    carbons = _num(props, "Number of carbon atoms")

    criteria = [
        RuleCriterion("Lipinski Rule of Five", "Molecular weight <= 500", mw, "<= 500 Da", mw <= 500),
        RuleCriterion("Lipinski Rule of Five", "Crippen logP <= 5", logp, "<= 5", logp <= 5),
        RuleCriterion("Lipinski Rule of Five", "H-bond donors <= 5", hbd, "<= 5", hbd <= 5),
        RuleCriterion("Lipinski Rule of Five", "H-bond acceptors <= 10", hba, "<= 10", hba <= 10),
        RuleCriterion("Veber Rules", "Rotatable bonds <= 10", rot, "<= 10", rot <= 10),
        RuleCriterion("Veber Rules", "TPSA <= 140 A^2", tpsa, "<= 140 A^2", tpsa <= 140),
        RuleCriterion("Ghose Filter", "Molecular weight 160-480", mw, "160-480 Da", 160 <= mw <= 480),
        RuleCriterion("Ghose Filter", "Crippen logP -0.4 to 5.6", logp, "-0.4 to 5.6", -0.4 <= logp <= 5.6),
        RuleCriterion("Ghose Filter", "Molar refractivity 40-130", mr, "40-130", 40 <= mr <= 130),
        RuleCriterion("Ghose Filter", "Atom count 20-70", atoms, "20-70 atoms", 20 <= atoms <= 70),
        RuleCriterion("Egan Filter", "Crippen logP <= 5.88", logp, "<= 5.88", logp <= 5.88),
        RuleCriterion("Egan Filter", "TPSA <= 131.6 A^2", tpsa, "<= 131.6 A^2", tpsa <= 131.6),
        RuleCriterion("Muegge Filter", "Molecular weight 200-600", mw, "200-600 Da", 200 <= mw <= 600),
        RuleCriterion("Muegge Filter", "Crippen logP -2 to 5", logp, "-2 to 5", -2 <= logp <= 5),
        RuleCriterion("Muegge Filter", "TPSA <= 150 A^2", tpsa, "<= 150 A^2", tpsa <= 150),
        RuleCriterion("Muegge Filter", "Total rings <= 7", rings, "<= 7", rings <= 7),
        RuleCriterion("Muegge Filter", "Rotatable bonds <= 15", rot, "<= 15", rot <= 15),
        RuleCriterion("Muegge Filter", "H-bond donors <= 5", hbd, "<= 5", hbd <= 5),
        RuleCriterion("Muegge Filter", "H-bond acceptors <= 10", hba, "<= 10", hba <= 10),
        RuleCriterion("Muegge Filter", "Carbon atoms >= 5", carbons, ">= 5", carbons >= 5),
    ]
    lipinski_violations = sum(
        1 for item in criteria if item.filter_name == "Lipinski Rule of Five" and not item.within_guideline
    )
    criteria.append(
        RuleCriterion(
            "Lipinski Rule of Five",
            "Total violations",
            lipinski_violations,
            "Fewer violations are generally preferred",
            lipinski_violations <= 1,
        )
    )
    return criteria

