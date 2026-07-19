"""Streamlit UI helper functions."""

from __future__ import annotations

from collections import defaultdict
from typing import Iterable

import pandas as pd
import streamlit as st

from chemapp.descriptors import PropertyRecord
from chemapp.druglikeness import RuleCriterion


def property_dataframe(records: Iterable[PropertyRecord], group: str | None = None) -> pd.DataFrame:
    """Return grouped property records as a presentation DataFrame."""

    selected = [record for record in records if group is None or record.group == group]
    return pd.DataFrame(
        [
            {
                "Property": record.property,
                "Value": record.value,
                "Unit": record.unit,
                "Typical guideline or reference range": record.guideline,
                "Interpretation": record.interpretation,
                "Calculation source": record.source,
            }
            for record in selected
        ]
    )


def grouped_property_tables(records: list[PropertyRecord]) -> None:
    """Render properties as grouped Streamlit tables."""

    groups: dict[str, list[PropertyRecord]] = defaultdict(list)
    for record in records:
        groups[record.group].append(record)
    for group, group_records in groups.items():
        st.subheader(group)
        st.dataframe(property_dataframe(group_records), use_container_width=True, hide_index=True)


def rule_dataframe(criteria: list[RuleCriterion]) -> pd.DataFrame:
    """Return drug-likeness rules as a presentation DataFrame."""

    return pd.DataFrame(
        [
            {
                "Filter": item.filter_name,
                "Criterion": item.criterion,
                "Value": item.value,
                "Accepted range": item.accepted_range,
                "Status": "Within guideline" if item.within_guideline else "Outside guideline",
                "Note": item.note,
            }
            for item in criteria
        ]
    )

