"""Mass and nitrogen budget for insect bioconversion of organic waste."""
from __future__ import annotations

from dataclasses import dataclass

__all__ = ["Bioconversion", "bioconversion"]


@dataclass(frozen=True)
class Bioconversion:
    """Dry matter in kg; fractions between 0 and 1."""

    substrate_dm: float
    larvae_dm: float
    frass_dm: float
    lost_dm: float
    bioconversion_rate: float
    substrate_reduction: float
    nitrogen_in: float | None
    nitrogen_in_larvae: float | None
    nitrogen_in_frass: float | None
    nitrogen_lost: float | None


def bioconversion(
    substrate_dm_kg: float,
    larvae_dm_kg: float,
    frass_dm_kg: float,
    substrate_n_fraction: float | None = None,
    larvae_n_fraction: float | None = None,
    frass_n_fraction: float | None = None,
) -> Bioconversion:
    """Close the dry matter budget of a rearing batch.

    bioconversion_rate : larvae dry matter / substrate dry matter.
    substrate_reduction : (substrate - frass) / substrate.
    lost_dm : dry matter not recovered in larvae or frass, which left as
        carbon dioxide, water of metabolism, and other gases.

    With all three nitrogen fractions (shares of dry matter, from analysis)
    the nitrogen budget is closed the same way.
    """
    if substrate_dm_kg <= 0 or larvae_dm_kg < 0 or frass_dm_kg < 0:
        raise ValueError("substrate must be positive and outputs non-negative")
    lost = substrate_dm_kg - larvae_dm_kg - frass_dm_kg
    if lost < -1e-9:
        raise ValueError("larvae and frass exceed the substrate supplied; check that all values are dry matter")
    n_in = n_l = n_f = n_lost = None
    fractions = (substrate_n_fraction, larvae_n_fraction, frass_n_fraction)
    if all(f is not None for f in fractions):
        if any(not 0 <= f <= 1 for f in fractions):
            raise ValueError("nitrogen fractions must be between 0 and 1")
        n_in = substrate_dm_kg * substrate_n_fraction
        n_l = larvae_dm_kg * larvae_n_fraction
        n_f = frass_dm_kg * frass_n_fraction
        n_lost = n_in - n_l - n_f
        if n_lost < -1e-9:
            raise ValueError("nitrogen in larvae and frass exceeds nitrogen supplied; check the fractions")
    elif any(f is not None for f in fractions):
        raise ValueError("give all three nitrogen fractions or none")
    return Bioconversion(substrate_dm_kg, larvae_dm_kg, frass_dm_kg, max(lost, 0.0), larvae_dm_kg / substrate_dm_kg,
                         (substrate_dm_kg - frass_dm_kg) / substrate_dm_kg, n_in, n_l, n_f,
                         None if n_lost is None else max(n_lost, 0.0))
