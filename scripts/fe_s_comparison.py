"""Coefficient comparison and plot panels shared by the Fe-S reproductions."""

from __future__ import annotations

import numpy as np

from scripts.validate_primary_eos_refits import _similar


def compare(published, refit):
    """Rows of ``{name: (value, error)}`` pairs for the refit ledger."""
    rows = []
    for name, (value, error) in published.items():
        fitted, fitted_error = refit[name]
        difference = fitted - value
        rows.append(
            {
                "parameter": name,
                "published": value,
                "published_error": error,
                "refit": fitted,
                "refit_error": fitted_error,
                "difference": difference,
                "relative_difference": abs(difference / value),
                "within_combined_2sigma": None
                if error is None
                else bool(abs(difference) <= 2 * np.hypot(error, fitted_error)),
                "similar": _similar(name, value, fitted),
            }
        )
    return rows


def check_published(record, published):
    """Refuse constants of a script that differ from the record they describe."""
    thermal = record.get("thermal") or {}
    values = {**record["eos"]["parameters"], **thermal.get("parameters", {})}
    errors = {**record["parameter_errors"], **thermal.get("parameter_errors", {})}
    for name, expected in published.items():
        if (values[name], errors[name]) != tuple(expected):
            raise ValueError(
                f"{record['identifier']}: {name} is {values[name]} "
                f"({errors[name]}), not {expected}"
            )


def status(rows):
    """The ledger rule: parity needs both tests, similar needs either one."""
    if all(r["similar"] and r["within_combined_2sigma"] is True for r in rows):
        return "parity"
    if all(r["similar"] or r["within_combined_2sigma"] is True for r in rows):
        return "similar"
    return "parity_not_achieved"


def standard_errors(fit, absolute=False):
    """One standard error per coefficient of a scipy least-squares result."""
    covariance = np.linalg.inv(fit.jac.T @ fit.jac)
    if not absolute:
        covariance = covariance * np.sum(fit.fun**2) / (len(fit.fun) - len(fit.x))
    return np.sqrt(np.diag(covariance))
