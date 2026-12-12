"""Scoring helpers for the forecast protocol."""

import numpy as np

from .forecast_grid import model_at_days
from .scoring import interval_production_rate


def observed_by_batch(observed):
    """Median measured methane indexed by batch and sampling day."""
    lookup = {}
    for _, row in observed.iterrows():
        lookup.setdefault(int(row["Batch ID"]), {})[float(row["day"])] = float(
            row["Cumulative Moles"]
        )
    return lookup


def _prediction(grid_entry, batch_id, day, anchor_day):
    if batch_id not in grid_entry:
        return np.nan
    model_days, model_moles = grid_entry[batch_id]
    sim_day = float(day) - float(anchor_day)
    if not len(model_days) or not model_days[0] <= sim_day <= model_days[-1]:
        return np.nan
    return model_at_days(model_days, model_moles, sim_day)


def _score_observations(predictions, measurements):
    """Score a fixed set of positive observations or reject incomplete coverage."""
    count = len(measurements)
    predictions = np.asarray(predictions, dtype=float)
    if not count or not np.isfinite(predictions).all():
        return np.inf, count

    log_observed = np.log10(measurements)
    # The logarithm needs a positive floor. Use one decade below the smallest
    # scored measurement, fixed across all candidates for this window.
    log_floor = log_observed.min() - 1
    log_predictions = np.full(count, log_floor)
    positive = predictions > 0
    log_predictions[positive] = np.maximum(
        np.log10(predictions[positive]), log_floor
    )
    return float(np.sqrt(np.mean((log_predictions - log_observed) ** 2))), count


def score_window(grid_entry, observed, days, anchor_day=0):
    """Score cumulative methane at the same positive observations for every candidate."""
    predictions, measurements = [], []
    for _, row in observed[observed["day"].isin(days)].iterrows():
        measured = row["Cumulative Moles"]
        if np.isfinite(measured) and measured > 0:
            measurements.append(measured)
            predictions.append(
                _prediction(grid_entry, int(row["Batch ID"]), row["day"], anchor_day)
            )
    return _score_observations(predictions, measurements)


def score_flux_window(grid_entry, observed, pairs, anchor_day=0):
    """Score positive measured interval rates, including zero modelled rates."""
    predictions, measurements = [], []
    for batch_id, batch_measured in observed_by_batch(observed).items():
        for t0, t1 in pairs:
            if t0 not in batch_measured or t1 not in batch_measured:
                continue
            measured = interval_production_rate(
                batch_measured[t0], batch_measured[t1], t0, t1
            )
            if np.isfinite(measured) and measured > 0:
                measurements.append(measured)
                predictions.append(
                    interval_production_rate(
                        _prediction(grid_entry, batch_id, t0, anchor_day),
                        _prediction(grid_entry, batch_id, t1, anchor_day),
                        t0,
                        t1,
                    )
                )
    return _score_observations(predictions, measurements)
