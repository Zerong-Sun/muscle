"""Fit only from the observed launch records. No access to the test process."""

from dataclasses import replace

import numpy as np
from kernel import Episodes, advance, analytic, fit, occupancy
from protocol import ARMS, CUT, LAGS, N_SIM, SYSTEMS, contexts, rng
from storage import timer


def forecast(case, run, data, model):
    n = SYSTEMS[case]
    c = len(contexts(n))
    rates = 2 * fit(data, n, "ctmc") if model == "fast" else fit(data, n, model)
    y = analytic(rates)
    ids = np.repeat(np.arange(c), N_SIM)
    ages = np.zeros(len(ids))
    # Independent direct and checkpointed propagations, including fresh random clocks.
    r = rng(case, run, 2, ARMS.index(model))
    _, _, paths = advance(r, rates, ids, ages, LAGS[-1], LAGS)
    r = rng(case, run, 3, ARMS.index(model))
    mid, age, _ = advance(r, rates, ids, ages, 2)
    end, _, _ = advance(r, rates, mid, age, 2)
    y["split"] = occupancy(np.array(contexts(n))[end, :1], c, n)[:, 0]
    y["lag"] = occupancy(paths, c, n)
    # Central 95% predictive interval, evaluated against future independent waits.
    e = -np.log1p(-np.array([0.025, 0.975]))
    a, b = rates.sum(2).T[:, :, None]
    y["interval"] = np.minimum(e / a, CUT) + np.maximum(0, e - CUT * a) / b
    y["rates"] = rates
    return y


def freeze_case(out, case, raw):
    forecasts, ablations = [], []
    for run in range(len(raw["duration"])):
        data = Episodes(**{k: v[run] for k, v in raw.items()})
        pred = []
        for model in ARMS:
            with timer(out, "fit_and_forecast", case, run, model):
                pred.append(forecast(case, run, data, model))
        forecasts.append({k: np.stack([y[k] for y in pred]) for k in pred[0]})
        with timer(out, "censor_controls", case, run):
            controls = (
                replace(data, known=data.known & (data.dest >= 0)),
                replace(data, known=np.ones_like(data.known)),
            )
            ablations.append([analytic(fit(d, SYSTEMS[case], "history"))["mean"] for d in controls])
    return dict(
        **{k: np.stack([y[k] for y in forecasts]) for k in forecasts[0]},
        ablation=np.array(ablations),
    )
