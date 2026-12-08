"""Repeatable tree accumulation; no model, input, or score formula changes."""
def predict_proba(model,values):
    # Parallel forest workers add completed tree results in arrival order.
    # Execute those same fitted trees in stored order for repeatable floats.
    if not hasattr(model,'estimators_') or not hasattr(model,'n_jobs'):
        return model.predict_proba(values)
    original_jobs=model.n_jobs
    try:
        model.n_jobs=1
        return model.predict_proba(values)
    finally:
        model.n_jobs=original_jobs
