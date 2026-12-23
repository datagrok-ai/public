import pickle
import pandas as pd


def PyKNNApply(
    model: bytes,
    df: pd.DataFrame,
    nameskeys: str = None,
    namesvalues: str = None
) -> pd.DataFrame:
    """Apply a trained KNN model to a dataset and return predictions."""
    keys = [k for k in (nameskeys or "").split(",") if k]
    values = [v for v in (namesvalues or "").split(",") if v]

    if keys and values and len(keys) == len(values):
        df = df.rename(columns=dict(zip(values, keys)))

    trained_model = pickle.loads(model)
    complete = df.notna().all(axis=1)
    preds = pd.Series(index=df.index, dtype=float)
    if complete.any():
        preds[complete] = trained_model.predict(df[complete].to_numpy())

    return pd.DataFrame({"pred": preds})
