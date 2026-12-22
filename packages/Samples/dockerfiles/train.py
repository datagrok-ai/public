import pickle
import pandas as pd
from sklearn.neighbors import KNeighborsClassifier, KNeighborsRegressor
from sklearn.utils.multiclass import type_of_target


def PyKNNTrain(
    df: pd.DataFrame,
    predictColumn: str,
    n_neighbors: int,
    weights: str,
    leaf_size: int,
    p: int,
    metric: str,
    algorithm: str
) -> bytes:
    """Train a KNN model and return it serialized: a regressor for continuous targets, a classifier otherwise."""
    X = df.drop(columns=[predictColumn])
    y = df[predictColumn].to_numpy()

    estimator = KNeighborsRegressor if type_of_target(y) == "continuous" else KNeighborsClassifier
    model = estimator(
        n_neighbors=n_neighbors,
        weights=weights,
        leaf_size=leaf_size,
        p=p,
        metric=metric,
        algorithm=algorithm
    )
    model.fit(X, y)

    return pickle.dumps(model)
